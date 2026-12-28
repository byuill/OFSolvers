"""Steady 3D vessel wake, squat and propeller cases for OpenFOAM v1912 interFoam.

The vessel is held still and the water, bed and banks move past it, on a mesh fitted to the
hull. Each run marches to a steady state with a local time step per cell. Sinkage and trim are
found by balancing the measured lift and pitching moment against the vessel's weight, one
attitude at a time, rather than by letting the hull bounce freely.

    python vessel_case.py write case.json CASE      # write one case, vessel at rest attitude
    python vessel_case.py run   case.json FOLDER    # solve, with the sinkage and trim loop
    python vessel_case.py report FOLDER             # compare with one-dimensional canal theory

Axes: x forward from midships, y to port from the centreline, z up from the still water level.
"""
import argparse, json, math, os, re, shutil, subprocess
from dataclasses import asdict, dataclass, field as default, fields, replace
from pathlib import Path

import numpy as np

import bank_erosion
import tide as tides
from riprap_case import field, foam, write
from rock_models import mass_properties, read_stl, stl

G, RHO = 9.81, 1000.
HULLS = ('barge', 'workboat', 'tow', 'none')
GATES = ('sector', 'miter', 'slide', 'lift')


def require(ok, message):
    if not ok:
        raise ValueError(message)


@dataclass(frozen=True)
class Hull:
    kind: str = 'barge'
    length: float = 59.4
    beam: float = 10.7
    draft: float = 2.7
    freeboard: float = 1.5
    rake: float = .12                # share of the length over which the ends rise (barge, tow)
    entry: float = .35               # share of the length over which the bow narrows (workboat)
    bilge: float = .08               # corner cut, share of beam
    stl: str = ''                    # own closed hull, metres, in the axes above

    def __post_init__(self):
        require(self.kind in HULLS, f'Hull kind must be one of {HULLS}')
        require(min(self.length, self.beam, self.draft, self.freeboard) > 0, 'Hull dimensions must be positive')
        require(0 < self.rake < .5 and 0 < self.entry < .8 and 0 < self.bilge < .4, 'Check rake, entry and bilge')


@dataclass(frozen=True)
class Propeller:
    radius: float = .9
    depth: float = 1.6               # shaft below still water
    position: float = -1.2           # behind the stern
    offsets: tuple = (0.,)           # sideways positions; one shaft per entry, port side only in half models
    torque_ratio: float = .17        # torque / (thrust x diameter); swirl needs a full model
    thrust: float = 0.               # N per shaft; 0 = balance the hull's drag


@dataclass(frozen=True)
class Gate:
    x: float                         # from the chamber centre, m
    opening: tuple = ((0., 0.),)     # (seconds, 0 closed .. 1 open), smooth in between
    kind: str = 'sector'
    thickness: float = 1.            # at least two cells
    facing: int = 1                  # side the leaves bulge or point to: 1 ahead, -1 astern

    def __post_init__(self):
        times = [t for t, _ in self.opening]
        require(self.kind in GATES, f'Gate kind must be one of {GATES}')
        require(times == sorted(set(times)) and times and all(0 <= o <= 1 for _, o in self.opening), 'Gate times must rise and openings lie between 0 and 1')
        require(self.facing in (1, -1) and self.thickness > 0, 'Check gate thickness and facing')

    def line(self, y, half):
        """Where the closed gate crosses each y, from its own x."""
        gap = half - np.minimum(abs(np.asarray(y, float)), half)
        shape = {'sector': np.sqrt((half / math.cos(math.pi / 6)) ** 2 - gap ** 2), 'miter': gap * math.tan(math.radians(18))}
        return self.x + self.facing * shape.get(self.kind, 0 * gap)


@dataclass(frozen=True)
class Lock:
    length: float = 182.9            # between gates
    width: float = 25.6
    floor: float = -4.               # chamber floor and sills
    top: float = 2.                  # walls and gates
    centre: float = 0.               # x of the chamber centre when the clock starts
    approach: float = 0.             # wall beyond each gate; 0 = room for the gate recesses
    gates: tuple = ()
    levels: tuple = (0., 0., 0.)     # still water astern of the lock, in the chamber, ahead of it
    duration: float = 300.           # simulated time, s
    frames: float = 0.               # save the flow this often, s; 0 = at the end only

    def __post_init__(self):
        require(self.length > self.width > 0 and self.top > max(self.levels) and self.floor < min(self.levels), 'Check lock size, floor, top and levels')
        require(len(self.levels) == 3 and self.duration > 0 and self.frames >= 0, 'Give three levels and a duration')
        require(all(abs(g.x) <= self.length / 2 + 1e-6 for g in self.gates), 'Gates must lie within the chamber length')
        xs = [g.x for g in self.gates]
        require(xs == sorted(xs), 'List gates from astern to ahead')
        require(len(self.gates) == 2 or len(set(self.levels)) == 1, 'Different water levels need two gates')

    @property
    def wall(self):
        return self.approach or .8 * self.width + max([g.thickness for g in self.gates], default=0)

    @property
    def level(self):
        return len(set(self.levels)) == 1 and self.levels[0] == 0


@dataclass(frozen=True)
class Sediment:
    """One suspended sediment, exchanged with a finite bed and banks. SI units."""
    grain: float = 3e-5              # diameter, m
    settling: float = 5e-4           # m/s, include flocculation for mud; 0 = from grain size
    initial: float = .05             # suspended in the water at the start, kg/m3
    ahead: float = .05               # arriving through the open boundary ahead, kg/m3
    astern: float = .05              # arriving through the open boundary astern, if water flows in there
    bed_stress: float = .2           # stress that starts bed erosion, Pa
    bed_rate: float = 1e-4           # erosion at twice that stress, kg/m2/s
    bank_stress: float = .5
    bank_rate: float = 5e-5
    exponent: float = 1.             # 1 for mud; about 1.5 for sand
    bed_layer: float = .1            # erodible thickness, m
    dry_density: float = 500.        # of the bed deposit, kg/m3
    grain_density: float = 2650.
    duration: float = 0.             # s; 0 = long enough for ground to pass the whole model, or the lock's duration
    passages: float = 1.             # per year, for the yearly figures
    rolling: bool = False            # grains also roll along the bed (sand and gravel)
    years: float = 0.                # reshape the channel over this long; 0 = keep its shape
    steps: int = 4                   # flow is worked out afresh at least this many times; more when the bed moves fast
    bank_strength: float = 5000.     # undrained shear strength of the banks, Pa
    bank_weight: float = 1500.       # density of the wet bank soil, kg/m3
    bank_top: float = .5             # bank height above still water, m
    overhang: float = .3             # undercut that stands before the bank above falls, m
    debris: float = .5               # share of fallen soil that stays at the toe

    def __post_init__(self):
        numbers = [float(getattr(self, n)) for n in self.__dataclass_fields__]
        require(all(math.isfinite(q) and q >= 0 for q in numbers), 'Sediment settings cannot be negative')
        require(min(self.grain, self.bed_stress, self.bank_stress, self.exponent, self.bed_layer, self.dry_density) > 0
                and self.grain_density > RHO, 'Check grain size, critical stresses, exponent, bed layer and densities')
        require(self.passages > 0 or not self.years, 'Reshaping needs passages per year')
        require(self.steps >= 1 and self.bank_strength > 0 and self.bank_weight > RHO and self.debris <= 1, 'Check reshaping steps, bank strength, bank density and debris share')

    def shields(self, stress):
        return stress / ((self.grain_density - RHO) * G * self.grain)


@dataclass(frozen=True)
class Salt:
    """Salinity at the start, g/kg, on each side of a lock and in its chamber."""
    astern: float = 0.
    chamber: float = 0.
    ahead: float = 20.
    lockages: float = 10.            # like this one, per day, for the daily figure
    contraction: float = 7.7e-4      # relative density gained per g/kg

    def __post_init__(self):
        require(all(math.isfinite(q) and 0 <= q <= 45 for q in (self.astern, self.chamber, self.ahead)), 'Salinity must lie between 0 and 45 g/kg')
        require(self.lockages >= 0 and 0 <= self.contraction < .01, 'Check lockages per day and contraction')

    @property
    def values(self):
        return self.astern, self.chamber, self.ahead


@dataclass(frozen=True)
class Case:
    speed: float = 1.8               # through the water, m/s
    speeds: tuple = ()               # with a lock: (seconds, m/s) points; the vessel may slow, stop and set off again
    rise: bool = False               # with a lock: let the vessel rise, sink and trim as the water changes
    current: float = 0.              # river or tide over the ground, m/s; positive when it follows the vessel
    width: float = 45.               # at the water surface
    depth: float = 4.
    side_slope: float = 0.           # horizontal per vertical
    hull: Hull = default(default_factory=Hull)
    propeller: object = None
    full: bool = False               # model both sides
    offset: float = 0.               # sailing line from the centreline, full models only
    ahead: float = 1.                # clear water ahead of the bow, hull lengths
    astern: float = 1.3
    cell: float = 1.                 # along the hull, m
    cell_y: float = .5
    cell_z: float = .1               # at the water surface
    layers_below: int = 3            # fewest cells under the keel
    roughness: float = .002          # bed and bank roughness height, m
    settle: float = 0.               # longest run, s, 0 = two crossings by a long wave; stops sooner once the hull forces hold still
    attitudes: int = 5               # sinkage and trim corrections
    courant: float = 30.             # real-time stage; only stray air cells get near this, see step
    step: float = 0.                 # largest time step, as cells travelled at vessel speed; 0 = .3, or .16 with a lock
    air_speed: float = 6.            # limit on spurious air jets, times the vessel speed
    processors: int = 2
    lock: object = None              # a Lock inside the domain
    sediment: object = None          # a Sediment, solved once the flow has settled
    bed_shape: tuple = ()            # (y, rise of the bed) from the plain section, both sides alike, m
    bank_shape: tuple = ()           # (z, retreat of the bank) from the plain section, m
    salt: object = None              # a Salt, with a lock
    tide: object = None              # a tide.Tide: run at several stages of the tidal day
    tide_ahead: tuple = ()           # (seconds, change of water level, m) at that end during the run
    tide_astern: tuple = ()
    domain: tuple = ()               # (aft x, forward x) of the mesh, even cells throughout; needed with a lock

    def __post_init__(self):
        if self.lock:
            require(len(self.domain) == 2 and self.domain[0] < self.domain[1], 'A lock needs a domain: (aft x, forward x)')
            require(self.speed == 0 or self.lock.level or self.speeds, 'A vessel at steady speed needs equal water levels at 0. Give it a speed timetable to stop in the chamber')
            require(self.hull.kind == 'none' or self.lock.level or self.lock.levels[0] == 0, 'The vessel starts astern of the lock, so that water level must be 0')
            require(not self.rise or self.hull.kind != 'none', 'There is no vessel to rise')
            times = [t for t, _ in self.speeds]
            require(times == sorted(set(times)) and all(v >= 0 for _, v in self.speeds), 'Speed timetable times must rise and speeds cannot be negative')
            require(not self.speeds or self.speeds[0][1] == self.speed, 'The speed timetable must start at the vessel speed')
            require(self.lock.width + 6 * self.cell_y <= 2 * self.toe + 1e-9 and self.lock.floor >= -self.depth, 'The lock must fit in the channel with three cells of wall on each side')
            require(all(g.thickness >= 2 * self.cell - 1e-9 for g in self.lock.gates), 'Gates need at least two cells through their thickness')
            require(self.hull.kind == 'none' or self.hull.beam + 2 * self.cell_y < self.lock.width, 'The vessel does not fit in the lock')
            require(self.hull.kind == 'none' or self.hull.draft + 2 * self.cell_z < -self.lock.floor + min(self.lock.levels), 'The vessel needs clearance over the sill')
            if self.speed == 0:
                a = self.lock.length / 2 + self.lock.wall
                require(self.domain[0] < self.lock.centre - a and self.lock.centre + a < self.domain[1], 'The domain must extend beyond the lock')
        require(not (self.sediment and self.sediment.years) or not (self.lock or self.current < 0 and self.ground_speed <= 0), 'Reshaping works without a lock')
        require(not (self.tide and self.sediment and self.sediment.years), 'Reshaping over years does not work with a tide yet; use the erosion averaged over the tide')
        for shape in (self.bed_shape, self.bank_shape):
            require([q for q, _ in shape] == sorted({q for q, _ in shape}), 'Shape points must be in rising order')
        if self.bed_shape and self.hull.kind != 'none':
            under = [r for y, r in self.bed_shape if y < self.hull.beam / 2 + abs(self.offset)]
            require(self.depth - max(under, default=0.) > self.hull.draft + 2 * self.cell_z, 'The bed has risen too close to the keel')
        require(not self.sediment or not (self.lock and self.lock.floor > -self.depth + 1e-6), 'With sediment, set the chamber floor at the channel bed')
        require(self.lock or not (self.speeds or self.rise), 'A speed timetable and rising vessel need a lock')
        require(not self.salt or (self.lock and len(self.lock.gates) == 2), 'Salt needs a lock with two gates')
        require(not (self.rise and self.sediment), 'Sediment cannot be combined with a rising vessel')
        require(self.speed > 0 or (self.speed == 0 and self.lock), 'Only a lock case can have a vessel at rest')
        require(not self.current or not self.lock, 'A current cannot be combined with a lock; set different water levels instead')
        require(self.speed == 0 or self.ground_speed > 0, 'The vessel must make headway over the ground')
        require(self.hull.kind != 'none' or (self.lock and not self.propeller), 'Only a lock case can run without a vessel')
        require(min(self.width, self.depth, self.cell, self.cell_y, self.cell_z) > 0, 'Case sizes must be positive')
        afloat = self.hull.kind != 'none'
        require(not afloat or self.hull.draft + 2 * self.cell_z < self.depth, 'The vessel needs clearance above the bed')
        require(not afloat or self.width / 2 - self.side_slope * self.hull.draft > self.hull.beam / 2 + abs(self.offset), 'The vessel touches the banks')
        require(self.full or not self.offset, 'An off-centre vessel needs a full model')
        require(not self.side_slope or self.width > 2 * self.side_slope * self.depth, 'Side slopes meet above the bed')
        require(not afloat or self.toe - abs(self.offset) > self.hull.beam / 2 + 2 * self.cell_y, 'The vessel must fit over the flat part of the bed')

    @property
    def area(self):
        area = self.depth * (self.width - self.side_slope * self.depth)
        if self.bed_shape:
            y = np.linspace(0, self.toe, 400); area -= 2 * float(np.interp(y, *zip(*self.bed_shape)).mean()) * self.toe
        if self.bank_shape:
            z = np.linspace(-self.depth, 0, 400); area += 2 * float(np.interp(z, *zip(*self.bank_shape)).mean()) * self.depth
        return area

    @property
    def toe(self):
        return self.width / 2 - self.side_slope * self.depth

    @property
    def top_speed(self):
        return max([self.speed] + [v for _, v in self.speeds])

    def speed_at(self, t):
        return float(np.interp(t, *zip(*self.speeds))) if self.speeds else self.speed

    def distance(self, t):
        """Travelled by the vessel since the clock started."""
        if not self.speeds:
            return self.speed * t
        times = sorted({0., float(t), *(q for q, _ in self.speeds if 0 < q < t)})
        v = [self.speed_at(q) for q in times]
        return float(sum((a + b) / 2 * (q - p) for a, b, p, q in zip(v, v[1:], times, times[1:])))

    @property
    def ground_speed(self):
        return self.speed + self.current

    @property
    def warm_up(self):
        """Time to reach speed, s: about that of a long wave running three hull lengths."""
        return 0. if self.lock or self.speed == 0 else float(f'{3 * self.hull.length / math.sqrt(9.81 * self.depth):.3g}')

    @property
    def time_step(self):
        return (self.step or (.16 if self.lock else .3)) * self.cell / max(self.top_speed, .5)

    @property
    def celerity(self):
        return math.sqrt(G * self.area / self.width)

    @property
    def duration(self):
        crossing = self.hull.length * (1 + self.ahead + self.astern) / (self.celerity - min(self.speed, .8 * self.celerity))
        if self.lock:
            return self.lock.duration
        return self.settle or round(2 * crossing)

    @property
    def sediment_duration(self):
        length = self.domain[1] - self.domain[0] if self.domain else self.hull.length * (1 + self.ahead + self.astern)
        return self.sediment.duration or (self.duration if self.lock else math.ceil(1.05 * length / self.ground_speed))

    def theory(self, block=.9):
        h = self.hull
        return bank_erosion.primary(bank_erosion.Channel(self.width, self.depth, self.side_slope),
                                    bank_erosion.Vessel('vessel', h.length, h.beam, h.draft, self.speed, block))


def load(path):
    return from_dict(json.loads(Path(path).read_text()))


def from_dict(data):
    data = dict(data); data.pop('iterations', None)                 # a start-up stage in older files
    data['hull'] = Hull(**data.get('hull', {}))
    if data.get('lock') is not None:
        k = dict(data['lock']); k['gates'] = tuple(Gate(**{**g, 'opening': tuple(map(tuple, g.get('opening', ((0, 0),))))}) for g in k.get('gates', ()))
        data['lock'] = Lock(**{**k, 'levels': tuple(k.get('levels', (0., 0., 0.)))})
    if data.get('sediment') is not None:
        data['sediment'] = Sediment(**data['sediment'])
    if data.get('salt') is not None:
        data['salt'] = Salt(**data['salt'])
    for name in ('bed_shape', 'bank_shape', 'tide_ahead', 'tide_astern'):
        data[name] = tuple(map(tuple, data.get(name, ())))
    if data.get('tide') is not None:
        q = dict(data['tide'])
        for name in ('constituents', 'record'):
            if name in q:
                q[name] = tuple(map(tuple, q[name]))
        data['tide'] = tides.Tide(**q)
    data['speeds'] = tuple(map(tuple, data.get('speeds', ())))
    data['domain'] = tuple(data.get('domain', ()))
    if data.get('propeller') is not None:
        data['propeller'] = Propeller(**{**data['propeller'], 'offsets': tuple(data['propeller'].get('offsets', (0.,)))})
    return Case(**data)


# ---------------------------------------------------------------- hull

def _section(x, hull):
    """Half breadth and keel level at one station."""
    s, half = x / hull.length + .5, hull.beam / 2
    if hull.kind in ('barge', 'tow'):
        t = max(1 - s / hull.rake, 1 - (1 - s) / hull.rake, 0)       # 0 along the flat bottom, 1 at the ends
        keel = -hull.draft + t ** 1.5 * (hull.draft + .3 * hull.freeboard)
        if hull.kind == 'tow' and s < .18:                          # pushboat behind the barges
            half, keel = .55 * half, max(-.8 * hull.draft, -hull.draft + (max(1 - s / .08, 0)) ** 1.5 * .9 * hull.draft)
        return half, keel
    bow = max((s - 1 + hull.entry) / hull.entry, 0)
    stern = max(1 - s / .25, 0)
    return half * max(1 - bow ** 2, .04) * (1 - .12 * stern), -hull.draft * (1 - .55 * stern ** 1.5) * (1 - .6 * bow ** 4)


def hull_surface(hull, stations=81):
    """Closed triangulated hull at rest: vertices, faces."""
    if hull.stl:
        vertices, faces = np.unique(read_stl(hull.stl).round(6).reshape(-1, 3), axis=0, return_inverse=True)
        faces = faces.reshape(-1, 3)
        return vertices, faces if signed_volume(vertices[faces]) > 0 else faces[:, ::-1]
    xs = set(np.linspace(-.5, .5, stations) * hull.length)
    if hull.kind == 'tow':
        xs |= {(.18 - .5) * hull.length - 1e-3 * hull.length, (.18 - .5) * hull.length}
    rings = []
    for x in sorted(xs):
        b, k = _section(x, hull)
        c = min(hull.bilge * hull.beam, .4 * b, .45 * (hull.freeboard - k))
        half = [(b - c, k), (b, k + c), (b, hull.freeboard)]
        rings.append([(x, y, z) for y, z in half] + [(x, -y, z) for y, z in reversed(half)])
    n, m = len(rings), 6
    v = np.array(rings).reshape(-1, 3)
    f = []
    for i in range(n - 1):
        for j in range(m):
            a, b, c, d = i * m + j, i * m + (j + 1) % m, (i + 1) * m + (j + 1) % m, (i + 1) * m + j
            f += [(a, b, c), (a, c, d)]
    for j in range(1, m - 1):
        f += [(0, j + 1, j), ((n - 1) * m, (n - 1) * m + j, (n - 1) * m + j + 1)]
    f = np.array(f)
    if signed_volume(v[f]) < 0:
        f = f[:, ::-1]
    return v, f


def signed_volume(t):
    return float(np.einsum('ij,ij->i', t[:, 0], np.cross(t[:, 1], t[:, 2])).sum() / 6)


def place(vertices, sinkage=0., trim=0., offset=0.):
    """Move a hull to an attitude. Sinkage is down; trim (radians) is bow down, about midships."""
    x, y, z = vertices.T
    c, s = math.cos(trim), math.sin(trim)
    return np.column_stack([x * c + z * s, y + offset, -x * s + z * c - sinkage])


def _clip(t):
    """Parts of triangles below z = 0."""
    out = []
    for tri in t:
        below = tri[:, 2] <= 0
        if below.all():
            out.append(tri)
        elif below.any():
            poly = []
            for i in range(3):
                a, b = tri[i], tri[(i + 1) % 3]
                if a[2] <= 0:
                    poly.append(a)
                if (a[2] <= 0) != (b[2] <= 0):
                    poly.append(a + (b - a) * (a[2] / (a[2] - b[2])))
            out += [np.array([poly[0], poly[i], poly[i + 1]]) for i in range(1, len(poly) - 1)]
    return np.array(out).reshape(-1, 3, 3)


def buoyancy(triangles):
    """Still-water lift [N] and bow-down moment [N m] about midships at the water line."""
    t = _clip(np.asarray(triangles, float))
    s = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]) / 2          # outward area
    mid = (t + np.roll(t, 1, axis=1)) / 2                           # exact for products of linear terms
    p = -RHO * G * mid[:, :, 2]
    fx, fz = -p * s[:, None, 0], -p * s[:, None, 2]
    return float(fz.mean(1).sum()), float((mid[:, :, 2] * fx - mid[:, :, 0] * fz).mean(1).sum())


def stiffness(triangles, step=.01):
    """Change in lift per metre of sinkage, and in bow-up moment per radian of trim."""
    v = np.asarray(triangles, float)
    flat = v.reshape(-1, 3)
    base = buoyancy(v)
    heave = buoyancy(place(flat, step).reshape(v.shape))
    pitch = buoyancy(place(flat, 0, step / 10).reshape(v.shape))
    return (heave[0] - base[0]) / step, -(pitch[1] - base[1]) / (step / 10)


# ---------------------------------------------------------------- mesh

def spaced(length, first, ratio, largest):
    """Number of cells and last/first ratio for a stretch growing from `first`."""
    sizes, total = [first], first
    while total < length:
        sizes.append(min(sizes[-1] * ratio, largest)); total += sizes[-1]
    return max(len(sizes), 1), sizes[-1] / first


def graded(parts):
    """Combine (length, cells, last/first) stretches into one blockMesh grading."""
    parts = [p for p in parts if p[0] > 1e-9]
    return sum(p[1] for p in parts), '(' + ' '.join(f'({a:.6g} {n} {r:.6g})' for a, n, r in parts) + ')'


def layout(case):
    h, L = case.hull, case.hull.length
    x0, x1 = -L * (.5 + case.astern), L * (.5 + case.ahead)
    near = .62 * L
    n, r = spaced(-near - x0, case.cell, 1.08, 6 * case.cell); a = (-near - x0, n, 1 / r)
    b = (2 * near, round(2 * near / case.cell), 1)
    n, r = spaced(x1 - near, case.cell, 1.08, 6 * case.cell); c = (x1 - near, n, r)
    x = graded([a, b, c])
    if case.domain:
        x0, x1 = case.domain
        x = graded([(x1 - x0, round((x1 - x0) / case.cell), 1)])

    # Columns are upright around the hull, then lean gradually until the last one lies on the bank.
    fine = max(h.beam if h.kind != 'none' else 0, case.lock.width if case.lock else 0) / 2 + 2 * case.cell_y
    n_in = round(fine / case.cell_y)
    strip = lambda length: spaced(length, case.cell_y, 1.12, 3 * case.cell_y)
    y = [(case.offset + fine, *strip(case.width / 2 - case.offset - fine), 1)]
    if case.full:
        y = [(case.offset - fine, *strip(case.width / 2 + case.offset - fine), -1), (2 * fine, 2 * n_in, 1., 0)] + y
    else:
        y = [(fine, n_in, 1., 0)] + y

    swing = max(map(abs, case.lock.levels)) + max([abs(z) for _, z in case.tide_ahead + case.tide_astern], default=0) + 3 * case.cell_z if case.lock else 0
    band = min(max(6 * case.cell_z, .15 * h.draft, swing), max(.6 * h.draft, swing))   # even cells either side of the still level
    gap = case.depth - h.draft
    under = max(case.layers_below + 1, round(gap / (2.5 * case.cell_z)))
    mid = h.draft - band
    n_mid = max(2, round(mid / (2 * case.cell_z)))
    nb = round(band / case.cell_z)
    lifted = max(0., *case.lock.levels) + .5 if case.rise else 0.   # room above the deck for a risen vessel
    top = max(h.freeboard + 1. + lifted, case.lock.top + .5 if case.lock else 0)
    n_top, r_top = spaced(top - band, case.cell_z, 1.25, 8 * case.cell_z)
    z = graded([(gap, under, 1), (mid, n_mid, 1), (2 * band, 2 * nb, 1), (top - band, n_top, r_top)])
    return dict(x=(x0, x1, *x), y=y, z=(-case.depth, top, *z), surface_cell=band / nb, fine=fine, band=band)


def block_mesh(case):
    m = layout(case)
    (x0, x1, nx, gx), (z0, z1, nz, gz) = m['x'], m['z']
    bank = lambda z: case.width / 2 + case.side_slope * z
    lines = []                                                      # y at the bed and at the top of each division
    if case.full:
        lines += [(-bank(z0), -bank(z1)), (m['y'][0][0],) * 2, (m['y'][2][0],) * 2, (bank(z0), bank(z1))]
    else:
        lines += [(0., 0.), (m['y'][1][0],) * 2, (bank(z0), bank(z1))]
    points = [(x, y, z) for pair in lines for y, z in zip(pair, (z0, z1)) for x in (x0, x1)]     # 4 per line
    blocks, bed, top, inlet, outlet = [], [], [], [], []
    for i, (_, n, ratio, side) in enumerate(m['y']):
        a, b = 4 * i, 4 * i + 4
        g = ratio if side >= 0 else 1 / ratio
        blocks.append(f'hex ({a} {a + 1} {b + 1} {b} {a + 2} {a + 3} {b + 3} {b + 2}) ({nx} {n} {nz}) simpleGrading ({gx} {g:.6g} {gz})')
        bed.append(f'({a} {b} {b + 1} {a + 1})'); top.append(f'({a + 2} {a + 3} {b + 3} {b + 2})')
        outlet.append(f'({a} {a + 2} {b + 2} {b})'); inlet.append(f'({a + 1} {b + 1} {b + 3} {a + 3})')
    e = 4 * (len(lines) - 1)
    near = 'bankStarboard { type wall;' if case.full else 'centre { type symmetryPlane;'
    j = ' '.join
    cells = nx * nz * sum(n for _, n, _, _ in m['y'])
    return foam('blockMeshDict', 'scale 1;\nvertices (' + j('(%.8g %.8g %.8g)' % p for p in points) + ');\nblocks\n(\n    ' + '\n    '.join(blocks)
                + f'''
);
edges ();
boundary
(
    {near} faces ((0 1 3 2)); }}
    bankPort {{ type wall; faces (({e} {e + 2} {e + 3} {e + 1})); }}
    bed {{ type wall; faces ({j(bed)}); }}
    top {{ type patch; faces ({j(top)}); }}
    outlet {{ type patch; faces ({j(outlet)}); }}
    inlet {{ type patch; faces ({j(inlet)}); }}
);'''), cells


QUALITY = '''
    maxNonOrtho 70; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80; minVol 1e-13; minTetQuality 1e-15;
    minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05; minVolRatio 0.01; minTriangleTwist -1;
    nSmoothScale 4; errorReduction 0.75; relaxed { maxNonOrtho 75; }'''


def snappy(case, surfaces):
    geometry = '\n'.join(f'    {n}.stl {{ type triSurfaceMesh; name {n}; }}' for n in surfaces)
    refine = '\n'.join(f'        {n} {{ level (0 0); patchInfo {{ type wall; }} }}' for n in surfaces)
    x = layout(case)['x'][1]
    return foam('snappyHexMeshDict', f'''castellatedMesh true; snap true; addLayers false;
geometry
{{
{geometry}
}}
castellatedMeshControls
{{
    maxLocalCells 2000000; maxGlobalCells 4000000; minRefinementCells 0; nCellsBetweenLevels 1;
    features ({' '.join(f'{{ file "{n}.eMesh"; level 0; }}' for n in surfaces)});
    refinementSurfaces
    {{
{refine}
    }}
    resolveFeatureAngle 30; refinementRegions {{}}
    locationInMesh ({x - .37 * case.cell:.6g} {case.offset + .013:.6g} {-.5137 * case.depth:.6g}); allowFreeStandingZoneFaces false;
}}
snapControls
{{
    nSmoothPatch 3; tolerance 1.5; nSolveIter 60; nRelaxIter 5; nFeatureSnapIter 10;
    implicitFeatureSnap false; explicitFeatureSnap true; multiRegionFeatureSnap false;
}}
addLayersControls
{{
    relativeSizes true; layers {{}} expansionRatio 1.2; finalLayerThickness .5; minThickness .1; nGrow 0; featureAngle 60;
    nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10; maxFaceThicknessRatio .5;
    maxThicknessToMedialRatio .3; minMedianAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 50;
}}
meshQualityControls
{{{QUALITY}
}}
mergeTolerance 1e-6;''')


# ---------------------------------------------------------------- case files

def surfaces_for(case, sinkage, trim):
    if case.hull.kind == 'none':
        return {}
    v, f = hull_surface(case.hull)
    return {'hull': (place(v, sinkage, trim, case.offset), f)}


def still_water(case):
    """Starting water level, and pressure to match, in each pool."""
    big, rows = 1e4, []

    dz = layout(case)['surface_cell']

    def fill(x0, x1, y0, y1, level, salinity=0.):
        box = f'({x0:.6g} {y0:.6g} {{}}) ({x1:.6g} {y1:.6g} {{}})'
        row = math.floor(level / dz + 1e-3) * dz; share = (level - row) / dz
        pieces = [(-big, row, 1, level), (row, big, 0, 0.)]
        if share > 1e-3:                                            # a partly filled row, with the pressure that keeps it at rest
            pieces = [(-big, row, 1, level), (row, row + dz, share, row + dz), (row + dz, big, 0, 0.)]
        for low, high, alpha, head in pieces:
            values = f'fieldValues ( volScalarFieldValue alpha.water {alpha:.6g} volScalarFieldValue p_rgh {(RHO - 1) * G * head * alpha:.8g}{f" volScalarFieldValue salt {salinity * alpha:.6g}" if case.salt else ""} );'
            for kind in ('boxToCell', 'boxToFace'):
                rows.append(f'    {kind} {{ box {box.format(f"{low:.6g}", f"{high:.6g}")}; {values} }}')
    k = case.lock
    if not k or (k.level and not case.salt):
        fill(-big, big, -big, big, 0.)
    else:
        levels = k.levels
        salts = case.salt.values if case.salt else (0., 0., 0.)
        fill(-big, big, -big, big, levels[0], salts[0])
        edges = np.arange(-math.ceil(k.width / 2 / case.cell_y) - 1, math.ceil(k.width / 2 / case.cell_y) + 1) * case.cell_y
        for g, level, salinity in zip(k.gates, levels[1:], salts[1:]):
            for y in edges:
                fill(k.centre + float(g.line(y + case.cell_y / 2, k.width / 2)), big, y, y + case.cell_y, level, salinity)
            for y0, y1 in ((-big, edges[0]), (edges[-1] + case.cell_y, big)):
                fill(k.centre + g.x, big, y0, y1, level, salinity)
    return foam('setFieldsDict', 'defaultFieldValues ( volScalarFieldValue alpha.water 0 );\nregions\n(\n' + '\n'.join(rows) + '\n);')


def pool_ends(case):
    """Water level, its change over time and salinity at each end."""
    k, out = case.lock, {}
    for i, name in ((2, 'inlet'), (0, 'outlet')):                   # ahead and astern
        level = k.levels[i] if k else 0.
        change = case.tide_ahead if i == 2 else case.tide_astern
        out[name] = f'level {level:.8g};' + (f" changes ({' '.join(f'({t:g} {v:.6g})' for t, v in change)});" if change else '')
        if case.salt:
            out[name] += f' salinity {case.salt.values[i]}; contraction {case.salt.contraction};'
        out[name] = out[name].rstrip(';')
    return out


def settled(case):
    """When a towed vessel's lift counts as steady, for the monitor."""
    v, f = hull_surface(case.hull)
    share, whole = 1 if case.full else .5, case.duration
    return f' settle {{ window {.1 * whole:.6g}; windows 3; earliest {case.warm_up + .3 * whole:.6g}; tolerance {share * .001 * case.hull.draft * stiffness(v[f])[0]:.6g}; }}'


def options(case, sinkage):
    lay = layout(case)
    x0, x1 = lay['x'][:2]
    L, V = case.hull.length, case.speed
    aft, fore = .7 * case.astern * L, .6 * case.ahead * L
    celerity, text = case.celerity, ''
    speeds = f"speeds ({' '.join(f'({t:g} {v:g})' for t, v in case.speeds)});" if case.speeds else ''
    # The ends hold their water level. They get just the resistance of an endless canal, so waves leave and slow flow passes.
    if case.domain:
        aft = fore = .12 * (x1 - x0)
    for name, start, end, size in (('Astern', x0 + aft, x0, aft), ('Ahead', x1 - fore, x1, fore)):
        text += f'''
waveDamping{name} {{ type vesselWaveDamping; active yes; selectionMode all; start {start:.6g}; end {end:.6g}; rate {3 * celerity / size:.6g}; velocity ({-V} 0 0); {speeds} }}'''
    if case.salt:
        text += f'''
salt {{ type vesselSalt; active yes; selectionMode all; contraction {case.salt.contraction}; }}'''
    text += f'''
airLimit {{ type vesselAirLimit; active yes; selectionMode all; maxSpeed {case.air_speed * max(V, 2):.6g}; }}
monitor {{ type vesselMonitor; active yes; selectionMode all; hullPatches ({'hull' if case.hull.kind != 'none' else ''}); wallPatches (bed "bank.*"); centre (0 {case.offset} 0); interval 5;{'' if case.lock else settled(case)} }}'''
    if speeds:
        text += f'''
frame {{ type vesselFrame; active yes; selectionMode all; {speeds} }}'''
    if case.lock:
        k = case.lock
        box = '' if case.hull.kind == 'none' else f'hullBox (({-L / 2 - 2 * case.cell:.6g} -1e4) ({L / 2 + 2 * case.cell:.6g} 1e4));'
        gates = '\n'.join(f'''        gate{i} {{ type {g.kind}; x {g.x:.6g}; thickness {g.thickness}; facing {g.facing}; opening ({' '.join(f'({t:g} {o:g})' for t, o in g.opening)}); }}'''
                          for i, g in enumerate(k.gates))
        text += f'''
lock {{ type vesselLock; active yes; selectionMode all; centre {k.centre:.6g}; velocity {-V:g}; {speeds} length {k.length}; width {k.width};
    approach {k.wall:.6g}; floor {k.floor}; top {k.top}; smear {.25 * min(case.cell, case.cell_y):.6g};
    {box}
    gates
    {{
{gates}
    }}
}}'''
    p = case.propeller
    if p:
        for i, y in enumerate(p.offsets):
            require(p.depth + p.radius < case.depth and p.depth > p.radius, 'The propeller must sit between the water surface and the bed')
            require(case.full or y == 0 or y > p.radius, 'In a half model a shaft is on the centreline or fully to port')
            share = (.5 if y == 0 else 1.) if not case.full else 1.
            swirl = p.torque_ratio if case.full or y else 0.
            auto = f'selfPropelled true; hullPatches (hull); share {1 / len(p.offsets):.6g};' if not p.thrust else f'thrust {p.thrust * share:.6g};'
            text += f'''
propeller{i} {{ type vesselPropeller; active yes; selectionMode all; origin ({-L / 2 + p.position:.6g} {case.offset + y:.6g} {-p.depth - sinkage:.6g});
    axis (1 0 0); radius {p.radius}; hubRadius {.2 * p.radius:.6g}; thickness {max(1.5 * case.cell, .4 * p.radius):.6g}; torqueRatio {swirl}; {auto} }}'''
    return foam('fvOptions', text)


def case_files(case, sinkage=0., trim=0.):
    V, h = case.speed, case.hull
    lay = layout(case)
    walls = ['bankPort'] + (['bankStarboard'] if case.full else [])
    ground = '"(bed|' + '|'.join(walls) + ')"'
    centre = {} if case.full else {'centre': 'type symmetryPlane;'}
    ends = pool_ends(case)
    k, w = 1.5 * (.01 * max(V, .3)) ** 2, 0.
    w = math.sqrt(k) / (.09 ** .25 * .07 * case.depth)
    rough = f'type nutkRoughWallFunction; Ks uniform {case.roughness}; Cs uniform 0.5; value uniform 0;'
    keep = 'type inletOutlet; inletValue uniform {0}; value uniform {0};'
    fields = {
        'U': field('U', '[0 1 -1 0 0 0 0]', f'({-V} 0 0)', {**centre,
            '"(inlet|outlet)"': 'type pressureInletOutletVelocity; value uniform (0 0 0);',
            'top': 'type pressureInletOutletVelocity; value uniform (0 0 0);',
            ground: f'type translatingWallVelocity; U ({-case.ground_speed} 0 0); value uniform ({-case.ground_speed} 0 0);',
            'hull': 'type noSlip;'}, 'volVectorField'),
        'p_rgh': field('p_rgh', '[1 -1 -2 0 0 0 0]', '0', {**centre,
            **{n: f'type vesselPoolPressure; {pool}; value uniform 0;' for n, pool in ends.items()},
            'top': 'type totalPressure; p0 uniform 0; value uniform 0;',
            ground: 'type fixedFluxPressure; value uniform 0;', 'hull': 'type fixedFluxPressure; value uniform 0;'}),
        'alpha.water': field('alpha.water', '[0 0 0 0 0 0 0]', '0', {**centre,
            **{n: f'type vesselPoolLevel; {pool}; value uniform 0;' for n, pool in ends.items()},
            'top': keep.format(0), ground: 'type zeroGradient;', 'hull': 'type zeroGradient;'}),
        'k': field('k', '[0 2 -2 0 0 0 0]', f'{k:.6g}', {**centre, '"(inlet|outlet|top)"': keep.format(f'{k:.6g}'), ground: f'type kqRWallFunction; value uniform {k:.6g};',
            'hull': f'type kqRWallFunction; value uniform {k:.6g};'}),
        'omega': field('omega', '[0 0 -1 0 0 0 0]', f'{w:.6g}', {**centre, '"(inlet|outlet|top)"': keep.format(f'{w:.6g}'), ground: f'type omegaWallFunction; value uniform {w:.6g};',
            'hull': f'type omegaWallFunction; value uniform {w:.6g};'}),
        'nut': field('nut', '[0 2 -1 0 0 0 0]', f'{k / w:.6g}', {**centre, '"(inlet|outlet|top)"': 'type calculated; value uniform 0;',
            ground: rough, 'hull': 'type nutkRoughWallFunction; Ks uniform 0.0003; Cs uniform 0.5; value uniform 0;'}),
    }
    if case.speeds:
        table = ' '.join(f'({t:g} ({-v:g} 0 0))' for t, v in case.speeds)
        fields['U'] = fields['U'].replace(f'type translatingWallVelocity; U ({-V} 0 0);', f'type uniformFixedValue; uniformValue table ({table});')
    if case.rise:
        fields['U'] = fields['U'].replace('hull { type noSlip; }', 'hull { type movingWallVelocity; value uniform (0 0 0); }')
    extra = {}
    if case.rise:
        fields['pointDisplacement'] = field('pointDisplacement', '[0 1 0 0 0 0 0]', '(0 0 0)', {**centre,
            '"(inlet|outlet|top)"': 'type fixedValue; value uniform (0 0 0);', ground: 'type fixedValue; value uniform (0 0 0);',
            'hull': 'type calculated;'}, 'pointVectorField')
        side = case.toe - abs(case.offset) - h.beam / 2
        extra['constant/dynamicMeshDict'] = foam('dynamicMeshDict', f'''dynamicFvMesh dynamicMotionSolverFvMesh; motionSolverLibs ("libvesselSources.so");
solver vesselRise; vesselRiseCoeffs
{{
    hull hull; min ({-h.length / 2} {case.offset - h.beam / 2} {-h.draft}); max ({h.length / 2} {case.offset + h.beam / 2} {h.freeboard});
    reach ({max(.6 * h.length, 2 * h.beam)} {side:.6g} 0); bottom {-case.depth + max([r for _, r in case.bed_shape], default=0.) :.6g};
}}''')
    if case.salt:
        salts = {'inlet': case.salt.ahead, 'outlet': case.salt.astern}
        fields['salt'] = field('salt', '[0 0 0 0 0 0 0]', '0', {**centre,
            **{n: f'type inletOutlet; phi phi; inletValue uniform {s}; value uniform {s};' for n, s in salts.items()},
            '"(top|hull)"': 'type zeroGradient;', ground: 'type zeroGradient;'})
    if case.sediment:
        q = case.sediment
        supply = {'inlet': q.ahead, 'outlet': q.astern}
        fields['C'] = field('C', '[1 -3 0 0 0 0 0]', f'{q.initial}', {**centre,
            **{n: f'type inletOutlet; phi phiSed; inletValue uniform {v}; value uniform {v};' for n, v in supply.items()},
            'top': 'type inletOutlet; phi phiSed; inletValue uniform 0; value uniform 0;', 'hull': 'type zeroGradient;',
            ground: f'type mixed; refValue uniform 0; refGradient uniform 0; valueFraction uniform 0; value uniform {q.initial};'})
        stock = q.bed_layer * q.dry_density
        fields['Mbed'] = field('Mbed', '[1 -2 0 0 0 0 0]', '0', {**centre, '"(inlet|outlet|top|hull)"': 'type zeroGradient;',
            ground: f'type fixedValue; value uniform {stock};'})
        soils = '\n'.join(f'    {n} {{ thetaCrit {q.shields(q.bank_stress):.8g}; erosionRate {q.bank_rate}; }}' for n in walls)
        settle = f'settlingModel constant; ws {q.settling};' if q.settling else 'settlingModel FergusonChurch;'
        extra['constant/sedimentProperties'] = foam('sedimentProperties', f'''d50 {q.grain}; rhoSediment {q.grain_density}; rhoFluid {RHO}; {settle}
thetaCrit {q.shields(q.bed_stress):.8g}; erosionRate {q.bed_rate}; erosionExponent {q.exponent};
bedPatches (bed {' '.join(walls)});
bedProperties
{{
{soils}
}}
bedLoad {'true' if q.rolling else 'false'};
bedVelocity ({-case.ground_speed} 0 0); {'speeds (' + ' '.join(f'({t:g} {v:g})' for t, v in case.speeds) + ');' if case.speeds else ''}; ledgerSpacing {case.cell};''')
    surfaces = surfaces_for(case, sinkage, trim)
    block, cells = block_mesh(case)
    big = 1e4
    files = {f'0.orig/{name}': text for name, text in fields.items()}
    files.update(extra)
    files.update({f'constant/triSurface/{name}.stl': stl(name, *s) for name, s in surfaces.items()})
    files.update({
        'system/blockMeshDict': block,
        'system/snappyHexMeshDict': snappy(case, list(surfaces)),
        'system/surfaceFeatureExtractDict': foam('surfaceFeatureExtractDict', '\n'.join(
            f'{s}.stl {{ extractionMethod extractFromSurface; includedAngle 150; extractFromSurfaceCoeffs {{ includedAngle 150; }} writeObj no; }}'
            for s in surfaces)),
        'system/setFieldsDict': still_water(case),
        'system/decomposeParDict': foam('decomposeParDict', f'numberOfSubdomains {case.processors};\nmethod hierarchical;\nhierarchicalCoeffs {{ n ({case.processors} 1 1); delta 0.001; order xyz; }}'),
        'system/fvOptions': options(case, sinkage),
        'constant/g': foam('g', f'dimensions [0 1 -2 0 0 0 0]; value (0 0 -{G});', 'uniformDimensionedVectorField'),
        'constant/hRef': foam('hRef', 'dimensions [0 1 0 0 0 0 0]; value 0;', 'uniformDimensionedScalarField'),
        'constant/transportProperties': foam('transportProperties', f'''phases (water air);
water {{ transportModel Newtonian; nu 1e-06; rho {RHO}; }}
air {{ transportModel Newtonian; nu 1.48e-05; rho 1; }}
sigma 0;'''),
        'constant/turbulenceProperties': foam('turbulenceProperties',
            'simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }'),
        'system/controlDict': foam('controlDict', f'''application interFoam; libs ("libvesselSources.so" "libwaveModels.so");
startFrom latestTime; startTime 0; stopAt endTime; endTime 1; deltaT 0.002; writeControl timeStep; writeInterval 1000;
purgeWrite 2; writeFormat binary; writePrecision 8; timeFormat general; timePrecision 6; runTimeModifiable yes;'''),
        'system/fvSchemes': foam('fvSchemes', '''ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; limitedGrad cellLimited Gauss linear 1; }
divSchemes
{
    div(rhoPhi,U) Gauss linearUpwind limitedGrad; div(phi,alpha) Gauss vanLeer; div(phirb,alpha) Gauss linear;
    div(phi,k) Gauss upwind; div(phiSalt,salt) Gauss vanLeer; div(phiSaltUpwind,salt) Gauss upwind; div(phiSed,C) Gauss upwind; div(phi,omega) Gauss upwind; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear limited 0.33; laplacian(Ds,C) Gauss linear uncorrected; laplacian(DSaltf,salt) Gauss linear uncorrected; }
interpolationSchemes { default linear; interpolate(DSalt) harmonic; }
snGradSchemes { default limited 0.33; }
wallDist { method meshWave; }'''),
        'system/fvSolution': foam('fvSolution', f'''solvers
{{
    "alpha.water.*" {{ nAlphaCorr 2; nAlphaSubCycles 1; cAlpha 1; icAlpha 0; MULESCorr yes; nLimiterIter 10; alphaApplyPrevCorr yes;
        solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; minIter 1; }}
    "pcorr.*" {{ solver PCG; preconditioner DIC; tolerance 1e-5; relTol 0.01; }}
    p_rgh {{ solver GAMG; smoother DIC; tolerance 1e-9; relTol 0.001; maxIter 60; }}
    p_rghFinal {{ $p_rgh; relTol 0.005; }}
    "cellDisplacement.*" {{ solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.01; }}
    "salt.*" {{ solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0; }}
    "C.*" {{ solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }}
    "(U|k|omega).*" {{ solver smoothSolver; smoother symGaussSeidel; nSweeps 1; tolerance 1e-8; relTol 0.1; minIter 1; }}
}}
PIMPLE
{{
    momentumPredictor no; correctPhi {'yes' if case.rise else 'no'}; moveMeshOuterCorrectors no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors {1 if case.side_slope else 0};
}}
relaxationFactors {{ equations {{ ".*" 1; }} }}
cache {{ grad(U); }}'''),
    })
    return files, cells


def estimate(case):
    """Mesh cells and a rough run time, s, on two ordinary processor cores."""
    cells = block_mesh(case)[1] * (1 if case.hull.kind == 'none' else .9)
    seconds = case.duration
    if not case.lock:
        seconds += (min(case.attitudes, 3) - 1) * case.duration / 2 + (case.sediment_duration if case.sediment else 0)
        if case.sediment and case.sediment.years:
            seconds += (case.sediment.steps - 1) * (case.duration / 2 + case.sediment_duration)
    if case.rise:
        cells *= 2                                                  # moving the mesh about doubles the work
    return int(cells), 3e-6 * cells * seconds / case.time_step * (case.tide.stages if case.tide else 1)


def warnings(case):
    out, h = [], case.hull
    if case.tide:
        day, cases = tidal_stages(case)
        for stage, one in cases:
            out += [q for q in warnings(one) if q not in out]
        return out
    if case.sediment and case.sediment.years:
        fallen = collapse(case, case.bank_shape)[1]
        if fallen > .01:
            out.append(f'With this soil strength the banks are already too steep to stand: {fallen:.1f} m² would fall on the first step.')
    if case.lock:
        k = case.lock
        if case.speed:
            end = k.centre - case.distance(k.duration) - k.length / 2 - k.wall
            if case.domain[0] > end:
                out.append(f'The lock leaves the aft end of the domain; water there is unreliable. Start the domain at {end - 10:.0f} m or stop sooner.')
            limit = bank_erosion.limit_speed(h.beam * h.draft / (k.width * -k.floor), -k.floor)
            if case.speed > .7 * limit:
                out.append(f'Speed is {case.speed / limit:.0%} of the limit inside the chamber ({limit:.2f} m/s); vessels enter locks far slower.')
        if case.salt and not k.frames:
            out.append('Set how often to save the flow: salt totals and movies are worked out from saved flow.')
        for g in k.gates:
            times = np.array(g.opening)
            if len(times) > 1:
                tip = (k.width * .6 * abs(np.diff(times[:, 1]) / np.diff(times[:, 0]))).max()
                if tip > 1:
                    out.append(f'A gate edge moves at about {tip:.1f} m/s; real gates take minutes.')
        return out
    wave = 2 * math.pi * case.speed ** 2 / G
    if wave / case.cell < 12:
        out.append(f'Short stern waves are {wave:.1f} m long, {wave / case.cell:.0f} cells: drawdown and return current are resolved, those waves are not.')
    t = case.theory()
    limit = bank_erosion.limit_speed(h.beam * h.draft / case.area, case.area / case.width)
    limit = limit[0] if isinstance(limit, tuple) else limit
    if case.speed > .92 * limit:
        out.append(f'Speed is {case.speed / limit:.0%} of the canal limit ({limit:.2f} m/s): no steady state may exist.')
    return out


# ---------------------------------------------------------------- running

VERBOSE = False


def sh(command, folder, log):
    with open(folder / log, 'w') as f:
        if VERBOSE:                                                 # also to the console, for the desktop app
            print(f'\n--- {command if isinstance(command, str) else " ".join(command)}', flush=True)
            with subprocess.Popen(command, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors='replace') as p:
                for line in p.stdout:
                    f.write(line); print(line, end='', flush=True)
            code = p.returncode
        else:
            code = subprocess.run(command, cwd=folder, stdout=f, stderr=subprocess.STDOUT).returncode
    if code:
        tail = (folder / log).read_text().splitlines()[-25:]
        raise RuntimeError(f'{command} failed in {folder}:\n' + '\n'.join(tail))


def mpi(case, command):
    return [os.environ.get('MPIRUN', 'mpirun'), '--oversubscribe', '-np', str(case.processors), *command, '-parallel']


def latest(folder):
    return max((p for p in folder.iterdir() if re.fullmatch(r'\d+(\.\d+)?', p.name)), key=lambda p: float(p.name))


def reshape(case, p):
    """Move points of the plain channel (n, 3) onto its present shape. The water surface band stays level."""
    if not (case.bed_shape or case.bank_shape):
        return p
    x, y, z = p.T; side = np.where(y < 0, -1., 1.); y = abs(y)
    fine = layout(case)['fine']; bank = case.width / 2 + case.side_slope * z
    share = np.clip((y - fine) / (bank - fine), 0, 1)              # 0 beside the hull, 1 on the bank
    foot = np.where(y <= fine, y, fine + share * (case.toe - fine))
    quiet = -layout(case)['band']
    lift = np.interp(foot, *zip(*case.bed_shape)) if case.bed_shape else 0 * y
    back = np.interp(z, *zip(*case.bank_shape)) if case.bank_shape else 0 * y
    return np.column_stack([x, side * (y + share * back), z + lift * np.clip((quiet - z) / (quiet + case.depth), 0, 1)])


def reshape_mesh(case, folder):
    if not (case.bed_shape or case.bank_shape):
        return
    path = Path(folder) / 'constant/polyMesh/points'; text = path.read_text()
    head, body = text[:text.index('\n(') + 2], text[text.index('\n(') + 2:]
    end = body.rindex('\n)')
    points = np.array(re.sub(r'[()]', ' ', body[:end]).split(), float).reshape(-1, 3)
    path.write_text(head + '\n' + '\n'.join('(%.10g %.10g %.10g)' % tuple(q) for q in reshape(case, points)) + body[end:])


def survey(points, slope=None):
    """Plain section and shapes that reproduce surveyed (distance from centre, level) points of half a channel.

    Levels are negative below still water; the points must run out from the centre and end above water."""
    y, z = np.array(points, float).T
    require(len(y) >= 3 and y[0] <= 1e-9 and (np.diff(y) >= 0).all() and z[-1] >= 0 and z.min() < 0, 'Survey points must run from the centreline to a bank above water')
    order = np.maximum.accumulate(z); depth = -z.min(); low = int(np.argmin(z))
    # The bank is the climb out of the deepest part; a gentle bed below 85% of the depth counts as bed.
    toe_level = -.85 * depth
    k = low + int(np.argmax(z[low:] > toe_level)); toe_y = np.interp(toe_level, z[k - 1:k + 1], y[k - 1:k + 1])
    edge = np.interp(0, order[k - 1:], y[k - 1:]); s = float((edge - toe_y) / (.85 * depth)) if slope is None else slope
    toe = edge - s * depth
    require(toe > 0, 'The banks take up the whole section; widen it or steepen the banks')
    ys = np.linspace(0, toe, 40); zs = np.linspace(-depth, max(z[-1], .5), 40)
    bed = np.minimum(np.interp(ys, y, z), toe_level) + depth
    rise = z[k - 1:] + np.arange(len(z) - k + 1) * 1e-9
    bank = np.interp(zs, np.maximum.accumulate(rise), y[k - 1:]) - (edge + s * zs)
    bank[zs < toe_level] = np.interp(toe_level, zs, bank) * (zs[zs < toe_level] + depth) / (.15 * depth)
    clean = lambda a, b: tuple((round(float(p), 4), round(float(q), 4)) for p, q in zip(a, b))
    return dict(width=round(2 * edge, 4), depth=round(depth, 4), side_slope=round(s, 4), bed_shape=clean(ys, bed), bank_shape=clean(zs, bank))


def build(case, folder, sinkage=0., trim=0., previous=None):
    """Write and mesh one attitude, starting from an earlier solution when there is one."""
    folder = Path(folder)
    if folder.exists():
        shutil.rmtree(folder)
    files, _ = case_files(case, sinkage, trim)
    write(folder, files)
    afloat = case.hull.kind != 'none'
    control = folder / 'system/controlDict'; text = control.read_text()
    control.write_text(text.replace('writeFormat binary', 'writeFormat ascii'))
    sh('blockMesh', folder, 'log.blockMesh')
    control.write_text(text)
    reshape_mesh(case, folder)
    if afloat:
        sh('surfaceFeatureExtract', folder, 'log.features')
        sh(['snappyHexMesh', '-overwrite'], folder, 'log.snappyHexMesh')
    sh('checkMesh', folder, 'log.checkMesh')
    shutil.copytree(folder / '0.orig', folder / '0')
    sh('setFields', folder, 'log.setFields')
    if previous:
        sh(['mapFields', str(Path(previous).resolve()), '-consistent', '-sourceTime', 'latestTime'], folder, 'log.mapFields')
        for name in ('phi', 'rDeltaT'):
            (folder / '0' / name).unlink(missing_ok=True)
    if afloat:
        sh(['surfaceMeshExtract', '-patches', '(hull)', '-time', '0', 'hull-meshed.stl'], folder, 'log.hull')
        if case.rise:                                               # weigh the hull as meshed, so it starts in balance
            hull = read_stl(folder / 'hull-meshed.stl') - np.array([0, case.offset, 0])
            hull = hull if signed_volume(hull) > 0 else hull[:, ::-1]
            (weight, moment), (heave, pitch) = buoyancy(hull), stiffness(hull)
            f = folder / '0/pointDisplacement'
            f.write_text(f.read_text().replace('hull { type calculated; }', f'hull {{ type vesselRise; weight {weight:.10g}; moment {moment:.10g}; heaveStiffness {heave:.8g}; '
                         f'pitchStiffness {pitch:.8g}; response 5; smoothing 2; start 1; centre (0 {case.offset} 0); value uniform (0 0 0); }}'))
    return folder


def run_up(case, folder):
    """Bring a towed vessel smoothly up to speed from rest. A sudden start leaves the canal sloshing for minutes."""
    T, V = case.warm_up, case.speed
    if not T:
        return
    share = lambda q: (1 - math.cos(math.pi * q)) / 2
    points = [(T * i / 12, V * share(i / 12)) for i in range(13)]; table = 'speeds (' + ' '.join(f'({t:.6g} {v:.6g})' for t, v in points) + ');'
    f = folder / 'system/fvOptions'; text = f.read_text()
    text = text.replace(f'velocity ({-V} 0 0); ', f'velocity ({-V} 0 0); {table} ') + f'\nframe {{ type vesselFrame; active yes; selectionMode all; {table} }}\n'
    f.write_text(text)
    walls = ' '.join(f'({t:.6g} ({-v - case.current:.6g} 0 0))' for t, v in points)
    f = folder / '0/U'; text = f.read_text(); old = f'type translatingWallVelocity; U ({-case.ground_speed} 0 0);'
    require(old in text and f'internalField uniform ({-V} 0 0)' in text, 'The start fields are not as expected')
    f.write_text(text.replace(old, f'type uniformFixedValue; uniformValue table ({walls});').replace(f'internalField uniform ({-V} 0 0)', 'internalField uniform (0 0 0)'))


def set_clock(case, folder, duration, surface=2.5):
    control = folder / 'system/controlDict'
    text = control.read_text()
    text = text[:text.index('startFrom')] + f'''startFrom latestTime; startTime 0; stopAt endTime; endTime {duration:g}; deltaT 0.002;
adjustTimeStep yes; maxCo {case.courant}; maxAlphaCo {surface}; maxDeltaT {case.time_step:.4g}; writeControl adjustableRunTime; writeInterval {case.lock.frames if case.lock and case.lock.frames else duration:g};
purgeWrite {0 if case.lock else 2}; writeFormat binary; writePrecision 8; timeFormat general; timePrecision 9; runTimeModifiable yes;
'''
    control.write_text(text)


def solve(case, folder, duration, solver='interFoam', whole=False):
    """Run for `duration`, or until the hull forces hold still unless `whole`."""
    sh(['decomposePar', '-force'], folder, 'log.decomposePar')
    set_clock(case, folder, duration, 1 if case.lock or solver != 'interFoam' else 2.5)
    if whole:
        f = folder / 'system/fvOptions'; f.write_text(re.sub(r' settle \{[^}]*\}', '', f.read_text()))
    sh(mpi(case, [solver]), folder, f'log.{solver}')
    sh(['reconstructPar'] + ([] if case.lock and case.lock.frames else ['-latestTime']), folder, 'log.reconstructPar')
    for p in folder.glob('processor*'):
        shutil.rmtree(p)


def forces(folder):
    """History: iteration, drag, lift, bow-down moment, pressure drag."""
    path = sorted((Path(folder) / 'postProcessing/vessel').glob('*/forces.dat'))[-1]
    d = np.loadtxt(path, ndmin=2)
    return np.column_stack([d[:, 0], -d[:, 1] - d[:, 4], d[:, 3] + d[:, 6], d[:, 8], -d[:, 1]])   # bow-down is +My


def salt_slices(case, folder):
    """Salinity along the middle of the lock at each saved time, on a grid fixed to the lock, and the
    salt above its starting level in each pool (kg, whole width). Kept in salt.npz."""
    import pyvista
    from scipy.interpolate import griddata
    folder = Path(folder); cache, here, k = folder / 'salt.npz', folder / 'passage', case.lock
    if cache.exists():
        return dict(np.load(cache))
    (here / 'case.foam').touch(); reader = pyvista.POpenFOAMReader(str(here / 'case.foam')); reader.cell_to_point_creation = False
    times = [t for t in reader.time_values]
    x0, x1 = case.domain[0] - k.centre, case.domain[1] - k.centre + case.distance(k.duration)
    x, z = np.linspace(x0, x1, 400), np.linspace(-case.depth, k.top + .4, 70); X, Z = np.meshgrid(x, z, indexing='ij')
    first = [k.gates[0].x, k.gates[1].x]; salts, water, excess = [], [], []
    for t in times:
        reader.set_active_time_value(t); g = reader.read()['internalMesh']; c = g.cell_centers().points
        s, a = np.asarray(g.cell_data['salt'], float), np.clip(np.asarray(g.cell_data['alpha.water'], float), 0, 1); s = np.where(a > .02, np.maximum(s, 0), 0)
        at = c[:, 0] - k.centre + case.distance(t)
        volume = abs(np.asarray(g.compute_cell_sizes(length=False, area=False)['Volume'], float)) * (1 if case.full else 2)
        # A pool starts at the shut gate's face, wherever across the lock that is
        aft, fore = at < k.gates[0].line(c[:, 1], k.width / 2), at > k.gates[1].line(c[:, 1], k.width / 2)
        excess.append([(volume * a * (s - q))[m].sum() for m, q in ((aft, case.salt.astern), (~aft & ~fore, case.salt.chamber), (fore, case.salt.ahead))])
        near = abs(c[:, 1] - case.offset) < 1.6 * case.cell_y
        for store, value in ((salts, s), (water, a)):
            store.append(griddata(np.column_stack([at[near], c[near, 2]]) / [case.cell, case.cell_z], value[near], (X / case.cell, Z / case.cell_z), 'nearest').astype(np.float32))
        outside = (x < at.min()) | (x > at.max()); water[-1][outside] = 0
    out = dict(times=np.array(times), x=x, z=z, salt=np.array(salts), water=np.array(water), excess=np.array(excess))
    np.savez_compressed(cache, **out)
    return out


def salt_history(case, folder):
    """Salt that has reached the fresher pool since the start, kg, and what an ideal exchange would give."""
    d, q, k = salt_slices(case, folder), case.salt, case.lock
    fresh = 0 if q.astern <= q.ahead else 2
    return dict(time=d['times'], passed=d['excess'][:, fresh] - d['excess'][0, fresh], chamber=d['excess'][:, 1] - d['excess'][0, 1],
                side=('astern', '', 'ahead')[fresh], full=abs(q.ahead - q.astern) * k.length * k.width * -k.floor)


def rise_history(folder):
    """Clock, rise (m), bow-down trim (radians) and lift over weight of a vessel in a lock."""
    path = sorted((Path(folder) / 'postProcessing/rise').glob('*/rise.dat'), key=lambda p: float(p.parent.name))[-1]
    return np.loadtxt(path, ndmin=2).T


def lock_history(folder):
    """Clock, chamber level, and per gate: opening, level astern, level ahead, flow towards +x (whole width in full models)."""
    path = sorted((Path(folder) / 'postProcessing/lock').glob('*/lock.dat'), key=lambda p: float(p.parent.name))[-1]
    d = np.loadtxt(path, ndmin=2); n = (d.shape[1] - 2) // 4
    return dict(time=d[:, 0], chamber=d[:, -1], gates=[dict(zip(('opening', 'astern', 'ahead', 'flow'), d[:, 1 + 4 * i:5 + 4 * i].T)) for i in range(n)])


def bed_change(case, folder):
    """Net change of bed and banks from the ground ledger, m of deposit (positive) or erosion.

    Returns x (ground, m), bed rows y and change[x, y]; the same for the port bank; and yearly rates.
    Whole-canal figures use only ground that has passed the full length of the model."""
    q, here = case.sediment, sorted((Path(folder) / 'postProcessing/bed').iterdir(), key=lambda p: float(p.name))[-1]
    lay, out = layout(case)['x'], {}
    seconds = 0.
    for name in ['bed', 'bankPort'] + (['bankStarboard'] if case.full else []):
        rows = np.loadtxt(here / f'{name}.rows', ndmin=2)
        maps = sorted(here.glob(f'{name}_*.map'), key=lambda p: float(p.stem.split('_')[-1]))
        require(maps, 'No bed map was written; the run did not finish')
        d = np.loadtxt(maps[-1], ndmin=2)
        series = np.loadtxt(here / f'{name}.series', ndmin=2)
        seconds = max(seconds, series[-1, 0])
        out[name] = dict(x=d[:, 0], y=rows[:, 0], z=rows[:, 1], area=rows[:, 2], change=d[:, 1:] / q.dry_density,
                         time=series[:, 0], gained=series[:, 1:])
    x = out['bed']['x']
    # Ground first met at the forward end and gone from the aft end; all of it in a still case.
    whole = (x > lay[1] + case.cell) & (x < lay[0] + case.distance(seconds) * case.ground_speed / case.speed - case.cell) if case.speed and not case.speeds else np.ones(len(x), bool)
    if case.speed and not case.speeds and not whole.any():                              # settled wake: rate over time is change per metre passed
        out['method'] = 'rate'
        for p in (p for p in out.values() if isinstance(p, dict)):
            k = p['time'] > .7 * p['time'][-1]
            slope = np.polyfit(p['time'][k], p['gained'][k], 1)[0]
            p['profile'] = slope / case.ground_speed / (p['area'] * q.dry_density)
    else:
        out['method'] = 'ground'
        for p in (p for p in out.values() if isinstance(p, dict)):
            p['profile'] = p['change'][whole].mean(0)
    out['whole'] = whole
    return out


def collapse(case, bank, drop=0.):
    """Let an undercut or over-steep bank fall. Returns the new (z, retreat) and the fallen area, m2.

    Above an undercut, the bank falls once it overhangs too far. A face fails along a plane when it is
    taller than Culmann's critical height for soil with undrained strength and no friction. A fast fall
    in water level, `drop`, removes the water's support while the soil is still wet."""
    q, s = case.sediment, case.side_slope
    z = np.linspace(-case.depth, max(q.bank_top, .01), 60)
    y0 = case.width / 2 + s * z + (np.interp(z, *zip(*bank)) if bank else 0)
    y = y0.copy()
    for _ in range(50):
        old = y.copy()
        y = np.maximum(y, np.maximum.accumulate(y) - q.overhang)
        worst, where = 1., None
        for i in range(len(z) - 3):
            height, run = z[-1] - z[i], y[-1] - y[i]
            angle = math.atan2(height, max(run, 1e-9))
            wet = min(max(-drop - z[i], 0), height)                 # still held up by water
            weight = G * (q.bank_weight * (height - wet) + (q.bank_weight - RHO) * wet) / height
            critical = 4 * q.bank_strength / weight * math.sin(angle) / (1 - math.cos(angle))
            if height / critical > worst * 1.0001:
                worst, where = height / critical, (i, angle / 2)
        if where:
            i, angle = where
            y[i:] = np.maximum(y[i:], y[i] + (z[i:] - z[i]) / math.tan(angle))
        if np.allclose(y, old, atol=1e-6):
            break
    fallen = float(np.sum((y - y0)[1:] + (y - y0)[:-1]) / 2 * (z[1] - z[0]))
    return tuple((round(float(a), 5), round(float(b - case.width / 2 - s * a), 5)) for a, b in zip(z, y)), fallen


def next_shape(case, change, passages, drop=0.):
    """Section after many like passages: exchange, then bank failure and its debris."""
    q, bed, bank = case.sediment, change['bed'], change['bankPort']
    ys = np.linspace(0, case.toe, 50); zs = np.linspace(-case.depth, max(q.bank_top, .01), 60)
    y = abs(bed['y']); order = np.argsort(y)
    even = lambda v: np.convolve(np.pad(v, 1, 'edge'), [.25, .5, .25], 'valid')     # removes cell-to-cell noise only
    lift = np.interp(ys, *zip(*case.bed_shape)) if case.bed_shape else 0 * ys
    lift = lift + passages * np.interp(ys, y[order], even(bed['profile'][order]))
    k = np.argsort(bank['z']); face = -passages * even(bank['profile'][k]) * math.hypot(1, case.side_slope)
    back = np.interp(zs, *zip(*case.bank_shape)) if case.bank_shape else 0 * zs
    back = back + np.interp(zs, bank['z'][k], face, right=0.)
    lift = np.maximum(lift, -(q.bed_layer if q.bed_layer else np.inf) + 0 * lift)
    shape, fallen = collapse(case, tuple(zip(zs, back)), drop)
    if fallen * q.debris > 1e-9:                                    # a wedge at the toe, four times as long as it is high
        high = math.sqrt(fallen * q.debris / 2)
        lift = lift + np.maximum(high * (1 - (case.toe - ys) / (4 * high)), 0)
    return dict(bed_shape=tuple((round(float(a), 5), round(float(b), 5)) for a, b in zip(ys, lift)), bank_shape=shape), fallen


def top_width(case):
    return case.width + 2 * (float(np.interp(0, *zip(*case.bank_shape))) if case.bank_shape else 0.)


def bed_summary(change):
    b, k = change['bed'], change['bankPort']
    lines = [f"Bed: most erosion {-1000 * min(b['change'].min(), 0):.3f} mm, most shoaling {1000 * max(b['change'].max(), 0):.3f} mm",
             f"Average along the canal: bed {1000 * np.average(b['profile'], weights=b['area']):+.4f} mm, bank {1000 * np.average(k['profile'], weights=k['area']):+.4f} mm (minus is erosion)"]
    return '\n'.join(lines)


def average(history, share=.3):
    tail = history[int(len(history) * (1 - share)):]
    return tail.mean(0), tail.std(0)


def balance(case, folder, sinkage, trim, weight, tolerance=.004):
    """Next attitude from measured lift and moment. Mesh volume error is removed exactly."""
    v, f = hull_surface(case.hull)
    exact = place(v, sinkage, trim)[f]
    half = 1 if case.full else 2
    meshed = read_stl(folder / 'hull-meshed.stl') - np.array([0, case.offset, 0])
    if signed_volume(meshed) * half < 0:
        meshed = meshed[:, ::-1]
    mean, spread = average(forces(folder))
    lift0, moment0 = (half * q for q in buoyancy(meshed))
    lift, moment = half * mean[2] - lift0, half * mean[3] - moment0       # what motion adds to flotation
    still, tilt = buoyancy(exact)
    kz, km = stiffness(exact)
    shortfall, push = weight[0] - still - lift, moment + tilt - weight[1]
    step = shortfall / kz, push / km
    return dict(sinkage=sinkage, trim=trim, step=step, dynamic_lift=lift, dynamic_moment=moment, drag=half * mean[1],
                pressure_drag=half * mean[4], lift_scatter=half * spread[2], drag_scatter=half * spread[1],
                meshed_volume_ratio=lift0 / still,
                balanced=bool(abs(step[0]) < tolerance * case.hull.draft and abs(step[1]) * case.hull.length / 2 < 2 * tolerance * case.hull.draft))


def evolve(case, folder):
    """Reshape the channel over years of passages, working out the flow afresh at each step."""
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True); q = case.sediment
    left, now, previous, start, story, i = q.passages * q.years, case, None, None, [], 0
    (folder / 'case.json').write_text(json.dumps(asdict(case), indent=1) + '\n')
    keep = lambda years, c, **more: story.append(dict(years=years, width=top_width(c), area=c.area, bed_shape=c.bed_shape, bank_shape=c.bank_shape, **more))
    keep(0., case)
    while left > 1e-9 * q.passages:
        i += 1
        here = folder / f'step{i}'
        one = replace(now, sediment=replace(q, years=0., bed_layer=max(q.bed_layer + min([r for _, r in now.bed_shape], default=0.), 1e-4)))
        log = run(one, here, start=start, previous=previous)
        change = bed_change(one, here / 'sediment'); info = report(here)
        # Fast change at first needs short steps; spend the saved ones later, up to three times as many in all.
        fastest = max(abs(change['bed']['profile']).max(), abs(change['bankPort']['profile']).max(), 1e-30)
        even_share = left / max(q.steps - i + 1, 1)
        passages = min(even_share, .05 * case.depth / fastest) if i < 3 * q.steps else left
        if passages * fastest > .1 * case.depth:
            print(f'Note: the section moves {passages * fastest:.2f} m in this step. Use more steps for a reliable result.', flush=True)
        shape, fallen = next_shape(now, change, passages, max(info['fall_at_bank'], 0.))
        now, left = replace(now, **shape), left - passages
        keep(q.years * (1 - left / (q.passages * q.years)), now, fallen=fallen, fall_at_bank=info['fall_at_bank'], return_current=info['theory']['return_current'], drag=info['drag'])
        (folder / 'evolution.json').write_text(json.dumps(story, indent=1) + '\n')
        print(f"Year {story[-1]['years']:.1f}: width {story[-1]['width']:.2f} m, section {now.area:.1f} m2, bank fall {fallen:.2f} m2", flush=True)
        previous, start = here / 'sediment', (log[-1]['sinkage'] + log[-1]['step'][0], log[-1]['trim'] + log[-1]['step'][1])
    return story


def first_guess(case):
    """Canal theory's fall of the water, a good first sinkage; the vessel sinks close to that far."""
    if case.attitudes < 2:
        return 0.
    return min(.9 * max(float(case.theory()['drawdown']), 0.), .3 * (case.depth - case.hull.draft))


def tidal_stages(case):
    """The tide at the site, and the case to run at each stage: depth, width, current and lock levels of that moment."""
    t, k = case.tide, case.lock
    day = tides.canal(t, case.width, case.depth, case.side_slope, shut=bool(k)); out = []
    for stage in tides.stages(t, day):
        try:
            out.append((stage, at_stage(replace(case, tide=None), t, day, stage)))
        except ValueError as exc:
            raise ValueError(f"{stage['name']} at hour {stage['hour']:.1f}, level {stage['level']:+.2f} m: {exc}") from None
    return day, out


def at_stage(plain, t, day, stage):
    k, up = plain.lock, stage['level']
    require(plain.depth + up > 0 and top_width(plain) + 2 * plain.side_slope * up > 0, 'The channel is dry at this stage of the tide')
    deeper = lambda c, by: replace(c, depth=c.depth + by, width=c.width + 2 * c.side_slope * by,
                                   bank_shape=tuple((z - by, q) for z, q in c.bank_shape),
                                   sediment=replace(c.sediment, bank_top=max(c.sediment.bank_top - by, .01)) if c.sediment else None)
    if not k:
        along = stage['current'] * (1 if t.heading == 'inland' else -1)
        one = replace(deeper(plain, up), current=plain.current + along)
    else:                                                           # the sea side of the lock follows the tide during the run too
        sea = 2 if t.heading == 'seaward' else 0
        levels = [q + up if i == sea or (i == 1 and q == k.levels[sea]) else q for i, q in enumerate(k.levels)]
        seconds = np.linspace(0, k.duration, max(int(k.duration / 300) + 1, 2))
        moved = np.interp(stage['hour'] + seconds / 3600, day['hours'], day['level']) - up
        change = {'tide_ahead' if sea else 'tide_astern': tuple((float(a), round(float(b), 6)) for a, b in zip(seconds, moved))}
        base = levels[0] if plain.hull.kind != 'none' else 0.   # a vessel's draft is measured from the water it floats in
        lock = replace(k, levels=tuple(round(q - base, 6) for q in levels), floor=k.floor - base, top=k.top - base)
        one = {f.name: getattr(plain, f.name) for f in fields(plain)}
        d = max(plain.depth + base, .01)
        one.update(change, lock=lock, depth=d, width=plain.width + 2 * plain.side_slope * base, bank_shape=tuple((z - base, q) for z, q in plain.bank_shape))
        if plain.sediment:
            one['sediment'] = replace(plain.sediment, bank_top=max(plain.sediment.bank_top - base, .01))
        one = Case(**one)
    return one


def run_tide(case, folder):
    """Run every stage of the tidal day and average them."""
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True)
    text, done, start = json.dumps(asdict(case), indent=1) + '\n', [], None
    if (folder / 'tide.json').is_file() and (folder / 'case.json').is_file() and (folder / 'case.json').read_text() == text:
        done = json.loads((folder / 'tide.json').read_text())['stages']        # carry on after an interruption
        if done:
            print(f'{len(done)} of {case.tide.stages} stages were already finished for these settings. Delete {folder} to start again.', flush=True)
    else:
        (folder / 'tide.json').unlink(missing_ok=True)
    (folder / 'case.json').write_text(text)
    day, cases = tidal_stages(case)
    slim = {k: [round(float(q), 5) for q in v[::10]] for k, v in day.items()}
    for i, (stage, one) in enumerate(cases):
        if i < len(done):
            continue
        print(f"Tide stage {i + 1} of {len(cases)}, {stage['name'].lower()} at hour {stage['hour']:.1f}: level {stage['level']:+.2f} m"
              + ('' if case.lock else f", current {stage['current']:+.2f} m/s inland"), flush=True)
        log = run(one, folder / f'stage{i + 1}', start=start)
        if not case.lock:                                           # a good first guess for the next stage
            start = log[-1]['sinkage'] + log[-1]['step'][0], log[-1]['trim'] + log[-1]['step'][1]
        done.append({**stage, **stage_result(one, folder / f'stage{i + 1}')})
        (folder / 'tide.json').write_text(json.dumps(dict(day=slim, stages=done), indent=1) + '\n')
    return done


def stage_result(case, folder):
    out = {}
    if case.lock:
        h = lock_history(folder / 'passage'); out.update(levels=case.lock.levels, chamber=float(h['chamber'][-1]))
        if case.salt:
            s = salt_history(case, folder); out.update(salt=float(s['passed'][-1]), side=s['side'])
    else:
        q = report(folder); out.update({k: q[k] for k in ('fall_at_bank', 'sinkage', 'drag', 'balanced', 'stress_99th_percentile')},
                                       clearance=case.depth - case.hull.draft - q['sinkage'])
    if case.sediment:
        c = bed_change(case, folder / ('passage' if case.lock else 'sediment'))
        for name, key in (('bed', 'bed'), ('bank', 'bankPort')):
            out[name] = float(np.average(c[key]['profile'], weights=c[key]['area']))
    return out


def run(case, folder, gain=1., start=None, previous=None):
    if case.sediment and case.sediment.years:
        return evolve(case, folder)
    if case.tide:
        return run_tide(case, folder)
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True)
    (folder / 'case.json').write_text(json.dumps(asdict(case), indent=1) + '\n')
    for text in warnings(case):
        print('Note:', text, flush=True)
    if case.lock:                                                   # a passing event: one run in real time at the rest attitude
        here = build(case, folder / 'passage')
        solve(case, here, case.duration, solver='sedimentInterFoam' if case.sediment else 'interFoam')
        if case.sediment:
            print(bed_summary(bed_change(case, here)), flush=True)
        return lock_history(here)
    v, f = hull_surface(case.hull)
    weight = buoyancy(v[f])
    sinkage, trim = start or (first_guess(case), 0.)
    first, log = previous is None, []
    clearance = case.depth - case.hull.draft
    for i in range(case.attitudes if first else 1):
        here = build(case, folder / f'attitude{i}', sinkage, trim, previous)
        fresh = first and i == 0
        if fresh:
            run_up(case, here)
        else:                                                       # the flow is carried over, so it settles sooner
            f = here / 'system/fvOptions'; f.write_text(f.read_text().replace(f'earliest {case.warm_up + .3 * case.duration:.6g};', f'earliest {.3 * case.duration:.6g};'))
        solve(case, here, case.duration + (case.warm_up if fresh else 0.))
        result = balance(case, here, sinkage, trim, weight)
        log.append(result)
        (folder / 'attitudes.json').write_text(json.dumps(log, indent=1) + '\n')
        print(f'attitude {i}: sinkage {sinkage:.3f} m, trim {math.degrees(trim):+.3f} deg, drag {result["drag"] / 1e3:.1f} kN, '
              f'next step {result["step"][0]:+.3f} m {math.degrees(result["step"][1]):+.3f} deg', flush=True)
        if result['balanced']:
            break
        limit = .3 * clearance
        sinkage += gain * max(-limit, min(limit, result['step'][0]))
        trim += gain * max(-.02, min(.02, result['step'][1]))
        low = sinkage + abs(trim) * case.hull.length / 2
        if low > clearance - case.cell_z:
            raise RuntimeError(f'The vessel grounds: squat {low:.2f} m, clearance {clearance:.2f} m')
        previous = here
    if case.sediment:
        last = log[-1]
        here = build(case, folder / 'sediment', last['sinkage'], last['trim'], here)
        print('Sediment stage', flush=True)
        solve(case, here, case.sediment_duration, solver='sedimentInterFoam', whole=True)
        print(bed_summary(bed_change(case, here)), flush=True)
    return log


# ---------------------------------------------------------------- results

def solution(folder):
    """Fields of the last iteration, as pyvista blocks."""
    import pyvista
    folder = Path(folder); marker = folder / 'case.foam'; marker.touch()
    reader = pyvista.POpenFOAMReader(str(marker)); reader.set_active_time_value(reader.time_values[-1])
    reader.cell_to_point_creation = True
    return reader.read()


def water_surface(folder):
    return solution(folder)['internalMesh'].contour([.5], scalars='alpha.water', preference='point')


def level_along(points, y, half=1.):
    """Mean water level by x in a strip about y."""
    p = points[abs(points[:, 1] - y) < half]
    order = np.argsort(p[:, 0]); p = p[order]
    edges = np.arange(p[0, 0], p[-1, 0] + 2, 2.)
    which = np.digitize(p[:, 0], edges)
    keep = [i for i in range(1, len(edges)) if (which == i).any()]
    return np.array([edges[i - 1] + 1 for i in keep]), np.array([np.median(p[which == i, 2]) for i in keep])


def report(folder):
    folder = Path(folder); case = load(folder / 'case.json')
    log = json.loads((folder / 'attitudes.json').read_text())
    here = folder / f'attitude{len(log) - 1}'
    points = np.asarray(water_surface(here).points)
    x, z = level_along(points, top_width(case) / 2 - 1.5, max(1., 1.6 * case.cell_y))
    beside = abs(x) < .3 * case.hull.length
    # Level the bank sees before the vessel arrives: clear of the bow, short of the absorbing stretch.
    edge = case.hull.length * (.5 + .4 * case.ahead)
    ahead = (x > edge - .2 * case.hull.length) & (x < edge)
    before = float(z[ahead].mean())
    ground, stress = solution(here)['boundary'], {}
    for name in ('bed', 'bankPort'):                                # shear by the water, away from the domain ends
        c = ground[name].cell_centers().points
        t = np.linalg.norm(np.asarray(ground[name].cell_data['wallShear']), axis=1)
        wet = (abs(c[:, 0]) < .75 * case.hull.length) & (c[:, 2] < float(z[beside].min()) - case.cell_z)
        stress[name] = float(np.percentile(t[wet], 99))
    out = dict(speed=case.speed, theory={k: bool(v) if isinstance(v, (bool, np.bool_)) else float(v) for k, v in case.theory().items()},
               fall_at_bank=-float(z[beside].min()), level_before=before,   # both from still water, which the ends hold
               sinkage=log[-1]['sinkage'] + log[-1]['step'][0], trim_degrees=math.degrees(log[-1]['trim'] + log[-1]['step'][1]),   # with the last correction
               stress_99th_percentile=stress, drag=log[-1]['drag'], balanced=log[-1]['balanced'], notes=warnings(case))
    (folder / 'report.json').write_text(json.dumps(out, indent=1) + '\n')
    return out


def section(case, top=None):
    """Half of the present section as (distance from centre, level), from the centreline to the top of the bank."""
    ys = np.linspace(0, case.toe, 60); lift = np.interp(ys, *zip(*case.bed_shape)) if case.bed_shape else 0 * ys
    top = top if top is not None else (case.sediment.bank_top if case.sediment else .5)
    zs = np.linspace(-case.depth, max(top, .01), 60); back = np.interp(zs, *zip(*case.bank_shape)) if case.bank_shape else 0 * zs
    z = zs + np.interp(case.toe, ys, lift) * np.clip(1 - (zs + case.depth) / (.4 * case.depth), 0, 1)
    return np.vstack([np.column_stack([ys, lift - case.depth]), np.column_stack([case.width / 2 + case.side_slope * zs + back, z])])


def plot_evolution(folder, case, figure):
    story = json.loads((folder / 'evolution.json').read_text()); a, b = figure.subplots(2, 1)
    for i, s in enumerate(story):
        now = replace(case, bed_shape=tuple(map(tuple, s['bed_shape'])), bank_shape=tuple(map(tuple, s['bank_shape'])))
        y, z = section(now).T; share = i / max(len(story) - 1, 1)
        a.plot(y, z, color=(.12 + .7 * share, .44, .70 - .55 * share), lw=1 + 1.4 * (i in (0, len(story) - 1)), label=f"Year {s['years']:g}" if i in (0, len(story) - 1) else None)
    a.axhline(0, color='#8b979d', lw=.8, ls=':'); a.set(title='Half section, from the centreline to the bank', xlabel='m from centre', ylabel='m'); a.legend(frameon=False, fontsize=8)
    years = [s['years'] for s in story]
    b.plot(years, [s['width'] for s in story], color='#1f6fb2', marker='o'); b.set(title='Channel width at the water surface', xlabel='Years', ylabel='m')
    for ax in (a, b):
        ax.title.set_size(10); ax.tick_params(labelsize=8); ax.xaxis.label.set_size(8); ax.yaxis.label.set_size(8)
    first, last = story[0], story[-1]
    lines = [f"Over {last['years']:g} years the channel goes from {first['width']:.1f} to {last['width']:.1f} m wide, and its section from {first['area']:.0f} to {last['area']:.0f} m².",
             f"Bank falls add up to {sum(s.get('fallen', 0) for s in story):.1f} m² on each side."]
    falls = [s['fall_at_bank'] for s in story[1:]]
    lines.append(f"Water fall at the bank per passage goes from {100 * falls[0]:.1f} to {100 * falls[-1]:.1f} cm as the shape changes.")
    lines.append('Same vessel, speed and soil throughout. Tides, other traffic, storms and vegetation are not included.')
    return '\n'.join(lines)


def plot_tide(folder, case, figure):
    d = json.loads((folder / 'tide.json').read_text()); day, rows = d['day'], d['stages']
    blue, orange, grey, dark = '#1f6fb2', '#d9691e', '#8b979d', '#1d2b33'
    keys = [('salt', 'Salt gained by the fresher side per lockage', 'tonnes', 1e-3)] if case.salt else [] if case.lock else \
        [('fall_at_bank', 'Water fall at the bank', 'cm', 100), ('clearance', 'Water left under the sunken vessel', 'm', 1)]
    if case.sediment:
        keys += [('bank', 'Bank change per passage (minus is erosion)', 'mm', 1000), ('bed', 'Bed change per passage', 'mm', 1000)]
    axes = np.atleast_1d(figure.subplots(1 + (not case.lock) + len(keys), 1)).tolist()
    hours = np.array(day['hours']) - day['hours'][0]; at = [q['hour'] - day['hours'][0] for q in rows]
    ax = axes.pop(0); ax.plot(hours, day['sea'], color=grey, ls='--', label='At the sea'); ax.plot(hours, day['level'], color=blue, label='At the lock' if case.lock else 'At the site')
    ax.plot(at, [q['level'] for q in rows], 'o', color=orange, label='3D runs'); ax.set(title='Water level through the tidal day', ylabel='m'); ax.legend(frameon=False, fontsize=8)
    if not case.lock:
        ax = axes.pop(0); ax.axhline(0, color=grey, lw=.8); ax.plot(hours, day['current'], color=dark); ax.plot(at, [q['current'] for q in rows], 'o', color=orange)
        ax.set(title='Tidal current (plus is inland)', ylabel='m/s', xlabel='Hours')
    lines = [f"Tide of {np.ptp(day['level']):.2f} m at the {'lock' if case.lock else 'site'}" + ('.' if case.lock else f", with currents up to {max(map(abs, day['current'])):.2f} m/s.")]
    if len(rows) < case.tide.stages:
        lines.append(f'Only {len(rows)} of {case.tide.stages} stages are finished.')
    for ax, (key, title, unit, scale) in zip(axes, keys):
        v = [scale * q[key] for q in rows]
        ax.bar(range(len(v)), v, color=blue, width=.6); ax.axhline(np.mean(v), color=orange, lw=1.2, ls='--'); ax.axhline(0, color=grey, lw=.8)
        ax.set(title=title, ylabel=unit); ax.set_xticks(range(len(v)), [f"{q['name']}, {q['hour'] - day['hours'][0]:.0f} h" for q in rows])
        lines.append(f'{title}: {min(v):.3g} to {max(v):.3g} {unit} over the tide, {np.mean(v):.3g} on average (dashed).')
    if case.lock and not keys:
        lines += [f"{q['name']}: levels {', '.join(f'{z:.2f}' for z in q['levels'])} m at the start; chamber ends at {q['chamber']:.2f} m." for q in rows]
    for ax in figure.axes:
        ax.title.set_size(10); ax.tick_params(labelsize=8); ax.xaxis.label.set_size(8); ax.yaxis.label.set_size(8)
    lines.append('Each stage counts equally, as if vessels pass at any time of the tide. Erosion by the tide alone between passages is not included.' if case.sediment else
                 'Each stage counts equally, as if vessels pass at any time of the tide.')
    return '\n'.join(lines)


def plot_results(folder, figure):
    """Draw a finished run on a matplotlib figure; returns a plain-language summary."""
    folder = Path(folder); case = load(folder / 'case.json')
    figure.clear(); lines = []
    if case.sediment and case.sediment.years:
        return plot_evolution(folder, case, figure)
    if case.tide:
        return plot_tide(folder, case, figure)
    here = folder / ('passage' if case.lock else 'sediment')
    sediment = bed_change(case, here) if case.sediment else None
    axes = np.atleast_1d(figure.subplots(1 + 2 * bool(sediment) + bool(case.lock) + 2 * bool(case.salt), 1)).tolist()
    blue, orange, grey, dark = '#1f6fb2', '#d9691e', '#8b979d', '#1d2b33'
    if case.lock:
        h = lock_history(here); ax = axes.pop(0); names = ('astern', 'ahead')
        for g, name, style in zip(h['gates'], names, ('-', '--')):
            ax.plot(h['time'], 100 * g['opening'], style, color=orange, label=f'Gate {name}')
        ax.set(title='Gate opening', ylabel='%', ylim=(-5, 105)); ax.legend(frameon=False, fontsize=8)
        ax = axes.pop(0)
        for level, name, colour in ((h['gates'][0]['astern'], 'Astern of lock', grey), (h['chamber'], 'Chamber', blue), (h['gates'][-1]['ahead'], 'Ahead of lock', dark)):
            ax.plot(h['time'], np.where(level < -case.depth + .01, np.nan, level), color=colour, label=name)
        if case.rise:
            t, up, trim, _ = rise_history(here); ax.plot(t, up, color=orange, ls='--', label='Vessel rise')
            lines.append(f'Vessel ends {up[-1]:+.2f} m from its starting height, after a rise of up to {up.max():.2f} m.')
        ax.set(title='Water level', ylabel='m', xlabel='Seconds'); ax.legend(frameon=False, fontsize=8)
        lines.append(f"Chamber level ends at {h['chamber'][-1]:.2f} m; largest flow through a gate {max(abs(g['flow']).max() for g in h['gates']) * (1 if case.full else 2):.1f} m³/s.")
        if case.salt:
            d, s = salt_slices(case, folder), salt_history(case, folder); q = case.salt
            ax = axes.pop(0); mesh = ax.pcolormesh(d['x'], d['z'], np.ma.masked_where(d['water'][-1].T < .5, d['salt'][-1].T), cmap='YlGnBu', vmin=0, vmax=max(q.values) or 1, rasterized=True)
            figure.colorbar(mesh, ax=ax, label='g/kg'); reach = case.lock.length / 2 + 45
            ax.set(title='Salinity along the lock at the end (height enlarged)', xlabel='m from the chamber centre', ylabel='m', xlim=(max(d['x'][0], -reach), min(d['x'][-1], reach)))
            for g in case.lock.gates:
                ax.axvline(float(g.line(0., case.lock.width / 2)), color=orange, lw=1.5)
            ax = axes.pop(0); ax.plot(s['time'], s['passed'] / 1000, color=dark, label=f"Fresher side ({s['side']})"); ax.plot(s['time'], s['chamber'] / 1000, color=blue, ls='--', label='Chamber')
            ax.set(title='Salt gained since the start', xlabel='Seconds', ylabel='tonnes'); ax.legend(frameon=False, fontsize=8)
            gained = s['passed'][-1]
            lines.append(f"Salt reaching the fresher side: {gained / 1000:.1f} t in this run, {gained / max(s['full'], 1e-9):.0%} of swapping one whole chamber.")
            if s['passed'][-1] - np.interp(s['time'][-1] * .9, s['time'], s['passed']) > .03 * abs(gained) + 1:
                lines.append('Salt was still passing at the end, so run longer for a full total.')
            if q.lockages:
                lines.append(f'At {q.lockages:g} like this a day: {q.lockages * gained / 86400:.2f} kg/s on average.')
    else:
        log = json.loads((folder / 'attitudes.json').read_text()); info = report(folder)
        x, z = level_along(np.asarray(water_surface(folder / f'attitude{len(log) - 1}').points), top_width(case) / 2 - 1.5, max(1., 1.6 * case.cell_y))
        ax = axes.pop(0); ax.plot(x, 100 * z, color=blue); ax.axhline(0, color=grey, lw=.8)
        ax.axvspan(-case.hull.length / 2, case.hull.length / 2, color='#5b4a48', alpha=.12, lw=0)
        ax.set(title='Water level at the bank (vessel shaded, moving right)', ylabel='cm', xlabel='m from midships')
        lines += [f"Water falls {100 * info['fall_at_bank']:.1f} cm at the bank as the vessel passes; canal theory gives {100 * info['theory']['drawdown']:.1f} cm.",
                  f"Vessel sinks {100 * info['sinkage']:.1f} cm; drag {info['drag'] / 1000:.0f} kN." + ('' if info['balanced'] else ' Its position had not fully balanced.')]
    if sediment:
        bed, bank = sediment['bed'], sediment['bankPort']
        ax = axes.pop(0); change = 1000 * bed['change']; top = max(np.percentile(abs(change), 99.5), 1e-6)
        y = bed['y']; edges = np.concatenate([[0 if not case.full else 2 * y[0] - y[1]], (y[1:] + y[:-1]) / 2, [case.toe]])
        dx = bed['x'][1] - bed['x'][0]
        mesh = ax.pcolormesh(np.append(bed['x'] - dx / 2, bed['x'][-1] + dx / 2), edges, change.T, cmap='BrBG', vmin=-top, vmax=top, rasterized=True)
        figure.colorbar(mesh, ax=ax, label='mm'); ax.set(title='Bed change: brown erosion, green shoaling', xlabel='m along the canal', ylabel='m from centre')
        ax = axes.pop(0); ax.axhline(0, color=grey, lw=.8); ax.plot(y, 1e3 * bed['profile'], color=blue, label='Bed')
        if case.side_slope:
            ax.plot(bank['y'], 1e3 * bank['profile'], color=orange, label='Bank')
        ax.set(title='Average change across the canal', xlabel='m from centre', ylabel='mm'); ax.legend(frameon=False, fontsize=8)
        lines += bed_summary(sediment).split('\n')
        if case.speed and case.sediment.passages:
            n = case.sediment.passages; b = np.average(bed['profile'], weights=bed['area']); k = np.average(bank['profile'], weights=bank['area'])
            lines.append(f'At {n:,.0f} such passages a year: bed {1000 * n * b:+.2g} mm, bank face {1000 * n * k:+.2g} mm on average, if nothing else changes.')
        lines.append('The bed shape is held fixed during a run, so changes do not alter the flow.')
    for ax in figure.axes:
        ax.title.set_size(10); ax.tick_params(labelsize=8); ax.xaxis.label.set_size(8); ax.yaxis.label.set_size(8)
    return '\n'.join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='action', required=True)
    for name in ('write', 'run'):
        p = sub.add_parser(name); p.add_argument('case'); p.add_argument('folder')
        p.add_argument('--verbose', action='store_true', help='show solver output')
    p = sub.add_parser('report'); p.add_argument('folder')
    a = parser.parse_args()
    global VERBOSE
    VERBOSE = getattr(a, 'verbose', False)
    if a.action == 'report':
        print(json.dumps(report(a.folder), indent=1)); return
    case = load(a.case)
    if a.action == 'write':
        files, cells = case_files(case); write(Path(a.folder), files)
        print(f'{cells} background cells'); print('\n'.join(warnings(case)))
    else:
        run(case, a.folder)


if __name__ == '__main__':
    main()
