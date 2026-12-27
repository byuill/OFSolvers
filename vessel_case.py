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
from dataclasses import asdict, dataclass, field as default
from pathlib import Path

import numpy as np

import bank_erosion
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
class Case:
    speed: float = 1.8               # through the water, m/s
    width: float = 45.               # at the water surface
    depth: float = 4.
    side_slope: float = 0.           # horizontal per vertical
    hull: Hull = default(default_factory=Hull)
    propeller: object = None
    full: bool = False               # model both sides
    offset: float = 0.               # sailing line from the centreline, full models only
    ahead: float = 1.5               # clear water ahead of the bow, hull lengths
    astern: float = 2.
    cell: float = 1.                 # along the hull, m
    cell_y: float = .5
    cell_z: float = .1               # at the water surface
    layers_below: int = 3            # fewest cells under the keel
    roughness: float = .002          # bed and bank roughness height, m
    iterations: int = 500            # quick start-up with a local time step
    settle: float = 0.               # then real time, s; 0 = two crossings by a long wave
    attitudes: int = 5               # sinkage and trim corrections
    courant: float = 30.             # real-time stage; only stray air cells get near this, see step
    step: float = .08                # largest real time step, as cells travelled at vessel speed
    air_speed: float = 6.            # limit on spurious air jets, times the vessel speed
    processors: int = 2
    lock: object = None              # a Lock inside the domain
    domain: tuple = ()               # (aft x, forward x) of the mesh, even cells throughout; needed with a lock

    def __post_init__(self):
        if self.lock:
            require(len(self.domain) == 2 and self.domain[0] < self.domain[1], 'A lock needs a domain: (aft x, forward x)')
            require(self.speed == 0 or self.lock.level, 'A moving vessel needs equal water levels at 0: equalise the chamber in a separate run')
            require(self.lock.width < 2 * self.toe and self.lock.floor >= -self.depth, 'The lock must fit in the channel')
            require(all(g.thickness >= 2 * self.cell - 1e-9 for g in self.lock.gates), 'Gates need at least two cells through their thickness')
            require(self.hull.kind == 'none' or self.hull.beam + 2 * self.cell_y < self.lock.width, 'The vessel does not fit in the lock')
            require(self.hull.kind == 'none' or self.hull.draft + 2 * self.cell_z < -self.lock.floor + min(self.lock.levels), 'The vessel needs clearance over the sill')
            if self.speed == 0:
                a = self.lock.length / 2 + self.lock.wall
                require(self.domain[0] < self.lock.centre - a and self.lock.centre + a < self.domain[1], 'The domain must extend beyond the lock')
        require(self.speed > 0 or (self.speed == 0 and self.lock), 'Only a lock case can have a vessel at rest')
        require(self.hull.kind != 'none' or (self.lock and not self.propeller), 'Only a lock case can run without a vessel')
        require(min(self.width, self.depth, self.cell, self.cell_y, self.cell_z) > 0, 'Case sizes must be positive')
        require(self.hull.draft + 2 * self.cell_z < self.depth, 'The vessel needs clearance above the bed')
        require(self.width / 2 - self.side_slope * self.hull.draft > self.hull.beam / 2 + abs(self.offset), 'The vessel touches the banks')
        require(self.full or not self.offset, 'An off-centre vessel needs a full model')
        require(not self.side_slope or self.width > 2 * self.side_slope * self.depth, 'Side slopes meet above the bed')
        require(self.toe - abs(self.offset) > self.hull.beam / 2 + 2 * self.cell_y, 'The vessel must fit over the flat part of the bed')

    @property
    def area(self):
        return self.depth * (self.width - self.side_slope * self.depth)

    @property
    def toe(self):
        return self.width / 2 - self.side_slope * self.depth

    @property
    def startup(self):
        """Pseudo-time iterations before the clock starts. None with a lock: they set the chamber sloshing."""
        return 0 if self.lock else self.iterations

    @property
    def celerity(self):
        return math.sqrt(G * self.area / self.width)

    @property
    def duration(self):
        crossing = self.hull.length * (1 + self.ahead + self.astern) / (self.celerity - min(self.speed, .8 * self.celerity))
        if self.lock:
            return self.lock.duration
        return self.settle or round(2 * crossing)

    def theory(self, block=.9):
        h = self.hull
        return bank_erosion.primary(bank_erosion.Channel(self.width, self.depth, self.side_slope),
                                    bank_erosion.Vessel('vessel', h.length, h.beam, h.draft, self.speed, block))


def load(path):
    data = json.loads(Path(path).read_text())
    data['hull'] = Hull(**data.get('hull', {}))
    if data.get('lock') is not None:
        k = dict(data['lock']); k['gates'] = tuple(Gate(**{**g, 'opening': tuple(map(tuple, g.get('opening', ((0, 0),))))}) for g in k.get('gates', ()))
        data['lock'] = Lock(**{**k, 'levels': tuple(k.get('levels', (0., 0., 0.)))})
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
    fine = max(h.beam, case.lock.width if case.lock else 0) / 2 + 2 * case.cell_y
    n_in = round(fine / case.cell_y)
    strip = lambda length: spaced(length, case.cell_y, 1.12, 3 * case.cell_y)
    y = [(case.offset + fine, *strip(case.width / 2 - case.offset - fine), 1)]
    if case.full:
        y = [(case.offset - fine, *strip(case.width / 2 + case.offset - fine), -1), (2 * fine, 2 * n_in, 1., 0)] + y
    else:
        y = [(fine, n_in, 1., 0)] + y

    swing = max(map(abs, case.lock.levels)) + 3 * case.cell_z if case.lock else 0
    band = min(max(6 * case.cell_z, .15 * h.draft, swing), max(.6 * h.draft, swing))   # even cells either side of the still level
    gap = case.depth - h.draft
    under = max(case.layers_below + 1, round(gap / (2.5 * case.cell_z)))
    mid = h.draft - band
    n_mid = max(2, round(mid / (2 * case.cell_z)))
    nb = round(band / case.cell_z)
    top = max(h.freeboard + 1., case.lock.top + .5 if case.lock else 0)
    n_top, r_top = spaced(top - band, case.cell_z, 1.25, 8 * case.cell_z)
    z = graded([(gap, under, 1), (mid, n_mid, 1), (2 * band, 2 * nb, 1), (top - band, n_top, r_top)])
    return dict(x=(x0, x1, *x), y=y, z=(-case.depth, top, *z))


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

    def fill(x0, x1, y0, y1, level):
        box = f'({x0:.6g} {y0:.6g} {{}}) ({x1:.6g} {y1:.6g} {{}})'
        for low, high, alpha in ((-big, level, 1), (level, big, 0)):
            values = f'fieldValues ( volScalarFieldValue alpha.water {alpha} volScalarFieldValue p_rgh {RHO * G * level * alpha:.8g} );'
            for kind in ('boxToCell', 'boxToFace'):
                rows.append(f'    {kind} {{ box {box.format(f"{low:.6g}", f"{high:.6g}")}; {values} }}')
    k = case.lock
    if not k or k.level:
        fill(-big, big, -big, big, 0.)
    else:
        fill(-big, big, -big, big, k.levels[0])
        edges = np.arange(-math.ceil(k.width / 2 / case.cell_y) - 1, math.ceil(k.width / 2 / case.cell_y) + 1) * case.cell_y
        for g, level in zip(k.gates, k.levels[1:]):
            for y in edges:
                fill(k.centre + float(g.line(y + case.cell_y / 2, k.width / 2)), big, y, y + case.cell_y, level)
            for y0, y1 in ((-big, edges[0]), (edges[-1] + case.cell_y, big)):
                fill(k.centre + g.x, big, y0, y1, level)
    return foam('setFieldsDict', 'defaultFieldValues ( volScalarFieldValue alpha.water 0 );\nregions\n(\n' + '\n'.join(rows) + '\n);')


def options(case, sinkage):
    lay = layout(case)
    x0, x1 = lay['x'][:2]
    L, V = case.hull.length, case.speed
    # Long waves cross at the shallow-water speed; three e-foldings each way leave little to reflect.
    aft, fore = .7 * case.astern * L, .6 * case.ahead * L
    celerity = case.celerity
    text = ''
    if case.domain:
        aft = fore = .12 * (x1 - x0)
    for name, start, end, size, speed in () if V == 0 else (('Astern', x0 + aft, x0, aft, celerity + V), ('Ahead', x1 - fore, x1, fore, celerity)):
        text += f'''
waveDamping{name} {{ type vesselWaveDamping; active yes; selectionMode all; start {start:.6g}; end {end:.6g}; rate {9 * speed / size:.6g}; velocity ({-V} 0 0); }}'''
    text += f'''
airLimit {{ type vesselAirLimit; active yes; selectionMode all; maxSpeed {case.air_speed * max(V, 2):.6g}; }}
monitor {{ type vesselMonitor; active yes; selectionMode all; hullPatches ({'hull' if case.hull.kind != 'none' else ''}); wallPatches (bed "bank.*"); centre (0 {case.offset} 0); interval 5; }}'''
    if case.lock:
        k = case.lock
        gates = '\n'.join(f'''        gate{i} {{ type {g.kind}; x {g.x:.6g}; thickness {g.thickness}; facing {g.facing}; opening ({' '.join(f'({t:g} {o:g})' for t, o in g.opening)}); }}'''
                          for i, g in enumerate(k.gates))
        text += f'''
lock {{ type vesselLock; active yes; selectionMode all; centre {k.centre:.6g}; velocity {-V:g}; clockStart {case.startup}; length {k.length}; width {k.width};
    approach {k.wall:.6g}; floor {k.floor}; top {k.top}; smear {.25 * min(case.cell, case.cell_y):.6g};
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
    k, w = 1.5 * (.01 * max(V, .3)) ** 2, 0.
    w = math.sqrt(k) / (.09 ** .25 * .07 * case.depth)
    rough = f'type nutkRoughWallFunction; Ks uniform {case.roughness}; Cs uniform 0.5; value uniform 0;'
    keep = 'type inletOutlet; inletValue uniform {0}; value uniform {0};'
    fields = {
        'U': field('U', '[0 1 -1 0 0 0 0]', f'({-V} 0 0)', {**centre,
            'inlet': f'type fixedValue; value uniform ({-V} 0 0);',
            'outlet': f'type outletPhaseMeanVelocity; alpha alpha.water; Umean {V}; value uniform ({-V} 0 0);',
            'top': 'type pressureInletOutletVelocity; value uniform (0 0 0);',
            ground: f'type translatingWallVelocity; U ({-V} 0 0); value uniform ({-V} 0 0);',
            'hull': 'type noSlip;'}, 'volVectorField'),
        'p_rgh': field('p_rgh', '[1 -1 -2 0 0 0 0]', '0', {**centre,
            'inlet': 'type fixedFluxPressure; value uniform 0;', 'outlet': 'type zeroGradient;',
            'top': 'type totalPressure; p0 uniform 0; value uniform 0;',
            ground: 'type fixedFluxPressure; value uniform 0;', 'hull': 'type fixedFluxPressure; value uniform 0;'}),
        'alpha.water': field('alpha.water', '[0 0 0 0 0 0 0]', '0', {**centre,
            'inlet': 'type fixedValue; value uniform 0;',
            'outlet': 'type variableHeightFlowRate; lowerBound 0; upperBound 1; value uniform 0;',
            'top': keep.format(0), ground: 'type zeroGradient;', 'hull': 'type zeroGradient;'}),
        'k': field('k', '[0 2 -2 0 0 0 0]', f'{k:.6g}', {**centre, 'inlet': f'type fixedValue; value uniform {k:.6g};',
            '"(outlet|top)"': keep.format(f'{k:.6g}'), ground: f'type kqRWallFunction; value uniform {k:.6g};',
            'hull': f'type kqRWallFunction; value uniform {k:.6g};'}),
        'omega': field('omega', '[0 0 -1 0 0 0 0]', f'{w:.6g}', {**centre, 'inlet': f'type fixedValue; value uniform {w:.6g};',
            '"(outlet|top)"': keep.format(f'{w:.6g}'), ground: f'type omegaWallFunction; value uniform {w:.6g};',
            'hull': f'type omegaWallFunction; value uniform {w:.6g};'}),
        'nut': field('nut', '[0 2 -1 0 0 0 0]', f'{k / w:.6g}', {**centre, '"(inlet|outlet|top)"': 'type calculated; value uniform 0;',
            ground: rough, 'hull': 'type nutkRoughWallFunction; Ks uniform 0.0003; Cs uniform 0.5; value uniform 0;'}),
    }
    if V == 0:                                                      # pools at each end hold their level
        pool = 'type pressureInletOutletVelocity; value uniform (0 0 0);'
        fields['U'] = re.sub(r'(inlet|outlet) \{[^}]*\}', lambda m: f'{m[1]} {{ {pool} }}', fields['U'])
        fields['p_rgh'] = re.sub(r'(inlet|outlet) \{[^}]*\}', lambda m: f'{m[1]} {{ type fixedValue; value uniform 0; }}', fields['p_rgh'])
        fields['alpha.water'] = re.sub(r'(inlet|outlet) \{[^}]*\}', lambda m: f'{m[1]} {{ type fixedValue; value uniform 0; }}', fields['alpha.water'])
        for q, v in (('k', k), ('omega', w)):
            fields[q] = re.sub(r'(inlet) \{[^}]*\}', f'inlet {{ type inletOutlet; inletValue uniform {v:.6g}; value uniform {v:.6g}; }}', fields[q])
    surfaces = surfaces_for(case, sinkage, trim)
    n = case.iterations
    block, cells = block_mesh(case)
    big = 1e4
    files = {f'0.orig/{name}': text for name, text in fields.items()}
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
startFrom latestTime; startTime 0; stopAt endTime; endTime {n}; deltaT 1; writeControl timeStep; writeInterval {n};
purgeWrite 2; writeFormat binary; writePrecision 8; timeFormat general; timePrecision 6; runTimeModifiable yes;'''),
        'system/fvSchemes': foam('fvSchemes', '''ddtSchemes { default localEuler; }
gradSchemes { default Gauss linear; limitedGrad cellLimited Gauss linear 1; }
divSchemes
{
    div(rhoPhi,U) Gauss linearUpwind limitedGrad; div(phi,alpha) Gauss vanLeer; div(phirb,alpha) Gauss linear;
    div(phi,k) Gauss upwind; div(phi,omega) Gauss upwind; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear limited 0.33; }
interpolationSchemes { default linear; }
snGradSchemes { default limited 0.33; }
wallDist { method meshWave; }'''),
        'system/fvSolution': foam('fvSolution', f'''solvers
{{
    "alpha.water.*" {{ nAlphaCorr 2; nAlphaSubCycles 1; cAlpha 1; icAlpha 0; MULESCorr yes; nLimiterIter 10; alphaApplyPrevCorr yes;
        solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; minIter 1; }}
    "pcorr.*" {{ solver PCG; preconditioner DIC; tolerance 1e-5; relTol 0.01; }}
    p_rgh {{ solver GAMG; smoother DIC; tolerance 1e-6; relTol 0.01; maxIter 60; }}
    p_rghFinal {{ $p_rgh; relTol 0.005; }}
    "(U|k|omega).*" {{ solver smoothSolver; smoother symGaussSeidel; nSweeps 1; tolerance 1e-8; relTol 0.1; minIter 1; }}
}}
PIMPLE
{{
    momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors {1 if case.side_slope else 0};
    maxCo 5; maxAlphaCo 2; rDeltaTSmoothingCoeff 0.05; rDeltaTDampingCoeff 0.5;
    nAlphaSpreadIter 0; nAlphaSweepIter 0; maxDeltaT 1;
}}
relaxationFactors {{ equations {{ ".*" 1; }} }}
cache {{ grad(U); }}'''),
    })
    return files, cells


def warnings(case):
    out, h = [], case.hull
    if case.lock:
        k = case.lock
        if case.speed:
            end = k.centre - case.speed * k.duration - k.length / 2 - k.wall
            if case.domain[0] > end:
                out.append(f'The lock leaves the aft end of the domain; water there is unreliable. Start the domain at {end - 10:.0f} m or stop sooner.')
            limit = bank_erosion.limit_speed(h.beam * h.draft / (k.width * -k.floor), -k.floor)
            if case.speed > .7 * limit:
                out.append(f'Speed is {case.speed / limit:.0%} of the limit inside the chamber ({limit:.2f} m/s); vessels enter locks far slower.')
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

def sh(command, folder, log):
    with open(folder / log, 'w') as f:
        code = subprocess.run(command, cwd=folder, stdout=f, stderr=subprocess.STDOUT, shell=isinstance(command, str)).returncode
    if code:
        tail = (folder / log).read_text().splitlines()[-25:]
        raise RuntimeError(f'{command} failed in {folder}:\n' + '\n'.join(tail))


def mpi(case, command):
    return [os.environ.get('MPIRUN', 'mpirun'), '--oversubscribe', '-np', str(case.processors), *command, '-parallel']


def latest(folder):
    return max((p for p in folder.iterdir() if re.fullmatch(r'\d+(\.\d+)?', p.name)), key=lambda p: float(p.name))


def build(case, folder, sinkage=0., trim=0., previous=None):
    """Write and mesh one attitude, starting from an earlier solution when there is one."""
    folder = Path(folder)
    if folder.exists():
        shutil.rmtree(folder)
    files, _ = case_files(case, sinkage, trim)
    write(folder, files)
    afloat = case.hull.kind != 'none'
    sh('blockMesh', folder, 'log.blockMesh')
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
    return folder


def real_time(case, folder, start, duration):
    """Switch a started case from local time steps to one real time step."""
    schemes, control = folder / 'system/fvSchemes', folder / 'system/controlDict'
    schemes.write_text(schemes.read_text().replace('localEuler', 'Euler'))
    text = control.read_text()
    text = text[:text.index('startFrom')] + f'''startFrom latestTime; startTime 0; stopAt endTime; endTime {start + duration:g}; deltaT 0.002;
adjustTimeStep yes; maxCo {case.courant}; maxAlphaCo 1; maxDeltaT {case.step * case.cell / max(case.speed, .5):.4g}; writeControl adjustableRunTime; writeInterval {case.lock.frames if case.lock and case.lock.frames else duration:g};
purgeWrite {0 if case.lock else 2}; writeFormat binary; writePrecision 8; timeFormat general; timePrecision 9; runTimeModifiable yes;
'''
    control.write_text(text)


def solve(case, folder, duration, startup=True):
    iterations = case.startup if startup else 0
    sh(['decomposePar', '-force'], folder, 'log.decomposePar')
    if iterations:
        sh(mpi(case, ['interFoam']), folder, 'log.startup')
    real_time(case, folder, iterations, duration)
    for p in folder.glob(f'processor*/{iterations}/uniform/time'):
        p.unlink()                                                  # otherwise the 1 s pseudo step is reused
    sh(mpi(case, ['interFoam']), folder, 'log.interFoam')
    sh(['reconstructPar'] + ([] if case.lock and case.lock.frames else ['-latestTime']), folder, 'log.reconstructPar')
    for p in folder.glob('processor*'):
        shutil.rmtree(p)


def forces(folder):
    """History: iteration, drag, lift, bow-down moment, pressure drag."""
    path = sorted((Path(folder) / 'postProcessing/vessel').glob('*/forces.dat'))[-1]
    d = np.loadtxt(path, ndmin=2)
    return np.column_stack([d[:, 0], -d[:, 1] - d[:, 4], d[:, 3] + d[:, 6], d[:, 8], -d[:, 1]])   # bow-down is +My


def lock_history(folder):
    """Clock, chamber level, and per gate: opening, level astern, level ahead, flow towards +x (whole width in full models)."""
    path = sorted((Path(folder) / 'postProcessing/lock').glob('*/lock.dat'), key=lambda p: float(p.parent.name))[-1]
    d = np.loadtxt(path, ndmin=2); n = (d.shape[1] - 2) // 4
    return dict(time=d[:, 0], chamber=d[:, -1], gates=[dict(zip(('opening', 'astern', 'ahead', 'flow'), d[:, 1 + 4 * i:5 + 4 * i].T)) for i in range(n)])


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


def run(case, folder, gain=1.):
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True)
    (folder / 'case.json').write_text(json.dumps(asdict(case), indent=1) + '\n')
    for text in warnings(case):
        print('Note:', text, flush=True)
    if case.lock:                                                   # a passing event: one run in real time at the rest attitude
        here = build(case, folder / 'passage')
        solve(case, here, case.duration)
        return lock_history(here)
    v, f = hull_surface(case.hull)
    weight = buoyancy(v[f])
    sinkage = trim = 0.
    previous, log = None, []
    clearance = case.depth - case.hull.draft
    for i in range(case.attitudes):
        here = build(case, folder / f'attitude{i}', sinkage, trim, previous)
        solve(case, here, case.duration if i == 0 else round(case.duration / 2), startup=i == 0)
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
    bank = case.width / 2 - 1.5
    x, z = level_along(points, bank)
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
               fall_at_bank=before - float(z[beside].min()), level_before=before, below_still_level=-float(z[beside].min()),
               sinkage=log[-1]['sinkage'], trim_degrees=math.degrees(log[-1]['trim']),
               stress_99th_percentile=stress, drag=log[-1]['drag'], balanced=log[-1]['balanced'], notes=warnings(case))
    (folder / 'report.json').write_text(json.dumps(out, indent=1) + '\n')
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='action', required=True)
    for name in ('write', 'run'):
        p = sub.add_parser(name); p.add_argument('case'); p.add_argument('folder')
    p = sub.add_parser('report'); p.add_argument('folder')
    a = parser.parse_args()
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
