# SPDX-License-Identifier: GPL-3.0-or-later
"""Bank stability and toe erosion through time, driven by water levels from the flow models.

    python bank_stability.py run BANK.json RESULTS_FOLDER
    python bank_stability.py movie RESULTS_FOLDER bank.mp4
    python bank_stability.py fit BANK.json RESULTS_FOLDER --rate 2.7      # match a measured retreat, m a year

An independent model in the manner of the USDA-ARS Bank Stability and Toe Erosion Model (BSTEM); it is not
that program. At each moment of a water-level record it works out:

1. the water table in the bank, which lags behind the channel (linearised Boussinesq flow);
2. wear of the bank face, rate = k (stress - critical stress);
3. the lowest safety factor of a block sliding on a plane, with optional tension crack, over all start heights
   and angles; of a deep curved slide (Bishop's simplified method); and of an undercut block breaking off. Below 1 the block falls and the bank takes its new shape.

Safety factor of a plane at angle b (sums over soil layers, forces per metre of bank):

    F = sum[c L + S tan(phi_b) + (N - U) tan(phi)] / T

N and T are the forces across and along the plane from the block's weight and the channel water pressing on its
face; U is pore pressure where the plane is below the water table and S is suction where it is above.

Heights z are metres from still water, y is metres from the canal centreline, SI units, soil stress in kPa."""
import argparse, csv, json, math
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded

WATER = 9.81                         # unit weight, kN/m3


def require(ok, message):
    if not ok:
        raise ValueError(message)


@dataclass(frozen=True)
class Soil:
    """One layer. Defaults are BSTEM-style median values for clay; use site tests."""
    name: str = 'Clay'
    thickness: float = 2.            # m; the lowest layer goes on down
    cohesion: float = 8.2            # effective, kPa
    friction: float = 21.1           # effective, degrees
    weight: float = 17.7             # saturated unit weight, kN/m3; used above the water table too, as in BSTEM
    suction_angle: float = 15.       # phi_b, degrees; usually 10 to 20
    critical: float = .5             # stress that starts erosion, Pa
    erodibility: float = 0.          # m/s per Pa; 0 = 1.62e-6 critical^-0.838 (USDA-ARS relation)

    def __post_init__(self):
        require(self.thickness > 0 and self.cohesion >= 0 and 0 <= self.friction < 60 and 0 <= self.suction_angle < 60, f'{self.name}: check thickness, cohesion and angles')
        require(self.weight > WATER and self.critical > 0 and self.erodibility >= 0, f'{self.name}: check unit weight, critical stress and erodibility')

    @property
    def rate(self):
        return self.erodibility or 1.62e-6 * self.critical ** -.838


# Strength: medians in Table 3 of USDA-ARS NSL Report 77. Critical stresses are placeholders.
SOILS = {'Gravel': Soil('Gravel', cohesion=0., friction=36., weight=20., critical=11.),
         'Sand': Soil('Sand', cohesion=.4, friction=30.3, weight=18.5, critical=.3),
         'Loam': Soil('Loam', cohesion=4.3, friction=26.6, weight=18., critical=1.),
         'Clay': Soil('Clay'),
         # Unit weight and critical stress: marsh platform near Pecan Island (French 2020; stress estimated there from bulk density).
         # Cohesion: middle of the 3-6 kPa vane strengths Turner (2010) found below 20 cm in marsh, taken as undrained.
         'Chenier Plain marsh': Soil('Chenier Plain marsh', cohesion=4.5, friction=0., weight=11.8, suction_angle=0., critical=.2),
         'Soft marsh (placeholder)': Soil('Soft marsh (placeholder)', cohesion=2.5, friction=20., weight=13., suction_angle=10., critical=.3)}


@dataclass(frozen=True)
class Bank:
    face: tuple = ((22.5, -4.), (22.5, 1.))        # (y, z) from the toe up to the bank top
    soils: tuple = (Soil(),)         # from the top down
    water_table: float = 0.          # level far inland, m
    far: float = 30.                 # how far inland that is, m
    conductivity: float = 1e-6       # of the bank, m/s
    drainable: float = .05           # share of the soil volume that drains
    suction: float = 20.             # most suction counted, kPa
    crack: float = 0.                # depth of a tension crack behind the block, m
    roots: float = 0.                # extra cohesion from roots, kPa
    root_depth: float = .5
    surcharge: float = 0.            # load on the bank top, kPa
    manning: float = .025            # turns current into stress when the record has no stress
    curved: bool = True              # also search deep curved slides, which pass below the toe in soft ground
    firm: float = 5.                 # depth of the lowest soil below the bed before firm ground, m
    erosion: bool = True             # wear the face down
    wear: float = 1.                 # multiplies the wear; fit it to a measured retreat
    failures: bool = True            # let failed blocks fall away; otherwise only report the safety factor

    def __post_init__(self):
        z = [q for _, q in self.face]
        require(len(self.face) > 1 and all(b > a for a, b in zip(z, z[1:])), 'Bank points must rise from the toe to the top')
        require(self.soils, 'Give at least one soil layer')
        require(self.far > 1 and self.conductivity > 0 and 0 < self.drainable < 1 and self.manning > 0, 'Check the water table distance, conductivity, drainable share and roughness')
        require(min(self.wear, self.firm, self.suction, self.crack, self.roots, self.root_depth, self.surcharge) >= 0, 'Suction, crack, roots, load, wear and depth to firm ground cannot be negative')
        require(self.crack < .9 * (z[-1] - z[0]), 'The tension crack is as deep as the bank')


@dataclass
class Record:
    """Channel water beside the bank. `stress` is Pa at each time, or at each time and height `z`."""
    time: np.ndarray                 # s
    level: np.ndarray                # m
    stress: np.ndarray = None
    z: np.ndarray = None
    current: np.ndarray = None       # m/s, used when there is no stress
    source: str = ''
    notes: list = field(default_factory=list)
    count: np.ndarray = None         # how many times over each interval wears the bank, for a mixed fleet

    def __post_init__(self):
        self.time, self.level = np.asarray(self.time, float), np.asarray(self.level, float)
        require(len(self.time) > 1 and len(self.time) == len(self.level) and (np.diff(self.time) > 0).all(), 'The water record needs rising times and a level at each')
        require(np.isfinite(self.level).all(), 'The water record has gaps')
        if self.stress is None and self.current is None:
            self.stress = np.zeros(len(self.time))

    def on(self, z, manning, bed):
        """Stress at every time on heights z, zero above the water."""
        if self.stress is not None:
            s = np.asarray(self.stress, float)
            s = np.array([np.interp(z, self.z, row) for row in s]) if s.ndim == 2 else np.repeat(s[:, None], len(z), 1)
        else:                                                       # uniform flow of that speed and depth
            depth = np.maximum(self.level - bed, .1)
            s = np.repeat((1000 * 9.81 * manning ** 2 * np.asarray(self.current) ** 2 / depth ** (1 / 3))[:, None], len(z), 1)
        return s * (z[None, :] < self.level[:, None])


# ---------------------------------------------------------------- the bank at one moment

class Section:
    """The bank on fine horizontal rows. y[i] is where the face crosses height z[i]."""

    def __init__(self, bank, rows=120):
        self.bank = b = bank
        y, z = np.array(b.face, float).T
        self.z = np.linspace(z[0], z[-1], rows + 1); self.dz = self.z[1] - self.z[0]
        self.y = np.interp(self.z, z, y); self.mid = (self.z[1:] + self.z[:-1]) / 2
        below = np.cumsum([s.thickness for s in b.soils])[:-1]
        self.layer = np.searchsorted(z[-1] - below[::-1], self.mid, side='right'); self.layer = len(b.soils) - 1 - self.layer
        node = len(b.soils) - 1 - np.searchsorted(z[-1] - below[::-1], self.z, side='right')
        pick = lambda f, at: np.array([f(s) for s in b.soils])[at]
        root = np.where(self.mid > z[-1] - b.root_depth, b.roots, 0.)
        self.cohesion = pick(lambda s: s.cohesion, self.layer) + root
        self.weight = pick(lambda s: s.weight, self.layer)
        self.tan = pick(lambda s: math.tan(math.radians(s.friction)), self.layer)
        self.tan_b = pick(lambda s: math.tan(math.radians(s.suction_angle)), self.layer)
        self.critical, self.rate = pick(lambda s: s.critical, node), pick(lambda s: s.rate, node)
        # Soil weight above any depth, and strength by height, with the lowest layer going on down
        deep = self.z[0] - b.firm - 1.
        self.load_z = np.r_[deep, self.z]; self.load = np.r_[-self.weight[0] * (self.z[0] - deep), 0., np.cumsum(self.weight) * self.dz]
        # Water table on points that crowd towards the face, where it moves fastest
        self.inland = np.r_[0., np.geomspace(.02, b.far, 45)]
        self.table = None

    # -------------------------------------------------------- water in the bank

    def start_water(self, level):
        self.table = level + (self.bank.water_table - level) * self.inland / self.bank.far

    def seep(self, level, dt):
        x, b = self.inland, self.bank
        level = max(level, self.z[0])
        left, right = np.diff(x)[:-1], np.diff(x)[1:]
        deep = np.maximum(self.table[1:-1] - self.z[0], .1)
        k = dt * b.conductivity * deep / b.drainable * 2 / (left + right)
        low, high = np.r_[-k / left, 0., 0.], np.r_[0., 0., -k / right]
        main = np.r_[1., 1 + k / left + k / right, 1.]
        self.table = solve_banded((1, 1), [high, main, low], np.r_[level, self.table[1:-1], b.water_table])

    def head(self, y):
        """Water table height above a point y in the bank."""
        face = np.interp(np.clip(self.table[0], self.z[0], self.z[-1]), self.z, self.y)
        return np.interp(np.maximum(y - face, 0.), self.inland, self.table)

    # -------------------------------------------------------- safety of a sliding block

    def slide(self, level, starts, angles):
        """Safety factor and block area for planes from face rows `starts` at `angles` (radians, matched arrays)."""
        z, dz, b = self.mid, self.dz, self.bank
        top, crack = self.z[-1], self.z[-1] - b.crack
        j, a = np.broadcast_arrays(np.asarray(starts), np.asarray(angles, float))
        shape = j.shape; j, a = j.ravel()[:, None], a.ravel()[:, None]
        sin, cos = np.sin(a), np.cos(a)
        plane = self.y[j] + (np.minimum(z, crack) - self.z[j]) * cos / sin
        face = (self.y[1:] + self.y[:-1]) / 2; wide = plane - face
        inside = np.arange(len(z)) >= j                             # rows above the start
        sound = inside & (z < crack)                                # where the plane still holds
        ok = (np.where(inside, wide, 1.) > -1e-9).all(1) & sound.any(1)
        weight = np.where(inside, self.weight * wide * dz, 0.)
        edge = (self.y[j[:, 0]] + (crack - self.z[j[:, 0]]) * (cos / sin)[:, 0]) - self.y[-1]
        weight[:, -1] += b.surcharge * np.maximum(edge, 0.)
        # Channel water presses square to the face: inwards, and down where the face leans back
        press = WATER * np.maximum(level - z, 0.) * inside; run = np.diff(self.y)
        across = weight * cos + press * (dz * sin + run * cos)
        along = weight * sin + press * (run * sin - dz * cos)
        pore = WATER * (self.head(plane) - z); length = dz / sin
        filled = np.where(inside & (z >= crack), np.maximum(pore, 0.), 0.) * dz     # water standing in the crack
        across, along = across - filled * sin, along + filled * cos
        normal = across - np.where(sound, np.maximum(pore, 0.), 0.) * length
        hold = np.where(sound, self.cohesion + np.minimum(np.maximum(-pore, 0.), b.suction) * self.tan_b, 0.) * length
        resist = hold.sum(1)
        for k in np.unique(self.layer):                             # each layer rubs with its own total force
            row = self.layer == k
            resist = resist + np.maximum(normal[:, row].sum(1), 0.) * self.tan[row][0]
        drive = along.sum(1); area = np.where(inside, wide, 0.).sum(1) * dz
        with np.errstate(divide='ignore', invalid='ignore'):
            f = np.where(ok & (drive > 1e-9), resist / drive, np.inf)
        return f.reshape(shape), area.reshape(shape)

    def weakest_slide(self, level):
        """Lowest safety factor over start heights and angles: (factor, row, angle, area)."""
        n, tall = len(self.mid), self.z[-1] - self.z[0]
        # Planes often start where the soil changes, so those rows are always tried
        change = np.where(np.diff(self.layer))[0]
        rows = np.unique(np.clip(np.r_[np.arange(0, .93 * n, 4), change, change + 1, change + 2], 0, .95 * n).astype(int)); angles = np.radians(np.arange(12., 89., 3.))

        def search(rows, angles):
            f, area = self.slide(level, rows[:, None], angles[None, :])
            return np.where(area > 2e-3 * tall ** 2, f, np.inf), area  # ignore crumbs
        f, _ = search(rows, angles); each = f.min(1); best = (np.inf, 0, math.pi / 4, 0.); tried = []
        for i in np.argsort(each):                                  # look closer around the three weakest, well apart
            if not np.isfinite(each[i]) or len(tried) == 3:
                break
            if any(abs(rows[i] - r) < 6 for r in tried):
                continue
            tried.append(rows[i]); near = np.unique(np.clip(rows[i] + np.arange(-3, 4), 0, int(.95 * n)))
            turn = np.clip(angles[np.argmin(f[i])] + np.radians(np.arange(-2.5, 2.6, .5)), .1, 1.56)
            g, area = search(near, turn); a, k = np.unravel_index(np.argmin(g), g.shape)
            if g[a, k] < best[0]:
                best = (float(g[a, k]), int(near[a]), float(turn[k]), float(area[a, k]))
        return best

    # -------------------------------------------------------- safety of a curved slide

    def curve(self, level, out, back, bulge, slices=36, rounds=12):
        """Bishop's simplified safety factor of circles, and their area.

        `out` is where the circle comes out: a height on the face, or below the toe, minus the distance out along
        the bed. `back` is how far behind the bank top it starts, and `bulge` its depth over its chord."""
        b, z = self.bank, self.z; low, top = z[0], z[-1]
        out, back, bulge = (np.asarray(q, float) for q in np.broadcast_arrays(out, back, bulge))
        z1 = np.maximum(out, low); y1 = np.where(out >= low, np.interp(z1, z, self.y), self.y[0] - (low - out)); y2 = self.y[-1] + back
        chord = np.hypot(y2 - y1, top - z1); sag = bulge * chord
        radius = (chord ** 2 / 4 + sag ** 2) / (2 * sag); off = radius - sag
        yc = (y1 + y2) / 2 - off * (top - z1) / chord; zc = (z1 + top) / 2 + off * (y2 - y1) / chord
        edge = y1[..., None] + (y2 - y1)[..., None] * np.linspace(0, 1, slices + 1); y = (edge[..., 1:] + edge[..., :-1]) / 2; wide = np.diff(edge, axis=-1)
        yc_, zc_, r_ = yc[..., None], zc[..., None], radius[..., None]
        base = zc_ - np.sqrt(np.maximum(r_ ** 2 - (y - yc_) ** 2, 0.))
        # Ground: the bed, then the highest part of the face over each y (an undercut counts as filled), then the top
        crest = np.maximum.accumulate(self.y); step = crest + np.arange(len(z)) * 1e-9
        ground = np.where(y < step[0], low, np.interp(y, step, z)); solid = np.interp(ground, self.load_z, self.load) - np.interp(base, self.load_z, self.load)
        water = WATER * np.maximum(level - ground, 0.)
        down = (solid + water + b.surcharge * (y > self.y[-1])) * wide
        arm = y - yc_; sin = arm / r_; cos = (zc_ - base) / r_
        drive = (down * arm).sum(-1)
        # Channel water also pushes the face sideways, into the bank
        press = WATER * np.maximum(level - self.mid, 0.) * self.dz * (self.mid > z1[..., None])
        drive = drive + (press * (self.mid - zc_)).sum(-1)
        row = np.clip(((base - low) / self.dz).astype(int), 0, len(self.mid) - 1)
        whole = base < top - b.crack
        pore = WATER * (np.where(y < self.y[0], level, self.head(y)) - base)
        glue = np.where(whole, self.cohesion[row] + np.minimum(np.maximum(-pore, 0.), b.suction) * self.tan_b[row], 0.) * wide
        rub = np.where(whole, np.maximum(down - np.maximum(pore, 0.) * wide, 0.) * self.tan[row], 0.); tan = np.where(whole, self.tan[row], 0.)
        ok = (zc >= top) & (sag > 1e-6) & (np.where(ground - base < -1e-6, 1, 0).sum(-1) == 0) & (zc - radius >= low - b.firm) & (drive > 1e-9)
        f = np.full(yc.shape, 1.5)
        with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
            for _ in range(rounds):
                m = cos + sin * tan / f[..., None]
                f = np.clip(((glue + rub) / np.maximum(m, .1)).sum(-1) * radius / np.where(drive > 1e-9, drive, 1.), .02, 1e3)
            ok &= m.min(-1) > .2                                    # beyond this the method itself breaks down
        return np.where(ok, f, np.inf), ((ground - base) * wide).sum(-1)

    def weakest_curve(self, level, under=True):
        """Lowest over exits, starts and bulges, closing in on the five best: (factor, (out, back, bulge), area).
        Without `under`, only circles that come out on the face, not in the bed."""
        low, tall = self.z[0], self.z[-1] - self.z[0]; best = (np.inf, None, 0.)
        outs = low + tall * np.r_[-2., -1.3, -.8, -.4, -.15, 0., .06, .12, .2, .28, .36, .44, .52, .6, .68, .76, .84]
        change = self.z[np.where(np.diff(self.layer))[0] + 1]; outs = np.unique(np.r_[outs, change, change + self.dz])   # slides often come out where the soil changes
        outs = outs if under else outs[outs >= low]; backs = tall * np.array([.04, .08, .14, .22, .35, .55, .8, 1.2, 1.8, 2.6]); bulges = np.array([.03, .08, .14, .2, .27, .35, .43])

        def search(o, k, g, **fine):
            f, area = self.curve(level, o[:, None, None], k[None, :, None], g[None, None, :], **fine)
            return np.where(area > .01 * tall ** 2, f, np.inf), area
        f, _ = search(outs, backs, bulges, slices=16, rounds=5); tried = []
        for flat in np.argsort(f, axis=None)[:200]:
            i, j, k = np.unravel_index(flat, f.shape)
            if not np.isfinite(f[i, j, k]) or len(tried) == 5:
                break
            if any(abs(i - a) + abs(j - c) + abs(k - d) < 3 for a, c, d in tried):
                continue
            tried.append((i, j, k)); at = np.array([outs[i], backs[j], bulges[k]]); reach = np.array([(.06 if outs[i] >= low else .2) * tall, .3 * backs[j], .035])
            for _ in range(9):
                near = np.linspace(-1, 1, 3)
                o, q, g = at[0] + reach[0] * near, np.maximum(at[1] + reach[1] * near, .02 * tall), np.clip(at[2] + reach[2] * near, .01, .5)
                o = np.clip(o, -np.inf if under else low, low + .9 * tall); e, area = search(o, q, g); a, c, d = np.unravel_index(np.argmin(e), e.shape); at = np.array([o[a], q[c], g[d]]); reach = reach * .62
                if e[a, c, d] < best[0]:
                    best = (float(e[a, c, d]), tuple(map(float, at)), float(area[a, c, d]))
        return best

    def circle(self, shape):
        out, back, bulge = shape; low, top = self.z[0], self.z[-1]
        z1 = max(out, low); y1 = float(np.interp(z1, self.z, self.y)) if out >= low else self.y[0] - (low - out); y2 = self.y[-1] + back
        chord = math.hypot(y2 - y1, top - z1); sag = bulge * chord; radius = (chord ** 2 / 4 + sag ** 2) / (2 * sag); off = radius - sag
        return y1, y2, (y1 + y2) / 2 - off * (top - z1) / chord, (z1 + top) / 2 + off * (y2 - y1) / chord, radius

    def weakest_overhang(self, level):
        """An undercut block shearing off along an upright plane: (factor, row, area)."""
        face, best = (self.y[1:] + self.y[:-1]) / 2, (np.inf, 0, 0.)
        lowest_above = np.minimum.accumulate(self.y[::-1])[::-1]
        for j in np.where(self.y[:-1] - lowest_above[:-1] > .02)[0]:
            hang = np.where(np.arange(len(face)) >= j, np.maximum(self.y[j] - face, 0.), 0.); on = hang > 0
            wet = self.mid < level
            load = ((self.weight - WATER * wet) * hang).sum() * self.dz + self.bank.surcharge * hang[-1]
            pore = WATER * (self.head(np.full(len(face), self.y[j])) - self.mid)
            hold = ((self.cohesion + np.minimum(np.maximum(-pore, 0.), self.bank.suction) * self.tan_b) * on).sum() * self.dz
            f = hold / load if load > 1e-9 else np.inf
            if f < best[0]:
                best = (float(f), int(j), float(hang.sum() * self.dz))
        return best

    def weakest(self, level, under=True):
        f, row, angle, area = self.weakest_slide(level); found = [dict(factor=f, kind='slide', row=row, angle=angle, area=area)]
        f, row, area = self.weakest_overhang(level); found.append(dict(factor=f, kind='overhang', row=row, angle=math.pi / 2, area=area))
        if self.bank.curved:
            f, shape, area = self.weakest_curve(level, under)
            if shape:
                found.append(dict(factor=f, kind='curve', row=0, angle=0., shape=shape, area=area, under=bool(shape[0] < self.z[0] - .01 * (self.z[-1] - self.z[0]))))
        return min(found, key=lambda q: q['factor'])

    def drop(self, fall):
        """Take the failed block away. Returns its area, m2."""
        j, old = fall['row'], self.y.copy()
        if fall['kind'] == 'overhang':
            self.y[j:] = np.maximum(self.y[j:], self.y[j])
        elif fall['kind'] == 'curve':
            y1, _, yc, zc, radius = self.circle(fall['shape']); on = self.z >= max(fall['shape'][0], self.z[0])
            self.y = np.where(on, np.maximum(self.y, yc + np.sqrt(np.maximum(radius ** 2 - (self.z - zc) ** 2, 0.))), self.y)
        else:
            up = np.minimum(self.z[j:], self.z[-1] - self.bank.crack) - self.z[j]
            self.y[j:] = np.maximum(self.y[j:], self.y[j] + up / math.tan(fall['angle']))
        return float((self.y - old).sum() * self.dz)

    def plane(self, fall):
        """(y, z) of the failure surface for drawing."""
        if fall['kind'] == 'curve':
            y1, y2, yc, zc, radius = self.circle(fall['shape']); y = np.linspace(y1, y2, 30)
            return [(float(a), float(zc - math.sqrt(max(radius ** 2 - (a - yc) ** 2, 0.)))) for a in y]
        z0, zc = self.z[fall['row']], self.z[-1] - (self.bank.crack if fall['kind'] == 'slide' else 0)
        y1 = self.y[fall['row']] + ((zc - z0) / math.tan(fall['angle']) if fall['kind'] == 'slide' else 0)
        return [(float(self.y[fall['row']]), float(z0)), (float(y1), float(zc)), (float(y1), float(self.z[-1]))]

    def wear(self, stress, dt):
        """Erode the face. Returns the eroded area, m2."""
        depth = self.rate * np.maximum(stress - self.critical, 0.) * dt
        if not depth.any():
            return 0.
        old = self.y; n = min(int(math.ceil(2 * depth.max() / self.dz)), 2000)   # the front may cross half a row at a time
        for _ in range(n):
            # The face moves square to itself. Slopes are taken from neighbours already worn further back,
            # which keeps the front from feeding on its own ripples.
            step = np.diff(self.y)
            lean = np.maximum(np.maximum(np.r_[step, 0.], np.r_[0., -step]), 0.) / self.dz
            self.y = self.y + depth / n * np.hypot(1., lean)
        return float((self.y - old).sum() * self.dz)


# ---------------------------------------------------------------- through time

def simulate(bank, record, repeats=1, each=1., frames=120, progress=None):
    """Follow the bank through the record, played `repeats` times. Each play wears the bank as `each` plays would."""
    require(repeats >= 1 and each > 0, 'Play the record at least once')
    s = Section(bank); bed = s.z[0]
    require(record.level.max() > bed, 'The water never reaches this bank')
    s.start_water(record.level[0])
    stress = record.on(s.z, bank.manning, bed)
    span = record.time - record.time[0]; steps = len(span) - 1
    total = steps * repeats; keep = max(total // frames, 1)
    out = {k: [] for k in ('time', 'level', 'factor', 'table', 'top', 'eroded', 'fallen')}
    shots, falls, worst = [], [], None
    eroded = fallen = fastest = 0.; first = s.y.copy()

    def note(now, level, weak):
        for k, v in zip(out, (now, level, min(weak['factor'], 99.), float(np.interp(1., s.inland, s.table)), float(s.y[-1] - first[-1]), eroded, fallen)):
            out[k].append(v)

    def shot(now, level, weak):
        shots.append(dict(time=now, level=level, y=[round(float(q), 4) for q in s.y], plane=s.plane(weak) if np.isfinite(weak['factor']) else [],
                          table=[round(float(q), 4) for q in s.table], factor=min(weak['factor'], 99.)))

    weak = s.weakest(record.level[0]); note(0., record.level[0], weak); shot(0., record.level[0], weak)
    checked = (record.level[0], s.table.copy(), s.y.copy())
    sunk = False                                                    # a slide under the bed is under way
    if weak['factor'] < 1:
        falls.append(dict(time=0., factor=weak['factor'], kind=weak['kind'], area=0., level=float(record.level[0]), at_start=True))
    for n in range(total):
        i = n % steps; dt = span[i + 1] - span[i]; now = (n // steps) * span[-1] + span[i + 1]; level = record.level[i + 1]
        s.seep(level, dt)
        if bank.erosion:
            before = s.y; eroded += s.wear((stress[i] + stress[i + 1]) / 2, dt * each * bank.wear * (1. if record.count is None else record.count[i + 1])); fastest = max(fastest, float((s.y - before).max()))
        moved = abs(level - checked[0]) > .01 or abs(s.table - checked[1]).max() > .02 or abs(s.y - checked[2]).max() > .002
        if moved or n == total - 1:
            weak = s.weakest(level); checked = (level, s.table.copy(), s.y.copy())
            lowest = weak
            if worst is None or weak['factor'] < worst['factor']:
                worst = dict(weak, time=now, level=float(level), plane=s.plane(weak), y=[float(q) for q in s.y], table=[float(q) for q in s.table])
            if bank.failures:
                for _ in range(30):
                    if weak['factor'] >= 1:
                        sunk = False; break
                    if weak.get('under'):                           # it lifts the bed and slumps, a shape this model cannot draw
                        if not sunk:
                            shot(now, level, weak); falls.append(dict(time=now, factor=weak['factor'], kind='under', area=0., level=float(level)))
                        sunk = True; weak = s.weakest(level, under=False)
                        if weak['factor'] >= 1:
                            break
                    shot(now, level, weak)
                    area = s.drop(weak); fallen += area
                    falls.append(dict(time=now, factor=weak['factor'], kind=weak['kind'], area=area, level=float(level)))
                    weak = s.weakest(level)
                checked = (level, s.table.copy(), s.y.copy())
            note(now, level, lowest)
        else:
            note(now, level, weak)
        if (n + 1) % keep == 0 or n == total - 1:
            shot(now, level, weak)
        if progress and (n + 1) % max(total // 20, 1) == 0:
            progress((n + 1) / total)
    notes = list(record.notes)
    if fastest > .1:
        notes.append(f'Wear reached {fastest:.2f} m between two water levels, too fast to follow the falls well. Count less wear for each play, and play more often.')
    return dict(source=record.source, notes=notes, repeats=repeats, each=each, z=[float(q) for q in s.z], start=[float(q) for q in first], end=[float(q) for q in s.y],
                inland=[float(q) for q in s.inland], history={k: [round(float(q), 6) for q in v] for k, v in out.items()}, frames=shots, falls=falls, worst=worst or dict(weak, time=0., level=float(record.level[0]), plane=s.plane(weak), y=[float(q) for q in s.y], table=[float(q) for q in s.table]))


# ---------------------------------------------------------------- water records from the flow models

def from_csv(path):
    """time (s, or dates), level (m) and optionally stress (Pa). A third heading with 'm/s' or 'current' means current."""
    from datetime import datetime
    rows, head = [], ''
    with open(path, newline='', encoding='utf-8-sig') as f:
        for row in csv.reader(f):
            try:
                try:
                    t = float(row[0])
                except ValueError:
                    t = datetime.fromisoformat(row[0].strip().replace('/', '-')).timestamp()
                rows.append((t, float(row[1]), float(row[2]) if len(row) > 2 and row[2].strip() else 0.))
            except (ValueError, IndexError):
                head = head or ','.join(row).lower()
    require(len(rows) > 1, f'{Path(path).name}: no time and level columns found')
    t, z, q = np.array(rows).T; hours = 'hour' in head.split(',')[0]
    speed = 'm/s' in head or 'current' in head or 'speed' in head or 'velocity' in head
    return Record((t - t[0]) * (3600 if hours else 1), z, **({'current': q} if speed else {'stress': q}), source=f'File {Path(path).name}')


def passage(folder, points=80):
    """What a point on the bank sees as the vessel goes by: seconds, change of level, and stress by height."""
    import vessel_case as vc
    folder = Path(folder); case = vc.load(folder / 'case.json')
    log = json.loads((folder / 'attitudes.json').read_text()); here = folder / f'attitude{len(log) - 1}'
    x, z = vc.level_along(np.asarray(vc.water_surface(here).points), vc.top_width(case) / 2 - 1.5, max(1., 1.6 * case.cell_y))
    L = case.hull.length; fore, aft = L * (.5 + .4 * case.ahead), -L * (.5 + .3 * case.astern)      # clear of the absorbing ends
    at = np.linspace(fore, aft, points)
    level = np.interp(at, x, z) * np.clip(np.minimum(np.arange(points), np.arange(points)[::-1]) / 6, 0, 1)   # from and back to still water
    bank = vc.solution(here)['boundary']['bankPort']; c = bank.cell_centers().points
    t = np.linalg.norm(np.asarray(bank.cell_data['wallShear']), axis=1)
    rows = np.linspace(-case.depth, max(level.max(), 0.) + .05, 25)
    from scipy.interpolate import griddata
    # Stretch heights so that neighbours along the canal and up the bank count alike
    scale = 20.
    stress = griddata((c[:, 0], scale * c[:, 2]), t, (at[:, None], scale * rows[None, :]), method='linear')
    near = griddata((c[:, 0], scale * c[:, 2]), t, (at[:, None], scale * rows[None, :]), method='nearest')
    return dict(time=(fore - at) / case.ground_speed, level=level, z=rows, stress=np.where(np.isfinite(stress), stress, near), case=case)


def from_vessel(folder, gap=3600.):
    """One passage, then `gap` seconds of still water before the next."""
    p = passage(folder); t, quiet = p['time'], np.geomspace(5., gap, 12)
    return Record(np.r_[t, t[-1] + quiet], np.r_[p['level'], np.zeros(len(quiet))], np.vstack([p['stress'], np.zeros((len(quiet), len(p['z'])))]), p['z'],
                  source='3D vessel passage', notes=[f"One passage of {t[-1]:.0f} s, then {gap / 60:.0f} minutes of still water."])


def from_fleet(runs, base='.'):
    """One passage of each run in turn, spaced as they come in a day; each wears the bank as often as it really passes."""
    runs = [(str(f), float(n)) for f, n in runs]; require(runs and all(n > 0 for _, n in runs), 'Give each vessel run a number of passages a day')
    total = sum(n for _, n in runs); gap = 86400 / total; seen = []
    for f, _ in runs:
        require((Path(base) / f / 'attitudes.json').is_file(), f'No finished vessel run in {f}'); seen.append(passage(Path(base) / f, 41))
    depth = seen[0]['case'].depth; require(all(abs(p['case'].depth - depth) < .01 * depth for p in seen), 'The vessel runs must share one canal')
    long = max(p['time'][-1] for p in seen); require(gap > 1.2 * long, f'With {total:.0f} vessels a day the passages overlap')
    rows = np.linspace(-depth, max(p['z'][-1] for p in seen), 40); time, level, stress, count = [], [], [], []
    for i, ((_, n), p) in enumerate(zip(runs, seen)):
        quiet = p['time'][-1] + np.geomspace(1., max(gap - p['time'][-1] - 1., 2.), 6)
        time += [i * gap + p['time'], i * gap + quiet]; level += [p['level'], np.zeros(6)]
        stress += [np.array([np.interp(rows, p['z'], q) for q in p['stress']]), np.zeros((6, len(rows)))]; count += [np.full(len(p['time']) + 6, n / total * len(runs))]
    return Record(np.concatenate(time), np.concatenate(level), np.vstack(stress), rows, source='Fleet of 3D vessel passages', count=np.concatenate(count),
                  notes=[f"{total:.1f} passages a day. Each play of the record stands for {len(runs)} of them, or {len(runs) * gap / 3600:.2g} hours."])


def from_tide(folder, per_day=10., step=600.):
    """A tidal day with vessels passing at even intervals; each brings the 3D result of the nearest stage of the tide."""
    folder = Path(folder); d = json.loads((folder / 'tide.json').read_text()); day = d['day']
    import vessel_case as vc
    case = vc.load(folder / 'case.json')
    hours = np.array(day['hours']); start = hours[0]; whole = (hours[-1] - start) * 3600
    grid = np.arange(0., whole + 1, step); extra, events = [grid], []
    n = 0 if case.lock else int(round(per_day * whole / 86400))
    cache = {}
    for i in range(n):
        at = (i + .5) * whole / n
        stage = min(range(len(d['stages'])), key=lambda k: abs((d['stages'][k]['hour'] - start - at / 3600 + 12.42) % 24.84 - 12.42))
        if stage not in cache:
            cache[stage] = passage(folder / f'stage{stage + 1}')
        p = cache[stage]; events.append((at - p['time'][-1] / 2, p)); extra.append(events[-1][0] + p['time'])
    time = np.unique(np.round(np.concatenate(extra), 3)); time = time[(time >= 0) & (time <= whole)]
    tide = np.interp(time / 3600 + start, hours, day['level']); level = tide.copy()
    low = -case.depth; rows = np.linspace(low, max(day['level']) + .3, 40)
    n_m = case.tide.manning; u = np.interp(time / 3600 + start, hours, day['current'])
    stress = np.repeat((9810 * n_m ** 2 * u ** 2 / np.maximum(tide - low, .1) ** (1 / 3))[:, None], len(rows), 1)
    for begin, p in events:
        on = np.where((time >= begin) & (time <= begin + p['time'][-1]))[0]; t = time[on] - begin
        level[on] += np.interp(t, p['time'], p['level'])
        up = tide[on]                                               # the passage was measured from its own still water
        k = np.clip(np.searchsorted(p['time'], t), 0, len(p['time']) - 1)
        for a, b, w in zip(on, k, up):
            stress[a] = np.interp(rows, p['z'] + w, p['stress'][b])
    note = 'Tide only: this was a lock run.' if case.lock else f'{n} passages in a tidal day of {whole / 3600:.1f} hours.'
    return Record(time, level, stress, rows, source='Tidal day' + ('' if case.lock else ' with 3D vessel passages'), notes=[note])


def from_lock(folder, side='ahead', gate_only=False):
    """Water level beside the lock through the run."""
    import vessel_case as vc
    folder = Path(folder); case = vc.load(folder / 'case.json'); h = vc.lock_history(folder / 'passage')
    level = {'astern': h['gates'][0]['astern'], 'chamber': h['chamber'], 'ahead': h['gates'][-1]['ahead']}[side]
    good = level > -case.depth + .01; require(good.sum() > 1, 'No water level was recorded there')
    t, z = h['time'][good], level[good]; _, keep = np.unique(t, return_index=True)
    return Record(t[keep] - t[keep][0], z[keep], source=f'Lock run, water {side}', notes=['Lock runs give the water level only; stress on the bank is taken as zero.'])


def from_openfoam(folder, y, x=None, z_offset=0., manning=.025):
    """Water level and depth-averaged speed over time at one spot of any saved OpenFOAM case with a free surface."""
    import pyvista
    folder = Path(folder).resolve()
    require(not (folder.parent / 'case.json').is_file(), 'This run moves with a vessel or lock, so its speeds are not over the ground. Choose the vessel, tide or lock source')
    marker = folder / 'case.foam'; made = not marker.exists(); marker.touch()
    try:
        cls = pyvista.POpenFOAMReader(str(marker))
        if list(folder.glob('processor*')) and not [p for p in folder.iterdir() if p.name.replace('.', '', 1).isdigit() and float(p.name) > 0]:
            cls.case_type = 'decomposed'
        times = [t for t in cls.time_values]; require(len(times) > 1, 'This case has saved fewer than two times')
        out = []
        for t in times:
            cls.set_active_time_value(t)
            for name in cls.cell_array_names:
                (cls.enable_cell_array if name == 'U' or name.startswith('alpha.') else cls.disable_cell_array)(name)
            m = cls.read()['internalMesh']
            names = [n for n in m.cell_data if n.startswith('alpha.')]
            require(names, 'This case has no free surface, so it holds no water level. Use a level file instead')
            alpha = 'alpha.water' if 'alpha.water' in names else names[0]
            x0, x1, _, _, z0, z1 = m.bounds; at = (x0 + x1) / 2 if x is None else x
            line = m.sample_over_line((at, y, z0 + 1e-4), (at, y, z1 - 1e-4), resolution=400)
            ok = np.asarray(line['vtkValidPointMask']) > 0 if 'vtkValidPointMask' in line.point_data else np.ones(401, bool)
            require(ok.any(), f'The spot y = {y:g} m lies outside the model'); zs = line.points[:, 2]; a = np.where(ok, np.asarray(line[alpha]), 0.)
            wet = np.where(a >= .5)[0]
            if not len(wet):
                out.append((t, z0, 0.)); continue
            i = wet[-1]; top = zs[i]
            if i + 1 < len(zs) and a[i] > a[i + 1] and ok[i + 1]:
                top += (a[i] - .5) / (a[i] - a[i + 1]) * (zs[i + 1] - zs[i])
            u = np.linalg.norm(np.asarray(line['U']), axis=1) if 'U' in line.point_data else np.zeros(len(zs))
            out.append((t, top, float((u * a).sum() / max(a.sum(), 1e-9))))
    finally:
        if made:
            marker.unlink(missing_ok=True)
    t, level, speed = np.array(out).T
    return Record(t - t[0], level + z_offset, current=speed, source=f'OpenFOAM case at y = {y:g} m', notes=['Stress comes from the depth-averaged speed and Manning roughness.'])


SOURCES = ('levels', 'csv', 'vessel', 'fleet', 'tide', 'lock', 'openfoam')


def water(settings, base='.'):
    """Record from the `water` block of a case file."""
    q = dict(settings); kind = q.pop('source', 'levels'); base = Path(base)
    require(kind in SOURCES, f'Water source must be one of {SOURCES}')
    if kind == 'levels':
        rows = np.array(q['points'], float); require(rows.ndim == 2 and rows.shape[1] in (2, 3), 'Water points are (seconds, level) or (seconds, level, stress)')
        t = np.unique(np.concatenate([np.linspace(a, b, max(2, min(200, int((b - a) / 60) + 2))) for a, b in zip(rows[:-1, 0], rows[1:, 0])] or [[]]))
        require(len(rows) > 1 and (np.diff(rows[:, 0]) > 0).all(), 'Water times must rise')
        return Record(t, np.interp(t, rows[:, 0], rows[:, 1]), np.interp(t, rows[:, 0], rows[:, 2]) if rows.shape[1] == 3 else None, source='Typed levels')
    if kind == 'csv':
        return from_csv(base / q['file'])
    if kind == 'fleet':
        return from_fleet(q.get('runs', ()), base)
    folder = base / q.get('folder', 'vessel-results')
    if kind == 'openfoam':
        return from_openfoam(folder, q['y'], q.get('x'), q.get('z_offset', 0.))
    require((folder / 'case.json').is_file(), 'Run a case on the Vessels page first; no results were found')
    if kind == 'vessel':
        inner = json.loads((folder / 'case.json').read_text()); require(not inner.get('tide') and not inner.get('lock'), 'Those results are a tide or lock run. Choose that source instead')
        require((folder / 'attitudes.json').is_file(), 'The vessel run has not finished')
        return from_vessel(folder, q.get('gap', 3600.))
    if kind == 'tide':
        require((folder / 'tide.json').is_file(), 'Those results have no tide')
        return from_tide(folder, q.get('per_day', 10.))
    require((folder / 'passage').is_dir(), 'Those results are not from a lock run')
    return from_lock(folder, q.get('side', 'ahead'))


# ---------------------------------------------------------------- files

def load(path):
    return json.loads(Path(path).read_text())


def bank_from(data):
    q = dict(data); q['face'] = tuple(tuple(map(float, p)) for p in q.get('face', Bank.face))
    q['soils'] = tuple(Soil(**s) for s in q.get('soils', [{}]))
    return Bank(**q)


def face_of(case, top=1.):
    """Bank face of a vessel case, from the toe up."""
    import vessel_case as vc
    line = vc.section(case, top); toe = line[60:]
    z = np.linspace(toe[0, 1], top, 40)
    return tuple((round(float(np.interp(q, toe[:, 1], toe[:, 0])), 4), round(float(q), 4)) for q in z)


def reshape(case, result):
    """The vessel case with the bank as this run left it, for the next flow run."""
    z, y = np.array(result['z']), np.array(result['end'])
    require(abs(z[0] + case.depth) < .02 * case.depth and abs(result['start'][0] - case.toe) < .05 * case.width, 'This bank does not start at the toe of that channel. Copy the channel to the bank page first')
    pick = np.linspace(0, len(z) - 1, 60).astype(int)
    return replace(case, bank_shape=tuple((round(float(max(z[i], -case.depth)), 5), round(float(y[i] - case.width / 2 - case.side_slope * z[i]), 5)) for i in pick))


def movie(folder, output, seconds=12, fps=15):
    """Draw every saved moment into a film."""
    import subprocess
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    r = load(Path(folder) / 'bank.json'); n = len(r['frames']); count = min(n, seconds * fps)
    fig = Figure(figsize=(8, 9), dpi=100, layout='constrained'); canvas = FigureCanvasAgg(fig); part = Path(output).with_suffix('.part.mp4')
    pipe = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgba', '-s', '800x900', '-r', str(max(count / seconds, 5)), '-i', '-',
                             '-c:v', 'libx264', '-crf', '20', '-pix_fmt', 'yuv420p', '-r', '30', str(part)], stdin=subprocess.PIPE)
    for i in np.linspace(0, n - 1, count).astype(int):
        plot(folder, fig, int(i)); canvas.draw(); pipe.stdin.write(bytes(canvas.buffer_rgba()))
    pipe.stdin.close(); require(pipe.wait() == 0, 'ffmpeg could not write the movie'); part.replace(output); print(f'Saved {output}')


def run(path, folder):
    path, folder = Path(path), Path(folder); data = load(path); bank = bank_from(data.get('bank', {}))
    folder.mkdir(parents=True, exist_ok=True)
    record = water(data.get('water', {}), path.parent)
    print(f'{record.source}: {len(record.time)} times over {(record.time[-1] - record.time[0]) / 3600:.2f} hours, level {record.level.min():+.2f} to {record.level.max():+.2f} m', flush=True)
    result = simulate(bank, record, int(data.get('repeats', 1)), float(data.get('each', 1.)), progress=lambda q: print(f'{q:.0%} done', flush=True))
    result['bank'] = asdict(bank)
    (folder / 'bank.json').write_text(json.dumps(result) + '\n')
    with open(folder / 'history.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['time_s', 'level_m', 'safety_factor', 'water_table_1m_inland_m', 'top_retreat_m', 'eroded_m2', 'fallen_m2'])
        w.writerows(zip(*result['history'].values()))
    print(summary(result), flush=True)
    return result


def edge_rate(result):
    """Retreat of the ground above still water, where surveys see the bank, in m a year of real time."""
    z, back = np.array(result['z']), np.array(result['end']) - np.array(result['start']); dry = z > min(0., z[-1] - .2)
    years = result['history']['time'][-1] * result['each'] / (86400 * 365.25)
    return float(back[dry].mean() / years)


def fit(path, folder, rate, rounds=9):
    """Find the wear factor that gives a measured retreat. Everything the model leaves out ends up in this number."""
    path, folder = Path(path), Path(folder); data = load(path); bank = bank_from(data.get('bank', {})); require(rate > 0, 'The measured retreat must be above zero')
    record = water(data.get('water', {}), path.parent); go = lambda f: edge_rate(simulate(replace(bank, erosion=True, wear=f), record, int(data.get('repeats', 1)), float(data.get('each', 1.)), frames=2))
    low = high = None; f = 1.; tried = []
    for _ in range(rounds):
        got = go(f); tried.append((f, got)); print(f'wear factor {f:.3g}: {got:.3g} m a year', flush=True)
        if abs(got / rate - 1) < .05:
            break
        low, high = (f, high) if got < rate else (low, f)
        f = math.sqrt(low * high) if low and high else f * (min(max(rate / got, 1.5), 20) if got > 0 else 10) if got < rate else f / min(max(got / rate, 1.5), 20)
    f, got = min(tried, key=lambda q: abs(math.log(max(q[1], 1e-9) / rate))); folder.mkdir(parents=True, exist_ok=True)
    out = dict(wear=f, gives=got, measured=rate, first=tried[0][1], close=abs(got / rate - 1) < .15); (folder / 'fit.json').write_text(json.dumps(out) + '\n')
    print(f"Use a wear factor of {f:.3g}: the bank then retreats {got:.2f} m a year against {rate:g} measured." + ('' if out['close'] else ' It does not match closely, because the bank retreats in jumps as blocks fall.')
          + f" With a factor of 1 it was {tried[0][1]:.2g}.", flush=True)
    return out


def spell(seconds):
    for size, name in ((86400 * 365.25, 'years'), (86400, 'days'), (3600, 'hours'), (60, 'minutes')):
        if seconds >= 1.5 * size:
            return f'{seconds / size:.1f} {name}'
    return f'{seconds:.0f} s'


def summary(r):
    h, w = r['history'], r['worst']; lines = []
    shape = {'slide': 'sliding block', 'curve': 'deep curved slide', 'overhang': 'undercut block'}[w['kind']]
    if w['factor'] > 90:
        lines.append('No block could fail on this bank.')
    else:
        lines.append(f"Lowest safety factor {w['factor']:.2f} ({shape}, {w['area']:.2f} m² per metre of bank), {spell(w['time'])} in, with the water at {w['level']:+.2f} m."
                     + (' Below 1 the bank fails.' if w['factor'] < 1 else ' It is above 1, so the bank stands; designers usually ask for 1.3 to 1.5.' if w['factor'] < 1.3 else ''))
    under = [f for f in r['falls'] if f['kind'] == 'under']; falls = [f for f in r['falls'] if not f.get('at_start') and f['kind'] != 'under']
    if any(f.get('at_start') for f in r['falls']):
        lines.append('The bank is unstable before anything happens, so check its shape and soil strength.')
    if under:
        lines.append(f"A deep slide under the bed starts {spell(under[0]['time'])} in. The bank is not redrawn for it, so what follows is less certain.")
    if falls:
        lines.append(f"{len(falls)} block{'s fall' if len(falls) > 1 else ' falls'}, the first {spell(falls[0]['time'])} in; {h['fallen'][-1]:.2f} m² in all.")
    lines.append(f"The water wears away {h['eroded'][-1]:.3g} m² and the bank top moves back {h['top'][-1]:.2f} m.")
    if h['time'][-1] * r['each'] > 20 * 86400:
        lines.append(f"Above the water the bank moves back {edge_rate(r):.2g} m a year.")
    if r['repeats'] > 1 or r['each'] != 1:
        lines.append(f"The record was played {r['repeats']} times" + (f", each standing for {r['each']:g}" if r['each'] != 1 else '') + '.')
    return '\n'.join(lines + r['notes'])


COLOURS = ('#d8c3a0', '#bfa47a', '#a3865c', '#87714f', '#6d5d45')


def draw_section(ax, bank, z, y, level=None, plane=(), table=None, inland=None, start=None):
    z, y = np.asarray(z), np.asarray(y); right = max(np.max(y), np.max(start) if start is not None else -1e9) + .9 * (z[-1] - z[0]) + .5
    left = np.min(y if start is None else np.minimum(y, start)) - .45 * (z[-1] - z[0]) - .5; low = z[0] - .12 * (z[-1] - z[0])
    ax.fill_between([left, right], low, z[0], color=COLOURS[(len(bank.soils) - 1) % 5], lw=0)
    if level is not None:
        ax.fill_between([left, right], z[0], max(level, z[0]), color='#cfe3ec', lw=0)
    top = z[-1]
    for i, s in enumerate(bank.soils):
        base = z[0] if i == len(bank.soils) - 1 else max(top - s.thickness, z[0])
        on = np.linspace(base, top, 60); ax.fill_betweenx(on, np.interp(on, z, y), right, color=COLOURS[i % 5], lw=0, label=s.name); top = base
        if top <= z[0]:
            break
    if start is not None and np.max(abs(np.asarray(start) - y)) > .005:
        ax.plot(start, z, color='#1d2b33', lw=1, ls=':', label='At the start')
    ax.plot(np.r_[y, right], np.r_[z, z[-1]], color='#1d2b33', lw=1.4)
    if table is not None:
        face = np.interp(np.clip(table[0], z[0], z[-1]), z, y); ax.plot(face + np.asarray(inland), np.minimum(table, z[-1]), color='#1f6fb2', lw=1.2, ls='--', label='Water table')
    if len(plane):
        ax.plot(*np.array(plane).T, color='#d9691e', lw=2, label='Weakest surface')
    ax.set(xlim=(left, right), ylim=(low, z[-1] + .15 * (z[-1] - z[0])), xlabel='m from the canal centre', ylabel='m'); ax.set_aspect('equal', adjustable='box')
    ax.legend(frameon=False, fontsize=7, loc='upper left', bbox_to_anchor=(1.01, 1))


def plot(folder, figure, frame=None):
    r = load(Path(folder) / 'bank.json'); bank = bank_from(r['bank']); h = r['history']; figure.clear()
    axes = figure.subplots(4, 1, height_ratios=[1.9, .9, .9, .9])
    if frame is None:
        w = r['worst']; draw_section(axes[0], bank, r['z'], w['y'], w['level'], w['plane'], w['table'], r['inland'], r['start']); title = f"Weakest moment, {spell(w['time'])} in"; now = w['time']
    else:
        f = r['frames'][min(frame, len(r['frames']) - 1)]; draw_section(axes[0], bank, r['z'], f['y'], f['level'], f['plane'], f['table'], r['inland'], r['start']); now = f['time']; title = f"{spell(now)} in, safety factor {f['factor']:.2f}" if f['factor'] < 90 else f'{spell(now)} in'
    axes[0].set_title(title)
    t = np.array(h['time']); size, unit = next(((s, u) for s, u in ((86400., 'Days'), (3600., 'Hours'), (60., 'Minutes')) if t[-1] >= 2 * s), (1., 'Seconds')); t = t / size
    axes[1].plot(t, h['level'], color='#1f6fb2', lw=1, label='Channel'); axes[1].plot(t, h['table'], color='#1d2b33', lw=1, ls='--', label='In the bank, 1 m from the face'); axes[1].set(title='Water level', ylabel='m')
    f = np.array(h['factor']); axes[2].plot(t, np.where(f < 90, np.minimum(f, 5), np.nan), color='#d9691e', lw=1); axes[2].axhline(1, color='#8b979d', lw=1, ls='--'); axes[2].set(title='Safety factor (fails below 1; drawn up to 5)', ylabel='')
    axes[3].plot(t, h['top'], color='#1d2b33', lw=1.2, label='Top moved back (m)'); axes[3].plot(t, h['eroded'], color='#1f6fb2', lw=1.2, ls='--', label='Worn away (m²)'); axes[3].plot(t, h['fallen'], color='#d9691e', lw=1.2, ls=':', label='Fallen (m²)')
    axes[3].set(title='Bank loss', xlabel=unit)
    for ax in axes[1:]:
        ax.axvline(now / size, color='#9aa5ab', lw=.8)
    for ax in (axes[1], axes[3]):
        ax.legend(frameon=False, fontsize=7)
    for ax in axes:
        ax.title.set_size(10); ax.tick_params(labelsize=8); ax.xaxis.label.set_size(8); ax.yaxis.label.set_size(8)
        for spine in ('top', 'right'):
            ax.spines[spine].set_visible(False)
    return summary(r)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='action', required=True)
    p = sub.add_parser('run'); p.add_argument('case'); p.add_argument('folder'); p.add_argument('--figure', help='also save a picture here')
    p = sub.add_parser('movie'); p.add_argument('folder'); p.add_argument('output')
    p = sub.add_parser('fit'); p.add_argument('case'); p.add_argument('folder'); p.add_argument('--rate', type=float, required=True, help='measured retreat, m a year')
    a = parser.parse_args()
    if a.action == 'fit':
        fit(a.case, a.folder, a.rate); return
    if a.action == 'movie':
        movie(a.folder, a.output); return
    run(a.case, a.folder)
    if a.figure:
        from matplotlib.figure import Figure
        f = Figure(figsize=(8, 10), layout='constrained'); plot(a.folder, f); f.savefig(a.figure, dpi=150)


if __name__ == '__main__':
    main()
