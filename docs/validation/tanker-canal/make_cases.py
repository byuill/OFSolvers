"""Cases for the tanker-in-a-canal comparison. Writes hull.stl and one case per speed into FOLDER.

The tests used KVLCC2, whose lines are not redistributed here. This hull is a stand-in with the same
length, beam, draft, block coefficient, and about the same waterplane area and centre of buoyancy.
"""
import json, sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
import vessel_case as vc
from rock_models import stl

L, B, T, CB, CWP, LCB = 320., 58., 20.8, .81, .90, .035             # full scale; LCB is forward of midships, share of L
CANAL, DEPTH, FROUDE = 2.5 * B, 1.35 * T, (.186, .248, .311)


def rings(p, n=121):
    entry, run, rise = p
    out = []
    for s in np.linspace(0, 1, n):
        bow, stern = max((s - 1 + entry) / entry, 0), max(1 - s / run, 0)
        b = B / 2 * max(1 - bow ** 3, .03) * (1 - .75 * stern ** 3)
        k = -T * (1 - .97 * stern ** rise) * (1 - .12 * bow ** 6)
        c = min(.05 * B, .4 * b, .4 * (8 - k))
        half = [(b - c, k), (b, k + c), (b, 8.)]
        out.append([((s - .5) * L, y, z) for y, z in half] + [((s - .5) * L, -y, z) for y, z in reversed(half)])
    return np.array(out)


def surface(p):
    r = rings(p); n, m = r.shape[:2]; f = []
    for i in range(n - 1):
        for j in range(m):
            a, b, c, d = i * m + j, i * m + (j + 1) % m, (i + 1) * m + (j + 1) % m, (i + 1) * m + j
            f += [(a, b, c), (a, c, d)]
    for j in range(1, m - 1):
        f += [(0, j + 1, j), ((n - 1) * m, (n - 1) * m + j, (n - 1) * m + j + 1)]
    v, f = r.reshape(-1, 3), np.array(f)
    return v, f if vc.signed_volume(v[f]) > 0 else f[:, ::-1]


def form(p):
    v, f = surface(p); lift, moment = vc.buoyancy(v[f]); q = vc.RHO * vc.G
    return np.array([lift / q / (L * B * T), vc.stiffness(v[f])[0] / q / (L * B), -moment / lift / L])


if __name__ == '__main__':
    out = Path(sys.argv[1]).resolve(); out.mkdir(parents=True, exist_ok=True)
    fit = least_squares(lambda p: form(p) - [CB, CWP, LCB], [.2, .4, 2.5], bounds=([.05, .1, 1.], [.45, .6, 6.])).x
    print('entry, run, rise', fit.round(3), 'block, waterplane, centre', form(fit).round(3))
    (out / 'hull.stl').write_text(stl('hull', *surface(fit)))
    for q in FROUDE:
        speed = q * (vc.G * DEPTH) ** .5
        case = dict(speed=round(speed, 3), width=CANAL, depth=DEPTH, roughness=.001, cell=6., cell_y=3., cell_z=.35, attitudes=4,
                    hull=dict(kind='barge', length=L, beam=B, draft=T, freeboard=8., stl=str(out / 'hull.stl')),
                    propeller=dict(radius=4.93, depth=14., position=-3.))
        (out / f'fh{round(1000 * q)}.json').write_text(json.dumps(case, indent=1))
        c = vc.from_dict(case); print(q, speed, vc.estimate(c), vc.warnings(c), c.theory()['drawdown'] / L)
