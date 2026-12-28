#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Close-up of the Bonnet Carre weir: half a low bay, a pier and half a high bay, with a free water surface (interFoam).

    python bay3d.py run FOLDER [--level 5.0] [--flow 27.5]      heights in m NAVD88, flow for this 6.7 m strip, m3/s
    python bay3d.py sand FOLDER                                 share of sand grains arriving at the weir that cross it

Crest heights, bay width and spacing are the reported ones. The shape of the crest block and pier is assumed.
"""
import argparse
import json
import math
import re
from pathlib import Path

import numpy as np

import river3d as r3
from river2d import settling
from weir3d import field, solve

FT = .3048
SITE = dict(bank=3.36, floodway=2.74, low=15 * FT - .282, high=17 * FT - .282, bay=20 * FT, pitch=22 * FT, crest_long=3., pier_long=5.)     # last two assumed


def stretch(a, b, first, grow=1.12, most=.8):
    """Points from a to b with steps growing from `first` at a."""
    steps = [first]
    while sum(steps) < abs(b - a):
        steps.append(min(steps[-1] * grow, most))
    s = np.r_[0, np.cumsum(steps)] * abs(b - a) / sum(steps); return a + math.copysign(1, b - a) * s


def grid(size=.2, up=25., down=30., top=7.6):
    g = SITE; near = np.arange(0, 9 + size / 2, size); x = np.unique(np.round(np.r_[stretch(-4, -up, size)[::-1], near - 4, stretch(5, down, size)], 6)); y = np.linspace(0, g['pitch'], int(round(g['pitch'] / size)) + 1)
    z = [g['floodway']]
    for stop in (g['bank'], g['low'], g['high'], 6.8, top):
        k = max(int(round((stop - z[-1]) / (.8 * size))), 1); z += list(np.linspace(z[-1], stop, k + 1)[1:])
    return x, y, np.array(z)


def blocks(x, y, z):
    """Cells left once the ground, crest and pier are cut out, as [i, j, k]."""
    g = SITE; cx, cy, cz = ((q[1:] + q[:-1]) / 2 for q in (x, y, z)); X, Y, Z = np.meshgrid(cx, cy, cz, indexing='ij'); over = (X > 0) & (X < g['crest_long']); middle = abs(Y - g['pitch'] / 2)
    solid = (X < 0) & (Z < g['bank']); solid |= over & (Z < np.where(Y < g['pitch'] / 2, g['low'], g['high'])); solid |= (abs(X - g['crest_long'] / 2) < g['pier_long'] / 2) & (middle < (g['pitch'] - g['bay']) / 2); return ~solid


def write_mesh(x, y, z, open_, folder):
    """polyMesh of the open cells. Returns the patches and the cell numbers."""
    number = -np.ones(open_.shape, int); number[open_] = np.arange(open_.sum()); ny, nz = len(y), len(z); pt = lambda i, j, k: (i * ny + j) * nz + k; pad = np.pad(number, 1, constant_values=-1); I, J, K = np.nonzero(open_); me = number[open_]; inside, outside = [], {}
    corners = {(1, 0, 0): ((1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)), (-1, 0, 0): ((0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0)), (0, 1, 0): ((0, 1, 0), (0, 1, 1), (1, 1, 1), (1, 1, 0)), (0, -1, 0): ((0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)), (0, 0, 1): ((0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)), (0, 0, -1): ((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0))}
    edge = {(1, 0, 0): (I, len(x) - 2, 'outlet'), (-1, 0, 0): (I, 0, 'inlet'), (0, 1, 0): (J, ny - 2, 'sides'), (0, -1, 0): (J, 0, 'sides'), (0, 0, 1): (K, nz - 2, 'air')}
    for way, c in corners.items():
        f = np.stack([pt(I + a, J + b, K + d) for a, b, d in c], -1); mate = pad[I + 1 + way[0], J + 1 + way[1], K + 1 + way[2]]; keep = mate >= 0
        if sum(way) > 0:
            inside.append((f[keep], me[keep], mate[keep]))
        out = edge.get(way); rim = (out[0] == out[1]) if out else np.zeros(len(me), bool)
        for name, q in ((out[2] if out else '', ~keep & rim), ('ground', ~keep & ~rim)):
            if q.any():
                outside.setdefault(name, []).append((f[q], me[q]))
    f, o, m = (np.concatenate([q[c] for q in inside]) for c in range(3)); s = np.lexsort((m, o)); faces, owner, patches = [f[s]], [o[s]], {}; at = len(s)
    for name, parts in outside.items():
        a, b = (np.concatenate([q[c] for q in parts]) for c in (0, 1)); patches[name] = (at, len(a)); at += len(a); faces.append(a); owner.append(b)
    P = np.stack(np.meshgrid(x, y, z, indexing='ij'), -1).reshape(-1, 3); faces = np.concatenate(faces); used, where = np.unique(faces, return_inverse=True); mesh = r3.Mesh(P[used], where.reshape(faces.shape), np.concatenate(owner), m[s], patches, None, None, None, 0.); r3.write_mesh(mesh, folder)
    b = Path(folder) / 'constant/polyMesh/boundary'; b.write_text(b.read_text().replace('ground { type patch', 'ground { type wall').replace('sides { type patch', 'sides { type slip_').replace('slip_', 'patch')); return patches, number


def run(folder, level=5., flow=27.5, size=.2, seconds=70., cores=2):
    """Pass a steady flow over the strip with the floodway held at `level`, and see how high the river side stands."""
    folder = Path(folder); (folder / '0').mkdir(parents=True, exist_ok=True); (folder / 'system').mkdir(exist_ok=True); x, y, z = grid(size); open_ = blocks(x, y, z); patches, number = write_mesh(x, y, z, open_, folder); h = r3.header; w = lambda name, text: (folder / name).write_text(text); mid = (z[1:] + z[:-1]) / 2; print(f'{open_.sum():,} cells', flush=True)
    cx = (x[1:] + x[:-1]) / 2; start = np.where(cx < 1, 6.4, level); wet = np.clip((start[:, None, None] - z[None, None, :-1]) / np.diff(z)[None, None, :], 0, 1) * np.ones(open_.shape); inner = lambda v: ('nonuniform List<vector> ' if v.ndim == 2 else 'nonuniform List<scalar> ') + r3.listing(v)
    own = number[-1][open_[-1]]; tall = np.broadcast_to(mid, open_[-1].shape)[open_[-1]]; low = np.clip((level - np.broadcast_to(z[:-1], open_[-1].shape)[open_[-1]]) / np.broadcast_to(np.diff(z), open_[-1].shape)[open_[-1]], 0, 1); every = lambda d: {p: d[p] for p in patches}
    def put(name, dims, first, parts, kind='volScalarField'):
        w('0/' + name, field(kind, name, dims, '0', every(parts)).replace('internalField uniform 0;', f'internalField {first};'))
    put('U', '[0 1 -1 0 0 0 0]', 'uniform (0 0 0)', dict(inlet=dict(type='variableHeightFlowRateInletVelocity', alpha='alpha.water', flowRate=f'{flow}', value='uniform (0 0 0)'), outlet=dict(type='pressureInletOutletVelocity', value='uniform (0 0 0)'), air=dict(type='pressureInletOutletVelocity', value='uniform (0 0 0)'), sides=dict(type='slip'), ground=dict(type='noSlip')), 'volVectorField')
    put('alpha.water', '[0 0 0 0 0 0 0]', inner(wet[open_]), dict(inlet=dict(type='variableHeightFlowRate', lowerBound='0', upperBound='1', value='uniform 0'), outlet=dict(type='inletOutlet', inletValue=low, value=low), air=dict(type='inletOutlet', inletValue='uniform 0', value='uniform 0'), sides=dict(type='zeroGradient'), ground=dict(type='zeroGradient')))
    put('p_rgh', '[1 -1 -2 0 0 0 0]', 'uniform 0', dict(inlet=dict(type='fixedFluxPressure', value='uniform 0'), outlet=dict(type='fixedValue', value='uniform 0'), air=dict(type='totalPressure', p0='uniform 0', value='uniform 0'), sides=dict(type='zeroGradient'), ground=dict(type='fixedFluxPressure', value='uniform 0')))
    for name, dims, v, wall in (('k', '[0 2 -2 0 0 0 0]', .02, 'kqRWallFunction'), ('omega', '[0 0 -1 0 0 0 0]', 1., 'omegaWallFunction')):
        put(name, dims, f'uniform {v}', dict(inlet=dict(type='fixedValue', value=f'uniform {v}'), outlet=dict(type='inletOutlet', inletValue=f'uniform {v}', value=f'uniform {v}'), air=dict(type='inletOutlet', inletValue=f'uniform {v}', value=f'uniform {v}'), sides=dict(type='zeroGradient'), ground=dict(type=wall, value=f'uniform {v}')))
    put('nut', '[0 2 -1 0 0 0 0]', 'uniform 0', {**{p: dict(type='calculated', value='uniform 0') for p in ('inlet', 'outlet', 'air', 'sides')}, 'ground': dict(type='nutkRoughWallFunction', Ks='uniform 0.02', Cs='uniform 0.5', value='uniform 0')})
    w('constant/g', h('uniformDimensionedVectorField', 'g') + 'dimensions [0 1 -2 0 0 0 0]; value (0 0 -9.81);\n'); w('constant/hRef', h('uniformDimensionedScalarField', 'hRef') + f'dimensions [0 1 0 0 0 0 0]; value {level};\n')
    w('constant/transportProperties', h('dictionary', 'transportProperties') + 'phases (water air); water { transportModel Newtonian; nu 1e-6; rho 1000; } air { transportModel Newtonian; nu 1.48e-5; rho 1; } sigma 0.07;\n'); w('constant/turbulenceProperties', h('dictionary', 'turbulenceProperties') + 'simulationType RAS; RAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }\n')
    w('system/controlDict', h('dictionary', 'controlDict') + f'application interFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime {seconds}; deltaT 0.002; writeControl adjustableRunTime; writeInterval 5; purgeWrite 5; writeFormat ascii; writePrecision 8; timePrecision 8; runTimeModifiable true; adjustTimeStep yes; maxCo 0.8; maxAlphaCo 0.8; maxDeltaT 0.1;\n')
    w('system/fvSchemes', h('dictionary', 'fvSchemes') + 'ddtSchemes { default Euler; } gradSchemes { default Gauss linear; } divSchemes { default none; div(rhoPhi,U) Gauss linearUpwind grad(U); div(phi,alpha) Gauss vanLeer; div(phirb,alpha) Gauss linear; div(phi,k) Gauss upwind; div(phi,omega) Gauss upwind; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; } laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; } wallDist { method meshWave; }\n')
    w('system/fvSolution', h('dictionary', 'fvSolution') + 'solvers { "alpha.water.*" { nAlphaCorr 1; nAlphaSubCycles 2; cAlpha 1; } "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-5; relTol 0; } p_rgh { solver PCG; preconditioner { preconditioner GAMG; smoother DICGaussSeidel; tolerance 1e-9; relTol 0.05; nVcycles 1; } tolerance 1e-7; relTol 0.02; maxIter 40; } p_rghFinal { $p_rgh; relTol 0.002; } "(U|k|omega).*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol 0; } }\nPIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }\nrelaxationFactors { equations { ".*" 1; } }\n')
    w('system/decomposeParDict', h('dictionary', 'decomposeParDict') + f'numberOfSubdomains {cores}; method simple; simpleCoeffs {{ n ({cores} 1 1); delta 0.001; }}\n'); (folder / 'bay.json').write_text(json.dumps(dict(level=level, flow=flow, size=size, seconds=seconds))); solve(folder, 'interFoam', cores)


def result(folder):
    """Mean of the last saved times on the full box, with blanks where solid, and the weir coefficient it implies."""
    folder = Path(folder); c = json.loads((folder / 'bay.json').read_text()); x, y, z = grid(c['size']); open_ = blocks(x, y, z); times = sorted((p for p in folder.iterdir() if re.fullmatch(r'\d+(\.\d+)?', p.name) and float(p.name) > 0), key=lambda p: float(p.name))[-1:]
    U, a, nut = (np.full(open_.shape + q, np.nan) for q in ((3,), (), ())); U[open_] = np.mean([r3.read_list(t / 'U') for t in times], 0); a[open_] = np.mean([r3.read_list(t / 'alpha.water') for t in times], 0); nut[open_] = np.mean([r3.read_list(t / 'nut') for t in times], 0)
    top = z[0] + np.nansum(a * np.diff(z), 2) + np.where(open_, 0, np.diff(z)).sum(2); cx = (x[1:] + x[:-1]) / 2; i = np.argmin(abs(cx + 10)); river = float(top[i].mean()); flood = float(top[np.argmin(abs(cx - 20))].mean()); speed = float(np.nansum(np.nan_to_num(U[i, :, :, 0]) * np.nan_to_num(a[i]) * np.diff(z)) / np.nansum(np.nan_to_num(a[i]) * np.diff(z)))
    g = SITE; part = lambda crest, H, D: g['bay'] / 2 * max(H - crest, 0) ** 1.5 * max(1 - (max(D - crest, 0) / (H - crest)) ** 1.5, 0) ** .385; m = np.argmin(abs(cx - 1.5)); half = len(y) // 2; q = np.nan_to_num(U[m, :, :, 0] * a[m]) * np.diff(z); q = q.sum(1) * np.diff(y)
    unit = sum(part(k, river, flood) for k in (g['low'], g['high'])); return dict(river=river, floodway=flood, approach=speed, flow=float(q.sum()), low_share=float(q[:half].sum() / q.sum()), low_share_formula=part(g['low'], river, flood) / unit, C_us=float(q.sum()) / unit / FT ** .5, C_us_with_approach=float(q.sum()) / sum(part(k, river + speed ** 2 / 19.62, flood) for k in (g['low'], g['high'])) / FT ** .5), (x, y, z, open_, U, a, nut, top)


def sand(folder, sizes=(.125, .2, .3), count=4000, seed=0):
    """Release grains through the river water 12 m above the weir and follow them; share that crosses the crest."""
    info, (x, y, z, open_, U, a, nut, top) = result(folder); rng = np.random.default_rng(seed); cx, cy, cz = ((q[1:] + q[:-1]) / 2 for q in (x, y, z)); V, N, out = np.nan_to_num(U), np.nan_to_num(nut), {}; at = lambda p: tuple(np.clip(np.searchsorted(e, p[:, n], 'right') - 1, 0, len(e) - 2) for n, e in enumerate((x, y, z)))
    dt, g = .02, SITE
    for d in sizes:
        for layer, (lo, hi) in dict(all=(0., 1.), bottom_tenth=(0., .1)).items():
            ws = settling(d / 1000); p = np.c_[np.full(count, -12.), rng.uniform(0, g['pitch'], count), g['bank'] + (info['river'] - g['bank']) * rng.uniform(lo, hi, count)]; alive = np.ones(count, bool); over = np.zeros(count, bool); landed = np.zeros(count, bool)
            for _ in range(int(90 / dt)):
                q = p[alive]; i, j, k = at(q); step = V[i, j, k] * dt; step[:, 2] -= ws * dt; new = q + step + rng.normal(size=q.shape) * np.sqrt(2 * np.minimum(N[i, j, k], .05) * dt)[:, None]; new[:, 1] = np.clip(new[:, 1], 1e-3, g['pitch'] - 1e-3); new[:, 2] = np.minimum(new[:, 2], top[i, j] - .01); i, j, k = at(new); bad = ~open_[i, j, k]; ids = np.nonzero(alive)[0]
                under = bad & (new[:, 2] < g['bank'] + .02) & (new[:, 0] < 0); fell = np.zeros(len(ids), bool); shear = np.hypot(V[at(q)][:, 0], V[at(q)][:, 1]); fell[under] = shear[under] < .35       # grains move on along the bed unless the water there is slow
                new[bad] = q[bad]; new[under, 2] = g['bank'] + .02; p[ids] = new; landed[ids[fell]] = True; alive[ids[fell]] = False; won = new[:, 0] > .3; over[ids[won]] = True; alive[ids[won]] = False
                if not alive.any():
                    break
            out[f'{d} mm, {layer}'] = float(over.mean())
    return info, out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sub = p.add_subparsers(dest='action', required=True)
    q = sub.add_parser('run'); q.add_argument('folder'); q.add_argument('--level', type=float, default=5.); q.add_argument('--flow', type=float, default=27.5); q.add_argument('--size', type=float, default=.2); q.add_argument('--seconds', type=float, default=70.); q.add_argument('--cores', type=int, default=2); q = sub.add_parser('sand'); q.add_argument('folder'); a = p.parse_args()
    if a.action == 'run':
        run(a.folder, a.level, a.flow, a.size, a.seconds, a.cores); print(json.dumps(result(a.folder)[0], indent=1))
    else:
        print(json.dumps(sand(a.folder), indent=1))


if __name__ == '__main__':
    main()
