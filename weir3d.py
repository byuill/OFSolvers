#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""3D flow and sand in the river bend, over the bank and up to the weir of the Bonnet Carre Spillway.

    python weir3d.py surface CASE FOLDER      2D run that sets the water level (a few minutes)
    python weir3d.py flow FOLDER              3D mesh and steady flow, needs OpenFOAM
    python weir3d.py sand FOLDER              sand carried through that flow, and how much reaches the weir
    python weir3d.py evolve FOLDER            the same through the whole opening, with a bed that changes
    python weir3d.py draw FOLDER FIGURE
    python weir3d.py movie FOLDER OUTPUT.mp4
"""
import argparse
import json
import math
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

import river3d as r3
from river2d import settling

FT = .3048


def ks_of(n):
    """Roughness height that gives Manning's n."""
    return (n * 8.1 * math.sqrt(r3.G)) ** 6


def surface(path, folder, day=10.5, cell=50., hours=5.):
    """Water surface and weir flow on one day of the opening, from the 2D model with a fixed bed."""
    import spillway
    case = spillway.load(path); s = spillway.Spillway(case, cell); m = s.m; at = lambda p: float(np.interp(day, *np.array(p, float).T)); flow = at(case['river_flow_m3s']['points']); wanted = at(list(zip(case['measured']['days'], case['measured']['flow_m3s'])))
    s.tail = at(case['river']['end_level_ft']['points']) * FT; s.level_out = s.end_stage + s.tail; s.share = .9
    for k in range(int(hours * 12)):
        s.match(wanted, flow); m.run(300.)
        if k % 12 == 11:
            print(f'{(k + 1) // 12} h: {m.over:,.0f} m3/s over the weir, {m.outflow[0]:,.0f} on down the river', flush=True)
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True); level = m.h + m.z; up, down = (np.maximum(level[tuple(q.T)] - m.crest, 0.) for q in (m.weir_from, m.weir_to)); over = np.zeros(len(s.x))
    np.add.at(over, m.weir_from[:, 0], (m.length + m.leak) * up ** 1.5 * np.maximum(1 - (np.minimum(down, up) / np.maximum(up, .01)) ** 1.5, 0.) ** .385)
    np.savez_compressed(folder / 'surface.npz', x=s.x, y=s.y, level=np.where(m.h > .05, m.h + m.z, np.nan), river=s.river, qx=m.qx, qy=m.qy, over=over / over.sum() * m.over, flow=flow, out=m.outflow[0], bays=s.share * s.bays)
    (folder / 'case.json').write_text(json.dumps(dict(case, day=day), indent=1)); print(f'Day {day}: river {flow:,.0f} m3/s, over the weir {m.over:,.0f}, gauge {(s.stage - case["terrain"]["ngvd_to_navd_m"]) / FT:.2f} ft, {s.share * s.bays:.0f} bays')


def ground(folder, cell):
    """River cells, bed and water surface on the 3D grid."""
    import spillway
    from scipy.interpolate import NearestNDInterpolator, RegularGridInterpolator
    from scipy.ndimage import gaussian_filter
    case = json.loads((Path(folder) / 'case.json').read_text()); s = spillway.Spillway(case, cell); f = np.load(Path(folder) / 'surface.npz'); ok = f['river'] & np.isfinite(f['level']); a, b = np.meshgrid(f['x'], f['y'], indexing='ij')
    level = gaussian_filter(NearestNDInterpolator(np.c_[a[ok], b[ok]], f['level'][ok])(a, b), 1.); X, Y = np.meshgrid(s.x, s.y, indexing='ij'); return case, s, f, RegularGridInterpolator((f['x'], f['y']), level, bounds_error=False, fill_value=None)((X, Y))


def mesh(folder, cell=25., n=20, reach=(-6500., 4600.), shallow=.8):
    from scipy.interpolate import RegularGridInterpolator
    from scipy.ndimage import binary_opening, label
    case, s, f, level = ground(folder, cell); X, Y = np.meshgrid(s.x, s.y, indexing='ij'); wet = s.river & (level - s.m.z > shallow) & (X > reach[0]) & (X < reach[1]); still = np.hypot(f['qx'], f['qy']) < .08 * np.maximum(np.nan_to_num(f['level']) - RegularGridInterpolator((s.x, s.y), s.m.z, bounds_error=False, fill_value=None)(tuple(np.meshgrid(f['x'], f['y'], indexing='ij'))), .5)
    wet &= ~((RegularGridInterpolator((f['x'], f['y']), still.astype(float), bounds_error=False, fill_value=0.)((X, Y)) > .5) & (level - s.m.z < 6)); wet = binary_opening(wet, np.ones((max(round(100 / cell), 1),) * 2)); g = label(wet)[0];                # leave out slack ponds and creeks narrower than 100 m, where the flow is only noise
    wet = g == np.bincount(g[wet]).argmax(); i0, i1 = np.where(wet.any(1))[0][[0, -1]]
    def ends(i, j, side):
        if side == '-x' and i == i0:
            return 'inlet'
        if side == '+x' and i == i1:
            return 'outlet'
        return 'weir' if side == '+y' and abs(s.y[j] + cell / 2) < 1 and 0 < s.x[i] < s.face else 'banks'
    bed = Path(folder) / 'bed.npy'; bed = np.minimum(np.load(bed), level - shallow) if bed.exists() else s.m.z; return case, s, f, r3.build(s.x, s.y, bed, level, wet, ends, n, .02)


def field(kind, name, dims, inside, parts):
    say = lambda v: v if isinstance(v, str) else 'nonuniform List<%s> ' % ('vector' if v.ndim == 2 else 'scalar') + r3.listing(v)
    return r3.header(kind, name, '0') + f'dimensions {dims};\ninternalField uniform {inside};\nboundaryField\n{{\n' + ''.join(f'{p} {{ ' + ' '.join(f'{k} {say(v)};' for k, v in d.items()) + ' }\n' for p, d in parts.items()) + '}\n'


def over_the_weir(m, s, f):
    """Water leaving through each face at the weir: nothing below the crests, then in line with the head."""
    part = slice(m.patches['weir'][0], sum(m.patches['weir'])); nz = len(m.edges) - 1; col = m.owner[part] // nz; tall = np.sort(m.points[m.faces[part]][:, :, 2], 1); lo, hi = tall[:, :2].mean(1), tall[:, 2:].mean(1)
    lid = np.full(len(m.where), -99.); np.maximum.at(lid, col, hi); pull = sum(np.clip(hi - np.maximum(lo, c), 0, None) * np.maximum(lid[col] - c, 0.) ** .5 for c in np.unique(s.m.crest)) * m.dx
    each = np.zeros(len(m.where)); np.add.at(each, col, pull); along = f['over'] / (f['x'][1] - f['x'][0]); want = np.interp(s.x[m.where[:, 0]], f['x'][along > 0], along[along > 0]) * m.dx
    leave = pull / np.maximum(each[col], 1e-9) * want[col]; return leave * float(f['over'].sum()) / leave.sum()


def write_case(folder, cell=25., n=20, steps=2500, cores=2, say=True):
    folder = Path(folder); case, s, f, m = mesh(folder, cell, n); c = folder / 'flow'; shutil.rmtree(c, ignore_errors=True); r3.write_mesh(m, c); centre, area = m.area(); part = lambda p: slice(m.patches[p][0], sum(m.patches[p])); total = float(f['flow'])
    if say:
        print(f'{len(m.where):,} columns, {m.cells:,} cells', flush=True)
    rough = np.array([ks_of(v) for v in s.m.rough[tuple(m.where.T)]]) / 30; col = m.owner[part('inlet')] // n; high = m.depth[col] * ((m.edges[1:] + m.edges[:-1]) / 2)[m.owner[part('inlet')] % n]; into = -area[part('inlet')][:, 0]
    shape = np.maximum(np.log((high + rough[col]) / rough[col]) / (np.log(m.depth[col] / rough[col]) - 1), .05) * m.depth[col] ** (2 / 3); shape *= total / (shape * into).sum(); star = r3.KAPPA * shape / np.log((high + rough[col]) / rough[col]); k = star ** 2 / .3 * np.maximum(1 - high / m.depth[col], .1); eps = star ** 3 / (r3.KAPPA * high)
    speed = np.zeros((m.patches['weir'][1], 3)); speed[:, 1] = over_the_weir(m, s, f) / area[part('weir')][:, 1]
    (c / '0').mkdir(exist_ok=True); (c / 'system').mkdir(exist_ok=True); h = r3.header; w = lambda name, text: (c / name).write_text(text); order = lambda d: {p: d[str(p)] for p in m.patches}; flat = {p: dict(type='zeroGradient') for p in ('weir', 'surface', 'outlet', 'inlet', 'bed', 'banks')}
    w('0/U', field('volVectorField', 'U', '[0 1 -1 0 0 0 0]', '(1 0 0)', order(dict(inlet=dict(type='fixedValue', value=np.c_[shape, np.zeros((len(shape), 2))]), outlet=dict(type='inletOutlet', inletValue='uniform (0 0 0)', value='uniform (1 0 0)'), weir=dict(type='fixedValue', value=speed), surface=dict(type='slip'), bed=dict(type='noSlip'), banks=dict(type='noSlip')))))
    w('0/p', field('volScalarField', 'p', '[0 2 -2 0 0 0 0]', '0', order({**flat, 'outlet': dict(type='fixedValue', value='uniform 0')})))
    for name, dims, v, wall in (('k', '[0 2 -2 0 0 0 0]', k, 'kqRWallFunction'), ('epsilon', '[0 2 -3 0 0 0 0]', eps, 'epsilonWallFunction')):
        first = f'uniform {np.median(v):.4g}'; w(f'0/{name}', field('volScalarField', name, dims, first.split()[1], order({**flat, 'inlet': dict(type='fixedValue', value=v), 'bed': dict(type=wall, value=first), 'banks': dict(type=wall, value=first)})))
    walls = {p: dict(type='nutkAtmRoughWallFunction', z0=rough[m.owner[part(p)] // n], value='uniform 0') for p in ('bed', 'banks')}; w('0/nut', field('volScalarField', 'nut', '[0 2 -1 0 0 0 0]', '0.1', order({**{p: dict(type='calculated', value='uniform 0') for p in flat}, **walls})))
    w('constant/transportProperties', h('dictionary', 'transportProperties') + 'transportModel Newtonian; nu 1e-6;\n'); w('constant/turbulenceProperties', h('dictionary', 'turbulenceProperties') + 'simulationType RAS;\nRAS { RASModel realizableKE; turbulence on; printCoeffs off; }\n')
    w('system/controlDict', h('dictionary', 'controlDict') + f'application simpleFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime {steps}; deltaT 1; writeControl timeStep; writeInterval {max(steps // 5, 1)}; purgeWrite 1; writeFormat ascii; writePrecision 9; timePrecision 8; runTimeModifiable true;\nlibs ("libatmosphericModels.so");\n')
    w('system/fvSchemes', h('dictionary', 'fvSchemes') + 'ddtSchemes { default steadyState; }\ngradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; }\ndivSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U); div(phi,k) bounded Gauss upwind; div(phi,epsilon) bounded Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }\nlaplacianSchemes { default Gauss linear limited 0.5; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default limited 0.5; }\nwallDist { method meshWave; }\n')
    w('system/fvSolution', h('dictionary', 'fvSolution') + 'solvers { p { solver PCG; preconditioner { preconditioner GAMG; smoother DICGaussSeidel; tolerance 1e-8; relTol 0.05; nVcycles 1; } tolerance 1e-9; relTol 0.03; maxIter 60; } "(U|k|epsilon)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.05; } }\nSIMPLE { consistent yes; nNonOrthogonalCorrectors 0; residualControl { p 1e-5; U 1e-6; "(k|epsilon)" 1e-6; } }\nrelaxationFactors { equations { U 0.85; k 0.7; epsilon 0.7; } }\n')
    w('system/decomposeParDict', h('dictionary', 'decomposeParDict') + f'numberOfSubdomains {cores}; method simple; simpleCoeffs {{ n ({cores} 1 1); delta 0.001; }}\n'); (folder / 'grid.json').write_text(json.dumps([cell, n])); return c


def start_from(folder, coarse):
    """Begin from the finished flow of a coarser run."""
    old, new = (mesh(p, *json.loads((Path(p) / 'grid.json').read_text())) for p in (coarse, folder)); a, b = old[3], new[3]; s, t = old[1], new[1]; x, y = t.x[b.where[:, 0]], t.y[b.where[:, 1]]; from scipy.spatial import cKDTree
    near = cKDTree(np.c_[s.x[a.where[:, 0]], s.y[a.where[:, 1]]]).query(np.c_[x, y])[1]; mid = [(q.edges[1:] + q.edges[:-1]) / 2 for q in (a, b)]; hi = np.clip(np.searchsorted(mid[0], mid[1]), 1, len(mid[0]) - 1); w = np.clip((mid[1] - mid[0][hi - 1]) / (mid[0][hi] - mid[0][hi - 1]), 0, 1)
    c = Path(coarse) / 'flow'; last = max((p for p in c.iterdir() if re.fullmatch(r'\d+', p.name) and p.name != '0'), key=lambda p: int(p.name))
    for name in ('U', 'p', 'k', 'epsilon'):
        v = r3.read_list(last / name); v = v.reshape(len(a.where), len(mid[0]), -1)[near]; v = v[:, hi - 1] * (1 - w)[None, :, None] + v[:, hi] * w[None, :, None]; v = v.reshape(b.cells, -1); v = v if v.shape[1] == 3 else v[:, 0]; f = Path(folder) / 'flow/0' / name; text = f.read_text(); i = text.index('internalField'); j = text.index('\n', i)
        f.write_text(text[:i] + 'internalField nonuniform List<%s> ' % ('vector' if v.ndim == 2 else 'scalar') + r3.listing(v) + ';' + text[j:])


def begin_with(c, fields):
    """Start a case from fields on a mesh of the same layout."""
    for name, v in fields.items():
        f = c / '0' / name; text = f.read_text(); i = text.index('internalField'); j = text.index('\n', i); f.write_text(text[:i] + 'internalField nonuniform List<%s> ' % ('vector' if v.ndim == 2 else 'scalar') + r3.listing(v) + ';' + text[j:])


def evolve(folder, days=29., step=1., daily=.41e6, steps=120, swirl=True, porosity=.4):
    """Let the bed change: steady flow, sand, new bed, and again. The folder must hold a finished flow.

    days: length of the opening at this day's flow (29 days pass the water of the whole 42-day opening). daily: sand the river brings
    each day, m3 with pores; pick-up is scaled once, on the first day, to give it. The bank can give back only the sand that landed on it.
    """
    folder = Path(folder); cell, n = json.loads((folder / 'grid.json').read_text()); case, s, f, m = mesh(folder, cell, n); first = m.bottom.copy(); z = s.m.z.copy(); at = tuple(m.where.T); held = np.zeros(len(m.where)); firm = first >= case['terrain']['sand_below_m']; scale, rows, total = None, [], dict(over=0., river=0., on=0.); keep = []
    for turn in range(int(round(days / step))):
        if turn:
            np.save(folder / 'bed.npy', z); g = np.load(folder / 'flow.npz'); fields = {k: g[k] for k in ('U', 'p', 'k', 'epsilon')}; c = write_case(folder, cell, n, steps, 2, say=False); begin_with(c, fields); solve(c, 'simpleFoam', 2); gather(folder)
        out, m, s, C, cut = sand(folder, quiet=True, swirl=swirl, stock=held > .05); per = 86400 * step / (1 - porosity); scale = scale or daily * step / (out['arrives'] * per); rise = -cut.sum(0) * scale * per; rise = np.where(firm, np.maximum(rise, -held), rise); rise = np.clip(rise, -1.5, 1.5)
        near = np.zeros(z.shape); near[at] = rise; ok = m.column >= 0; pad = lambda q: np.pad(q, 1); weight = sum(np.roll(pad(ok.astype(float)), k, a)[1:-1, 1:-1] for k in (1, -1) for a in (0, 1)); around = sum(np.roll(pad(near), k, a)[1:-1, 1:-1] for k in (1, -1) for a in (0, 1)); smooth = near + .1 * (around - weight * near); rise = smooth[at]      # evens out cell-to-cell noise, loses nothing
        z[at] += rise; held = np.where(firm, np.maximum(held + rise, 0.), 0.); big = scale * per; total['over'] += out['over'] * big; total['river'] += out['arrives'] * big; total['on'] += out['on'] * big; x, y = s.x[m.where[:, 0]], s.y[m.where[:, 1]]; slope = (x > 0) & (x < s.face + 200) & (y > -700); gain = (z[at] - np.load(folder / 'bed0.npy')[at] if (folder / 'bed0.npy').exists() else rise) * m.dx ** 2
        if not turn:
            np.save(folder / 'bed0.npy', z - np.where(ok, smooth, 0.)); gain = rise * m.dx ** 2
        rows.append(dict(day=(turn + 1) * step, over=total['over'], river=total['river'], share=out['sand_share'], richness=out['richness'], water_share=out['water_share'], slope=float(gain[slope & ~firm].sum()), bank=float(gain[firm & slope].sum()), below=float(gain[(x > 0)].sum()), slope_rise=float(gain[slope & ~firm].sum() / (slope & ~firm).sum() / m.dx ** 2), sizes=[q['richness'] for q in out['sizes']])); keep.append(z.astype(np.float32).copy()); q = rows[-1]
        print(f"Day {q['day']:.0f}: over the weir {q['over'] / 1e6:.2f} of {q['river'] / 1e6:.2f} million m3, today {q['share']:.0%} (richness {q['richness']:.2f}); slope up {q['slope_rise']:.1f} m, {q['slope'] / 1e6:.2f} million m3; on the bank {q['bank'] / 1e6:.2f}; river below {q['below'] / 1e6:.2f}", flush=True); (folder / 'evolve.json').write_text(json.dumps(dict(rows=rows, scale=scale, swirl=swirl), indent=1)); np.savez_compressed(folder / 'beds.npz', z=np.array(keep))


def solve(c, solver, cores):
    def do(*a, log):
        with open(c / log, 'w') as out:
            if subprocess.run(a, cwd=c, stdout=out, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL).returncode:
                raise RuntimeError(f'{a[0]} failed; see {c / log}')
    if cores < 2:
        return do(solver, log='log.' + solver)
    do('decomposePar', '-force', log='log.decompose'); do('mpirun', '-np', str(cores), solver, '-parallel', log='log.' + solver); do('reconstructPar', '-latestTime', log='log.reconstruct')


def gather(folder):
    """Read the finished flow and keep what the sand step and the pictures need."""
    folder = Path(folder); c = folder / 'flow'; last = max((p for p in c.iterdir() if re.fullmatch(r'\d+', p.name) and p.name != '0'), key=lambda p: int(p.name)); m = mesh(folder, *json.loads((folder / 'grid.json').read_text()))[3]; phi = np.zeros(len(m.faces)); phi[:len(m.neighbour)] = r3.read_list(last / 'phi')
    for name, (a, b) in m.patches.items():
        phi[a:a + b] = r3.read_list(last / 'phi', name)
    np.savez_compressed(folder / 'flow.npz', phi=phi, **{k: r3.read_list(last / k) for k in ('U', 'p', 'nut', 'k', 'epsilon')})


def drag(m, s, U):
    """Friction speed at the bed of each column, all of it and the part the grains feel; depth-mean speed; roughness length."""
    n = len(m.edges) - 1; u = U.reshape(-1, n, 3); z = m.depth * (m.edges[1] + m.edges[0]) / 2; manning = s.m.rough[tuple(m.where.T)]; z0 = ks_of_all(manning) / 30; star = r3.KAPPA * np.hypot(u[:, 0, 0], u[:, 0, 1]) / np.log((z + z0) / z0)
    mean = np.linalg.norm((u * np.diff(m.edges)[None, :, None]).sum(1)[:, :2], axis=1); grain = 18 * np.log10(12 * m.depth / (3 * max(s.m.sizes))); return star, star * np.minimum(m.depth ** (1 / 6) / manning / grain, 1.), mean, z0


ks_of_all = np.vectorize(ks_of)


def level_out(m, phi):
    """The same water between columns, but moving alike at every depth: a 2D model's view, with no swirl."""
    n = len(m.edges) - 1; ni = len(m.neighbour); out = phi.copy(); between = m.owner[:ni] // n != m.neighbour // n; side = np.nonzero(between)[0]; _, which = np.unique((m.owner[side] // n) * len(m.where) + m.neighbour[side] // n, return_inverse=True)
    share = np.diff(m.edges); out[side] = np.bincount(which, phi[side])[which] * share[m.owner[side] % n]
    for name in ('inlet', 'outlet'):
        a, b = m.patches[name]; f = slice(a, a + b); col = m.owner[f] // n; out[f] = np.bincount(col, phi[f], len(m.where))[col] * share[m.owner[f] % n]
    up = np.nonzero(~between)[0]; out[up] = 0.; net = np.bincount(m.owner, out, m.cells) - np.bincount(m.neighbour, out[:ni], m.cells); out[up] = -np.cumsum(net.reshape(-1, n), 1).ravel()[m.owner[up]]; return out


def sand(folder, loose_to=None, lift=1., quiet=False, trap=False, swirl=True, stock=None):
    """Carry each sand size through the finished flow. Returns what arrives and what crosses the weir, m3/s of solid.

    The bed below loose_to (NAVD88 m) has all the sand the water can lift. The bank above it is firm: sand that lands there moves on
    if the water can lift it, but no new sand is cut. trap=True makes sand that lands on the firm bank stay for good.
    swirl=False moves the water alike at every depth, to show what the third dimension does.
    """
    folder = Path(folder); cell, n = json.loads((folder / 'grid.json').read_text()); case, s, f, m = mesh(folder, cell, n); g = np.load(folder / 'flow.npz'); phi, nut = g['phi'] if swirl else level_out(m, g['phi']), g['nut'] * lift; star, grain, mean, z0 = drag(m, s, g['U']); loose_to = case['terrain']['sand_below_m'] if loose_to is None else loose_to
    h = m.depth; a = np.minimum(np.maximum(.01 * h, 30 * z0), .2 * h); part = lambda p: slice(m.patches[p][0], sum(m.patches[p])); own = m.owner[part('inlet')]; col, k = own // n, own % n; z = h[:, None] * (m.edges[1:] + m.edges[:-1])[None] / 2; loose = (m.bottom if not (folder / 'bed0.npy').exists() else np.load(folder / 'bed0.npy')[tuple(m.where.T)]) < loose_to; loose = loose if stock is None else loose | stock; bed = m.owner[part('bed')] // n; rows, C, down, cut = [], [], [], []
    fx = np.where(np.abs(m.area()[1][:len(m.neighbour), 0]) > 1)[0]; edge = np.argmin(abs(s.x + cell / 2 + 100.)); line = fx[m.where[m.owner[fx] // n, 0] == edge]          # river section just above the weir
    for d, share, ws in zip(s.m.sizes, s.m.share, map(settling, s.m.sizes)):
        P = np.minimum(ws / (r3.KAPPA * np.maximum(star, 1e-3)), 5.); profile = (share * r3.pickup(grain, d, h, ws, a))[:, None] * np.minimum(((h[:, None] - z) / z * (a / (h - a))[:, None]) ** P[:, None], 20.); hold = profile[:, 0]; open_ = np.ones(len(a), bool)
        for turn in range(12):                                                                                            # firm bed: find where more lands than the water can lift
            c = r3.carry(m, phi, nut, ws, (hold * ws * np.where(loose, 1., 0. if trap or not turn else 1.) * open_)[bed], open_[bed].astype(float), profile[col, k]); full = loose | (c[::n] > hold); same = turn and int((full != open_).sum()) < 1 + len(a) // 5000
            if same or trap:
                break
            open_ = full
        come = float((phi[line] * np.where(phi[line] > 0, c[m.owner[line]], c[m.neighbour[line]])).sum()); over = r3.through(m, 'weir', phi, c)
        rows.append(dict(size_mm=d * 1000, arrives=come, over=float(over.sum()), on=float(r3.through(m, 'outlet', phi, c).sum()), into_reach=float((-phi[part('inlet')] * profile[col, k]).sum()))); C.append(c); cut.append(ws * (hold * np.where(trap & ~loose, 0., 1.) - c[::n]) * open_)
    water = dict(arrives=float(phi[line].sum()), over=float(phi[part('weir')].sum())); rich = lambda q: (q['over'] / water['over']) / (q['arrives'] / water['arrives']); all_ = {k: sum(q[k] for q in rows) for k in ('arrives', 'over', 'on')}
    out = dict(loose_to=loose_to, water=water, water_share=water['over'] / water['arrives'], sizes=[dict(q, richness=rich(q)) for q in rows], richness=rich(all_), sand_share=all_['over'] / all_['arrives'], river_mg_l=all_['arrives'] / water['arrives'] * 2.65e6, weir_mg_l=all_['over'] / water['over'] * 2.65e6, **all_)
    if not quiet:
        print(f"Sand loose below {loose_to:g} m{', firm bank keeps what lands' if trap else ''}{'' if swirl else ', no swirl'}: river {out['river_mg_l']:.0f} mg/L, over the weir {out['weir_mg_l']:.0f} mg/L. {out['sand_share']:.0%} of the sand in {out['water_share']:.0%} of the water. Richness {out['richness']:.2f}; by size " + ', '.join(f"{q['size_mm']:.3f} mm {q['richness']:.2f}" for q in out['sizes']), flush=True)
    return out, m, s, np.array(C), np.array(cut)


def draw(folder, figure, at=1200.):
    """Map of the depth and the currents, a slice from the river to the weir, and what each kind of bank gives."""
    folder = Path(folder); out, m, s, C, _ = sand(folder, quiet=True); n = len(m.edges) - 1; g = np.load(folder / 'flow.npz'); U = g['U'].reshape(-1, n, 3); km = 1000.; i, j = m.where.T; full = lambda v: np.where(m.column >= 0, v[m.column], np.nan); sums = json.loads((folder / 'sand.json').read_text())
    grid = figure.subplot_mosaic([['map', 'bars'], ['cut', 'cut']], width_ratios=[1.7, 1], height_ratios=[1.35, 1]); ax = grid['map']; ax.set_facecolor('#e9e4da'); c = ax.pcolormesh(s.x / km, s.y / km, full(m.depth).T, cmap='Blues', vmin=0, vmax=45, shading='nearest', rasterized=True); figure.colorbar(c, ax=ax, label='depth, m', shrink=.8)
    gap = max(int(round(200 / m.dx)), 1); pick = (i % gap == 0) & (j % gap == 0) & (s.x[i] > -3500); 
    for v, colour, name in ((U[:, -2], '#1b3a57', 'near the surface'), (U[:, 1], '#d9691e', 'near the bed')):
        d = np.hypot(v[pick, 0], v[pick, 1]); ax.quiver(s.x[i[pick]] / km, s.y[j[pick]] / km, v[pick, 0] / d, v[pick, 1] / d, color=colour, scale=32, width=.0028, label=name)
    ax.plot([0, s.face / km], [0, 0], color='#c0392b', lw=2); ax.text(s.face / 2 / km, .32, 'weir', color='#c0392b', ha='center'); ax.axvline(at / km, color='k', lw=.7, ls=':', ymax=.6); ax.set(title='River depth and direction of flow', xlabel='km along the weir', ylabel='km from the weir', aspect='equal', xlim=(-3.2, 4.4), ylim=(-1.9, 1.9)); ax.legend(loc='lower left', fontsize=8)
    ax = grid['bars']; names = [('firm', 'Firm bank'), ('flat', 'Swirl removed'), ('built', 'Bed built up\nover the opening'), ('loose', 'Bank made of\nloose sand')]; names = [q for q in names if q[0] in sums]; vals = [sums[k]['richness'] for k, _ in names]; ax.barh([b for _, b in names], vals, color=['#1f6fb2', '#9fb8cc', '#5b8fbf', '#d9691e'][:len(names)], height=.6); ax.invert_yaxis(); [ax.text(v + .06, k, f'{v:.1f}', va='center') for k, v in enumerate(vals)]
    ax.axvspan(1.9, 2.9, color='#7a9a4a', alpha=.3, lw=0); ax.text(2.4, .5, 'measured\n2011', ha='center', va='center', color='#40561f', fontsize=9); ax.axvline(1, color='#666', lw=.8, ls=':'); ax.set(title='Sand in the water over the weir\ncompared with the river average', xlabel='times the river average', xlim=(0, max(max(vals) + .6, 3.1))); [ax.spines[e].set_visible(False) for e in ('top', 'right')]
    ax = grid['cut']; q = np.nonzero(i == np.argmin(abs(s.x - at)))[0]; q = q[np.argsort(j[q])]; e = m.edges; Y = np.repeat(s.y[j[q]][:, None], n, 1); Z = m.bottom[q][:, None] + m.depth[q][:, None] * (e[1:] + e[:-1]) / 2; total = C.sum(0).reshape(-1, n)[q] / (out['river_mg_l'] / 2.65e6)
    from matplotlib.colors import LogNorm
    p = ax.contourf(Y, Z, np.clip(total, .021, 9.9), levels=np.geomspace(.02, 10, 13), norm=LogNorm(.02, 10), cmap='YlOrBr'); figure.colorbar(p, ax=ax, label='sand, times the river average', ticks=[.03, .1, .3, 1, 3, 10], format='%g'); k = slice(1, n, 3); step = max(int(round(50 / m.dx)), 1); ax.quiver(Y[::step, k], Z[::step, k], U[q][::step, k, 1], U[q][::step, k, 2], scale=45, width=.0013, color='#1b3a57')
    ax.fill_between(s.y[j[q]], m.bottom[q], m.bottom.min() - 5, color='#b9a27c'); ax.plot([-1, -1], [s.m.z[np.argmin(abs(s.x - at)), np.argmin(abs(s.y + 20))], s.m.crest.min()], color='#c0392b', lw=5, solid_capstyle='butt'); ax.set(title=f'Slice at {at / km:.1f} km, looking downriver, firm bank. Arrows show flow across the river', xlabel='m from the weir', ylabel='height, m NAVD88', xlim=(-1150, 15), ylim=(m.bottom[q].min() - 2, 9))


def bed_frame(folder, figure, day=-1):
    """The changing bed on one day: map, slice up to the weir, and sand so far."""
    from matplotlib.colors import TwoSlopeNorm
    folder = Path(folder); case, s, f, m = mesh(folder, *json.loads((folder / 'grid.json').read_text())); beds = np.load(folder / 'beds.npz')['z']; first = np.load(folder / 'bed0.npy'); rows = json.loads((folder / 'evolve.json').read_text())['rows']; z = beds[day]; km = 1000.; figure.clear(); on = m.column >= 0; level = f['level']; t = [q['day'] for q in rows]
    grid = figure.subplot_mosaic([['map', 'sum'], ['cut', 'cut']], width_ratios=[1.9, 1], height_ratios=[1.2, 1]); ax = grid['map']; ax.set_facecolor('#e9e4da'); c = ax.pcolormesh(s.x / km, s.y / km, np.where(on, z - first, np.nan).T, cmap='BrBG_r', norm=TwoSlopeNorm(0, -6, 6), shading='nearest', rasterized=True); figure.colorbar(c, ax=ax, label='m', shrink=.8); ax.plot([0, s.face / km], [0, 0], color='#c0392b', lw=2.5); ax.text(s.face / 2 / km, .1, 'weir', color='#c0392b', ha='center'); ax.axvline(1.2, color='k', lw=.7, ls=':', ymax=.75)
    ax.set(title='Change in the bed since the opening', xlabel='km along the weir', ylabel='km from the weir', aspect='equal', xlim=(-1.6, 4.4), ylim=(-1.6, .4)); ax = grid['sum']; ax.plot(t, [q['over'] / 1e6 for q in rows], color='#d9691e'); ax.plot(t[day], rows[day]['over'] / 1e6, 'o', color='#d9691e'); ax.axhline(4.9, color='#55702f', ls='--', lw=1); ax.text(t[-1], 4.75, 'measured in the floodway', color='#40561f', ha='right', va='top', fontsize=9); ax.set(title='Sand over the weir, million m³', xlabel='days at peak-day flow', ylim=(0, 5.4)); [ax.spines[e].set_visible(False) for e in ('top', 'right')]
    ax = grid['cut']; i = int(np.argmin(abs(s.x - 1200))); q = np.nonzero(on[i])[0]; y = s.y[q]; ax.fill_between(y, z[i, q], first[i, q], where=z[i, q] >= first[i, q], color='#d9a441', label='sand that has settled'); ax.fill_between(y, first[i, q], -40, color='#b9a27c', label='ground before'); k = m.column[i, q]; ax.plot(y, (m.bottom + m.depth)[k], color='#1f6fb2', lw=1.2); ax.plot([-3, -3], [first[i, q[-1]], float(s.m.crest.min())], color='#c0392b', lw=5, solid_capstyle='butt')
    ax.set(title='Slice at 1.2 km, looking downriver', xlabel='m from the weir', ylabel='height, m NAVD88', xlim=(-1150, 15), ylim=(-32, 9)); ax.legend(loc='upper left', bbox_to_anchor=(.2, .75), frameon=False); figure.suptitle(f'Day {t[day]:.0f} of 29 at peak-day flow (as much water as the whole 42-day opening)')


def movie(folder, output, fps=4):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    f = Figure(figsize=(11, 7.2), dpi=100, layout='constrained'); canvas = FigureCanvasAgg(f); part = Path(output).with_suffix('.part.mp4'); n = len(np.load(Path(folder) / 'beds.npz')['z'])
    pipe = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgba', '-s', '1100x720', '-r', str(fps), '-i', '-', '-c:v', 'libx264', '-crf', '20', '-pix_fmt', 'yuv420p', '-r', '30', str(part)], stdin=subprocess.PIPE)
    for k in list(range(n)) + [n - 1] * 8:
        bed_frame(folder, f, k); canvas.draw(); pipe.stdin.write(bytes(canvas.buffer_rgba()))
    pipe.stdin.close()
    if pipe.wait():
        raise RuntimeError('ffmpeg could not write the movie')
    part.replace(output); print(f'Saved {output}')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sub = p.add_subparsers(dest='action', required=True)
    q = sub.add_parser('surface'); q.add_argument('case'); q.add_argument('folder'); q.add_argument('--day', type=float, default=10.5); q.add_argument('--cell', type=float, default=50.); q.add_argument('--hours', type=float, default=5.)
    q = sub.add_parser('sand'); q.add_argument('folder'); q = sub.add_parser('evolve'); q.add_argument('folder'); q.add_argument('--days', type=float, default=29.); q.add_argument('--step', type=float, default=1.); q.add_argument('--no-swirl', action='store_true'); q = sub.add_parser('movie'); q.add_argument('folder'); q.add_argument('output'); q = sub.add_parser('draw'); q.add_argument('folder'); q.add_argument('figure'); q = sub.add_parser('flow'); q.add_argument('folder'); q.add_argument('--cell', type=float, default=25.); q.add_argument('--layers', type=int, default=20); q.add_argument('--steps', type=int, default=2500); q.add_argument('--cores', type=int, default=2); q.add_argument('--start', help='folder of a coarser run to begin from'); a = p.parse_args()
    if a.action == 'surface':
        return surface(a.case, a.folder, a.day, a.cell, a.hours)
    if a.action == 'sand':
        kinds = dict(firm={}, flat=dict(swirl=False), lift=dict(lift=1.5), loose=dict(loose_to=9.), trap=dict(trap=True)); got = {k: sand(a.folder, **v)[0] for k, v in kinds.items()}; return (Path(a.folder) / 'sand.json').write_text(json.dumps(got, indent=1))
    if a.action == 'evolve':
        return evolve(a.folder, a.days, a.step, swirl=not a.no_swirl)
    if a.action == 'movie':
        return movie(a.folder, a.output)
    if a.action == 'draw':
        from matplotlib.figure import Figure
        f = Figure(figsize=(11, 8), layout='constrained'); draw(a.folder, f); return f.savefig(a.figure, dpi=130)
    c = write_case(a.folder, a.cell, a.layers, a.steps, a.cores)
    if a.start:
        start_from(a.folder, a.start)
    solve(c, 'simpleFoam', a.cores); gather(a.folder)


if __name__ == '__main__':
    main()
