# SPDX-License-Identifier: GPL-3.0-or-later
"""A synthetic steep step-pool creek on bedrock, run with SPH water, a thin gravel layer and loose cobbles.

    python creek_sph.py run CASE FOLDER [--size 0.1] [--flow 2.5] [--threads N]
    python creek_sph.py terrain CASE FIGURE            what the creek looks like, without running it
    python creek_sph.py draw FOLDER FIGURE             depth, speed, gravel and cobbles after a run
    python creek_sph.py movie FOLDER OUTPUT.mp4        three-dimensional view

x runs downstream from 0, y across, z up; metres, seconds, m3/s. See docs/creek-sph.md for checks and limits.
"""
import argparse
import hashlib
import heapq
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'applications' / 'sph' / 'creekSph.c'
DEFAULT = dict(
    name='Step-pool creek', kind='steps', seed=7, size=.1, flow=2.5,
    channel=dict(length=42., across=12., slope=.08, step_length=6.8, uneven=.2, pool=.45, width=5.4, bend=.9, notch=.22, rough=1.),
    boulders=dict(per_step=6, step_size=[.55, 1.1], scattered=95, size=[.35, 1.1], blocks=4, block_size=[1.7, 2.8]),
    gravel=dict(thickness=.09, most=.3, d50=.032, critical=.05, feed=0.),
    cobbles=dict(number=2200, size=[.09, .26], middle=.13, drag=1., lift=.3, grip=1.2),
    water=dict(rock_roughness=.03, gravel_roughness=.08),
    time=dict(settle=8., loose=4., run=40., film=0., frame=1.))


def merge(a, b):
    out = dict(a)
    for k, v in b.items():
        if k not in a:
            raise ValueError(f'Unknown setting: {k}')
        out[k] = merge(a[k], v) if isinstance(a[k], dict) else v
    return out


def load(case):
    c = merge(DEFAULT, json.loads(Path(case).read_text()) if isinstance(case, (str, Path)) else case); k = c['channel']
    if not 0 < c['flow'] <= 20:
        raise ValueError('The flow must be between 0 and 20 m3/s')
    if not .03 <= c['size'] <= .25:
        raise ValueError('The particle size must be between 0.03 and 0.25 m')
    if not .0 <= k['slope'] <= .3 or k['step_length'] < 2:
        raise ValueError('The slope must be between 0.005 and 0.3, with steps at least 2 m apart')
    if k['across'] < k['width'] + 4 or k['length'] < 2 * k['step_length'] + 6:
        raise ValueError('The model must be at least 4 m wider than the channel, and hold at least two steps')
    return c


def program():
    """Build the solver once per version and computer."""
    text = SOURCE.read_bytes(); tag = hashlib.sha1(text + os.uname().nodename.encode()).hexdigest()[:12]; exe = Path(tempfile.gettempdir()) / f'creekSph-{tag}'
    if not exe.exists():
        if not shutil.which('gcc'):
            raise RuntimeError('The creek model needs gcc')
        part = exe.with_suffix(f'.{os.getpid()}'); subprocess.run(['gcc', '-O3', '-march=native', '-ffast-math', '-mrecip', '-fopenmp', '-o', str(part), str(SOURCE), '-lm'], check=True); part.rename(exe)
    return exe


# ---- the creek ----
def smooth(rng, shape, scale, e):
    """Random bumps about `scale` metres across, with a spread of 1."""
    from scipy.ndimage import gaussian_filter
    a = gaussian_filter(rng.standard_normal(shape), scale / e / 2, mode='reflect'); return (a - a.mean()) / a.std()


def blocky(rng, X, Y, scale):
    """Jointed rock: tilted flat facets about `scale` metres across."""
    from scipy.spatial import cKDTree
    n = int(X.max() * Y.max() / scale ** 2 * 1.3) + 4; p = rng.uniform([0, 0], [X.max(), Y.max()], (n, 2)); _, i = cKDTree(p * [1, .8]).query(np.c_[X.ravel(), Y.ravel() * .8]); tilt = rng.normal(0, .13, (n, 2)); up = rng.normal(0, .05, n)
    return (up[i] + ((np.c_[X.ravel(), Y.ravel()] - p[i]) * tilt[i]).sum(1)).reshape(X.shape)


def crests(c):
    """Where the steps are and how high: uneven spacing, each dropping in proportion to the distance to the next."""
    k = c['channel']; rng = np.random.default_rng(c['seed']); x = [5.5]
    while x[-1] + k['step_length'] * .8 < k['length'] - 1.5:
        x.append(x[-1] + k['step_length'] * (1 + k['uneven'] * rng.uniform(-1, 1)))
    if k['length'] - x[-1] < 1.:
        x.pop()
    x = np.array(x); return x, -k['slope'] * (x - x[0])


def fill(z, e):
    """Level that water stands at if every hollow is full to its lip and drains off the downstream end."""
    nx, ny = z.shape; w = np.full(z.shape, np.inf); heap = []
    for j in range(ny):
        w[-1, j] = z[-1, j]; heap.append((z[-1, j], nx - 1, j))
    heapq.heapify(heap)
    while heap:
        q, i, j = heapq.heappop(heap)
        if q > w[i, j]:
            continue
        for a, b in ((i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)):
            if 0 <= a < nx and 0 <= b < ny:
                v = max(q, z[a, b])
                if v < w[a, b]:
                    w[a, b] = v; heapq.heappush(heap, (v, a, b))
    return w


def terrain(c, e=.05):
    """Bedrock with boulders, gravel thickness, starting water level and cobbles, on an `e` metre map."""
    from scipy.ndimage import gaussian_filter, zoom
    k, B, V, Q = c['channel'], c['boulders'], c['gravel'], c['cobbles']; nx, ny = round(k['length'] / e), round(k['across'] / e); x = (np.arange(nx) + .5) * e; y = (np.arange(ny) + .5) * e; X, Y = np.meshgrid(x, y, indexing='ij'); rng = np.random.default_rng(c['seed'] + 1)
    if c['kind'] == 'plane':                                                                             # a plain sloping flume, for checks
        z = -k['slope'] * X + 3 * np.clip((abs(Y - k['across'] / 2) - k['width'] / 2) / .1, 0, 1); return dict(x=x, y=y, rock=z, gravel=np.zeros_like(z), level=np.where(abs(Y - k['across'] / 2) < k['width'] / 2, z + .3, -99.), cobbles=np.zeros((0, 4)), middle=np.full(nx, k['across'] / 2), crest=(np.array([]), np.array([])), slot=slot(c, k['across'] / 2, 0.))
    xc, zc = crests(c); ends = np.r_[xc, xc[-1] + k['step_length']]; high = np.r_[zc, zc[-1] - k['slope'] * k['step_length']]; bed = np.zeros(nx); floor = zc[0] - .75; half = np.zeros(nx)
    for i, a in enumerate(x):
        q = np.searchsorted(xc, a) - 1
        if q < 0:                                                                                      # the pool the water comes in through
            s = np.clip((a - 3.2) / (xc[0] - 3.2), 0, 1); bed[i] = floor + (zc[0] - floor) * s * s * (3 - 2 * s); half[i] = 1.12 - .2 * s; continue
        L = ends[q + 1] - xc[q]; s = (a - xc[q]) / L; low = high[q + 1] - k['pool']; face = min(.9 / L, .2); drop = np.clip(s / face, 0, 1); rise = np.clip((s - .5) / .5, 0, 1); bed[i] = high[q] + (low - high[q]) * drop ** 1.3 + (high[q + 1] - low) * rise * rise * (3 - 2 * rise) * (s > .5); half[i] = .86 + .28 * np.sin(np.pi * np.clip(s, 0, 1)) ** .8
    half = gaussian_filter(half, .3 / e) * k['width'] / 2; mid = k['across'] / 2 + k['bend'] * np.sin(2 * np.pi * x / 23 + 1.1) + .35 * k['bend'] * np.sin(2 * np.pi * x / 9.5); mid[x < 3] = mid[np.searchsorted(x, 3)]; mid = gaussian_filter(mid, .8 / e)
    off = Y - mid[:, None]; a = abs(off) / half[:, None]; z = bed[:, None] + .12 * np.minimum(a, 1) ** 2 + np.where(a > 1, (a - 1) * half[:, None] * np.where(off > 0, .62, .8), 0)          # one bank a smoother slab, the other steeper
    calm = np.clip((x - 1.5) / 2, 0, 1)[:, None]; r = k['rough']; z += calm * r * (.07 * smooth(rng, z.shape, 1.6, e) + .035 * smooth(rng, z.shape, .5, e) + .012 * smooth(rng, z.shape, .15, e) + .8 * gaussian_filter(blocky(rng, X, Y, 1.1), 1))
    for q, a in enumerate(xc):                                                                         # a low place in each step where most water goes
        z -= k['notch'] * np.exp(-((X - a) / .9) ** 2 - ((off - rng.uniform(-.28, .28) * k['width']) / .75) ** 2)
    stones = []

    def boulder(bx, by, size, sink, square=2., top=None):
        i, j = min(int(bx / e), nx - 1), int(np.clip(by / e, 0, ny - 1)); A, C, H = size / 2 * rng.uniform(1, 1.35), size / 2 * rng.uniform(.8, 1), size / 2 * rng.uniform(.65, .95); t = rng.uniform(0, np.pi); u = (X - bx) * np.cos(t) + (Y - by) * np.sin(t); v = -(X - bx) * np.sin(t) + (Y - by) * np.cos(t); d = (abs(u) / A) ** square + (abs(v) / C) ** square; base = z[i, j] - sink * H if top is None else top - H
        np.maximum(z, np.where(d < 1, base + H * np.maximum(1 - d, 0) ** (1 / square), -99), out=z); stones.append((bx, by, size))
    for q, a in enumerate(xc):
        for w in np.linspace(-1, 1, B['per_step']) + rng.uniform(-.1, .1, B['per_step']):
            size = rng.uniform(*B['step_size']); boulder(a + rng.uniform(-.45, .35), np.interp(a, x, mid) + w * k['width'] / 2 * .95, size, 0, top=zc[q] + rng.uniform(.1, .6) * (.5 + .7 * abs(w)), square=rng.uniform(2, 3))
    for _ in range(B['scattered']):
        a = rng.uniform(3.5, k['length'] - .5); w = rng.normal(0, 1.) ; w = np.sign(w) * (.12 + abs(w) * .7); boulder(a, np.interp(a, x, mid) + w * k['width'] / 2, B['size'][0] * (B['size'][1] / B['size'][0]) ** rng.uniform(0, 1), rng.uniform(0, .45), square=rng.uniform(2, 2.8))
    for q in range(B['blocks']):
        a = xc[0] + (q + .55) * (k['length'] - xc[0] - 2) / B['blocks']; size = rng.uniform(*B['block_size']); side = -1 if q % 2 else 1; boulder(a, np.interp(a, x, mid) + side * (k['width'] / 2 + size * .28), size, .3, square=3.2)
    z = np.maximum(z, -k['slope'] * X - 3); edge = np.minimum(np.minimum(Y, k['across'] - Y), 1.) ; z = np.maximum(z, np.where(edge < .15, bed[:, None] + 1.6, -99))
    # gravel lies in the hollows: thick at the tails and sides of pools, none on steps, chutes and boulders
    wide = gaussian_filter(z, .55 / e); s = np.zeros(nx)
    for q in range(len(xc)):
        L = ends[q + 1] - xc[q]; w = (x - xc[q]) / L; s += np.where((w >= 0) & (w < 1), np.exp(-((w - .68) / .2) ** 2) + .35 * np.exp(-((w - .35) / .15) ** 2), 0)
    s += .5 * (x > 2) * (x < 4.5); a = abs(off) / half[:, None]; thick = V['thickness'] * s[:, None] * (.55 + .9 * np.clip(a, 0, 1)) * np.clip((1.45 - a) / .35, 0, 1) * (1 + .5 * smooth(rng, z.shape, .9, e)); gravel = np.clip((wide - z) * .8 * np.clip(s, 0, 1)[:, None] * (a < 1.3) + thick - .35 * V['thickness'], 0, V['most']); gravel = gaussian_filter(gravel, 1) * (z < wide + .12); gravel[gravel < .004] = 0
    if V['thickness'] <= 0:
        gravel[:] = 0
    ground = z + gravel; coarse = ground[::2, ::2]; pond = fill(coarse, 2 * e); level = np.kron(np.where(pond > coarse + .05, pond, -99.), np.ones((2, 2)))[:nx, :ny]; level = np.where(level > ground + .03, level, -99.)
    # start near running level: the pools raised by the head that carries the flow over a step, and spread to what that floods
    from scipy.ndimage import distance_transform_edt
    away, near = distance_transform_edt(level < -90, return_indices=True); head = 1.7 * ((c['flow'] / (.85 * k['width'])) ** 2 / 9.81) ** (1 / 3); raised = level[near[0], near[1]] + head; level = np.where((away * e < 1.6) & (raised > ground + .04) & (raised < bed[:, None] + 1.7), raised, -99.)
    # cobbles: mostly on the gravel
    stone = []; want = Q['number']; cell = {}; tries = 0; chance = np.clip(gravel / .06, 0, 1) + .06 * (a < 1.2); cg = np.gradient(gaussian_filter(ground, 1), e)
    while len(stone) < want and tries < want * 60:
        tries += 1; px, py = rng.uniform(2.5, k['length'] - .6), rng.uniform(.4, k['across'] - .4); i, j = int(px / e), int(py / e)
        if rng.uniform() > chance[i, j] or np.hypot(cg[0][i, j], cg[1][i, j]) > .55:
            continue
        d = float(np.clip(Q['middle'] * np.exp(rng.normal(0, .33)), *Q['size'])); key = int(px / .3), int(py / .3)
        if any((px - q[0]) ** 2 + (py - q[1]) ** 2 < (.5 * (d + q[3])) ** 2 for m in range(-1, 2) for n in range(-1, 2) for q in cell.get((key[0] + m, key[1] + n), ())):
            continue
        n = np.array([-cg[0][i, j], -cg[1][i, j], 1.]); lift = d / 2 * np.linalg.norm(n) * .98; stone.append((px, py, ground[i, j] + lift, d)); cell.setdefault(key, []).append(stone[-1])
    return dict(x=x, y=y, rock=z, gravel=gravel, level=level, cobbles=np.array(stone).reshape(-1, 4), middle=mid, half=half, crest=(xc, zc), bed=bed, boulders=np.array(stones), slot=slot(c, mid[0], floor + .12))


def slot(c, y, z):
    """The opening the water comes in through, a whole number of particles each way."""
    r = c['size']; w = c['channel']['width'] * (.74 if c['kind'] == 'steps' else 1); t = .6 if c['kind'] == 'steps' else .3; n, m = round(w / r), round(t / r); lo = round((y - w / 2) / r) * r; zl = np.ceil(z / r) * r; return [lo, lo + n * r, zl, zl + m * r]


def coarse_grain(c, t):
    """Size that 84% of the surface is finer than, counted on a grid: boulders, cobbles, gravel; bare rock is left out."""
    k = c['channel']; rng = np.random.default_rng(3); x = rng.uniform(4, k['length'] - 1, 20000); y = np.interp(x, t['x'], t['middle']) + rng.uniform(-1, 1, 20000) * k['width'] / 2; size = np.full(20000, np.nan); e = t['x'][1] - t['x'][0]; size[t['gravel'][(x / e).astype(int), np.clip((y / e).astype(int), 0, len(t['y']) - 1)] > .01] = c['gravel']['d50']
    for group in (t['cobbles'][:, [0, 1, 3]], t['boulders']):
        for px, py, d in group:
            size[(x - px) ** 2 + (y - py) ** 2 < (d / 2) ** 2] = d
    return float(np.nanpercentile(size, 84))


# ---- running ----
def sound(c):
    """Speed of sound in the water: six or seven times the fastest fall, which keeps its volume within about 2%."""
    k = c['channel']; return max(28., 6.5 * (2 * 9.81 * (k['slope'] * k['step_length'] + k['pool'] + .6)) ** .5) if c['kind'] == 'steps' else 28.


def write(c, folder, t=None):
    from scipy.ndimage import map_coordinates
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True); t = t or terrain(c); r = c['size']; e = r / 2; k = c['channel']; g = t['x'][1] - t['x'][0]; nx, ny = round(k['length'] / e), round(k['across'] / e); P = np.meshgrid(((np.arange(nx) + .5) * e) / g - .5, ((np.arange(ny) + .5) * e) / g - .5, indexing='ij')
    pick = lambda a, o=1: map_coordinates(a, P, order=o, mode='nearest').astype('f4')
    with open(folder / 'terrain.bin', 'wb') as f:
        np.array([nx, ny], 'i4').tofile(f); np.array([e], 'f4').tofile(f); pick(t['rock']).tofile(f); pick(t['gravel']).tofile(f); pick(t['level'], 0).tofile(f)
    with open(folder / 'cobbles.bin', 'wb') as f:
        np.array([len(t['cobbles'])], 'i4').tofile(f); t['cobbles'].astype('f4').tofile(f)
    m, s, q, w = c['time'], t['slot'], c['cobbles'], c['water']; end = m['settle'] + m['run']
    text = dict(dp=r, lx=k['length'], ly=k['across'], c0=sound(c), end=end, frame=m['frame'], film0=end - m['film'], film1=end if m['film'] else 0, film=1 / 30, mean0=end - min(m['run'] - m['loose'], 15), bed0=m['settle'], base=m['settle'] + m['loose'], q=c['flow'], slot_y0=s[0], slot_y1=s[1], slot_z0=s[2], slot_z1=s[3], ks_rock=w['rock_roughness'], ks_gravel=w['gravel_roughness'], d50=c['gravel']['d50'], crit=c['gravel']['critical'], feed=c['gravel']['feed'], cd=q['drag'], cl=q['lift'], grip=q['grip'], room=max(60, 25 * c['flow']))
    (folder / 'settings.txt').write_text(''.join(f'{a} {float(b):.8g}\n' for a, b in text.items())); (folder / 'case.json').write_text(json.dumps(c, indent=1)); np.savez_compressed(folder / 'terrain.npz', x=t['x'], y=t['y'], rock=t['rock'], gravel=t['gravel'], level=t['level'], cobbles=t['cobbles'], middle=t['middle'], xc=t['crest'][0], zc=t['crest'][1], d84=coarse_grain(c, t) if len(t.get('boulders', ())) else np.nan); return t


def run(case, folder, size=None, flow=None, threads=None, quiet=False):
    c = load(case); c = load(dict(c, **{a: b for a, b in (('size', size), ('flow', flow)) if b})); folder = Path(folder); write(c, folder)
    if threads:
        (folder / 'settings.txt').open('a').write(f'threads {threads}\n')
    subprocess.run([str(program()), *(str(folder / q) for q in ('settings.txt', 'terrain.bin', 'cobbles.bin', 'run'))], check=True, stdout=subprocess.DEVNULL if quiet else None); return summary(folder)


# ---- reading ----
def frames(folder, want=None):
    """Yield t, water x y z speed, cobble centres, gravel thickness. `want(t)` skips frames cheaply."""
    with open(Path(folder) / 'run.frames', 'rb') as f:
        nx, ny, m = np.fromfile(f, 'i4', 3); f.seek(4 * int(m), 1); size = f.seek(0, 1)
        while True:
            t = np.fromfile(f, 'f4', 1)
            if not len(t):
                return
            n, m = map(int, np.fromfile(f, 'i4', 2)); rest = 8 * n + 12 * m + 2 * int(nx) * int(ny)
            if want and not want(float(t[0])):
                f.seek(rest, 1); continue
            w = np.fromfile(f, 'i2', 4 * n); s = np.fromfile(f, 'f4', 3 * m); g = np.fromfile(f, 'i2', int(nx) * int(ny))
            if len(g) < int(nx) * int(ny):
                return
            w = w.reshape(-1, 4) / np.array([500, 500, 500, 1000.]); yield float(t[0]), w, s.reshape(-1, 3), g.reshape(nx, ny) / 20000


def result(folder):
    """Averages over the last 15 s on particle-size cells: depth, u, v, speed, push on gravel; and gravel left and carried on the fine map."""
    folder = Path(folder); c = json.loads((folder / 'case.json').read_text())
    with open(folder / 'run.end', 'rb') as f:
        bx, by = map(int, np.fromfile(f, 'i4', 2)); a = np.fromfile(f, 'f4', 5 * bx * by).reshape(5, bx, by); e = c['size'] / 2; nx, ny = round(c['channel']['length'] / e), round(c['channel']['across'] / e); g = np.fromfile(f, 'f4', 2 * nx * ny).reshape(2, nx, ny)
    r = c['size']; return dict(case=c, x=(np.arange(bx) + .5) * r, y=(np.arange(by) + .5) * r, depth=a[0], u=a[1], v=a[2], speed=a[3], tau=a[4], gravel=g[0], carried=g[1], fx=(np.arange(nx) + .5) * e, fy=(np.arange(ny) + .5) * e, log=np.loadtxt(folder / 'run.log', ndmin=2))


def summary(folder):
    folder = Path(folder); d = result(folder); c = d['case']; r = c['size']; t = np.load(folder / 'terrain.npz'); log = d['log']; late = log[log[:, 0] > log[-1, 0] - min(c['time']['run'] - c['time']['loose'], 15)]; k = (d['x'] > 6) & (d['x'] < c['channel']['length'] - 1.5); wet = d['depth'] > .03
    area = float((d['depth'] * r)[k].sum(1).mean()); passing = float(late[:, 1:3].mean()); speed = passing / area; width = float((wet * r)[k].sum(1).mean()); q = passing / width; out = dict(flow_in=float(late[:, 1].mean()), flow_out=float(late[:, 2].mean()), speed=speed, width=width, depth=area / width, d84=float(t['d84']), gravel_start=float(log[0, 6]), gravel_end=float(log[-1, 6]), gravel_gone=float(log[-1, 9]), cobbles=int(len(t['cobbles'])), cobbles_moved=int(log[-1, 8]), fastest=float(d['speed'][k][wet[k]].max()), deepest=float(d['depth'][k].max()))
    if out['d84'] == out['d84']:
        D = out['d84']; out['field_speed'] = float(.92 * (q / (9.81 * D ** 3) ** .5) ** .66 * (9.81 * D) ** .5)
    (folder / 'results.json').write_text(json.dumps(out, indent=1)); return out


def backdrop(a, t, ground):
    """Shaded rock under a map."""
    from matplotlib.colors import LightSource
    a.imshow(LightSource(315, 45).shade((ground - np.interp(t['x'], [t['x'][0], t['x'][-1]], [ground[0].min(), ground[-1].min()])[:, None]).T, __import__('matplotlib').colormaps['Greys_r'], vert_exag=1.2, dx=t['x'][1], dy=t['x'][1], blend_mode='soft', vmin=-3, vmax=5), extent=(0, t['x'][-1], 0, t['y'][-1]), origin='lower', interpolation='bilinear'); a.set(xlim=(0, t['x'][-1]), ylim=(0, t['y'][-1]), aspect='equal', ylabel='m'); a.spines[['top', 'right']].set_visible(False)


def draw(folder, figure):
    """Depth, speed, gravel and cobbles, and the long profile, averaged over the last part of the run."""
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
    folder = Path(folder); d = result(folder); t = dict(np.load(folder / 'terrain.npz')); c = d['case']; ground = t['rock'] + t['gravel']; wet = np.where(d['depth'] > .04, 1, np.nan); ax = figure.subplots(4, 1, height_ratios=[1, 1, 1, .8]); box = (0, d['x'][-1], 0, d['y'][-1]); blue = LinearSegmentedColormap.from_list('blue', ['#cfe5fa', '#5aa4e6', '#1d5fae', '#0b2a55'])
    for a, q, name, top in ((ax[0], d['depth'], 'Water depth', 1.2), (ax[1], d['speed'], 'Water speed, averaged over the depth', 3.)):
        backdrop(a, t, ground); m = a.imshow((q * wet).T, extent=box, origin='lower', cmap=blue, vmin=0, vmax=top, alpha=.92, interpolation='bilinear'); figure.colorbar(m, ax=a, pad=.01, label='m' if a is ax[0] else 'm/s', extend='max'); a.set_title(name, loc='left')
    a = ax[2]; backdrop(a, t, ground); base = c['time']['settle'] + c['time']['loose']; got = [(s, g) for T, _, s, g in frames(folder, lambda T: T >= base - .02 and abs(T - round(T)) < .017)]; path = np.array([q[0] for q in got]); change = (d['gravel'] - got[0][1]) * 100; m = a.imshow(np.where(abs(change) > .15, change, np.nan).T, extent=box, origin='lower', cmap='BrBG_r', norm=TwoSlopeNorm(0, -6, 6), interpolation='nearest'); figure.colorbar(m, ax=a, pad=.01, label='cm', extend='both'); a.set_title('Gravel: green is lost, brown is gained. Lines show cobbles that moved', loc='left')
    far = np.hypot(*(path[-1] - path[0])[:, :2].T); lost = path[-1][:, 2] < -90
    for k in np.flatnonzero((far > .15) | lost):
        q = path[:, k][path[:, k, 2] > -90]; a.plot(q[:, 0], q[:, 1], color='#d1495b', lw=1.2); a.plot(*q[-1:, :2].T, 'o', ms=2.5, color='#d1495b')
    a = ax[3]; r = c['size']; j = np.clip((np.interp(d['x'], t['x'], t['middle']) / r).astype(int), 0, len(d['y']) - 1); i = np.arange(len(d['x'])); near = [np.clip(j + q, 0, len(d['y']) - 1) for q in range(-3, 4)]; bed = np.interp(d['x'], t['x'], ground[np.arange(len(t['x'])), (t['middle'] / (t['x'][1] - t['x'][0])).astype(int)]); depth = np.mean([d['depth'][i, q] for q in near], 0)
    a.fill_between(d['x'], bed, bed + depth, color='#5aa4e6', lw=0, label='water'); a.fill_between(d['x'], bed, bed.min() - .5, color='#8d8882', lw=0, label='rock and gravel'); a.set(xlim=(0, d['x'][-1]), ylim=(bed.min() - .5, (bed + depth).max() + .3), xlabel='m downstream', ylabel='m'); a.set_title('Down the middle (stretched upright)', loc='left'); a.spines[['top', 'right']].set_visible(False); a.legend(frameon=False, loc='upper right', ncol=2); figure.suptitle(c['name'])


def picture(case, figure):
    c = load(case); t = terrain(c); a = figure.subplots(); g = t['rock'] + t['gravel']; backdrop(a, t, g); a.imshow(np.where(t['level'] > g, 1., np.nan).T, extent=(0, t['x'][-1], 0, t['y'][-1]), origin='lower', cmap='Blues', vmin=0, vmax=2, alpha=.4); s = t['cobbles']; a.scatter(s[:, 0], s[:, 1], s=(s[:, 3] * 30) ** 2 / 3, c='#b8763e', ec='#4a2c12', lw=.3); a.set(xlabel='m downstream', title=c['name'])


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sub = p.add_subparsers(dest='action', required=True)
    q = sub.add_parser('run'); q.add_argument('case'); q.add_argument('folder'); q.add_argument('--size', type=float); q.add_argument('--flow', type=float); q.add_argument('--threads', type=int)
    for name in ('terrain', 'draw', 'movie'):
        q = sub.add_parser(name); q.add_argument('source'); q.add_argument('output')
    a = p.parse_args()
    if a.action == 'run':
        print(json.dumps(run(a.case, a.folder, a.size, a.flow, a.threads), indent=1))
    elif a.action == 'movie':
        import creek_movie
        print('Saved', creek_movie.film(a.source, a.output))
    else:
        from matplotlib.figure import Figure
        f = Figure(figsize=(13, 15.5) if a.action == 'draw' else (14, 5), layout='constrained'); (draw if a.action == 'draw' else picture)(a.source, f); f.savefig(a.output, dpi=120)
