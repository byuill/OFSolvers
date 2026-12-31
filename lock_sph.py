#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Shoaling and scour from working lock gates, by SPH (moving water particles). No vessel, salt or banks.

    python lock_sph.py run CASE FOLDER [--size 0.3333]     one lockage, or a chain of them if the case has "stages"
    python lock_sph.py run CASE FOLDER --resume            carry on with a chain that was stopped
    python lock_sph.py quick CASE                          seconds, not minutes: shoaling from the waits alone, for several waits
    python lock_sph.py draw FOLDER FIGURE
    python lock_sph.py movie FOLDER OUTPUT.mp4
    python lock_sph.py compare FOLDER OPENFOAM_FOLDER FIGURE   the first filling beside an OpenFOAM run of the same lock

x runs along the lock from its centre, z is height above still water, and half the lock is solved because the leaves mirror each other.
The solver is applications/sph/lockSph.c; it is compiled the first time (needs gcc).
"""
import argparse
import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'applications/sph/lockSph.c'
KINDS = {'sector': 0, 'lift': 1}
LOCK = dict(length=40., width=10., floor=-4., top=1.5, wall=1., approach=24., canal=20., levels=[0., 0., .5])
CYCLE = dict(start=4., open=45., stand=5., close=20., wait=600.)
SEDIMENT = dict(mud=[.2, .2], sand=[0., 0.], mud_settling=5e-4, sand_size=1.5e-4, apron=5., loose=2., soft=.05, mud_share=.7, mud_density=500., sand_density=1600., settle_below=.1, fresh_moves=.15, native_moves=.6, fresh_rate=5e-4, native_rate=1e-4, grain_roughness=.001, chamber=None)
NEEDS = dict(lock=LOCK, cycle=CYCLE, sediment=SEDIMENT)


def load(path):
    case = json.loads(Path(path).read_text()) if not isinstance(path, dict) else dict(path); out = {}
    for part, defaults in NEEDS.items():
        given = case.get(part, {}); odd = set(given) - set(defaults)
        if odd:
            raise ValueError(f'Unknown {part} setting: {", ".join(sorted(odd))}')
        out[part] = {**defaults, **given}
    odd = set(case) - set(NEEDS) - {'name', 'gate', 'stages', 'lockages_per_day', 'about', 'size'}
    if odd:
        raise ValueError('Unknown setting: ' + ', '.join(sorted(odd)))
    out.update(name=case.get('name', 'lock'), gate=case.get('gate', 'sector'), stages=case.get('stages', [1]), size=case.get('size', 1 / 3), lockages_per_day=case.get('lockages_per_day', 15))
    if out['gate'] not in KINDS:
        raise ValueError('gate must be one of ' + ', '.join(KINDS))
    return out


def settling_of(d):
    """Ferguson and Church (2004), quartz in water."""
    return 1.65 * 9.81 * d * d / (18e-6 + (.75 * .4 * 1.65 * 9.81 * d ** 3) ** .5)


def program():
    """Compile the solver once for this machine and source."""
    tag = hashlib.sha1(SOURCE.read_bytes() + os.uname().nodename.encode()).hexdigest()[:12]; exe = Path(tempfile.gettempdir()) / f'lockSph-{os.getuid()}-{tag}'
    if not exe.exists():
        part = exe.with_suffix(f'.{os.getpid()}'); subprocess.run([os.environ.get('CC', 'gcc'), '-O3', '-march=native', '-ffast-math', '-mrecip', '-fopenmp', '-o', str(part), str(SOURCE), '-lm'], check=True); part.replace(exe)
    return exe


class Grid:
    """Map cells and wet area. Every length is rounded to whole particles."""
    def __init__(self, case, size):
        k = case['lock']; self.dx = self.size = size; snap = lambda v: round(v / size) * size; self.half, self.chalf, self.gate, self.wall = snap(k['canal'] / 2), snap(k['width'] / 2), snap(k['length'] / 2), max(snap(k['wall']), size); self.xl = self.gate + self.wall; self.end = self.xl + max(snap(k['approach']), 10 * size)
        if self.chalf < 4 * size:
            raise ValueError(f'The chamber is only {2 * self.chalf / size:.0f} particles wide; use particles of {self.chalf / 5:.2g} m or less')
        if self.half < self.chalf:
            raise ValueError('The canal must be at least as wide as the chamber')
        if min(k['levels']) - k['floor'] < 4 * size:
            raise ValueError('The water must be at least four particles deep')
        if k['top'] <= max(k['levels']):
            raise ValueError('Walls and gates must stand above the water')
        self.nx, self.ny = round(2 * self.end / size), round(self.half / size); self.x = -self.end + (np.arange(self.nx) + .5) * size; self.y = (np.arange(self.ny) + .5) * size; X, Y = np.meshgrid(self.x, self.y, indexing='ij'); self.wet = Y < np.where(abs(X) < self.xl, self.chalf, self.half); self.X, self.Y = X, Y


def first_bed(case, g):
    """Hard floor, nothing fresh on it, and loose ground outside the aprons."""
    k, s = case['lock'], case['sediment']; loose = np.abs(g.X) > g.xl + s['apron']; base = np.where(loose, k['floor'] - s['loose'], k['floor']); total = s['loose'] / (s['mud_share'] / s['mud_density'] + (1 - s['mud_share']) / s['sand_density']); native = np.where(loose, total, 0.)[..., None] * np.array([s['mud_share'], 1 - s['mud_share']]); fresh = np.zeros(g.X.shape + (2,)); fresh[..., 0] = s['soft'] * s['mud_density']; return base, fresh, native


def height(case, bed):
    s = case['sediment']; return bed[0] + ((bed[1] + bed[2]) / np.array([s['mud_density'], s['sand_density']])).sum(-1)


def write_bed(path, bed):
    with open(path, 'wb') as f:
        for a in bed:
            np.asarray(a, float).tofile(f)


def read_bed(path, g):
    a = np.fromfile(path); n = g.nx * g.ny; return a[:n].reshape(g.nx, g.ny), a[n:3 * n].reshape(g.nx, g.ny, 2), a[3 * n:].reshape(g.nx, g.ny, 2)


def timetable(case):
    """Gate moves for one lockage: fill from ahead, stand, wait, shut, empty astern, stand, wait, shut.
    The particles sit out a wait, and the shutting after it: the solver's wait model covers both (seconds, and how many of them the gate takes to shut)."""
    c = case['cycle']; shut = .5 if c['wait'] else c['close']; a = c['start']; b = a + c['open']; d = b + c['stand']; e = d + .1 + shut; f = e + c['open']; h = f + c['stand']; end = h + .1 + shut
    return dict(ahead=[(0, 0), (a, 0), (b, 1), (d + .1, 1), (e, 0)], astern=[(0, 0), (e, 0), (f, 1), (h + .1, 1), (end, 0)], hold=[(q, c['wait'] + c['close'], c['close']) for q in (d, h)] if c['wait'] else [], end=end)


def wait(case, depth, chamber, canal, seconds, tail=0., swirl=0.):
    """One wait with a gate open, by the solver's wait model: mud left in the chamber, kg/m3, and settled on its floor, kg/m2."""
    k, s = case['lock'], case['sediment']; a = k['length'], k['approach'] + k['wall'], k['width'] / 2, k['canal'] / 2, depth, chamber, canal, s['mud_settling'], s['settle_below'], swirl, seconds, tail
    return tuple(map(float, subprocess.run([str(program()), 'wait', *map(repr, map(float, a))], check=True, capture_output=True, text=True).stdout.split()))


def routine(case):
    """Mud in the chamber's water, kg/m3, when one lockage has followed another for long enough that each starts as the last one did."""
    k, c, (low, high) = case['lock'], case['cycle'], case['sediment']['mud']; deep = max(k['levels']) - k['floor']; shallow = min(k['levels']) - k['floor']; mud = low
    for _ in range(60):
        was = mud; mud = (mud * shallow + high * (deep - shallow)) / deep
        for depth, canal in ((deep, high), (shallow, low)):
            mud = wait(case, depth, mud, canal, c['wait'] + c['close'], c['close'])[0] if c['wait'] else mud
        if abs(mud - was) < 1e-4 * max(low, high, 1e-9):
            break
    return mud



def shoaling(case):
    """Mud left on the chamber floor by one lockage in routine use, mm, without the particles: settling alone, and with muddy water creeping through the open gate. Jets are left out."""
    k, c, s = case['lock'], case['cycle'], case['sediment']; low, high = s['mud']; deep = max(k['levels']) - k['floor']; shallow = min(k['levels']) - k['floor']; seconds = c['wait'] + c['close']; mud = low
    for _ in range(300):
        fell = 0.; mud = (mud * shallow + high * (deep - shallow)) / deep
        for depth in (deep, shallow):
            share = min(s['mud_settling'] * seconds / depth, 1.); fell += share * mud * depth; mud *= 1 - share
    alone = fell; mud = routine(case); fell = 0.; mud = (mud * shallow + high * (deep - shallow)) / deep
    for depth, canal in ((deep, high), (shallow, low)):
        mud, down = wait(case, depth, mud, canal, seconds, c['close']); fell += down
    return alone / s['mud_density'] * 1000, fell / s['mud_density'] * 1000


def quick(path, minutes=(2, 5, 10, 20, 30, 60)):
    """Print the shoaling estimate for this lock with shorter and longer waits."""
    case = load(path); print('Mud left in the chamber by one lockage, from the waits alone (no jets), in mm\nWait at each level   Settling only   With muddy water creeping in')
    for m in minutes:
        a, b = shoaling(dict(case, cycle=dict(case['cycle'], wait=60. * m))); print(f'{m:4d} minutes         {a:8.3f}        {b:8.3f}', flush=True)


def sound(case):
    """Speed of sound used in the water: eight times the fastest flow, which keeps its volume within about 2%."""
    v = case['lock']['levels']; return max(28., 8 * (2 * 9.81 * max(max(v) - min(v), .1)) ** .5)


def effort(case, g):
    """Particles, steps and rough hours for one lockage on this computer."""
    k = case['lock']; x = g.X[g.wet]; deep = np.where(x < g.gate, min(k['levels']), max(k['levels'])) - k['floor']; grains = float(deep.sum() / g.dx); steps = timetable(case)['end'] * (sound(case) + 2.5) / (1.3 * g.dx); return dict(particles=grains, steps=steps, hours=grains * steps / (6.5e5 * (os.cpu_count() or 1)) / 3600)


def settings(case, g, end=None, frame=1., chamber=None):
    """What the solver reads. `chamber` is the mud and sand in the chamber's water at the start, kg/m3."""
    k, s, t = case['lock'], case['sediment'], timetable(case); inside = chamber or (s['mud'][0], s['sand'][0]); flat = lambda q: ' '.join(f'{a:g}' for p in q for a in p);
    rows = dict(dp=repr(g.dx), xa=repr(-g.end), xb=repr(g.end), half=g.half, chalf=g.chalf, xl=g.xl, floor=k['floor'], top=k['top'], c0=sound(case), cfl=1, end=end or t['end'], frame=frame, ks=s['grain_roughness'], d50=s['sand_size'], tau_dep=s['settle_below'], tau_fresh=s['fresh_moves'], tau_native=s['native_moves'], m_fresh=s['fresh_rate'], m_native=s['native_rate'], dens_mud=s['mud_density'], dens_sand=s['sand_density'],
                level=' '.join(map(str, k['levels'])), conc=f"{s['mud'][0]} {s['sand'][0]} {inside[0]} {inside[1]} {s['mud'][1]} {s['sand'][1]}", ws=f"{s['mud_settling']} {settling_of(s['sand_size'])}", gate0=f"{-g.gate} {KINDS[case['gate']]}", gate1=f"{g.gate} {KINDS[case['gate']]}", opening0=flat(t['astern']), opening1=flat(t['ahead']), hold=flat(t['hold']))
    return ''.join(f'{a} {b}\n' for a, b in rows.items())


def step_on(case, before, after, times, most=.25, g=None):
    """Bed after `times` more lockages like the last one. Stops short where a spot would run out of ground, or change by more than `most` m. The last 5 m of canal follow the bed next to them, since the moving end wall sweeps up mud there."""
    change = [(a - b) * times for a, b in zip(after[1:], before[1:])]; rim = round(5 / g.dx) if g else 0
    for c in change if rim else ():
        c[:rim], c[-rim:] = c[rim], c[-rim - 1]
    dens = np.array([case['sediment']['mud_density'], case['sediment']['sand_density']]); worst = float(np.percentile(np.abs(sum(c / dens for c in change).sum(-1)), 99.8)); used = times * min(1., most / max(worst, 1e-9)); fresh, native = (after[k + 1] + change[k] * used / times for k in (0, 1)); short = np.minimum(fresh, 0); return (after[0], np.maximum(fresh, 0), np.maximum(native + short, 0)), used


def run(path, folder, size=None, frame=1., threads=0, resume=False):
    case = load(path); size = size or case['size']; g = Grid(case, size); folder = Path(folder); folder.mkdir(parents=True, exist_ok=True); (folder / 'case.json').write_text(json.dumps(dict(case, size=g.dx), indent=1)); exe = program(); bed = first_bed(case, g); done, rows = 0., []; mud = case['sediment']['chamber']; inside = routine(case) if mud is None else mud, 0.
    for k, times in enumerate(case['stages']):
        (folder / 'settings.txt').write_text(settings(case, g, frame=frame, chamber=inside) + (f'threads {threads}\n' if threads else ''))
        if not (resume and (folder / f'stage{k}.npz').exists() and np.allclose(np.fromfile(folder / f'stage{k}.start'), np.concatenate([np.ravel(b) for b in bed]))):
            write_bed(folder / f'stage{k}.start', bed); subprocess.run([str(exe), str(folder / 'settings.txt'), str(folder / f'stage{k}.start'), str(folder / f'stage{k}')], check=True)
        after = read_bed(folder / f'stage{k}.bed', g); one = height(case, after) - height(case, bed); new, used = step_on(case, bed, after, times - 1, g=g) if times > 1 else (after, 0.); done += 1 + used; bed = new; np.savez_compressed(folder / f'stage{k}.npz', one=one, total=height(case, bed) - height(case, first_bed(case, g)), fresh=bed[1]); rows.append(dict(summary(case, g, one), stage=k + 1, lockages=done, **balance(folder / f'stage{k}.log'))); (folder / 'results.json').write_text(json.dumps(rows, indent=1)); r = rows[-1]; inside = r['chamber_mud'][1], r['chamber_sand']
        print(f"After {done:.0f} lockages: this one left {r['chamber_mm']:.3f} mm in the chamber and took up to {max(r['deepest_mm'], 0):.2f} mm from the bed outside", flush=True)
    return rows


def summary(case, g, dz):
    """Bed change of one lockage, whole lock (both halves), volumes in m3 and depths in mm."""
    cell = 2 * g.dx ** 2; inside = g.wet & (abs(g.X) < g.gate - 1); near = g.wet & (abs(g.X) >= g.xl) & (abs(g.X) < g.end - 5); vol = lambda q, sign: float(np.clip(sign * dz[q], 0, None).sum() * cell); ahead, astern = near & (g.X > 0), near & (g.X < 0)
    return dict(chamber_mm=float(dz[inside].mean() * 1000), chamber_m3=float(dz[inside].sum() * cell), scour_ahead_m3=vol(ahead, -1), scour_astern_m3=vol(astern, -1), shoal_ahead_m3=vol(ahead, 1), shoal_astern_m3=vol(astern, 1), deepest_mm=float(-dz[near].min() * 1000), highest_mm=float(dz[near].max() * 1000), deepest_x=float(g.X[near][dz[near].argmin()]))


def balance(log):
    d = np.loadtxt(log); mud = d[:, 8] - d[:, 10] + d[:, 12]; sand = d[:, 9] - d[:, 11] + d[:, 13]; moved = max(d[-1, 10] + d[-1, 12], 1e-9); return dict(peak_flow=float(np.abs(d[:, 6:8]).max()), fastest=float(d[8:, 14].max()), chamber_mud=[float(d[0, 15]), float(d[-1, 15])], chamber_sand=float(d[-1, 16]), mud_error=float((mud[-1] - mud[0]) / moved), sand_error_kg=float(sand[-1] - sand[0]))


def frames(folder, stage=0):
    """Yield every saved moment: time, gates (astern, ahead), map layers [x, y, 8] and water near the centreline [n, 5]."""
    with open(Path(folder) / f'stage{stage}.frames', 'rb') as f:
        nx, ny, _, _ = np.fromfile(f, 'i4', 4)
        while True:
            head = np.fromfile(f, 'f4', 8)
            if len(head) < 8:
                return
            layers = np.fromfile(f, 'f4', nx * ny * 8).reshape(nx, ny, 8); k = int(head[3]); yield float(head[0]), head[1:3].copy(), layers, np.fromfile(f, 'f4', k * 5).reshape(k, 5)


def mirror(a):
    return np.concatenate([a[:, ::-1], a], 1)


def _walls(ax, case, g, gates=None, plan=True):
    from matplotlib.patches import Rectangle
    k = case['lock']; grey, red = '#8d8a83', '#c0392b'
    if plan:
        for sign in (1, -1):
            ax.add_patch(Rectangle((-g.xl, g.chalf if sign > 0 else -g.half), 2 * g.xl, g.half - g.chalf, color=grey, lw=0))
        for x, o in zip((-g.gate, g.gate), gates if gates is not None else (0, 0)):
            for sign in (1, -1):
                far = o * g.chalf if case['gate'] == 'sector' else 0.
                if far < g.chalf - .01:
                    ax.plot([x, x], [sign * far, sign * g.chalf], color=red, lw=4, solid_capstyle='butt')
    else:
        for x, o in zip((-g.gate, g.gate), gates if gates is not None else (0, 0)):
            if o < .02 or case['gate'] != 'sector':
                rise = o * (k['top'] - k['floor']) if case['gate'] == 'lift' else 0; ax.plot([x, x], [k['floor'] + rise, k['top'] + rise], color=red, lw=5, solid_capstyle='butt')


def marks(lim):
    big = 10. ** np.floor(np.log10(lim)); return [-big, -big / 10, 0, big / 10, big]


def sketch(case, g, figure):
    """The lock from above and along the middle, and when the gates move."""
    from matplotlib.patches import Rectangle
    k, t, s = case['lock'], timetable(case), case['sediment']; plan, cut, when = figure.subplots(3, 1, height_ratios=[1.3, 1, .9]); blue, firm = '#a9cbe6', '#cbb68f'
    plan.add_patch(Rectangle((-g.end, -g.half), 2 * g.end, 2 * g.half, color=blue, lw=0)); far = g.xl + s['apron']
    for x in (-g.xl - s['apron'], g.xl):
        plan.add_patch(Rectangle((x, -g.half), s['apron'], 2 * g.half, facecolor='none', edgecolor='#777', hatch='..', lw=0))
    _walls(plan, case, g); plan.set(xlim=(-g.end, g.end), ylim=(-g.half, g.half), aspect='equal', ylabel='m', title='From above. Dots mark the hard floor outside the lock'); low, high = min(k['levels']), max(k['levels'])
    cut.fill_between([-g.end, g.gate], k['floor'], low, color=blue, lw=0); cut.fill_between([g.gate, g.end], k['floor'], high, color=blue, lw=0); cut.fill_between([-g.end, g.end], k['floor'] - max(s['loose'], .5), k['floor'], color=firm, lw=0); cut.fill_between([-far, far], k['floor'] - max(s['loose'], .5), k['floor'], color='#8d8a83', lw=0); _walls(cut, case, g, plan=False); cut.set(xlim=(-g.end, g.end), xlabel='m along the lock', ylabel='height, m', title='Along the middle at the start (stretched upright)')
    for name, rows, c in (('higher gate', t['ahead'], '#5b8f6a'), ('lower gate', t['astern'], '#1f5fa8')):
        when.plot([a for a, _ in rows] + [t['end']], [100 * b for _, b in rows] + [100 * rows[-1][1]], color=c, label=name)
    [when.axvline(a, color='#d9691e', ls=':', lw=1.2) for a, *_ in t['hold']]; when.set(xlabel='seconds of moving water; dotted lines are the waits', ylabel='open, %', title='Gate timetable', ylim=(-4, 108)); when.legend(frameon=False, fontsize=8, loc='upper center', ncol=2)


def words(folder, stage=None):
    """The result in a few plain sentences."""
    folder = Path(folder); case = json.loads((folder / 'case.json').read_text()); rows = json.loads((folder / 'results.json').read_text()); k = len(rows) - 1 if stage is None else stage; r = rows[k]; g = Grid(case, case['size']); d = np.load(folder / f'stage{k}.npz'); inner = g.wet & (abs(g.X) < g.gate - 1); near = g.wet & (abs(g.X) < g.end - 5); one, total = d['one'] * 1000, d['total'] * 100; clear = 2 * g.dx ** 2 * float((one[near] < -.01).sum()); days = r['lockages'] / case['lockages_per_day']
    text = f"One lockage: the chamber gains {r['chamber_mm']:.2f} mm on average. The jets wear {clear:.0f} m² of bed, up to {max(-one[near].min(), 0):.2f} mm. Peak flow {r['peak_flow']:.0f} m³/s."
    if r['lockages'] > 1.5:
        text += f" After {r['lockages']:,.0f} lockages ({days:.0f} days): the chamber is {total[inner].mean():.1f} cm shallower on average and {total[inner].max():.0f} cm at most; the deepest scour is {max(-total[near].min(), 0):.0f} cm."
    return text + f" Mud not accounted for: {abs(r['mud_error']):.1%} of what moved."


def draw(folder, figure, stage=None):
    """Bed change of the latest lockage, of all of them if there were more, and what the water did."""
    from matplotlib.colors import SymLogNorm
    folder = Path(folder); case = json.loads((folder / 'case.json').read_text()); g = Grid(case, case['size']); rows = json.loads((folder / 'results.json').read_text()); stage = len(rows) - 1 if stage is None else stage; d = np.load(folder / f'stage{stage}.npz'); log = np.loadtxt(folder / f'stage{stage}.log'); y = np.r_[-g.y[::-1], g.y]
    maps = [('One lockage' if rows[stage]['lockages'] < 1.5 else 'Latest single lockage', d['one'] * 1000, 'mm')] + ([(f'After {rows[stage]["lockages"]:.0f} lockages', d['total'] * 100, 'cm')] if rows[stage]['lockages'] > 1.5 else [])
    ax = figure.subplots(len(maps) + 2, 1, height_ratios=[1.6] * len(maps) + [1, 1])
    for a, (name, z, unit) in zip(ax, maps):
        z = np.where(g.wet, z, np.nan); lim = max(float(np.nanpercentile(abs(z), 99.5)), 1e-3); m = a.pcolormesh(g.x, y, mirror(z).T, cmap='BrBG_r', norm=SymLogNorm(lim / 30, vmin=-lim, vmax=lim, base=10), shading='nearest', rasterized=True); figure.colorbar(m, ax=a, label=unit, pad=.01, format='%.3g', ticks=marks(lim)); _walls(a, case, g); a.set(aspect='equal', title=f'{name}: brown is shoaling, green is scour', ylabel='m', xlim=(5 - g.end, g.end - 5))
    ax[len(maps) - 1].set_xlabel('m along the lock'); t = log[:, 0]
    for a, title, unit, lines in ((ax[-2], 'Water level', 'm', ((3, 'canal astern'), (4, 'chamber'), (5, 'canal ahead'))), (ax[-1], 'Flow through each gate', 'm³/s', ((6, 'gate astern'), (7, 'gate ahead')))):
        for (k, name), c in zip(lines, ('#00b894', '#257de0', '#f47230') if len(lines) > 2 else ('#00b894', '#f47230')):
            a.plot(t, log[:, k] if len(lines) > 2 else np.convolve(log[:, k], np.ones(5) / 5, 'same'), label=name, color=c, lw=2)
        a.set_title(title, loc='left', fontsize=None if figure.get_figwidth() > 8 else 10); a.set_ylabel(unit); a.legend(frameon=False, ncol=3, loc='lower right', bbox_to_anchor=(1, .98), borderaxespad=0, **({} if figure.get_figwidth() > 8 else dict(fontsize=8, handlelength=1, columnspacing=.8, handletextpad=.4))); a.spines[['top', 'right']].set_visible(False); a.grid(axis='y', color='#e4e4e4', lw=.8); a.set_axisbelow(True)
    ax[-1].set_xlabel('seconds, waits left out'); figure.suptitle(case['name'])


def compare(folder, other, figure, times=(12, 18, 24)):
    """The filling of this lock beside an OpenFOAM run of the same one (vessel_case.py, tutorials/vesselWake/lock-sph-check.json)."""
    import pyvista as pv
    folder, passage = Path(folder), Path(other) / 'passage'; log = np.loadtxt(folder / 'stage0.log'); of = np.loadtxt(next(passage.glob('postProcessing/lock/*/lock.dat')), ndmin=2); (passage / 'a.foam').touch()
    r = pv.OpenFOAMReader(str(passage / 'a.foam')); r.cell_to_point_creation = False; end = of[-1, 0]; ax = figure.subplots(2, 3); log = log[log[:, 0] <= end]; blue, orange = '#257de0', '#f47230'; x = np.arange(-19., 20., 2.); out = []; moments = [(t, w) for t, _, _, w in frames(folder) if t <= end]
    near = lambda px, up, u, v: np.array([np.average(u[k], weights=v[k]) if (k := (abs(px - a) < 1) & up).any() else np.nan for a in x])
    curves = ((ax[0, 0], 'Chamber level', 'm', log[:, 4], of[:, 9]), (ax[0, 1], 'Flow through the gate', 'm³/s', np.convolve(log[:, 7], np.ones(3) / 3, 'same'), -2 * of[:, 8]), (ax[0, 2], 'Gate opening', 'share of the width', log[:, 2], of[:, 5]))
    for a, title, unit, mine, theirs in curves:
        a.plot(of[:, 0], theirs, color=orange, lw=2, label='OpenFOAM'); a.plot(log[:, 0], mine, color=blue, lw=2, label='SPH'); a.set(title=title, ylabel=unit, xlabel='seconds')
    for a, t in zip(ax[1], times):
        when = min(r.time_values, key=lambda q: abs(q - t)); r.set_active_time_value(when); m = r.read()['internalMesh']; c = m.cell_centers().points; wet = m.cell_data['alpha.water'] > .5; theirs = near(c[:, 0], wet & (abs(c[:, 1]) < 1) & (c[:, 2] < c[:, 2].min() + 1), -m.cell_data['U'][:, 0], m.compute_cell_sizes()['Volume'])
        w = min(moments, key=lambda q: abs(q[0] - t))[1]; mine = near(w[:, 0], w[:, 1] < w[:, 1].min() + 1, -w[:, 2], np.ones(len(w))); out.append((t, mine, theirs))
        a.plot(x, theirs, color=orange, lw=2, label='OpenFOAM'); a.plot(x, mine, color=blue, lw=2, label='SPH'); a.set(title=f'Speed in the lowest metre at {t} s', ylabel='m/s', xlabel='m along the chamber (gate at 20)', ylim=(-.3, 3.6))
    for a in ax.flat:
        a.spines[['top', 'right']].set_visible(False); a.grid(axis='y', color='#e4e4e4', lw=.8); a.set_axisbelow(True)
    ax[0, 0].legend(frameon=False); return x, out


def movie(folder, output, stage=0, fps=12, until=None):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    folder = Path(folder); case = json.loads((folder / 'case.json').read_text()); g = Grid(case, case['size']); y = np.r_[-g.y[::-1], g.y]; k = case['lock']; t = timetable(case); hold = [a for a, *_ in t['hold']]; f = Figure(figsize=(12.8, 7.2), dpi=100, layout='constrained'); canvas = FigureCanvasAgg(f); part = Path(output).with_suffix('.part.mp4'); ax = f.subplots(3, 1, height_ratios=[1.3, 1, 1.3]); bars = False; first = None; peak = max(float(np.hypot(l[..., 2], l[..., 3]).max()) for _, _, l, _ in frames(folder, stage)); ends = np.load(folder / f'stage{stage}.npz')['one'] * 1000; lim = max(float(np.percentile(abs(ends[g.wet]), 99.5)), 1e-3)
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize, SymLogNorm
    top = max(case['sediment']['mud']) * 1.5 + 1e-6; norms = Normalize(0, .8 * peak), Normalize(0, top), SymLogNorm(lim / 30, vmin=-lim, vmax=lim, base=10); maps = 'viridis', 'YlOrBr', 'BrBG_r'
    pipe = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgba', '-s', '1280x720', '-r', str(fps), '-i', '-', '-c:v', 'libx264', '-crf', '20', '-pix_fmt', 'yuv420p', '-r', '24', str(part)], stdin=subprocess.PIPE)
    for a, n, c, label in zip(ax, norms, maps, ('m/s', 'kg/m³', 'mm')):
        f.colorbar(ScalarMappable(n, c), ax=a, label=label, pad=.01, format='%.2g', ticks=marks(lim) if n is norms[2] else None)
    for now, gates, layers, water in frames(folder, stage):
        first = layers[..., 0] if first is None else first
        if until and now > until:
            break
        for a in ax:
            a.clear()
        dry = layers[..., 7] < .5; speed = np.where(dry, np.nan, np.hypot(layers[..., 2], layers[..., 3])); ax[0].pcolormesh(g.x, y, mirror(speed).T, cmap=maps[0], norm=norms[0], shading='nearest'); q = max(round(1 / g.dx), 1); s = np.s_[q // 2::q, q // 2::q]; u, v = np.where(dry, np.nan, layers[..., 2]), np.where(dry, np.nan, layers[..., 3]); ax[0].quiver(g.X[s], g.Y[s], u[s], v[s], color='w', scale=45, width=.0012); ax[0].quiver(g.X[s], -g.Y[s], u[s], -v[s], color='w', scale=45, width=.0012)
        order = np.argsort(water[:, 4]); ax[1].scatter(water[order, 0], water[order, 1], c=water[order, 4], s=(g.dx / .3333) ** 2 * 7, cmap=maps[1], norm=norms[1], lw=0); ax[1].fill_between(g.x, layers[:, 0, 0], k['floor'] - .8, color='#6f665a'); ax[2].pcolormesh(g.x, y, mirror(np.where(dry, np.nan, (layers[..., 0] - first) * 1000)).T, cmap=maps[2], norm=norms[2], shading='nearest')
        _walls(ax[0], case, g, gates); _walls(ax[2], case, g, gates); _walls(ax[1], case, g, gates, plan=False); [a.set(xlim=(-g.end, g.end), ylim=(-g.half, g.half), ylabel='m') for a in (ax[0], ax[2])]; ax[1].set(xlim=(-g.end, g.end), ylim=(k['floor'] - .8, k['top'] + .3), ylabel='height, m')
        ax[0].set_title('Speed, from above'); ax[1].set_title('Mud and sand in the water along the middle (stretched upright)'); ax[2].set_title('Bed so far: brown is shoaling, green is scour'); ax[2].set_xlabel('m along the lock'); past = sum(now > a for a in hold); f.suptitle(f'{now:.0f} s' + (f' + {past * case["cycle"]["wait"] / 60:.0f} min of waiting' if past else '') + f'     gate astern {gates[0]:.0%} open, gate ahead {gates[1]:.0%} open'); canvas.draw(); pipe.stdin.write(bytes(canvas.buffer_rgba()))
    pipe.stdin.close()
    if pipe.wait():
        raise RuntimeError('ffmpeg could not write the movie')
    part.replace(output); print('Saved', output)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sub = p.add_subparsers(dest='action', required=True)
    q = sub.add_parser('run'); q.add_argument('case'); q.add_argument('folder'); q.add_argument('--size', type=float, help='particle spacing, m; default is the case\'s own, or 0.3333'); q.add_argument('--frame', type=float, default=1.); q.add_argument('--threads', type=int, default=0); q.add_argument('--resume', action='store_true', help='keep the stages already finished in the folder'); q = sub.add_parser('draw'); q.add_argument('folder'); q.add_argument('figure'); q = sub.add_parser('movie'); q.add_argument('folder'); q.add_argument('output'); q.add_argument('--stage', type=int, default=0)
    q = sub.add_parser('quick'); q.add_argument('case'); q = sub.add_parser('compare'); q.add_argument('folder'); q.add_argument('openfoam'); q.add_argument('figure'); a = p.parse_args()
    if a.action == 'run':
        size = 1 / 3 if a.size and abs(a.size - 1 / 3) < .001 else a.size; run(a.case, a.folder, size, a.frame, a.threads, a.resume)
    elif a.action == 'quick':
        quick(a.case)
    elif a.action == 'draw':
        from matplotlib.figure import Figure
        f = Figure(figsize=(11, 9), layout='constrained'); draw(a.folder, f); f.savefig(a.figure, dpi=130)
    elif a.action == 'compare':
        from matplotlib.figure import Figure
        f = Figure(figsize=(13, 7), layout='constrained'); compare(a.folder, a.openfoam, f); f.savefig(a.figure, dpi=130)
    else:
        movie(a.folder, a.output, a.stage)


if __name__ == '__main__':
    main()
