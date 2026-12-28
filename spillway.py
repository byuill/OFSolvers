# SPDX-License-Identifier: GPL-3.0-or-later
"""Flow and sand through a river spillway and its floodway, such as Bonnet Carre.

    python spillway.py run tutorials/bonnetCarre/opening-2011.json RESULTS_FOLDER [--cell 50] [--speedup 24] [--mixed]
    python spillway.py movie RESULTS_FOLDER opening.mp4

x runs down the river, y from the river's far bank through the structure to the lake. `survey` in the case (a CSV of
x, y, z in metres, in these axes) replaces the simplified ground wherever its points reach."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

import river2d as r2

FT, CFS = .3048, .0283168


def load(path):
    return json.loads(Path(path).read_text())


class Spillway:
    def __init__(self, case, cell=50., skim=True, base='.'):
        s, f, v, sand = case['structure'], case['floodway'], case['river'], case['sand']; self.case, dx = case, float(cell); self.dx = dx
        rows = lambda q: max(int(round(q / dx)), 1)
        up, face, down = rows(v['upstream_m']), rows(s['length'] * FT), rows(v['downstream_m']); nx = up + face + down
        nr, nb, nf = rows(v['width_m']), rows(v['batture_m']), rows(f['length'] * FT); extra = (f['width_lake'] - f['width_river']) * FT / 2
        ny = nr + nb + 1 + nf; self.x = (np.arange(nx + 2) - .5 - up) * dx; self.y = (np.arange(ny + 2) - .5) * dx; X, Y = np.meshgrid(self.x, self.y, indexing='ij')
        self.bank, self.weir = nr * dx, (nr + nb) * dx                # distance out from the far bank
        out = (Y - (nr + nb + 1) * dx); reach = f['length'] * FT; wide = extra * np.clip(out / reach, 0, 1)
        kind = np.zeros(X.shape, int); inside = np.zeros(X.shape, bool); inside[1:-1, 1:-1] = True
        river, batture = inside & (Y < self.bank), inside & (Y > self.bank) & (Y < self.weir) & (X > 0) & (X < face * dx)
        flood = inside & (out > 0) & (X > -wide) & (X < face * dx + wide)
        kind[river | batture | flood] = r2.WATER; j = np.arange(1, nr + 1); kind[0, j] = r2.INFLOW; kind[-1, j] = r2.STAGE
        self.river, self.batture, self.flood = river, batture, flood; self.sea = np.zeros(X.shape, bool); self.sea[-1, j] = True; self.lake = np.zeros(X.shape, bool); self.lake[:, -1] = flood[:, -2]; kind[self.lake] = r2.STAGE
        # Ground: river trough with falling bed, batture, floodway sloping to the lake
        site = v['stage_site'] * FT; fall = v['slope'] * (X - face * dx / 2); top = v['batture_ground'] * FT
        z = v['bed_m'] + (top - v['bed_m']) * np.clip(abs(2 * Y / self.bank - 1), 0, 1) ** v['shape'] - fall
        z = np.where(Y > self.bank, top, z); z = np.where(out > -dx / 2, (f['ground_river'] + (f['ground_lake'] - f['ground_river']) * np.clip(out / reach, 0, 1)) * FT, z)
        self.surveyed = 0.
        if case.get('survey'):
            from scipy.interpolate import griddata
            p = np.loadtxt(Path(base) / case['survey'], delimiter=',', ndmin=2, comments='#'); new = griddata(p[:, :2], p[:, 2], (X, Y)); good = np.isfinite(new) & (kind == r2.WATER)
            if not good.any():
                raise ValueError('The survey points do not reach the model. They must be in metres in its own axes')
            z = np.where(good, new, z); self.surveyed = good.sum() / (kind == r2.WATER).sum()
        rough = np.where(flood | self.lake, f['manning'], v['manning']); self.lake_level = f['lake_level'] * FT
        level = np.where(river | batture | self.sea | (kind == r2.INFLOW), site - fall, np.where(self.lake | flood, self.lake_level, z))
        cells = np.arange(up + 1, up + face + 1); a = np.array([(i, nr + nb) for i in cells] * len(s['crests'])); crest = np.repeat([q * FT for _, q in s['crests']], len(cells))
        self.full = np.repeat([n * s['bay_width'] * FT / len(cells) for n, _ in s['crests']], len(cells)); self.leakage = s['leakage_share']; self.bays = s['bays']
        self.m = r2.River(dx, z, kind, rough, level, a, a + [0, 2], crest, s['coefficient_us'] * FT ** .5, tuple(q / 1000 for q in sand['sizes_mm']), tuple(sand['share']), river, skim=skim, sand_rough=np.where(flood, f.get('sand_manning', f['manning']), v['manning']))
        self.end_stage = site - v['slope'] * (down + face / 2) * dx; self.base_flow = v['flow_site_m3s']; self.m.qx[river] = 1.8 * self.m.h[river]; self.level_out = self.end_stage; self.face = face * dx
        self.gauge = (up + face // 2, nr + nb)                      # at the structure, on the river side

    def set(self, bays, flow):
        share = bays / self.bays; self.m.length[:] = self.full * share; self.m.leak[:] = self.full * (1 - share) * self.leakage
        if hasattr(self.m, 'outflow'):                              # stage at the lower end follows the flow there
            aim = self.end_stage * (self.m.outflow[0] / self.base_flow); self.level_out += .1 * (aim - self.level_out)
        self.m.ends(flow, [(self.sea, self.level_out), (self.lake, self.lake_level)])

    def settle(self, bays, flow, hours):
        for _ in range(int(hours * 12)):
            self.set(bays, flow); self.m.run(300.)

    @property
    def stage(self):
        i, j = self.gauge
        return float(self.m.h[i, j] + self.m.z[i, j])


def run(path, folder, cell=50., speedup=24., mixed=False, days=None):
    case, folder = load(path), Path(folder); folder.mkdir(parents=True, exist_ok=True); s = Spillway(case, cell, not mixed, Path(path).parent); m = s.m
    opening = np.array(case['opening']['bays'], float).T; flow = np.array(case['river_flow_m3s']['points'], float).T; days = days or case['opening']['days']
    print(f"{int((m.kind == 1).sum()):,} cells of {s.dx:g} m; {days:g} days in {days * 24 / speedup:.0f} hours of flow", flush=True)
    s.settle(0, flow[1, 0], 8.); rows, frames = [], []; whole = 86400 / speedup; parts = max(int(round(whole / 300)), 1); step = whole / parts
    print(f'River settled: {s.stage / FT:.1f} ft at the structure, {m.outflow[0]:,.0f} m3/s', flush=True); m.passed[:] = 0
    for day in range(int(math.ceil(days))):
        over = out = 0.; bays = 0.
        for k in range(parts):
            t = day + (k + .5) / parts; bays = float(np.interp(t, *opening)); s.set(bays, float(np.interp(t, *flow))); m.run(step, morph=speedup); over += m.over / parts; out += m.outflow[0] / parts
        pore = 1 - m.porosity; sand = m.gone.sum(1) / pore * speedup
        rows.append(dict(day=day + 1, bays=bays, flow_in=float(np.interp(day + .5, *flow)), over=over, out=out, stage=s.stage, sand_over=float(sand[0]), sand_in=float(sand[1]), sand_out=float(sand[2]), sand_lake=float(sand[3])))
        frames.append((m.h.astype(np.float32), np.hypot(m.qx, m.qy).astype(np.float32), (m.z - m.start).astype(np.float32)))
        if (day + 1) % 3 == 0 or day + 1 >= days:
            print(f"Day {day + 1}: {bays:.0f} bays, {over:,.0f} m3/s over the weir, river {s.stage / FT:.1f} ft, sand in {sand[0] / 1e6:.2f} million m3", flush=True)
    np.savez_compressed(folder / 'fields.npz', x=s.x, y=s.y, kind=m.kind, z=m.start, river=s.river, flood=s.flood, bed=m.bed.astype(np.float32), h=np.array([f[0] for f in frames]), q=np.array([f[1] for f in frames]), dz=np.array([f[2] for f in frames]))
    change = m.z - m.start; area = s.dx ** 2; below = s.river & (s.x[:, None] > 0) & (s.x[:, None] < s.face + case['observed']['river_deposit_reach_m']) if 'observed' in case else s.river & (s.x[:, None] > 0)
    above = s.river & (s.x[:, None] <= 0); far = s.y[None, :] - s.weir - s.dx
    ground = change * s.flood * area; near = float(ground[:, (far < 2500)[0]].sum())
    carried = m.bed[s.flood].sum(0) * area / (1 - m.porosity); held = float(m.m[m.kind == 1].sum() * area / (1 - m.porosity) * speedup)
    # Sand over the weir against sand that came down the river to it
    arrived = rows[-1]['sand_in'] - float(change[above].sum() * area)
    info = dict(cell=s.dx, speedup=speedup, skim=not mixed, surveyed=s.surveyed, face=s.face, peak_flow=max(q['over'] for q in rows), mean_flow=float(np.mean([q['over'] for q in rows])), peak_stage_ft=max(q['stage'] for q in rows) / FT,
                sand_over=rows[-1]['sand_over'], sand_arriving=arrived, sand_share=rows[-1]['sand_over'] / arrived, water_share=float(sum(q['over'] for q in rows) / sum(q['flow_in'] for q in rows)),
                floodway_deposit=float(ground.sum()), near_share=near / max(float(ground.sum()), 1.), to_lake=rows[-1]['sand_lake'], thickest=float((change * s.flood).max()), sizes=[float(q) for q in carried],
                river_change_t=float(change[below].sum() * area * (1 - m.porosity) * 2.65), upstream_change_t=float(change[above].sum() * area * (1 - m.porosity) * 2.65),
                budget_error=float((rows[-1]['sand_in'] - rows[-1]['sand_out'] - rows[-1]['sand_lake'] - change[m.kind == 1].sum() * area - held) / max(rows[-1]['sand_in'], 1.)))
    (folder / 'case.json').write_text(json.dumps(case, indent=1)); (folder / 'results.json').write_text(json.dumps(dict(summary=info, days=rows), indent=1)); print(summary(folder), flush=True)
    return info


def summary(folder):
    d = load(Path(folder) / 'results.json')['summary']; o = load(Path(folder) / 'case.json').get('observed', {})
    lines = [('Peak flow over the weir, m3/s', f"{d['peak_flow']:,.0f}", o.get('peak_flow_m3s') and f"{o['peak_flow_m3s']:,}"), ('Average flow, m3/s', f"{d['mean_flow']:,.0f}", o.get('mean_flow_m3s') and f"{o['mean_flow_m3s']:,}"),
             ('Share of the river water', f"{d['water_share']:.0%}", '10-20%' if o else None), ('Sand into the floodway, million m3', f"{d['sand_over'] / 1e6:.2f}", o.get('sand_in_m3') and f"{o['sand_in_m3'] / 1e6:.1f}"),
             ('Share of the river sand', f"{d['sand_share']:.0%}", o.get('sand_share') and f"{o['sand_share'][0]:.0%}-{o['sand_share'][1]:.0%}"), ('Sand settled in the floodway, million m3', f"{d['floodway_deposit'] / 1e6:.2f}", o.get('sand_in_m3') and f"{o['sand_in_m3'] / 1e6:.1f}"), ('  of that, within 2.5 km of the weir', f"{d['near_share']:.0%}", 'much of it' if o else None),
             ('River bed below the spillway, million t', f"{d['river_change_t'] / 1e6:+.1f}", o.get('river_deposit_t') and f"+{o['river_deposit_t'] / 1e6:.1f}")]
    return '\n'.join(f'{a:<42}{b:>10}' + (f'   observed {c}' if c else '') for a, b, c in lines)


def draw(folder, figure, day=-1):
    from matplotlib.colors import TwoSlopeNorm
    f = np.load(Path(folder) / 'fields.npz'); d = load(Path(folder) / 'results.json'); figure.clear(); km = 1000.
    x, y, on = f['x'] / km, f['y'] / km, f['kind'] == r2.WATER; h, q, dz = f['h'][day], f['q'][day], f['dz'][day]; grid = figure.subplot_mosaic([['speed', 'bed'], ['time', 'sand']], height_ratios=[2.6, 1])
    speed = np.where(on & (h > .05), q / np.maximum(h, .05), np.nan); show = lambda ax, v, **k: ax.pcolormesh(x, y, np.where(on, v, np.nan).T, shading='nearest', rasterized=True, **k)
    for ax, v, title, unit, k in ((grid['speed'], speed, 'Speed of the water', 'm/s', dict(cmap='viridis', vmin=0, vmax=2.5)), (grid['bed'], dz, 'Change in the bed', 'm', dict(cmap='BrBG_r', norm=TwoSlopeNorm(0, -2, 2)))):
        ax.set_facecolor('#e9e4da'); c = show(ax, v, **k); figure.colorbar(c, ax=ax, label=unit, shrink=.8); ax.set(title=title, xlabel='km along the river', aspect='equal', xlim=(-6, 10), ylim=(0, y[-1]))
        ax.plot([0, d['summary']['face'] / km], [y[np.where(f['flood'].any(0))[0][0] - 1]] * 2, color='#c0392b', lw=1.5)
    grid['speed'].set_ylabel('km from the far bank'); rows = d['days']; t = [r['day'] for r in rows]; now = t[day]
    ax = grid['time']; ax.plot(t, [r['over'] / 1000 for r in rows], color='#1f6fb2'); ax.set(title='Water over the weir', xlabel='Day of the opening', ylabel='thousand m³/s'); ax.axvline(now, color='#9aa5ab', lw=.8)
    ax = grid['sand']; ax.plot(t, [r['sand_over'] / 1e6 for r in rows], color='#d9691e'); ax.set(title='Sand carried into the floodway', xlabel='Day of the opening', ylabel='million m³'); ax.axvline(now, color='#9aa5ab', lw=.8)
    for ax in (grid['time'], grid['sand']):
        ax.set_ylim(bottom=0); [ax.spines[e].set_visible(False) for e in ('top', 'right')]
    figure.suptitle(f"Day {now} · {rows[day]['bays']:.0f} bays open")


def movie(folder, output, fps=5):
    import subprocess
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    n = len(load(Path(folder) / 'results.json')['days']); fig = Figure(figsize=(11, 7.2), dpi=100, layout='constrained'); canvas = FigureCanvasAgg(fig); part = Path(output).with_suffix('.part.mp4')
    pipe = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgba', '-s', '1100x720', '-r', str(fps), '-i', '-', '-c:v', 'libx264', '-crf', '20', '-pix_fmt', 'yuv420p', '-r', '30', str(part)], stdin=subprocess.PIPE)
    for i in range(n):
        draw(folder, fig, i); canvas.draw(); pipe.stdin.write(bytes(canvas.buffer_rgba()))
    pipe.stdin.close()
    if pipe.wait():
        raise RuntimeError('ffmpeg could not write the movie')
    part.replace(output); print(f'Saved {output}')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sub = p.add_subparsers(dest='action', required=True)
    q = sub.add_parser('run'); q.add_argument('case'); q.add_argument('folder'); q.add_argument('--cell', type=float, default=50.); q.add_argument('--speedup', type=float, default=24., help='days of bed change for each day of flow')
    q.add_argument('--mixed', action='store_true', help='move the average sand, not the clearer upper water'); q.add_argument('--days', type=float); q.add_argument('--figure')
    q = sub.add_parser('movie'); q.add_argument('folder'); q.add_argument('output'); a = p.parse_args()
    if a.action == 'movie':
        return movie(a.folder, a.output)
    run(a.case, a.folder, a.cell, a.speedup, a.mixed, a.days)
    if a.figure:
        from matplotlib.figure import Figure
        f = Figure(figsize=(11, 7.2), layout='constrained'); draw(a.folder, f); f.savefig(a.figure, dpi=130)


if __name__ == '__main__':
    main()
