# SPDX-License-Identifier: GPL-3.0-or-later
"""Movie of a riprap flow case: moving rocks, water surface and flow speed.

    python visualize_riprap.py CASE --output riprap.mp4      # needs pyvista, ffmpeg
    python visualize_riprap.py CASE --still 0.8 --output frame.png

Rock poses and flow are interpolated between saved states for smooth playback.
"""
import argparse
import csv
import json
import subprocess
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation, Slerp

from riprap_case import body_files
from rock_models import read_stl


def rock_motion(case):
    """Reference triangles, times, centres (time, rock, 3), rotations per rock."""
    states = body_files(case)
    count = len(list(states[0][1].glob('*.stl')))
    shape = [read_stl(states[0][1] / f'{k}.stl').reshape(-1, 3) for k in range(count)]
    centre = np.empty((len(states), count, 3))
    turn = [[Rotation.identity()] for _ in range(count)]
    for i, (_, folder) in enumerate(states):
        for k in range(count):
            p = shape[k] if i == 0 else read_stl(folder / f'{k}.stl').reshape(-1, 3)
            centre[i, k] = p.mean(0)
            if i:                                # saved vertices keep their order
                turn[k].append(Rotation.align_vectors(p - p.mean(0), shape[k] - shape[k].mean(0))[0])
    times = np.array([t for t, _ in states])
    return shape, times, centre, [Rotation.concatenate(r) for r in turn]


def inlet_speed(settings, t):
    s = settings
    return np.interp(t, [0, s['start_time'], s['ramp_time']], [0, s['start_speed'], s['end_speed']])


def moved(centre, distance):
    """Rocks displaced further than `distance` from where they started, per time."""
    return (np.linalg.norm(centre - centre[0], axis=2) > distance).sum(1)


class Flow:
    """Water surface z(x, y) and mid-plane speed of each saved time."""

    def __init__(self, case):
        import pyvista as pv
        case = Path(case)
        (case / 'case.foam').touch()
        self.reader = pv.POpenFOAMReader(str(case / 'case.foam'))
        self.reader.case_type = 'decomposed' if (case / 'processor0').is_dir() else 'reconstructed'
        self.reader.enable_all_cell_arrays()
        self.times, self.cache = np.array(self.reader.time_values), {}

    def state(self, k):
        if k not in self.cache:
            self.reader.set_active_time_value(self.times[k])
            mesh = self.reader.read()['internalMesh'].cell_centers()
            c = np.round(mesh.points, 6)
            x, y, z = (np.unique(c[:, i]) for i in range(3))
            order = np.lexsort((c[:, 2], c[:, 1], c[:, 0]))
            n = (len(x), len(y), len(z))
            alpha = np.asarray(mesh['alpha.water'])[order].reshape(n)
            speed = np.linalg.norm(np.asarray(mesh['U'])[order], axis=1).reshape(n)
            solid = np.asarray(mesh['lambda'])[order].reshape(n)
            # Lowest crossing of alpha = 0.5 going up from the bed.
            dry = alpha < .5
            top = np.where(dry.any(2), dry.argmax(2), n[2] - 1).clip(1)
            i, j = np.indices(top.shape)
            a, b = alpha[i, j, top - 1], alpha[i, j, top]
            surface = z[top - 1] + (z[top] - z[top - 1]) * np.clip((a - .5) / np.maximum(a - b, 1e-9), 0, 1)
            m = n[1] // 2
            self.cache = {q: v for q, v in self.cache.items() if abs(q - k) < 2}
            self.cache[k] = (x, y, z, surface, speed[:, m], alpha[:, m], solid[:, m], speed[i, j, top - 1])
        return self.cache[k]

    def at(self, t):
        k = int(np.clip(np.searchsorted(self.times, t, 'right') - 1, 0, len(self.times) - 2))
        w = float(np.clip((t - self.times[k]) / (self.times[k + 1] - self.times[k]), 0, 1))
        a, b = self.state(k), self.state(k + 1)
        return a[:3] + tuple((1 - w) * p + w * q for p, q in zip(a[3:], b[3:]))


class Movie:
    size = (1280, 960)
    deck, ink, quiet, accent = '#10161c', '#f2f5f7', '#9fb0bd', '#ff8a3d'

    def __init__(self, case):
        import pyvista as pv
        self.pv, self.case = pv, Path(case)
        self.settings = json.loads((self.case / 'riprap-case.json').read_text())
        self.shape, self.times, self.centre, self.turn = rock_motion(case)
        self.slerp = [Slerp(self.times, r) for r in self.turn]
        self.d50 = json.loads((self.case / 'rock-model.json').read_text())['summary']['gradation']['D50']
        self.count = moved(self.centre, self.d50 / 2)
        self.flow = Flow(case)
        self.end = min(self.times[-1], self.flow.times[-1])
        self.vmax = 1.5 * self.settings['end_speed']
        rng = np.random.default_rng(3)
        self.gray = rng.uniform(.62, .9, len(self.shape))
        self.plot = pv.Plotter(off_screen=True, window_size=(self.size[0], 560), lighting='none')
        self.plot.set_background('#1b262f', top='#33444f')
        for position, power in (((.1, -1.2, 1.5), .85), ((1.2, -.6, .8), .3), ((-.5, 1, 1), .25)):
            self.plot.add_light(pv.Light(position=position, focal_point=(.25, .05, 0), intensity=power))
        self.plot.enable_anti_aliasing('ssaa')

    def scene(self, t):
        pv, p = self.pv, self.plot
        x, y, _, surface, _, _, _, top_speed = self.flow.at(t)
        length, width = self.settings['length'], y[-1] + y[0]
        p.add_mesh(pv.Box((0, length, 0, width, -.008, 0)), color='#5d6a70', name='bed')
        centre = np.array([[np.interp(t, self.times, self.centre[:, k, i]) for i in range(3)] for k in range(len(self.shape))])
        shift = np.linalg.norm(centre - self.centre[0], axis=1)
        points, colors = [], []
        orange, stone = np.array([255, 138, 61]) / 255, np.array([214, 205, 190]) / 255
        for k, s in enumerate(self.shape):
            points.append(self.slerp[k](t).apply(s - s.mean(0)) + centre[k])
            blend = np.clip(shift[k] / self.d50, 0, 1)
            colors += [(1 - blend) * stone * self.gray[k] + blend * orange] * (len(s) // 3)
        points = np.concatenate(points)
        faces = np.c_[np.full(len(points) // 3, 3), np.arange(len(points)).reshape(-1, 3)]
        rocks = pv.PolyData(points, faces)
        rocks['color'] = (np.array(colors) * 255).astype(np.uint8)
        p.add_mesh(rocks, scalars='color', rgb=True, name='rocks', ambient=.18, diffuse=.95)
        xx, yy = np.meshgrid(x, np.r_[0, y[1:-1], width], indexing='ij')
        sheet = pv.StructuredGrid(xx, yy, surface)
        sheet['speed'] = top_speed.ravel('F')
        p.add_mesh(sheet, color='#6fb7dc', opacity=.34, smooth_shading=True, specular=.6, specular_power=25, name='water', show_scalar_bar=False)
        wall = np.stack([np.c_[x, 0 * x, 0 * x], np.c_[x, 0 * x, surface[:, 0]]], 1).reshape(-1, 3)
        n = 2 * np.arange(len(x) - 1)
        quads = np.c_[np.full(len(n), 4), n, n + 2, n + 3, n + 1]
        p.add_mesh(pv.PolyData(wall, quads), color='#6fb7dc', opacity=.13, name='side', lighting=False)
        p.camera_position = [(.12, -.60, .30), (.335, .06, .05), (0, 0, 1)]
        p.camera.view_angle = 29
        p.render()
        return p.screenshot(return_img=True)

    def figure(self):
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 15, 'text.color': self.ink, 'axes.labelcolor': self.quiet,
                             'xtick.color': self.quiet, 'ytick.color': self.quiet, 'axes.edgecolor': '#40505c'})
        w, h = self.size
        self.fig = plt.figure(figsize=(w / 100, h / 100), dpi=100, facecolor=self.deck)
        view = self.fig.add_axes([0, 1 - 560 / h, 1, 560 / h]); view.axis('off')
        self.view = view.imshow(np.zeros((560, w, 3), np.uint8), aspect='auto')
        view.text(.02, .95, 'Loose riprap patch under rising flow', transform=view.transAxes, fontsize=24, weight='bold', va='top')
        view.text(.02, .87, 'Rocks turn orange as they move from their starting place', transform=view.transAxes, fontsize=16, color='#d5dee4', va='top')
        self.clock = view.text(.98, .95, '', transform=view.transAxes, fontsize=22, ha='right', va='top')
        self.side = self.fig.add_axes([.06, .245, .83, .145], facecolor='#d9e3ea')
        bar = self.fig.add_axes([.905, .245, .012, .145])
        self.side.set_title('Flow speed along the centreline (m/s)', loc='left', fontsize=16, color=self.ink)
        self.side.set_yticks([0, .1]); self.side.set_xlabel('')
        import matplotlib.cm as cm
        import matplotlib.colors as mc
        self.fig.colorbar(cm.ScalarMappable(mc.Normalize(0, self.vmax), 'viridis'), cax=bar)
        left = self.fig.add_axes([.06, .055, .39, .12], facecolor=self.deck)
        right = self.fig.add_axes([.56, .055, .39, .12], facecolor=self.deck)
        t = np.linspace(0, self.end, 200)
        left.plot(t, inlet_speed(self.settings, t), color='#56b4e9', lw=3); left.set_ylim(0, 1.15 * self.settings['end_speed'])
        left.set_title('Inlet speed (m/s)', loc='left', fontsize=16, color=self.ink)
        right.step(self.times, self.count, where='post', color=self.accent, lw=3); right.set_ylim(0, max(4, 1.15 * self.count.max()))
        right.set_title(f'Rocks moved over half a D50, of {len(self.shape)}', loc='left', fontsize=16, color=self.ink)
        self.marks = []
        for a in (left, right):
            a.set_xlim(0, self.end); a.spines[['top', 'right']].set_visible(False)
            a.set_xlabel('Time (s)', labelpad=1); self.marks.append(a.axvline(0, color=self.ink, lw=1.5))
        self.drawn = []

    def frame(self, t):
        if not hasattr(self, 'fig'):
            self.figure()
        self.view.set_data(self.scene(t))
        x, _, z, _, speed, alpha, solid, _ = self.flow.at(t)
        for d in self.drawn:
            d.remove()
        s = self.side
        self.drawn = [s.pcolormesh(x, z, np.ma.masked_where(alpha < .5, speed).T, cmap='viridis', vmin=0, vmax=self.vmax, shading='nearest'),
                      s.pcolormesh(x, z, np.ma.masked_where(solid < .5, solid).T, cmap='Greys', vmin=0, vmax=1.6, shading='nearest')]
        s.set_xlim(0, self.settings['length']); s.set_ylim(0, 1.5 * self.settings['depth'])
        self.clock.set_text(f't = {t:.2f} s   inlet {inlet_speed(self.settings, t):.2f} m/s')
        for m in self.marks:
            m.set_xdata([t, t])
        self.fig.canvas.draw()
        return np.asarray(self.fig.canvas.buffer_rgba())[..., :3].copy()

    def save(self, output, slow, fps=30, hold=1.5):
        w, h = self.size
        temporary = Path(output).with_suffix('.part.mp4')
        pipe = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{w}x{h}', '-r', str(fps), '-i', '-',
                                 '-vf', f'tpad=stop_mode=clone:stop_duration={hold}', '-c:v', 'libx264', '-crf', '18', '-preset', 'veryfast',
                                 '-pix_fmt', 'yuv420p', '-movflags', '+faststart', str(temporary)], stdin=subprocess.PIPE)
        for t in np.arange(0, self.end + 1e-9, 1 / (fps * slow)):
            pipe.stdin.write(self.frame(t).tobytes())
        pipe.stdin.close()
        if pipe.wait():
            raise RuntimeError('ffmpeg failed')
        temporary.replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('case')
    parser.add_argument('--output', default='riprap.mp4')
    parser.add_argument('--slow', type=float, default=10, help='playback slowdown')
    parser.add_argument('--still', type=float, action='append', help='save one time as an image instead')
    parser.add_argument('--csv', help='also write rock displacement history')
    args = parser.parse_args()
    movie = Movie(args.case)
    if args.csv:
        with open(args.csv, 'w', newline='') as f:
            rows = csv.writer(f)
            rows.writerow(['time_s', 'inlet_speed_m_s', 'rocks_moved', 'median_dx_mm', 'max_dx_mm'])
            for t, n, c in zip(movie.times, movie.count, movie.centre):
                dx = (c - movie.centre[0])[:, 0] * 1e3
                rows.writerow([f'{t:.4g}', f'{inlet_speed(movie.settings, t):.3f}', n, f'{np.median(dx):.3f}', f'{dx.max():.3f}'])
    if args.still:
        import matplotlib.image as image
        for k, t in enumerate(args.still):
            path = Path(args.output)
            image.imsave(path if len(args.still) == 1 else path.with_stem(f'{path.stem}-{k}'), movie.frame(min(t, movie.end)))
    else:
        movie.save(args.output, args.slow)


if __name__ == '__main__':
    main()
