# SPDX-License-Identifier: GPL-3.0-or-later
"""Movie of a vessel passing a fixed point on the bank, from a `vessel_case.py run` folder.

    python visualize_vessel.py FOLDER --output passage.mp4        # needs pyvista, matplotlib, ffmpeg
    python visualize_vessel.py FOLDER --still 45 --output frame.png

The solver holds the vessel still and finds its settled wave pattern. Here that pattern is
carried past a fixed stretch of canal at the vessel's speed, as someone on the bank sees it.
Water level changes are drawn enlarged; hull and canal are to scale.
"""
import argparse
import json
import math
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
from scipy.interpolate import RegularGridInterpolator, griddata
from scipy.ndimage import gaussian_filter

import vessel_case as vc

WATER = matplotlib.colors.LinearSegmentedColormap.from_list('water', ['#0a2a52', '#1c5d94', '#4f9dbd', '#a9d5d2', '#eef3d6'])
WINDOW, INK, MUTED, BLUE, PAPER = 90., '#1d2b33', '#5d6d75', '#1f6fb2', '#f6f4ef'


def level_map(case, folder):
    """Water level on a regular grid in the vessel's frame, both sides of the centreline."""
    p = np.asarray(vc.water_surface(folder).points)
    lay = vc.layout(case); half = case.width / 2
    x = np.arange(lay['x'][0] + 1, lay['x'][1] - 1, .5)
    y = np.arange(0 if not case.full else -half, half + .01, .5)
    X, Y = np.meshgrid(x, y, indexing='ij')
    z = griddata(p[:, :2], p[:, 2], (X, Y), 'linear')
    near = griddata(p[:, :2], p[:, 2], (X, Y), 'nearest')
    z = gaussian_filter(np.where(np.isnan(z), near, z), .8)         # half a metre: removes cell steps only
    if not case.full:
        y, z = np.concatenate([-y[:0:-1], y]), np.concatenate([z[:, :0:-1], z], axis=1)
    return RegularGridInterpolator((x, y), z, bounds_error=False, fill_value=np.nan), x


class Movie:
    def __init__(self, folder, exaggeration, size):
        folder = Path(folder)
        self.case = c = vc.load(folder / 'case.json')
        log = json.loads((folder / 'attitudes.json').read_text())
        self.last, self.scale, self.size = log[-1], exaggeration, size
        self.level, x = level_map(c, folder / f'attitude{len(log) - 1}')
        # The vessel's x that keeps the visible canal inside the solved length.
        self.start, self.end = WINDOW - x[-1], -x[0]
        self.duration = (self.end - self.start) / c.ground_speed
        self.bank = c.width / 2 - 1
        self.post = WINDOW / 2
        self.t = np.linspace(0, self.duration, 600)
        self.trace = 100 * self.level(np.column_stack([self.post - self.position(self.t), np.full(600, self.bank)]))
        self.view()

    def position(self, t):
        return self.start + self.case.ground_speed * t

    def view(self):
        c, w = self.case, self.case.width / 2
        self.p = p = pv.Plotter(off_screen=True, window_size=self.size)
        p.set_background(PAPER)
        self.grid = pv.StructuredGrid(*np.meshgrid(np.linspace(0, WINDOW, 181), np.linspace(-w, w, 91), [0.], indexing='ij'))
        self.flat = np.asarray(self.grid.points).copy()
        self.grid['level'] = np.zeros(self.grid.n_points)
        low, top = 5 * math.floor(self.trace.min() / 5), 5 * math.ceil(self.trace.max() / 5)
        p.add_mesh(self.grid, scalars='level', cmap=WATER, clim=(low, top), smooth_shading=True, show_scalar_bar=False,
                   ambient=.35, diffuse=.7, specular=.25, specular_power=20)
        self.range = low, top
        land, soil = '#a9b586', '#8c7a62'
        for y0, y1 in ((w, w + 9), (-w - 3, -w)):
            block = pv.Box((0, WINDOW, y0, y1, -c.depth, 1.3))
            p.add_mesh(block, color=soil, ambient=.3)
            p.add_mesh(pv.Box((0, WINDOW, y0, y1, 1.3, 1.5)), color=land, ambient=.35)
        p.add_mesh(pv.Box((0, WINDOW, -w, w, -c.depth - .3, -c.depth)), color=soil)
        p.add_mesh(pv.Cylinder(center=(self.post, self.bank, 1.), direction=(0, 0, 1), radius=.6, height=9), color='#f07d12', lighting=False)
        v, f = vc.hull_surface(c.hull)
        self.hull = pv.PolyData(vc.place(v, self.last['sinkage'], self.last['trim'], c.offset), np.column_stack([np.full(len(f), 3), f]))
        self.shape = np.asarray(self.hull.points).copy()
        self.body = p.add_mesh(self.hull, color='#5b4a48', ambient=.35, show_edges=False)
        p.add_mesh(self.hull.extract_feature_edges(40), color='#2c2322', line_width=2, name='edges')
        p.camera_position = [(WINDOW / 2 + 9, -84, 58), (WINDOW / 2 + .5, 1, -3), (0, 0, 1)]
        p.camera.view_angle = 35

    def scene(self, t):
        at = self.position(t)
        z = self.level(np.column_stack([self.flat[:, 0] - at, self.flat[:, 1]]))
        self.grid['level'] = 100 * z
        self.grid.points = np.column_stack([self.flat[:, :2], self.scale * z])
        points = self.shape + [at, 0, 0]
        points[:, 0] = np.clip(points[:, 0], 0, WINDOW)             # cut where the drawn canal ends
        self.hull.points = points
        inside = bool(-self.case.hull.length / 2 < at < WINDOW + self.case.hull.length / 2 - .3)
        self.body.SetVisibility(inside)
        if inside:
            self.p.add_mesh(self.hull.extract_feature_edges(40), color='#2c2322', line_width=2, name='edges')
        else:
            self.p.remove_actor('edges')
        self.p.render()                                             # a screenshot alone can return the previous frame
        return self.p.screenshot(return_img=True)

    def panel(self, figure_size, dpi=100):
        c = self.case
        fig = plt.figure(figsize=figure_size, dpi=dpi, facecolor=PAPER)
        self.fig = fig
        fig.text(.04, .965, 'Barge passing in a narrow canal' if c.hull.kind == 'barge' else 'Vessel passing in a narrow canal',
                 size=23, weight='bold', color=INK, va='top')
        fig.text(.04, .905, f'{c.hull.length:.0f} m hull at {c.speed:.1f} m/s ({c.speed * 1.944:.1f} knots) in a {c.width:.0f} m wide, {c.depth:.0f} m deep canal',
                 size=14.5, color=MUTED, va='top')
        self.image = fig.add_axes([0, .335, 1, .53]); self.image.axis('off')
        bar = fig.add_axes([.7, .345, .25, .014])
        m = matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(*self.range), WATER)
        cb = fig.colorbar(m, cax=bar, orientation='horizontal'); cb.outline.set_visible(False)
        cb.set_ticks([self.range[0], 0, self.range[1]], labels=[f'{self.range[0]} cm', '0', f'+{self.range[1]} cm']); cb.ax.tick_params(labelsize=11.5, colors=MUTED, length=0)
        fig.text(.04, .347, f'Water level changes drawn {self.scale:g} times larger', size=12, color=MUTED)
        ax = self.ax = fig.add_axes([.09, .09, .87, .185], facecolor=PAPER)
        ax.set(xlim=(0, self.duration), ylim=(min(self.trace) * 1.35, max(self.trace.max() * 1.8, 5)))
        ax.axhline(0, color='#b9bdb8', lw=1); ax.tick_params(colors=MUTED, labelsize=12, length=0)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_xlabel('Seconds', color=MUTED, size=12.5)
        fig.text(.04, .287, 'Water level at the orange post, cm', size=14, color=INK, weight='bold')
        self.line, = ax.plot([], [], color=BLUE, lw=3); self.dot, = ax.plot([], [], 'o', color=BLUE, ms=9)
        i = int(np.argmin(self.trace)); self.low = i
        self.note = ax.annotate(f'{self.trace[i]:.0f} cm', (self.t[i], self.trace[i]), xytext=(-14, -20), textcoords='offset points', size=14, color=INK, weight='bold', visible=False)
        self.artist = None

    def frame(self, t):
        img = self.scene(t)
        if self.artist is None:
            self.artist = self.image.imshow(img, interpolation='none', aspect='auto')
        else:
            self.artist.set_data(img)
        k = self.t <= t
        self.line.set_data(self.t[k], self.trace[k]); self.dot.set_data([t], [np.interp(t, self.t, self.trace)])
        self.note.set_visible(t >= self.t[self.low])
        self.fig.canvas.draw()
        return np.asarray(self.fig.canvas.buffer_rgba())[:, :, :3]


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('folder'); a.add_argument('--output', default='passage.mp4'); a.add_argument('--still', type=float)
    a.add_argument('--exaggeration', type=float, default=10.); a.add_argument('--speedup', type=float, default=6.); a.add_argument('--fps', type=int, default=30)
    a = a.parse_args()
    w, h = 1080, 1080
    movie = Movie(a.folder, a.exaggeration, (w, round(.53 * h))); movie.panel((w / 100, h / 100))
    if a.still is not None:
        plt.imsave(a.output, movie.frame(a.still)); return
    count = math.ceil(movie.duration / a.speedup * a.fps)
    out = Path(a.output); part = out.with_name(out.stem + '.part.mp4')
    pipe = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{w}x{h}', '-r', str(a.fps), '-i', '-',
                             '-vf', 'tpad=stop_mode=clone:stop_duration=1.5', '-c:v', 'libx264', '-crf', '18', '-preset', 'veryfast', '-pix_fmt', 'yuv420p',
                             '-movflags', '+faststart', str(part)], stdin=subprocess.PIPE)
    for i in range(count):
        pipe.stdin.write(movie.frame(min(i / a.fps * a.speedup, movie.duration)).tobytes())
    pipe.stdin.close()
    if pipe.wait():
        raise RuntimeError('ffmpeg failed')
    part.rename(out)


if __name__ == '__main__':
    main()
