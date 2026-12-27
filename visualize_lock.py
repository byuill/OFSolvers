# SPDX-License-Identifier: GPL-3.0-or-later
"""Movie of a lock run from `vessel_case.py run` with lock.frames set, seen from the bank.

    python visualize_lock.py FOLDER --output lockage.mp4
    python visualize_lock.py FOLDER --still 60 --output frame.png

Water level changes are drawn enlarged. Beyond the solved length, which travels with the
vessel, the water is drawn at the still level that the solver holds at its ends.
"""
import argparse
import math
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter

import vessel_case as vc
from visualize_vessel import BLUE, INK, MUTED, PAPER, WATER

ORANGE = '#d9691e'


def leaves(gate, lock, opening):
    """Closed prisms of the two leaves (one for a lift gate) in plan, with base and top."""
    W, half, t = lock.width / 2, gate.thickness / 2, max(.8, .3 * gate.thickness)
    top, out = lock.top + .4, []
    if gate.kind == 'lift':
        rise = opening * (top - lock.floor)
        return [(np.array([(gate.x - t, -W), (gate.x + t, -W), (gate.x + t, W), (gate.x - t, W)]), lock.floor + rise, top + rise)]
    for side in (1, -1):
        if gate.kind == 'sector':
            a = np.linspace(math.pi / 6, math.pi / 2, 16) + opening * math.pi / 3; R = W / math.cos(math.pi / 6)
            ring = [np.column_stack([r * np.sin(a), W - r * np.cos(a)]) for r in (R - t, R + t)]
            plan = np.vstack([ring[0], ring[1][::-1]])
        elif gate.kind == 'miter':
            a = math.radians(18) + opening * math.radians(72); d = np.array([math.sin(a), -math.cos(a)]); n = np.array([-d[1], d[0]]) * t
            h = np.array([0, W + half]); e = h + d * (W + half) / math.cos(math.radians(18)); plan = np.array([h - n, e - n, e + n, h + n])
        else:
            plan = np.array([(-t, opening * W), (t, opening * W), (t, (1 + opening) * W), (-t, (1 + opening) * W)])
        out.append((plan * [gate.facing, side] + [gate.x, 0], lock.floor, top))
    return out


def prism(plan, z0, z1):
    n = len(plan)
    v = np.vstack([np.column_stack([plan, np.full(n, z)]) for z in (z0, z1)])
    faces = [n, *range(n), n, *range(2 * n - 1, n - 1, -1)]
    for i in range(n):
        j = (i + 1) % n
        faces += [4, i, j, j + n, i + n]
    return pv.PolyData(v, faces).triangulate()


class Movie:
    def __init__(self, folder, exaggeration, size, reach=20.):
        folder = Path(folder); self.case = c = vc.load(folder / 'case.json'); self.lock = k = c.lock
        here = folder / 'passage'
        self.history = vc.lock_history(here); self.rise = vc.rise_history(here) if c.rise else None; self.scale = exaggeration or (10. if k.level else 1.)
        times = sorted((float(p.name) for p in here.iterdir() if p.name.replace('.', '', 1).isdigit()))
        times = [t for t in times if t >= c.startup and (t > 0 or not c.startup)]
        self.half = k.length / 2 + k.wall + reach
        self.wide = k.width / 2 + 12
        self.gx = np.arange(-self.half, self.half + .1, 1.); self.gy = np.arange(-k.width / 2 - 6, k.width / 2 + 6.1, .75)
        cache = folder / 'levels.npz'
        if not cache.exists():
            np.savez(cache, times=np.array(times) - c.startup, level=np.array([self.water(here, t) for t in times], np.float32))
        d = np.load(cache); self.times, self.level = d['times'], d['level']
        X, Y = np.meshgrid(self.gx, self.gy, indexing='ij')         # nothing to show inside the walls
        self.level = np.where((abs(X) < k.length / 2 + k.wall) & (abs(Y) > k.width / 2), 0., self.level)
        middle = (abs(self.gx) < 3)[:, None] & ((self.gy > k.width / 2 - 2) & (self.gy < k.width / 2))[None]
        self.trace = 100 * self.level[:, middle].mean(1)
        self.size = size; self.view()

    def centre(self, t):
        return self.lock.centre - self.case.distance(t)

    def water(self, here, t):
        """Water level on the lock's own grid at one saved time."""
        import pyvista
        (here / 'case.foam').touch()
        r = pyvista.POpenFOAMReader(str(here / 'case.foam')); r.cell_to_point_creation = True; r.set_active_time_value(t)
        r.disable_all_cell_arrays(); r.enable_cell_array('alpha.water')
        p = np.asarray(r.read()['internalMesh'].contour([.5], scalars='alpha.water', preference='point').points)
        x = p[:, 0] - self.centre(t - self.case.startup)
        inside = (x > -self.half - 5) & (x < self.half + 5)
        X, Y = np.meshgrid(self.gx, self.gy if self.case.full else self.gy[self.gy >= 0], indexing='ij')
        z = np.zeros(X.shape)
        if inside.sum() > 10:
            z = griddata(np.column_stack([x, p[:, 1]])[inside], p[inside, 2], (X, Y), 'linear', fill_value=np.nan)
            z = np.where(np.isnan(z), 0., z)
        if not self.case.full:
            q = self.gy[self.gy >= 0]; z = np.array([np.interp(abs(self.gy), q, row) for row in z])
        return gaussian_filter(z, .8)

    def view(self):
        k, c = self.lock, self.case
        self.p = p = pv.Plotter(off_screen=True, window_size=self.size); p.set_background(PAPER)
        self.grid = pv.StructuredGrid(*np.meshgrid(self.gx, self.gy, [0.], indexing='ij')); self.flat = np.asarray(self.grid.points).copy()
        self.grid['level'] = np.zeros(self.grid.n_points)
        seen = self.level[:, :, abs(self.gy) < k.width / 2]
        r = max(1, math.ceil(100 * np.percentile(abs(seen), 99.5))); self.range = -r, r
        p.add_mesh(self.grid, scalars='level', cmap=WATER, clim=self.range, show_scalar_bar=False, smooth_shading=True, ambient=.4, diffuse=.65, specular=.2)
        a, W = k.length / 2 + k.wall, k.width / 2
        for s in (1, -1):
            y0, y1 = sorted((s * W, s * self.wide))
            p.add_mesh(pv.Box((-a, a, y0, y1, -3, k.top)), color='#bdb8ab', ambient=.2, diffuse=.7)
            for x0, x1 in ((-self.half, -a), (a, self.half)):
                y0, y1 = sorted((s * (W + 6), s * self.wide)); p.add_mesh(pv.Box((x0, x1, y0, y1, -3, 1.2)), color='#a9b586', ambient=.4)
        p.add_mesh(pv.Cylinder(center=(0, W - self.half / 135, 2.), direction=(0, 0, 1), radius=self.half / 135, height=12 * self.half / 135), color='#f07d12', lighting=False)
        if c.hull.kind != 'none':
            v, f = vc.hull_surface(c.hull); self.shape = v.copy()
            self.hull = pv.PolyData(v, np.column_stack([np.full(len(f), 3), f])); self.body = p.add_mesh(self.hull, color='#5b4a48', ambient=.4)
            house = pv.Box((.08 * c.hull.length, .3 * c.hull.length, -.3 * c.hull.beam, .3 * c.hull.beam, c.hull.freeboard, c.hull.freeboard + 3.5))
            self.house, self.rest = house, np.asarray(house.points).copy(); self.cabin = p.add_mesh(house, color='#f2efe8', ambient=.5)
        m = self.half / 135; p.camera_position = [(6 * m, -150 * m, 185 * m), (0, 0, -4 * m), (0, 0, 1)]; p.camera.view_angle = 40

    def scene(self, t):
        i = min(np.searchsorted(self.times, t, side='right') - 1, len(self.times) - 2); f = np.clip((t - self.times[i]) / (self.times[i + 1] - self.times[i]), 0, 1)
        z = ((1 - f) * self.level[i] + f * self.level[i + 1])
        self.grid['level'] = 100 * z.ravel(order='F'); self.grid.points = np.column_stack([self.flat[:, :2], self.scale * z.ravel(order='F')])
        h = self.history
        for n, g in enumerate(self.lock.gates):
            o = float(np.interp(t, h['time'], h['gates'][n]['opening']))
            for m, (plan, z0, z1) in enumerate(leaves(g, self.lock, o)):
                self.p.add_mesh(prism(plan, max(z0, -3), z1), color=ORANGE, ambient=.4, name=f'gate{n}{m}', reset_camera=False)
        if self.case.hull.kind != 'none':
            at = -self.centre(t); inside = bool(abs(at) < self.half - self.case.hull.length / 2 + 6)
            up, trim = (float(np.interp(t, self.rise[0], q)) for q in self.rise[1:3]) if self.rise is not None else (0., 0.)
            for body, rest in ((self.hull, self.shape), (self.house, self.rest)):
                body.points = vc.place(rest, -up, trim, self.case.offset) + [at, 0, 0]
            self.body.SetVisibility(inside); self.cabin.SetVisibility(inside)
        self.p.render()
        return self.p.screenshot(return_img=True)

    def panel(self, inches, dpi=100):
        c, k, h = self.case, self.lock, self.history
        fig = self.fig = plt.figure(figsize=inches, dpi=dpi, facecolor=PAPER)
        fig.text(.04, .965, 'Workboat passing through a lock' if c.hull.kind == 'workboat' else 'Lock operation', size=23, weight='bold', color=INK, va='top')
        kinds = ' and '.join(dict.fromkeys(g.kind for g in k.gates))
        fig.text(.04, .905, f'Chamber {k.length:.0f} m by {k.width:.1f} m, {kinds} gates in orange' + ((f'; {c.hull.length:.0f} m boat' + (', stopping inside' if c.speeds and c.speeds[-1][1] == 0 or any(v == 0 for _, v in c.speeds) else f' at {c.speed:.1f} m/s')) if c.speed else ''), size=14.5, color=MUTED, va='top')
        self.image = fig.add_axes([0, .335, 1, .53]); self.image.axis('off')
        m = matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(*self.range), WATER)
        cb = fig.colorbar(m, cax=fig.add_axes([.7, .345, .25, .014]), orientation='horizontal'); cb.outline.set_visible(False)
        cb.set_ticks([self.range[0], 0, self.range[1]], labels=[f'{self.range[0]} cm', '0', f'+{self.range[1]} cm']); cb.ax.tick_params(labelsize=11.5, colors=MUTED, length=0)
        fig.text(.04, .347, f'Water level changes drawn {self.scale:g} times larger' if self.scale != 1 else 'Water levels drawn to scale', size=12, color=MUTED)
        ax = fig.add_axes([.09, .09, .87, .185], facecolor=PAPER); n = 2 * int(4 / (self.times[1] - self.times[0])) + 1; y = self.y = np.convolve(np.pad(self.trace, n // 2, 'edge'), np.ones(n) / n, 'valid')
        ax.plot(self.times, self.trace, color='#c9d6de', lw=1.2, zorder=0)
        self.stop = self.times[-1]
        pad = .25 * np.ptp(y) + .3; ax.set(xlim=(0, self.stop), ylim=(self.trace.min() - pad, self.trace.max() + pad)); ax.tick_params(colors=MUTED, labelsize=12, length=0)
        ax.axhline(0, color='#b9bdb8', lw=1)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_xlabel('Seconds', color=MUTED, size=12.5); fig.text(.04, .287, 'Water level at the orange post, halfway along the chamber, cm' + (' (smoothed; raw in grey)' if n > 1 else ''), size=14, color=INK, weight='bold')
        self.line, = ax.plot([], [], color=BLUE, lw=3); self.dot, = ax.plot([], [], 'o', color=BLUE, ms=9); self.artist = None

    def frame(self, t):
        img = self.scene(t)
        if self.artist is None:
            self.artist = self.image.imshow(img, interpolation='none', aspect='auto')
        else:
            self.artist.set_data(img)
        x = np.append(self.times[self.times < t], t)
        self.line.set_data(x, np.interp(x, self.times, self.y)); self.dot.set_data([t], [np.interp(t, self.times, self.y)]); self.fig.canvas.draw()
        return np.asarray(self.fig.canvas.buffer_rgba())[:, :, :3]


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('folder'); a.add_argument('--output', default='lockage.mp4'); a.add_argument('--still', type=float)
    a.add_argument('--exaggeration', type=float, default=0., help='default 10, or 1 when the lock changes water levels'); a.add_argument('--speedup', type=float, default=12.); a.add_argument('--fps', type=int, default=30)
    a = a.parse_args(); w = h = 1080
    movie = Movie(a.folder, a.exaggeration, (w, round(.53 * h))); movie.panel((w / 100, h / 100))
    if a.still is not None:
        plt.imsave(a.output, movie.frame(a.still)); return
    out = Path(a.output); part = out.with_name(out.stem + '.part.mp4')
    pipe = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{w}x{h}', '-r', str(a.fps), '-i', '-',
                             '-vf', 'tpad=stop_mode=clone:stop_duration=1.5', '-c:v', 'libx264', '-crf', '18', '-preset', 'veryfast', '-pix_fmt', 'yuv420p',
                             '-movflags', '+faststart', str(part)], stdin=subprocess.PIPE)
    for i in range(math.ceil(movie.stop / a.speedup * a.fps)):
        pipe.stdin.write(movie.frame(i / a.fps * a.speedup).tobytes())
    pipe.stdin.close()
    if pipe.wait():
        raise RuntimeError('ffmpeg failed')
    part.rename(out)


if __name__ == '__main__':
    main()
