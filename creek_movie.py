# SPDX-License-Identifier: GPL-3.0-or-later
"""Three-dimensional pictures and films of a creek run (creek_sph.py).

    python creek_movie.py FOLDER OUTPUT.mp4 [--width 1920] [--workers 2] [--only 0,300,600]
"""
import argparse
import subprocess
import tempfile
from multiprocessing import get_context
from pathlib import Path

import numpy as np

import creek_sph as creek

FPS = 30
CELL = .09                                                                       # m, grid the water surface is drawn from


def shade(z, e, sun=(-.45, -.62, .64)):
    """Sun shadows and sky light on a height map, baked once: 0 dark, 1 lit; and how open each place is to the sky."""
    from scipy.ndimage import gaussian_filter, map_coordinates
    sx, sy, sz = np.array(sun) / np.linalg.norm(sun); flat = np.hypot(sx, sy); lit = np.ones(z.shape); I, J = np.meshgrid(*(np.arange(n) for n in z.shape), indexing='ij')
    for step in np.arange(1.5, 90, 1.5):
        up = map_coordinates(z, [I + sx / flat * step, J + sy / flat * step], order=1, mode='nearest'); lit = np.minimum(lit, np.clip(1 - (up - z - step * e * sz / flat) / .12, 0, 1))
    sky = sum(np.clip(.5 + (z - gaussian_filter(z, s)) / (s * e * .9), 0, 1) for s in (3, 8, 20)) / 3; return gaussian_filter(lit, 1), np.clip(sky * 1.25, .25, 1)


def ball(n=2):
    import pyvista as pv
    s = pv.Icosphere(radius=1, nsub=n); return np.asarray(s.points), s.faces.reshape(-1, 4)[:, 1:]


def spin(axis, angle):
    """Rotation matrices about unit axes."""
    K = np.zeros((len(axis), 3, 3)); K[:, 0, 1], K[:, 0, 2], K[:, 1, 0], K[:, 1, 2], K[:, 2, 0], K[:, 2, 1] = -axis[:, 2], axis[:, 1], axis[:, 2], -axis[:, 0], -axis[:, 1], axis[:, 0]; s, c = np.sin(angle)[:, None, None], np.cos(angle)[:, None, None]; return np.eye(3) + s * K + (1 - c) * K @ K


class Scene:
    def __init__(self, folder, size):
        import pyvista as pv
        from scipy.ndimage import gaussian_filter
        pv.OFF_SCREEN = True; self.pv = pv; self.folder = Path(folder); t = self.t = dict(np.load(self.folder / 'terrain.npz')); self.case = creek.load(self.folder / 'case.json'); self.x, self.y = t['x'], t['y']; self.e = self.x[1] - self.x[0]; rng = np.random.default_rng(5); self.slope = self.case['channel']['slope']
        self.top = t['rock'] + t['gravel']; p = self.p = pv.Plotter(off_screen=True, window_size=size, lighting='none'); p.set_background('#0d1420', top='#5d7fa3'); p.enable_anti_aliasing('ssaa')
        p.add_light(pv.Light(position=(-45, -62, 70), focal_point=(0, 0, 0), color='#fff1d8', intensity=.85, light_type='scene light')); p.add_light(pv.Light(position=(40, 60, 50), focal_point=(0, 0, 0), color='#a9c8ff', intensity=.28, light_type='scene light')); p.add_light(pv.Light(light_type='headlight', intensity=.18))
        self.lit, self.sky = shade(self.top, self.e); self.paint = self.granite(rng); self.ground = None; self.water = self.spray = self.stones = None
        d = self.t['cobbles'][:, 3]; m = len(d); self.unit, self.face = ball(2); self.axes = np.stack([d / 2 * rng.uniform(1, 1.3, m), d / 2 * rng.uniform(.85, 1.05, m), d / 2 * rng.uniform(.68, .9, m)], 1); w = rng.normal(size=(m, 3)); w[:, :2] *= .25; self.turn = spin(w / np.linalg.norm(w, axis=1)[:, None], rng.uniform(0, 2 * np.pi, m)); tone = rng.uniform(0, 1, (m, 1)); self.tint = (np.array([150, 118, 88]) * (1 - tone) + np.array([186, 176, 160]) * tone) * rng.uniform(.75, 1.08, (m, 1)); self.lump = 1 + .07 * np.sin(self.unit @ rng.normal(0, 3, (3, 6))).sum(1) / 2
        self.skirt(); self.trees(rng); self.home = None

    def granite(self, rng):
        from scipy.ndimage import gaussian_filter
        s = self.top.shape; a = creek.smooth(rng, s, .1, self.e)[..., None]; b = creek.smooth(rng, s, .8, self.e)[..., None]; c = creek.smooth(rng, s, 2.5, self.e)[..., None]; fine = rng.normal(0, 1, (*s, 1)); crack = np.clip(1 - abs(creek.smooth(rng, s, .55, self.e)) / .07, 0, 1)[..., None]; col = np.array([172, 168, 162]) + 11 * a + 9 * b + 9 * fine - 26 * crack + c * np.array([10, 7, 2.]); y = (self.y - self.t['middle'][:, None]); high = np.clip((self.top + self.slope * (self.x[:, None] - 5.5) - .55) / .5, 0, 1)[..., None]          # lichen and moss above the usual water line
        moss = np.clip(b * .6 + c * .6 + .1, 0, 1) * high; col = col * (1 - .55 * moss) + np.array([92, 104, 58]) * .55 * moss; col = col * (1 - .25 * high) + np.array([96, 92, 88]) * .25 * high; return col

    def add(self, points, faces, colors, old=None, **k):
        pv = self.pv; m = pv.PolyData(points, np.c_[np.full(len(faces), 3), faces].ravel()) if faces is not None else pv.PolyData(points); m['c'] = np.clip(colors, 0, 255).astype('u1')
        if old is not None:
            self.p.remove_actor(old, render=False)
        return self.p.add_mesh(m, scalars='c', rgb=True, show_scalar_bar=False, render=False, reset_camera=False, **k)

    def grid_faces(self, nx, ny):
        i = np.arange(nx * ny).reshape(nx, ny); a, b, c, d = i[:-1, :-1].ravel(), i[1:, :-1].ravel(), i[1:, 1:].ravel(), i[:-1, 1:].ravel(); return np.r_[np.c_[a, b, c], np.c_[a, c, d]]

    def bed(self, gravel, wet, cut=None):
        """Rock and gravel, darker where wet."""
        from scipy.ndimage import zoom
        z = self.t['rock'] + gravel; g = np.clip(gravel / .025, 0, 1)[..., None]; rng = np.random.default_rng(1)
        if not hasattr(self, 'pebble'):
            q = rng.uniform(0, 1, (*z.shape, 1)); self.pebble = np.array([122, 106, 90]) * (.65 + .6 * q)
        c = self.paint * (1 - g) + self.pebble * g; c = c * (1 - .38 * wet[..., None]); c = c * (.36 + .4 * self.sky + .5 * self.lit * self.sky ** .5)[..., None]; X, Y = np.meshgrid(self.x, self.y, indexing='ij')
        if not hasattr(self, 'gf'):
            self.gf = self.grid_faces(*z.shape)
        if cut is not None:                                                    # the same map, squeezed to start at the slice, with a rock face below it
            from scipy.ndimage import map_coordinates
            a = cut(X); f = (Y - Y[0, 0]) / (Y[0, -1] - Y[0, 0]); Y = a + (Y[0, -1] - a) * f ** 1.6; at = [(X - self.x[0]) / self.e, (Y - self.y[0]) / self.e]; z = map_coordinates(z, at, order=1, mode='nearest'); c = np.stack([map_coordinates(c[..., q], at, order=1, mode='nearest') for q in range(3)], -1)
            n, k = len(self.x), 16; f = np.linspace(0, 1, k); P = np.stack([np.repeat(self.x[:, None], k, 1), np.repeat(Y[:, :1], k, 1), z[:, :1] * (1 - f[None]) + (-self.slope * self.x[:, None] - 2.9) * f[None]], -1).reshape(-1, 3); band = 1 + .1 * np.sin((P[:, 2] + .08 * P[:, 0]) * 9 + np.sin(P[:, 0] * 1.3)) + np.random.default_rng(2).normal(0, .05, len(P)); g0 = np.clip(map_coordinates(gravel, [at[0][:, 0], at[1][:, 0]], order=1), 0, 1)
            col = np.array([104, 99, 97]) * band[:, None] * np.linspace(1, .3, k)[None].repeat(n, 0).reshape(-1, 1); k0 = (P[:, 2].reshape(n, k) > (z[:, 0] - g0)[:, None] - 1e-6).ravel() & (np.repeat(g0, k) > .02); col[k0] = [128, 112, 94]; self.face_ = self.add(P, self.grid_faces(n, k), col, getattr(self, 'face_', None), ambient=.6, diffuse=.5)
        self.ground = self.add(np.c_[X.ravel(), Y.ravel(), z.ravel()], self.gf, c.reshape(-1, 3), self.ground, smooth_shading=True, ambient=.28, diffuse=.85, specular=.04)

    def skirt(self):
        z = self.top; low = z.min() - 1.2; e = []; X, Y = self.x, self.y
        for a, b, h in ((X, np.full(len(X), Y[0]), z[:, 0]), (X, np.full(len(X), Y[-1]), z[:, -1]), (np.full(len(Y), X[0]), Y, z[0]), (np.full(len(Y), X[-1]), Y, z[-1])):
            n = len(a); k = 14; f = np.linspace(0, 1, k); P = np.stack([np.repeat(a[:, None], k, 1), np.repeat(b[:, None], k, 1), h[:, None] + (low - h[:, None]) * f], -1).reshape(-1, 3); band = 1 + .13 * np.sin(P[:, 2] * 5 + .8 * np.sin(P[:, 0] * .9 + P[:, 1])) + .05 * np.sin(P[:, 0] * 7 + P[:, 2] * 3); e.append((P, self.grid_faces(n, k), np.array([98, 93, 90]) * band[:, None] * np.linspace(1, .45, k)[None].repeat(n, 0).reshape(-1, 1)))
        self.sides = [self.add(*q, ambient=.45, diffuse=.6) for q in e]

    def trees(self, rng):
        """A few conifers on the far bank."""
        P, F, C = [], [], []; n = 0
        for _ in range(34):
            x = rng.uniform(.5, 41.5); y = rng.uniform(10.7, 11.8) if rng.uniform() < 2 else 0; i, j = int(x / self.e), int(y / self.e)
            H = rng.uniform(2.2, 5.5) * (1 if y > 6 else .3); z = self.top[i, j] - .1; k = 11; a = np.linspace(0, 2 * np.pi, k, endpoint=False); green = np.array([44, 78, 40]) * rng.uniform(.7, 1.35)
            P.append(np.r_[np.c_[x + .035 * H * np.cos(a), y + .035 * H * np.sin(a), np.full(k, z)], np.c_[x + .02 * H * np.cos(a), y + .02 * H * np.sin(a), np.full(k, z + .3 * H)]]); F.append(np.array([[q, (q + 1) % k, k + q] for q in range(k)] + [[(q + 1) % k, k + (q + 1) % k, k + q] for q in range(k)]) + n); C.append(np.tile([74, 52, 36], (2 * k, 1))); n += 2 * k
            for lay in range(9):
                f = lay / 9; r = .19 * H * (1 - f) ** .9 + .03; b = z + H * (.16 + .8 * f); jag = 1 + .22 * (np.arange(2 * k) % 2 * 2 - 1); a2 = np.linspace(0, 2 * np.pi, 2 * k, endpoint=False) + rng.uniform(0, 1); P.append(np.r_[np.c_[x + r * jag * np.cos(a2), y + r * jag * np.sin(a2), np.full(2 * k, b) - .04 * H * (jag - 1)], [[x, y, b + .21 * H * (1 - .4 * f)]]]); F.append(np.array([[q, (q + 1) % (2 * k), 2 * k] for q in range(2 * k)]) + n); C.append(np.r_[np.tile(green * (.7 + .07 * lay), (2 * k, 1)), [green * (1. + .07 * lay)]]); n += 2 * k + 1
        self.add(np.concatenate(P), np.concatenate(F), np.concatenate(C), ambient=.35, diffuse=.8, smooth_shading=False)

    def cobbles(self, s, glow=0., cut=None):
        ok = s[:, 2] > -90
        if cut is not None:
            ok = ok & (s[:, 1] > cut(s[:, 0]))
        self.home = s.copy() if self.home is None else self.home; d = (s - self.home) * ok[:, None]; far = np.linalg.norm(d, axis=1); a = np.cross([0, 0, 1.], d) + [1e-9, 0, 0]; a /= np.linalg.norm(a, axis=1)[:, None]; turn = spin(a, far / self.axes.mean(1)) @ self.turn; gone = far > .1          # each stone turned as far as it has rolled
        P = np.einsum('mij,mvj->mvi', turn, (self.unit * self.lump[:, None])[None] * self.axes[:, None]) + s[:, None]; i, j = np.clip((s[:, 0] / self.e).astype(int), 0, len(self.x) - 1), np.clip((s[:, 1] / self.e).astype(int), 0, len(self.y) - 1); light = (.55 + .5 * self.lit[i, j])[:, None]; c = self.tint * light; c[gone] = c[gone] * (1 - glow) + np.array([255, 120, 30]) * glow; P, c = P[ok], c[ok]; v = len(self.unit); F = (self.face[None] + (np.arange(len(P)) * v)[:, None, None]).reshape(-1, 3); self.stones = self.add(P.reshape(-1, 3), F, np.repeat(c, v, 0), self.stones, smooth_shading=True, ambient=.3, diffuse=.8, specular=.12, specular_power=12)

    def flow(self, w, gravel, look=0., cut=None):
        """Draw the water's surface. look 0 natural, 1 coloured by speed; cut(x) slices away everything nearer than that y."""
        from scipy.ndimage import gaussian_filter, map_coordinates
        c = CELL; hill = self.slope; X, Y = self.x[-1] + self.e / 2, self.y[-1] + self.e / 2; base = -1.5; shape = (int(X / c) + 4, int(Y / c), int(3.4 / c)); at = np.c_[w[:, 0] / c + 1, w[:, 1] / c, (w[:, 2] + hill * w[:, 0] - base) / c] - .5; ok = ((at > 0) & (at < np.array(shape) - 1.01)).all(1); at, v = at[ok], w[ok, 3]; lo = at.astype(int); f = at - lo; flat = np.zeros((3, int(np.prod(shape))), 'f4'); size = self.case['size'] ** 3 / c ** 3
        for a in (0, 1):
            for b in (0, 1):
                for d in (0, 1):
                    q = ((lo[:, 0] + a) * shape[1] + lo[:, 1] + b) * shape[2] + lo[:, 2] + d; k = abs(1 - a - f[:, 0]) * abs(1 - b - f[:, 1]) * abs(1 - d - f[:, 2]) * size
                    for z, m in enumerate((k, k * v, k * v * v)):
                        flat[z] += np.bincount(q, m, flat.shape[1]).astype('f4')
        full, mean, square = (gaussian_filter(q.reshape(shape), 1.05, truncate=2.5) for q in flat); wide = [gaussian_filter(q, 1.3, truncate=2) for q in (full, mean, square)]; speed = wide[1] / np.maximum(wide[0], 1e-3); rough = np.sqrt(np.maximum(wide[2] / np.maximum(wide[0], 1e-3) - speed ** 2, 0))
        gx, gy = np.meshgrid((np.arange(shape[0]) - .5) * c, (np.arange(shape[1]) + .5) * c, indexing='ij'); ground = map_coordinates(self.t['rock'] + gravel, [gx / self.e - .5, gy / self.e - .5], order=1, mode='nearest'); level = (np.arange(shape[2]) + .5) * c + base; under = np.clip((ground + hill * gx)[..., None] - level + .35 * c, 0, c) / c; field = np.maximum(full, under * .95 * (gaussian_filter(full, 1.5) > .02))
        field = np.maximum.accumulate(field[:, :, ::-1], 2)[:, :, ::-1]                                   # solid from the surface down: no pockets, no underside
        near = map_coordinates(full, at.T, order=1); drop = w[ok]; drop = drop[(near < .3) & (drop[:, 2] - map_coordinates(ground, [at[:, 0], at[:, 1]], order=1, mode='nearest') > .2) & (drop[:, 3] > .8)]
        if cut is not None:
            field = field * np.clip((gy - cut(gx)) / c + .5, 0, 1)[..., None]; drop = drop[drop[:, 1] > cut(drop[:, 0])]
        g = self.pv.ImageData(dimensions=shape, spacing=(c, c, c), origin=(-.5 * c, .5 * c, base + .5 * c)); g['f'] = field.ravel('F'); m = g.contour([.5], 'f', method='flying_edges')
        P = np.asarray(m.points).copy(); P[:, 2] -= hill * P[:, 0]; m.points = P; z = self.t['rock'] + gravel; gone = np.hypot(*np.gradient(gaussian_filter(z, 1.5), self.e)); here = lambda a, P: map_coordinates(a, [P[:, 0] / self.e - .5, P[:, 1] / self.e - .5], order=1, mode='nearest')
        m['clear'] = (P[:, 2] - here(z, P)) / np.sqrt(1 + here(gone, P) ** 2); m['clear'] = np.minimum(m['clear'], .03 + .5 * (map_coordinates(wide[0], [P[:, 0] / c + .5, P[:, 1] / c - .5, (P[:, 2] + hill * P[:, 0] - base) / c - .5], order=1, mode='nearest') - .3)); m = m.clip_scalar('clear', value=.03, invert=False).extract_surface(algorithm='dataset_surface').triangulate().smooth_taubin(n_iter=14, pass_band=.12, feature_smoothing=False, boundary_smoothing=True)          # trimmed along a smooth line where it meets the rock
        P = np.asarray(m.points); F = m.faces.reshape(-1, 4)[:, 1:]; depth = P[:, 2] - here(z, P); face = np.zeros(len(P), bool) if cut is None else P[:, 1] < cut(P[:, 0]) + .6 * c; at = [P[:, 0] / c + .5, P[:, 1] / c - .5, (P[:, 2] + hill * P[:, 0] - base) / c - .5]; v, r = (map_coordinates(q, at, order=1, mode='nearest') for q in (speed, rough))
        n = self.pv.PolyData(P, np.c_[np.full(len(F), 3), F].ravel()).compute_normals(cell_normals=False, consistent_normals=False, auto_orient_normals=False, split_vertices=False)['Normals']; eye = np.array(self.p.camera.position) - P; eye /= np.linalg.norm(eye, axis=1)[:, None]; facing = abs((n * eye).sum(1)); sheen = .03 + .75 * (1 - facing) ** 4
        speck = np.random.default_rng(int(v.sum() * 10) % 9999).uniform(.75, 1.15, len(P)); foam = np.clip((r - .28) / .55, 0, 1) * speck + np.clip((v - 2.4) / 2.2, 0, 1) * .55; foam = np.clip(foam, 0, 1)[:, None] ** .8; deep = (1 - np.exp(-1.7 * np.clip(depth, 0, 3)))[:, None]; col = np.array([96, 134, 116]) * (1 - deep) + np.array([18, 66, 74]) * deep; col = col * (1 - sheen[:, None]) + np.array([176, 205, 232]) * sheen[:, None]; col = col * (1 - foam) + np.array([240, 247, 250]) * foam; alpha = np.clip(.18 + .72 * deep[:, 0] + .5 * sheen, 0, .93); alpha = alpha * (1 - foam[:, 0]) + .96 * foam[:, 0]
        if look > 0:
            hot = ramp(v / 4.5); col = col * (1 - look) + hot * look; alpha = alpha * (1 - look) + np.where(face, 1, .82) * look
        alpha[face] = np.maximum(alpha[face], .92); self.water = self.add(P, F, np.c_[col, 255 * alpha], self.water, smooth_shading=True, ambient=.42 + .25 * look, diffuse=.65 - .2 * look, specular=.55 * (1 - look), specular_power=45)
        if self.spray is not None:
            self.p.remove_actor(self.spray, render=False); self.spray = None
        if len(drop):
            q = np.repeat([[238, 245, 250]], len(drop), 0) * (1 - look) + ramp(drop[:, 3] / 4.5) * look; self.spray = self.add(drop[:, :3], None, np.c_[q, np.full(len(drop), 190)], style='points', point_size=self.p.window_size[0] / 640, lighting=False)

    def wetness(self, w):
        """How wet each patch of rock is: under water or splashed."""
        from scipy.ndimage import gaussian_filter, zoom
        a = np.zeros((len(self.x), len(self.y))); i, j = np.clip((w[:, 0] / self.e).astype(int), 0, a.shape[0] - 1), np.clip((w[:, 1] / self.e).astype(int), 0, a.shape[1] - 1); a[i, j] = 1; return np.clip(gaussian_filter(a, 4) * 5, 0, 1)


SPEED = np.array([[0, 9, 26, 66], [.2, 20, 74, 140], [.42, 30, 140, 186], [.62, 88, 200, 190], [.8, 214, 232, 150], [1, 255, 250, 214]])


def ramp(q):
    """Speed colours, dark to bright."""
    q = np.clip(q, 0, 1); return np.stack([np.interp(q, SPEED[:, 0], SPEED[:, k]) for k in (1, 2, 3)], -1)


class Frames:
    """Any frame of a run, in any order."""
    def __init__(self, folder):
        self.f = open(Path(folder) / 'run.frames', 'rb'); f = self.f; self.nx, self.ny, m = map(int, np.fromfile(f, 'i4', 3)); f.seek(4 * m, 1); end = Path(f.name).stat().st_size; self.at, self.t = [], []
        while f.tell() < end:
            p = f.tell(); t = np.fromfile(f, 'f4', 1); q = np.fromfile(f, 'i4', 2)
            if len(q) < 2:
                break
            n, m = map(int, q); f.seek(8 * n + 12 * m + 2 * self.nx * self.ny, 1)
            if f.tell() <= end:
                self.at.append(p); self.t.append(float(t[0]))
        self.t = np.array(self.t)

    def get(self, t):
        f = self.f; f.seek(self.at[int(abs(self.t - t).argmin())]); t = np.fromfile(f, 'f4', 1); n, m = map(int, np.fromfile(f, 'i4', 2)); w = np.fromfile(f, 'i2', 4 * n).reshape(-1, 4) / np.array([500, 500, 500, 1000.]); s = np.fromfile(f, 'f4', 3 * m).reshape(-1, 3).astype(float); g = np.fromfile(f, 'i2', self.nx * self.ny).reshape(self.nx, self.ny) / 20000; return float(t[0]), w, s, g


# ---- the film ----
# seconds of film, camera, what it looks at, view angle; the camera glides through them
SHOTS = [
    dict(name='flight', start=0., stop=12.5, rate=1., look=0., keys=[(0, (47.5, 3.0, 1.2), (36, 6.2, -2.6), 44), (4, (38.2, 3.6, -.15), (30, 6.4, -2.0), 46), (8, (29.8, 3.9, .7), (20.5, 6.3, -1.2), 46), (12.5, (20.5, 2.6, 3.4), (10.5, 6.4, -.7), 48)]),
    dict(name='close', start=12.5, stop=19., rate=.4, look=0., keys=[(12.5, (24.6, 4.6, -.35), (20.6, 6.9, -1.55), 44), (19, (24.4, 8.3, .15), (20.7, 6.3, -1.6), 40)]),
    dict(name='slice', start=19., stop=30., rate=1., look=1., keys=[(19, (12.5, -4.2, 1.5), (12.8, 7, -1.1), 42), (25.5, (29.5, -4.6, .3), (29, 7, -2.5), 42), (30, (24, -19, 7.5), (22.5, 6.5, -1.8), 42)])]


def glide(keys, t):
    from scipy.interpolate import PchipInterpolator
    k = [q[0] for q in keys]; v = np.array([[*q[1], *q[2], q[3]] for q in keys]); u = np.clip(t, k[0], k[-1])
    if len(k) == 2:
        f = (u - k[0]) / (k[1] - k[0]); f = f * f * (3 - 2 * f) * .5 + f * .5; a = v[0] + (v[1] - v[0]) * f
    else:
        a = PchipInterpolator(k, v)(u)
    return a[:3], a[3:6], float(a[6])


def label(im, shot, t, case, size):
    """Quiet captions, and the speed scale for the sliced shot."""
    from PIL import Image, ImageDraw, ImageFont
    im = Image.fromarray(im).convert('RGB'); over = Image.new('RGBA', im.size, (0, 0, 0, 0)); d = ImageDraw.Draw(over); s = size[1] / 1080

    def font(px, weight='Medium'):
        for name in (f'/usr/share/fonts/opentype/inter/Inter-{weight}.otf', 'DejaVuSans.ttf'):
            try:
                return ImageFont.truetype(name, int(px * s))
            except OSError:
                pass
        return ImageFont.load_default()
    fade = lambda a, b: int(255 * np.clip(min((t - a) / .6, (b - t) / .6), 0, 1)); m = 70 * s

    def words(x, y, big, small, a):
        for k in (2, 1):
            d.text((x + k * s, y + k * s), big, font=font(46, 'SemiBold'), fill=(0, 0, 0, a // 3)); d.text((x + k * s, y + 58 * s + k * s), small, font=font(27), fill=(0, 0, 0, a // 3))
        d.text((x, y), big, font=font(46, 'SemiBold'), fill=(255, 255, 255, a)); d.text((x, y + 58 * s), small, font=font(27), fill=(225, 235, 242, a))
    c = case['channel']; y = size[1] - 170 * s
    if shot['name'] == 'flight':
        words(m, y, case['name'].split(',')[0], f"{case['flow']:g} m³/s down an {c['slope'] * 100:.0f}% bedrock channel", fade(.8, 6.5))
    elif shot['name'] == 'close':
        words(m, y, 'One step, slowed down', 'Water dives to the pool floor and rolls back', fade(shot['start'] + .3, shot['stop']))
    else:
        a = fade(shot['start'] + .3, 29.9); words(m, y, 'Sliced along the middle', 'Colour shows speed. Orange stones have moved.', a); w, h = 430 * s, 16 * s; x0 = size[0] - m - w; y0 = y + 26 * s
        for q in range(int(w)):
            d.line([(x0 + q, y0), (x0 + q, y0 + h)], fill=(*map(int, ramp(q / w)), a))
        for v in (0, 1.5, 3, 4.5):
            d.text((x0 + w * v / 4.5, y0 + h + 8 * s), f'{v:g}' + (' m/s' if v == 4.5 else ''), font=font(24), fill=(235, 242, 246, a), anchor='ma' if v < 4.5 else 'ma')
    out = Image.alpha_composite(im.convert('RGBA'), over).convert('RGB'); dark = np.clip(min(t / .7, (30 - t) / .8), 0, 1); return np.asarray(out) if dark >= 1 else (np.asarray(out) * dark).astype('u1')


def draw(scene, reel, t, start):
    """One frame of the film, t seconds in."""
    from scipy.ndimage import map_coordinates
    shot = next(q for q in SHOTS if t < q['stop'] or q is SHOTS[-1]); inside = t - shot['start']; when = start + dict(flight=17., close=27., slice=19.)[shot['name']] + inside * shot['rate']; when = min(when, reel.t[-1]); S = scene; h = S.case['size'] / 2; at = np.meshgrid((np.arange(len(S.x)) + .5) * S.e / h - .5, (np.arange(len(S.y)) + .5) * S.e / h - .5, indexing='ij')
    k = int(np.searchsorted(reel.t, when, side='right') - 1); k = max(k, 0); _, w, s, g = reel.get(reel.t[k]); g = map_coordinates(g, at, order=1, mode='nearest')
    if S.home is None:
        S.home = reel.get(start)[2]
    pos, look, angle = glide(shot['keys'], t); cam = S.p.camera; cam.position = tuple(pos); cam.focal_point = tuple(look); cam.up = (0, 0, 1); cam.view_angle = angle; cam.clipping_range = (.05, 150); cut = (lambda x: np.interp(x, S.x, S.t['middle']) - .15) if shot['look'] else None
    if not hasattr(S, 'wet'):
        S.wet = np.max([S.wetness(reel.get(q)[1]) for q in np.linspace(start, reel.t[-1], 6)], 0)
    S.bed(g, S.wet, cut); S.cobbles(s, shot['look'], cut); S.sides[0].SetVisibility(not shot['look'])
    if not shot['look'] and getattr(S, 'face_', None) is not None:
        S.p.remove_actor(S.face_, render=False); S.face_ = None
    S.flow(w, g, shot['look'], cut); S.p.render(); return label(S.p.screenshot(return_img=True), shot, t, S.case, tuple(S.p.window_size))


def part(job):
    folder, output, size, numbers, start = job; scene, reel = Scene(folder, size), Frames(folder); wait = Path(output).with_suffix('.part.mp4'); p = subprocess.Popen(['ffmpeg', '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{size[0]}x{size[1]}', '-r', str(FPS), '-i', '-', '-c:v', 'libx264', '-crf', '18', '-preset', 'medium', '-pix_fmt', 'yuv420p', '-r', str(FPS), str(wait)], stdin=subprocess.PIPE)
    for k in numbers:
        p.stdin.write(np.ascontiguousarray(draw(scene, reel, k / FPS, start)).tobytes())
    p.stdin.close()
    if p.wait():
        raise RuntimeError('ffmpeg failed')
    wait.rename(output); return str(output)


def film(folder, output, width=1920, workers=2, seconds=30):
    """The whole film, in pieces so that a stopped render can carry on."""
    folder, output = Path(folder), Path(output); size = (width, width * 9 // 16); start = max(float(Frames(folder).t[-1]) - 30, 0); store = output.with_suffix('.parts'); store.mkdir(parents=True, exist_ok=True); n = seconds * FPS; pieces = [range(a, min(a + 45, n)) for a in range(0, n, 45)]; jobs = [(str(folder), str(store / f'{k:03d}.mp4'), size, q, start) for k, q in enumerate(pieces)]; todo = [q for q in jobs if not Path(q[1]).exists()]
    with get_context('spawn').Pool(workers, maxtasksperchild=1) as pool:
        for k, name in enumerate(pool.imap_unordered(part, todo)):
            print(f'{k + 1} of {len(todo)} pieces done', flush=True)
    (store / 'list.txt').write_text(''.join(f"file '{Path(q[1]).name}'\n" for q in jobs)); subprocess.run(['ffmpeg', '-v', 'error', '-y', '-f', 'concat', '-safe', '0', '-i', str(store / 'list.txt'), '-c', 'copy', '-movflags', '+faststart', str(output)], check=True); return output


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('folder'); p.add_argument('output'); p.add_argument('--width', type=int, default=1920); p.add_argument('--workers', type=int, default=2); p.add_argument('--only', help='film frame numbers to save as pictures instead, for a look first'); a = p.parse_args()
    if a.only:
        from PIL import Image
        S, R = Scene(a.folder, (a.width, a.width * 9 // 16)), Frames(a.folder)
        for k in map(int, a.only.split(',')):
            Image.fromarray(draw(S, R, k / FPS, max(float(R.t[-1]) - 30, 0))).save(f'{a.output}-{k:04d}.png')
    else:
        print('Saved', film(a.folder, a.output, a.width, a.workers))
