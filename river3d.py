# SPDX-License-Identifier: GPL-3.0-or-later
"""Three-dimensional river flow and suspended sand on real ground.

A 2D run (river2d.py) gives the water surface. This lays layers of cells between that surface and the bed,
writes an OpenFOAM case for the steady turbulent flow, and then carries sand through the finished flow:

    div(C (u - ws k)) = div(nut/S grad C)

At the bed sand is picked up at E ws and settles at ws times the concentration beside the bed. E is van Rijn's
near-bed concentration for the drag on the grains. The lid is held where the 2D run puts the water surface;
the pressure left on it says how far that is off.
"""
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

G, KAPPA, EXCESS, NU, CMU, SCHMIDT = 9.81, .41, 1.65, 1e-6, .09, 1.


def layers(n, first=.012):
    """Heights of layer edges, 0 at the bed to 1 at the surface, growing evenly from the first layer."""
    lo, hi = 1., 3.
    for _ in range(80):
        r = (lo + hi) / 2; s = n if abs(r - 1) < 1e-12 else (r ** n - 1) / (r - 1); lo, hi = (r, hi) if first * s < 1 else (lo, r)
    if first * n >= 1:
        return np.linspace(0, 1, n + 1)
    e = np.r_[0, np.cumsum(first * r ** np.arange(n))]; return e / e[-1]


@dataclass
class Mesh:
    """Columns of cells. Cell number = column x layers + layer, counted up from the bed."""
    points: np.ndarray
    faces: np.ndarray            # four corners each, inside faces first
    owner: np.ndarray
    neighbour: np.ndarray
    patches: dict                # name -> (first face, count)
    column: np.ndarray           # [i, j] -> column number, -1 outside
    where: np.ndarray            # column -> i, j
    edges: np.ndarray            # layer edges as shares of depth
    dx: float
    bottom: np.ndarray = field(default=None)   # bed height of each column
    depth: np.ndarray = field(default=None)

    @property
    def cells(self):
        return len(self.where) * (len(self.edges) - 1)

    def area(self):
        """Face centres and area vectors; a face is split into two triangles."""
        p = self.points[self.faces]; a = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]) / 2; b = np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]) / 2
        return p.mean(1), a + b

    def centres(self):
        n = len(self.edges) - 1; mid = (self.edges[1:] + self.edges[:-1]) / 2; i, j = self.where.T
        z = self.bottom[:, None] + self.depth[:, None] * mid; return z, np.outer(self.depth, np.diff(self.edges)) * self.dx ** 2


def build(x, y, bed, surface, wet, ends, n=20, first=.012, thin=.6):
    """Mesh the wet cells. x, y: cell centres on an even grid. ends(i, j, side) names the patch on an open side of a cell."""
    dx = x[1] - x[0]; column = -np.ones(wet.shape, int); where = np.argwhere(wet); column[tuple(where.T)] = np.arange(len(where)); e = layers(n, first)
    # corner heights: mean over the wet cells that touch each corner
    total, count, top = (np.zeros((len(x) + 1, len(y) + 1)) for _ in range(3))
    for a in (0, 1):
        for b in (0, 1):
            np.add.at(total, (where[:, 0] + a, where[:, 1] + b), bed[wet]); np.add.at(top, (where[:, 0] + a, where[:, 1] + b), surface[wet]); np.add.at(count, (where[:, 0] + a, where[:, 1] + b), 1)
    used = count > 0; corner = -np.ones(used.shape, int); spots = np.argwhere(used); corner[used] = np.arange(len(spots)); high = top[used] / count[used]; low = np.minimum(total[used] / count[used], high - thin)
    z = low[:, None] + (high - low)[:, None] * e; gx, gy = x[0] - dx / 2 + dx * spots[:, 0], y[0] - dx / 2 + dx * spots[:, 1]
    points = np.c_[np.repeat(gx, n + 1), np.repeat(gy, n + 1), z.ravel()]; pt = lambda i, j, k: corner[i, j] * (n + 1) + k
    i, j = where[:, 0][:, None], where[:, 1][:, None]; k = np.arange(n)[None, :]; me = np.arange(len(where))[:, None] * n + k
    quad = lambda *c: np.stack([np.broadcast_to(q, me.shape) for q in c], -1).reshape(-1, 4)
    sides = {'+x': (1, 0, quad(pt(i + 1, j, k), pt(i + 1, j + 1, k), pt(i + 1, j + 1, k + 1), pt(i + 1, j, k + 1))), '-x': (-1, 0, quad(pt(i, j, k), pt(i, j, k + 1), pt(i, j + 1, k + 1), pt(i, j + 1, k))),
             '+y': (0, 1, quad(pt(i, j + 1, k), pt(i, j + 1, k + 1), pt(i + 1, j + 1, k + 1), pt(i + 1, j + 1, k))), '-y': (0, -1, quad(pt(i, j, k), pt(i + 1, j, k), pt(i + 1, j, k + 1), pt(i, j, k + 1)))}
    pad = -np.ones((wet.shape[0] + 2, wet.shape[1] + 2), int); pad[1:-1, 1:-1] = column; flat = me.reshape(-1); inside, outside = [], {}
    for side, (a, b, f) in sides.items():
        nb = pad[where[:, 0] + 1 + a, where[:, 1] + 1 + b]; other = np.repeat(nb, n); mate = other * n + np.tile(np.arange(n), len(where)); keep = other >= 0
        if side[0] == '+':
            inside.append((f[keep], flat[keep], mate[keep]))
        names = np.array([ends(p, q, side) if m < 0 else '' for (p, q), m in zip(where, nb)]); wide = np.repeat(names, n)
        for name in sorted(set(names.tolist()) - {''}):
            outside.setdefault(name, []).append((f[wide == name], flat[wide == name]))
    lid = quad(pt(i, j, k + 1), pt(i + 1, j, k + 1), pt(i + 1, j + 1, k + 1), pt(i, j + 1, k + 1)); up = (flat % n) < n - 1; inside.append((lid[up], flat[up], flat[up] + 1)); outside['surface'] = [(lid[~up], flat[~up])]
    floor = quad(pt(i, j, k), pt(i, j + 1, k), pt(i + 1, j + 1, k), pt(i + 1, j, k)); down = flat % n == 0; outside['bed'] = [(floor[down], flat[down])]
    f, o, m = (np.concatenate([q[c] for q in inside]) for c in range(3)); swap = np.lexsort((m, o)); f, o, m = f[swap], o[swap], m[swap]; patches, at = {}, len(f); fs, os = [f], [o]
    for name, parts in outside.items():
        a, b = (np.concatenate([q[c] for q in parts]) for c in (0, 1)); patches[name] = (at, len(a)); at += len(a); fs.append(a); os.append(b)
    h = lambda q: q[corner[i[:, 0], j[:, 0]]] / 4 + q[corner[i[:, 0] + 1, j[:, 0]]] / 4 + q[corner[i[:, 0], j[:, 0] + 1]] / 4 + q[corner[i[:, 0] + 1, j[:, 0] + 1]] / 4
    return Mesh(points, np.concatenate(fs), np.concatenate(os), m, patches, column, where, e, dx, h(low), h(high) - h(low))


# ---------------------------------------------------------------- OpenFOAM files
def header(kind, name, place=''):
    return f'FoamFile\n{{\n version 2.0; format ascii; class {kind}; location "{place}"; object {name};\n}}\n'


def listing(a, form='%.9g'):
    a = np.asarray(a)
    rows = '\n'.join(('(' + ' '.join([form] * a.shape[1]) + ')') % tuple(r) for r in a.tolist()) if a.ndim == 2 else '\n'.join(form % v for v in a.tolist())
    return f'{len(a)}\n(\n{rows}\n)\n'


def write_mesh(mesh, folder):
    d = Path(folder) / 'constant/polyMesh'; d.mkdir(parents=True, exist_ok=True)
    (d / 'points').write_text(header('vectorField', 'points') + listing(mesh.points, '%.6f'))
    (d / 'faces').write_text(header('faceList', 'faces') + f'{len(mesh.faces)}\n(\n' + '\n'.join('4(%d %d %d %d)' % tuple(f) for f in mesh.faces.tolist()) + '\n)\n')
    (d / 'owner').write_text(header('labelList', 'owner') + listing(mesh.owner, '%d')); (d / 'neighbour').write_text(header('labelList', 'neighbour') + listing(mesh.neighbour, '%d'))
    kinds = {'bed': 'wall', 'banks': 'wall', 'sill': 'wall'}
    (d / 'boundary').write_text(header('polyBoundaryMesh', 'boundary') + f'{len(mesh.patches)}\n(\n' + ''.join(f'{n} {{ type {kinds.get(n, "patch")}; nFaces {c}; startFace {s}; }}\n' for n, (s, c) in mesh.patches.items()) + ')\n')


def read_list(path, patch=None):
    """Numbers of a field file, inside values or those of one patch."""
    text = Path(path).read_text(); at = 0 if patch is None else text.index('\n    ' + patch + '\n', text.index('boundaryField')); at = text.index('internalField' if patch is None else 'value', at); line = text[at:text.index('\n', at)]
    if 'nonuniform' not in line:
        return np.array(line.split('uniform')[1].split(';')[0].strip(' ()').split(), float)
    vector = 'vector' in line; start = text.index('(', at); end = text.index('\n)', start) if text[start + 1] == '\n' else text.index(')', start); body = text[start + 1:end].replace('(', ' ').replace(')', ' '); a = np.array(body.split(), float)
    return a.reshape(-1, 3) if vector else a


# ---------------------------------------------------------------- sand
def pickup(star, d, depth, ws, above):
    """van Rijn (1984): sand held at a height `above` the bed, share of volume, for grain friction speed `star`."""
    grain = d * (EXCESS * G / NU ** 2) ** (1 / 3); r = EXCESS * G * d
    critical = np.interp(grain, [1, 4, 10, 20, 150], [.24, .14 * 4 ** -.36, .04 * 10 ** -.1, .013 * 20 ** .29, .055]) * r
    t = np.maximum(star ** 2 / critical - 1, 0.); return np.minimum(.015 * d / above * t ** 1.5 / grain ** .3, .1)


def near_bed(ws, star, z, a, h):
    """Concentration at height a over that at z, from Rouse's profile."""
    P = np.minimum(ws / (KAPPA * np.maximum(star, 1e-4)), 5.); return np.clip(((h - a) / a * z / np.maximum(h - z, .05 * h)) ** P, 1., 50.)


def carry(mesh, phi, nut, ws, source, stick, inlet, weir_block=None, tolerance=1e-8):
    """Steady sand concentration in each cell.

    phi: water through every face, m3/s. source: pick-up from the bed, m/s, one per bed face. stick: what settles is stick x ws x C in
    the bottom cell. inlet: concentration on water coming in, one per face of patch 'inlet'.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import LinearOperator, bicgstab, spilu
    n = mesh.cells; ni = len(mesh.neighbour); o, m = mesh.owner[:ni], mesh.neighbour; centre, area = mesh.area(); z, vol = mesh.centres(); z = z.ravel(); nz = len(mesh.edges) - 1
    drop = -ws * area[:, 2]; flux = phi + np.where(np.arange(len(phi)) < ni, drop, 0.)                                                            # settling is a flux through every inside face
    i, j = mesh.where.T; cx, cy = np.repeat(i, nz) * mesh.dx, np.repeat(j, nz) * mesh.dx; dist = np.sqrt((cx[o] - cx[m]) ** 2 + (cy[o] - cy[m]) ** 2 + (z[o] - z[m]) ** 2); size = np.linalg.norm(area[:ni], axis=1)
    k = (nut[o] + nut[m]) / 2 / SCHMIDT + NU; D = k * size / dist; f = flux[:ni]; peclet = np.clip(f / np.maximum(D, 1e-30), -500, 500)
    bern = lambda q: np.where(np.abs(q) < 1e-6, 1 - q / 2, q / np.expm1(np.where(np.abs(q) < 1e-6, 1., q)))                                      # exponential fitting: exact for a steady column
    back = D * bern(np.abs(peclet)); into, back = np.where(f > 0, f + back, back), np.where(f > 0, back, back - f)                                                                                             # flux o->m = into Co - back Cm
    rows = [o, o, m, m]; cols = [o, m, m, o]; vals = [into, -back, back, -into]; rhs = np.zeros(n)
    for name, (s, c) in mesh.patches.items():
        q, own = phi[s:s + c], mesh.owner[s:s + c]
        if name == 'bed':
            floor = area[s:s + c, 2] * -1; rows.append(own); cols.append(own); vals.append(floor * ws * stick); np.add.at(rhs, own, floor * source)
        else:
            rows.append(own); cols.append(own); vals.append(np.maximum(q, 0.))
            if name == 'inlet':
                np.add.at(rhs, own, -np.minimum(q, 0.) * inlet)
            else:
                rows.append(own); cols.append(own); vals.append(np.minimum(q, 0.))
    r, c, v = np.concatenate(rows), np.concatenate(cols), np.concatenate(vals); net = np.zeros(n); np.add.at(net, mesh.owner, phi); np.add.at(net, m, -phi[:ni])
    A = coo_matrix((np.r_[v, -net], (np.r_[r, np.arange(n)], np.r_[c, np.arange(n)])), (n, n)).tocsc(); scale = 1 / np.maximum(A.diagonal(), 1e-30)   # -net: leftover imbalance of the flow makes no sand
    from scipy.sparse import diags
    A = (diags(scale) @ A).tocsc(); b = rhs * scale; lu = spilu(A, drop_tol=1e-4, fill_factor=10, permc_spec='NATURAL', diag_pivot_thresh=0.); C, bad = bicgstab(A.tocsr(), b, x0=lu.solve(b), rtol=tolerance, atol=0, maxiter=400, M=LinearOperator((n, n), lu.solve))
    if bad:
        raise RuntimeError('The sand calculation did not settle')
    return C


def through(mesh, name, phi, C):
    """Sand leaving through a patch, m3/s of solid, by face."""
    s, c = mesh.patches[name]; return phi[s:s + c] * C[mesh.owner[s:s + c]]
