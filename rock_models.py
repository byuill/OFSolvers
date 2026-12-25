# SPDX-License-Identifier: GPL-3.0-or-later
"""Reproducible angular riprap and jointed-bedrock geometry from JSON recipes.

    python rock_models.py rock_library/recipes/riprap-patch.json /new/empty/folder

The same recipe always gives the same STL files. Lengths are metres, density is
kg/m3. `rock-model.json` in the output records the recipe, hashes and mass properties.
"""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, HalfspaceIntersection

SCHEMA = 1


def require(ok, message):
    if not ok:
        raise ValueError(message)


# ---------------------------------------------------------------- polyhedra
def convex(points):
    """Closed triangulated hull: (vertices, outward faces)."""
    hull = ConvexHull(points)
    index = np.full(len(points), -1)
    index[hull.vertices] = np.arange(len(hull.vertices))
    vertices, faces = np.asarray(points)[hull.vertices], index[hull.simplices]
    a, b, c = (vertices[faces[:, k]] for k in range(3))
    inward = np.einsum('ij,ij->i', np.cross(b - a, c - a), hull.equations[:, :3]) < 0
    faces[inward] = faces[inward][:, ::-1]
    return vertices, faces


def mass_properties(vertices, faces):
    """Volume, centroid and unit-density inertia about the centroid."""
    origin = vertices.mean(0)
    a, b, c = (vertices[faces[:, k]] - origin for k in range(3))
    six = np.einsum('ij,ij->i', a, np.cross(b, c))
    volume = six.sum() / 6
    centroid = ((a + b + c) * six[:, None]).sum(0) / (24 * volume)
    corners = np.stack([a, b, c])
    total = corners.sum(0)
    second = (np.einsum('i,kix,kiy->xy', six, corners, corners)
              + np.einsum('i,ix,iy->xy', six, total, total)) / 120
    second -= volume * np.outer(centroid, centroid)
    return volume, centroid + origin, np.trace(second) * np.eye(3) - second


def is_closed(faces):
    """Every directed edge must be matched once by its reverse."""
    edges = [tuple(e) for f in faces for e in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0]))]
    return len(set(edges)) == len(edges) and all(e[::-1] in set(edges) for e in edges)


def stl(name, vertices, faces):
    lines = [f'solid {name}']
    for tri in vertices[faces]:
        normal = np.cross(tri[1] - tri[0], tri[2] - tri[0])
        normal = normal / max(np.linalg.norm(normal), 1e-300)
        lines += [' facet normal ' + ' '.join(f'{x:.9g}' for x in normal), '  outer loop']
        lines += ['   vertex ' + ' '.join(f'{x:.9g}' for x in p) for p in tri]
        lines += ['  endloop', ' endfacet']
    return '\n'.join(lines + [f'endsolid {name}', ''])


def read_stl(path):
    """Triangles (n, 3, 3) from an ASCII STL."""
    rows = [line.split()[1:] for line in Path(path).read_text().splitlines()
            if line.lstrip().startswith('vertex')]
    return np.array(rows, float).reshape(-1, 3, 3)


def rotation(rng):
    q = rng.normal(size=4)
    w, x, y, z = q / np.linalg.norm(q)
    return np.array([[1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)],
                     [2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)],
                     [2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)]])


# ------------------------------------------------------------------- riprap
def angular_rock(rng, size, elongation, flatness, points):
    """Convex rock centred on its centroid. `size` is the intermediate axis;
    elongation = intermediate/long, flatness = short/intermediate."""
    for _ in range(200):
        p = rng.normal(size=(points, 3))
        p /= np.linalg.norm(p, axis=1)[:, None]
        p *= rng.uniform(.8, 1, points)[:, None]
        try:
            p = p[ConvexHull(p).vertices]
        except Exception:                      # degenerate random draw
            continue
        p = p / np.ptp(p, axis=0) * [size / elongation, size, size * flatness]
        v, f = convex(p)
        tri = v[f]
        sides = np.linalg.norm(tri - np.roll(tri, 1, axis=1), axis=2)
        height = np.linalg.norm(np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0]), axis=1) / sides.max(1)
        volume, centroid, _ = mass_properties(v, f)
        # Slivers and badly hollow draws upset contact detection.
        if height.min() > .06 * size and volume > .35 * np.prod(np.ptp(v, axis=0)):
            return v - centroid, f
    raise ValueError('Could not draw a well-shaped rock; relax the axis ratios')


def gradation_size(curve, passing):
    percent, size = np.array(sorted((float(k), v) for k, v in curve.items())).T
    return float(np.exp(np.interp(passing, percent, np.log(size))))


def riprap(recipe):
    curve = recipe['gradation']                 # percent finer by mass -> size
    sizes = [v for _, v in sorted((float(k), v) for k, v in curve.items())]
    require({float(k) for k in curve} >= {0., 100.}, 'gradation needs 0 and 100 percent sizes')
    require(sizes[0] > 0 and all(a <= b for a, b in zip(sizes, sizes[1:])),
            'gradation sizes must be positive and increase with percent passing')
    x0, x1, y0, y1 = recipe['patch']
    require(x1 > x0 and y1 > y0 and recipe['solid_volume'] > 0, 'patch and solid_volume must be positive')
    rng = np.random.default_rng(recipe['seed'])
    target, filled, rocks = recipe['solid_volume'], 0., []
    # March up the mass curve so the sample follows it even for few rocks.
    while filled < target:
        size = gradation_size(curve, 100 * filled / target)
        size = gradation_size(curve, min(100., 100 * (filled + .25 * size**3) / target))
        v, f = angular_rock(rng, size, rng.uniform(*recipe['elongation']),
                            rng.uniform(*recipe['flatness']), recipe.get('points', 12))
        volume = mass_properties(v, f)[0]
        rocks.append((size, v @ rotation(rng).T, f, volume))
        filled += volume
    # Loose, contact-free starting stack; the dry DEM run settles it.
    order = rng.permutation(len(rocks))
    radius = max(np.linalg.norm(r[1], axis=1).max() for r in rocks)
    pitch = 2.04 * radius
    nx, ny = int((x1 - x0) // pitch), int((y1 - y0) // pitch)
    require(nx > 0 and ny > 0, 'patch is narrower than the largest rock')
    bodies, floor = [], .02 * radius
    for start in range(0, len(order), nx * ny):
        layer = [rocks[k] for k in order[start:start + nx * ny]]
        for cell, (size, v, f, _) in enumerate(layer):
            i, j = divmod(cell, ny)
            centre = [x0 + (x1-x0)*(i+.5)/nx, y0 + (y1-y0)*(j+.5)/ny, floor - v[:, 2].min()]
            bodies.append(dict(name=f'rock{start + cell:04d}', vertices=v + centre, faces=f, size=size, loose=True))
        floor = max(b['vertices'][:, 2].max() for b in bodies[start:]) + .02 * radius
    return bodies, {'rocks': len(bodies), 'gradation': achieved(bodies)}


def achieved(bodies):
    size = np.array([b['size'] for b in bodies])
    volume = np.array([mass_properties(b['vertices'], b['faces'])[0] for b in bodies])
    order = np.argsort(size)
    middle = (np.cumsum(volume[order]) - volume[order] / 2) / volume.sum() * 100
    return {f'D{p}': float(np.interp(p, middle, size[order])) for p in (15, 50, 85)}


# ------------------------------------------------------------------ bedrock
def cut(vertices, faces, normal, offset, tolerance):
    """Split a convex polyhedron by normal.x = offset into 1 or 2 pieces."""
    d = vertices @ normal - offset
    if d.max() < tolerance or d.min() > -tolerance:
        return [(vertices, faces)]
    edges = np.unique(np.sort(np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1), axis=0)
    crossing = edges[d[edges[:, 0]] * d[edges[:, 1]] < 0]
    t = d[crossing[:, 0]] / (d[crossing[:, 0]] - d[crossing[:, 1]])
    section = vertices[crossing[:, 0]] + t[:, None] * (vertices[crossing[:, 1]] - vertices[crossing[:, 0]])
    return [convex(np.vstack([vertices[side], section])) for side in (d <= 0, d >= 0)]


def planes(vertices, faces):
    """Distinct outward face planes [n, -offset]."""
    unique = []
    for q in ConvexHull(vertices).equations:
        if not any(np.allclose(q, p, atol=1e-7) for p in unique):
            unique.append(q)
    return np.array(unique)


def shrink(vertices, faces, gap):
    q = planes(vertices, faces)
    q[:, 3] += gap
    _, centre, _ = mass_properties(vertices, faces)
    if (q[:, :3] @ centre + q[:, 3]).max() >= 0:
        return None
    return convex(HalfspaceIntersection(q, centre).intersections)


def removable(vertices, faces, top):
    """True if some translation leaves every joint face without closing it
    (finite-removable block with a free face at z = top)."""
    q = planes(vertices, faces)
    free = np.abs(vertices[:, 2] - top) < 1e-9
    if free.sum() < 3:
        return False
    joint = q[q[:, 2] < 1 - 1e-7, :3]
    answer = linprog([0, 0, -1], A_ub=joint, b_ub=np.zeros(len(joint)), bounds=[(-1, 1)] * 3)
    return bool(answer.success and -answer.fun > 1e-6)


def bedrock(recipe):
    low, high = np.array(recipe['box_min'], float), np.array(recipe['box_max'], float)
    require((high > low).all(), 'box_max must exceed box_min')
    rng = np.random.default_rng(recipe['seed'])
    corners = np.array(np.meshgrid(*zip(low, high))).reshape(3, -1).T
    blocks, length = [convex(corners)], float(np.linalg.norm(high - low))
    minimum = 1e-9 * np.prod(high - low)
    for joint in recipe['joint_sets']:
        spacing = joint['spacing']
        require(spacing > 0 and 0 <= joint.get('scatter', 0) < .5, 'spacing must be positive, scatter in [0, 0.5)')
        dip, direction = np.radians(joint['dip']), np.radians(joint['dip_direction'])
        # Dip direction is measured from +x (downstream) towards +y.
        normal = np.array([np.sin(dip)*np.cos(direction), np.sin(dip)*np.sin(direction), np.cos(dip)])
        reach = corners @ normal
        for offset in np.arange(reach.min() + spacing * joint.get('phase', .5), reach.max(), spacing):
            offset += spacing * joint.get('scatter', 0) * rng.uniform(-1, 1)
            blocks = [p for b in blocks for p in cut(*b, normal, offset, 1e-9 * length)]
    blocks = [b for b in blocks if mass_properties(*b)[0] > minimum]
    region, bodies = recipe.get('loose_region'), []
    for k, (v, f) in enumerate(blocks):
        _, centre, _ = mass_properties(v, f)
        inside = region is None or (region[0] <= centre[0] <= region[1] and region[2] <= centre[1] <= region[3])
        bodies.append(dict(name=f'block{k:04d}', vertices=v, faces=f, size=float(np.ptp(v, axis=0).max()),
                           loose=bool(inside and removable(v, f, high[2])),
                           fluid=shrink(v, f, recipe['aperture'] / 2) if recipe.get('aperture') else None))
    volume = sum(mass_properties(b['vertices'], b['faces'])[0] for b in bodies)
    error = float(volume / np.prod(high - low) - 1)
    require(abs(error) < 1e-3, f'Block volumes differ from the rock mass by {error:.2%}')
    return bodies, {'blocks': len(bodies), 'loose_blocks': sum(b['loose'] for b in bodies), 'volume_error': error}


# ------------------------------------------------------------------- output
KINDS = {'riprap': riprap, 'bedrock': bedrock}


def generate(recipe):
    require(recipe.get('kind') in KINDS, f'recipe kind must be one of {sorted(KINDS)}')
    require(recipe.get('density', 0) > 0, 'density must be positive')
    bodies, summary = KINDS[recipe['kind']](recipe)
    for b in bodies:
        require(is_closed(b['faces']), f"{b['name']} is not a closed surface")
    return bodies, summary


def commit():
    try:
        return subprocess.run(['git', '-C', str(Path(__file__).resolve().parent), 'rev-parse', 'HEAD'],
                              capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def write_model(folder, recipe):
    folder = Path(folder)
    require(not folder.exists() or not any(folder.iterdir()), 'Choose a new or empty output folder')
    bodies, summary = generate(recipe)
    (folder / 'shapes').mkdir(parents=True)
    records = []
    for b in bodies:
        text = stl(b['name'], b['vertices'], b['faces'])
        (folder / 'shapes' / f"{b['name']}.stl").write_text(text)
        if b.get('fluid') is not None:
            (folder / 'fluid-shapes').mkdir(exist_ok=True)
            (folder / 'fluid-shapes' / f"{b['name']}.stl").write_text(stl(b['name'], *b['fluid']))
        volume, centre, inertia = mass_properties(b['vertices'], b['faces'])
        records.append(dict(name=b['name'], loose=b['loose'], size=b['size'], mass=volume * recipe['density'],
                            centre=centre.tolist(), inertia=(inertia * recipe['density']).tolist(),
                            sha256=hashlib.sha256(text.encode()).hexdigest()))
    fixed = [b for b in bodies if not b['loose']]
    if fixed:
        (folder / 'fixed-bed.stl').write_text(''.join(stl(b['name'], b['vertices'], b['faces']) for b in fixed))
    manifest = dict(schema=SCHEMA, recipe=recipe, generator_commit=commit(), summary=summary, bodies=records)
    (folder / 'rock-model.json').write_text(json.dumps(manifest, indent=1) + '\n')
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('recipe', type=Path)
    parser.add_argument('folder', type=Path, help='new or empty output folder')
    args = parser.parse_args()
    try:
        manifest = write_model(args.folder, json.loads(args.recipe.read_text()))
    except (ValueError, KeyError) as error:
        parser.error(str(error))
    print(json.dumps(manifest['summary'], indent=1))


if __name__ == '__main__':
    main()
