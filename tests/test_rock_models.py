import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip('scipy')
import rock_models as rm

RECIPES = Path(__file__).resolve().parents[1] / 'rock_library' / 'recipes'


def recipe(name):
    return json.loads((RECIPES / f'{name}.json').read_text())


def cube(length=2.):
    return rm.convex(np.array(np.meshgrid(*[[0, length]] * 3)).reshape(3, -1).T)


def test_cube_mass_properties():
    volume, centre, inertia = rm.mass_properties(*cube())
    assert volume == pytest.approx(8)
    assert centre == pytest.approx([1, 1, 1])
    assert inertia == pytest.approx(np.eye(3) * 8 * 4 / 6)


@pytest.mark.parametrize('name', ['riprap-patch', 'bedrock-three-joints'])
def test_same_recipe_gives_identical_files(tmp_path, name):
    first, second = (rm.write_model(tmp_path / x, recipe(name)) for x in 'ab')
    assert first == second
    for path in (tmp_path / 'a').rglob('*.stl'):
        assert path.read_bytes() == (tmp_path / 'b' / path.relative_to(tmp_path / 'a')).read_bytes()
    with pytest.raises(ValueError, match='empty'):
        rm.write_model(tmp_path / 'a', recipe(name))


def test_riprap_gradation_shape_and_clearance():
    r = recipe('riprap-patch')
    bodies, summary = rm.generate(r)
    for p in (15, 50, 85):
        assert summary['gradation'][f'D{p}'] == pytest.approx(r['gradation'][str(p)], rel=.05)
    volume = sum(rm.mass_properties(b['vertices'], b['faces'])[0] for b in bodies)
    assert volume == pytest.approx(r['solid_volume'], rel=.05)
    boxes = np.array([[b['vertices'].min(0), b['vertices'].max(0)] for b in bodies])
    apart = (boxes[:, None, 0] > boxes[None, :, 1]) | (boxes[None, :, 0] > boxes[:, None, 1])
    assert (apart.any(2) | np.eye(len(bodies), dtype=bool)).all()
    assert min(b['vertices'][:, 2].min() for b in bodies) > 0


def test_bedrock_blocks_fill_the_rock_without_overlap():
    bodies, summary = rm.generate(recipe('bedrock-three-joints'))
    assert abs(summary['volume_error']) < 1e-9
    assert 0 < summary['loose_blocks'] < summary['blocks']
    points = np.random.default_rng(0).uniform([0, 0, -.3], [1.2, .6, 0], (400, 3))
    inside = sum(((p[:, :3] @ points.T + p[:, 3:]).max(0) < 0).astype(int)
                 for p in (rm.planes(b['vertices'], b['faces']) for b in bodies))
    assert (inside == 1).all()


def test_aperture_moves_every_face_by_half():
    v, f = rm.shrink(*cube(), .05)
    assert np.ptp(v, axis=0) == pytest.approx([1.9] * 3)


@pytest.mark.parametrize('slope,expected', [(.2, True), (-.2, False)])
def test_block_removability(slope, expected):
    """A block wider at its free top can lift out; one wider below is locked."""
    top, bottom = 1 + slope, 1 - slope
    points = [[s * x, t * x, z] for x, z in ((top, 0), (bottom, -1)) for s in (-1, 1) for t in (-1, 1)]
    assert rm.removable(*rm.convex(np.array(points)), 0) is expected


def test_bad_recipes_are_refused():
    for change in ({'kind': 'sand'}, {'density': 0}, {'gradation': {'50': .02}}, {'patch': [0, .01, 0, .01]}):
        with pytest.raises(ValueError):
            rm.generate({**recipe('riprap-patch'), **change})
