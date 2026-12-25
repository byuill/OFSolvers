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


def test_riprap_cases_are_complete(tmp_path):
    import riprap_case as rc
    rm.write_model(tmp_path / 'model', recipe('riprap-patch'))
    dry = rc.settle_case(tmp_path / 'dry', tmp_path / 'model')
    names = [b['name'] for b in json.loads((dry / 'rock-model.json').read_text())['bodies']]
    # Stand-in for a finished dry run, numbered the way the library saves it.
    saved = dry / 'bodiesInfo/0.6/stlFiles'
    saved.mkdir(parents=True)
    for k, name in enumerate(names):
        text = (dry / f'constant/triSurface/{name}.stl').read_text().splitlines()
        rows = [l if 'vertex' not in l else 'vertex {} {} {}'.format(*l.split()[1:3], float(l.split()[3]) * .08) for l in text]
        (saved / f'{k}.stl').write_text('\n'.join(rows) + '\n')
    flow = rc.flow_case(tmp_path / 'flow', tmp_path / 'model', dry)
    for path in ('0/U', '0/alpha.water', '0/p_rgh', '0/f', '0/lambda', 'constant/HFDIBDEMDict', 'system/blockMeshDict'):
        text = (flow / path).read_text()
        assert text.count('{') == text.count('}') and text.count('(') == text.count(')')
    assert all((flow / f'constant/triSurface/{n}.stl').read_bytes() == (saved / f'{k}.stl').read_bytes() for k, n in enumerate(names))
    with pytest.raises(ValueError, match='empty'):
        rc.flow_case(flow, tmp_path / 'model', dry)
    with pytest.raises(ValueError, match='surface'):
        rc.flow_case(tmp_path / 'shallow', tmp_path / 'model', dry, rc.Settings(depth=.03))
    held = rc.flow_case(tmp_path / 'held', tmp_path / 'model', dry, held=True)
    assert 'staticBody' in (held / 'constant/HFDIBDEMDict').read_text()
    assert 'staticBody' not in (flow / 'constant/HFDIBDEMDict').read_text()


def test_adopt_keeps_the_new_inflow():
    import riprap_case as rc
    old, new = ('internalField x;\nboundaryField\n{\n inlet { type %s; list { 1 } }\n outlet { type out; }\n}\n' % t for t in ('held', 'rising'))
    assert rc.swap_inlet(old, new) == new
