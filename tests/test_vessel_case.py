import math
import numpy as np
import pytest

import vessel_case as v
from vessel_case import Case, G, Hull, Propeller, RHO


def box(length=20., beam=6., draft=2., top=1.):
    x, y = length / 2, beam / 2
    p = np.array([(a, b, c) for a in (-x, x) for b in (-y, y) for c in (-draft, top)], float)
    f = np.array([(0, 1, 3), (0, 3, 2), (4, 6, 7), (4, 7, 5), (0, 4, 5), (0, 5, 1), (2, 3, 7), (2, 7, 6), (0, 2, 6), (0, 6, 4), (1, 5, 7), (1, 7, 3)])
    return p, f


def test_box_floats_and_stiffens_as_archimedes():
    p, f = box()
    assert v.signed_volume(p[f]) == pytest.approx(20 * 6 * 3)
    lift, moment = v.buoyancy(p[f])
    assert lift == pytest.approx(RHO * G * 240) and moment == pytest.approx(0, abs=1e-3 * lift)
    heave, pitch = v.stiffness(p[f])
    assert heave == pytest.approx(RHO * G * 120, rel=1e-6)
    # Waterplane inertia, less the weight-lever term for a moment taken at the water line.
    assert pitch == pytest.approx(RHO * G * (6 * 20 ** 3 / 12 - 240 * 1.), rel=.01)


def test_moment_sign_is_bow_down():
    p, f = box()
    assert v.buoyancy(v.place(p, 0, .01)[f])[1] < 0       # a bow-down hull is pushed back up at the bow
    assert v.place(p, 0, .01)[:, 2][p[:, 0] > 0].min() < p[:, 2].min()


@pytest.mark.parametrize('kind', v.HULLS)
def test_hulls_are_closed_and_float_at_the_stated_draft(kind):
    p, f = v.hull_surface(Hull(kind=kind))
    edges = np.sort(np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]), axis=1)
    assert (np.unique(edges, axis=0, return_counts=True)[1] == 2).all()
    assert v.signed_volume(p[f]) > 0
    assert p[:, 2].min() == pytest.approx(-2.7)
    block = v.buoyancy(p[f])[0] / (RHO * G * 59.4 * 10.7 * 2.7)
    assert .5 < block < .95


def test_balance_finds_the_attitude_for_a_known_load(tmp_path):
    """Feed the balance an exact extra load; it must return the sinkage and trim that carry it."""
    case = Case(full=True)
    p, f = v.hull_surface(case.hull)
    weight = v.buoyancy(p[f])
    suction, turning = -.05 * weight[0], .002 * weight[0] * case.hull.length
    from rock_models import stl
    sinkage = trim = 0.
    for i in range(6):
        folder = tmp_path / str(i); (folder / 'postProcessing/vessel/0').mkdir(parents=True)
        q = v.place(p, sinkage, trim)
        (folder / 'hull-meshed.stl').write_text(stl('hull', q, f))
        lift, moment = v.buoyancy(q[f])
        row = f'1 -900 0 {lift + suction:.10g} -100 0 0 0 {moment + turning:.10g} 0\n'
        (folder / 'postProcessing/vessel/0/forces.dat').write_text('# head\n' + row * 10)
        result = v.balance(case, folder, sinkage, trim, weight)
        assert result['drag'] == pytest.approx(1000)
        assert result['dynamic_lift'] == pytest.approx(suction, rel=1e-4)
        sinkage += result['step'][0]; trim += result['step'][1]
    assert result['balanced'] and sinkage > 0 and trim > 0
    heave, pitch = v.stiffness(p[f])
    assert sinkage == pytest.approx(-suction / heave, rel=.05) and trim == pytest.approx(turning / pitch, rel=.1)


def test_mesh_grading_fills_the_box():
    lay = v.layout(Case())
    for low, high, cells, text in (lay['x'], lay['z']):
        parts = [tuple(float(q) for q in s.split()) for s in text.strip('()').replace(') (', '|').split('|')]
        assert sum(a for a, _, _ in parts) == pytest.approx(high - low, rel=1e-5)
        assert sum(n for _, n, _ in parts) == cells


def test_sloping_banks_meet_the_water_at_the_stated_width():
    c = Case(width=75, depth=4.9, side_slope=3., full=True, offset=4.)
    text = v.block_mesh(c)[0]
    points = np.array([[float(q) for q in p.split()] for p in text.split('vertices (')[1].split(');')[0].strip('()').split(') (')])
    outer = points[points[:, 1] == points[:, 1].max()][0]
    assert outer[1] - 3 * outer[2] == pytest.approx(37.5)
    assert points[:, 1].min() == -points[:, 1].max()
    bed = points[points[:, 2] == -4.9][:, 1]
    assert np.ptp(bed) == pytest.approx(75 - 2 * 3 * 4.9)


def test_case_text_and_limits():
    files, cells = v.case_files(Case(side_slope=2., width=60., propeller=Propeller()))
    assert cells > 1e4 and 'vesselPropeller' in files['system/fvOptions']
    assert 'symmetryPlane' in files['0.orig/U']
    assert 'symmetryPlane' not in v.case_files(Case(full=True, offset=3.))[0]['0.orig/U']
    with pytest.raises(ValueError):
        Case(depth=2.7)
    with pytest.raises(ValueError):
        Case(offset=2.)
    assert any('limit' in n for n in v.warnings(Case(speed=3.3)))


def test_lock_gates_and_levels(tmp_path):
    gates = [dict(x=-20, thickness=2), dict(x=20, thickness=2, kind='miter', opening=[[0, 0], [60, 1]])]
    data = dict(speed=0, width=30, depth=4, domain=[-80, 80], hull=dict(kind='none'),
                lock=dict(length=40, width=10, floor=-4, top=2, levels=[0, 0, .5], gates=gates))
    path = tmp_path / 'case.json'; path.write_text(v.json.dumps(data))
    c = v.load(path)
    files, _ = v.case_files(c)
    assert 'type miter; x 20' in files['system/fvOptions']
    assert 'hull' not in files['system/snappyHexMeshDict'].split('geometry')[1].split('castellated')[0]
    assert 'p_rgh 4900.09' in files['system/setFieldsDict']
    path.write_text(v.json.dumps({**v.json.loads(v.json.dumps(v.asdict(c)))}))
    assert v.load(path) == c                                        # settings survive saving
    # A closed sector leaf meets its twin at mid-channel and its pivot line at the wall.
    line = v.Gate(0., kind='sector').line([0., 5.], 5.)
    assert line[0] == pytest.approx(5 * math.tan(math.pi / 6)) and line[1] == pytest.approx(5 / math.cos(math.pi / 6))
    for bad in (dict(speed=1.), dict(domain=[]), dict(lock={**data['lock'], 'width': 40})):
        path.write_text(v.json.dumps({**data, **bad}))
        with pytest.raises(ValueError):
            v.load(path)


def test_vessel_can_slow_stop_and_leave():
    lock = v.Lock(length=60, width=12, floor=-4, top=2, levels=(0., 0., .5), gates=(v.Gate(-30.), v.Gate(30.)))
    c = Case(speed=1.2, speeds=((0, 1.2), (30, 1.2), (70, 0), (200, 0), (220, 1.)), rise=True, width=30, depth=4, domain=(-100, 120),
             hull=Hull(kind='workboat', length=20, beam=6, draft=1.6), cell=.5, lock=lock)
    assert c.distance(30) == pytest.approx(36) and c.distance(70) == pytest.approx(60) and c.distance(230) == pytest.approx(80)
    files, _ = v.case_files(c)
    assert 'vesselFrame' in files['system/fvOptions'] and 'movingWallVelocity' in files['0.orig/U'] and '(70 (0 0 0))' in files['0.orig/U'].replace('-0', '0')
    assert 'dynamicMotionSolverFvMesh' in files['constant/dynamicMeshDict']
    with pytest.raises(ValueError):
        v.replace(c, speeds=())                                     # unequal levels at steady speed
    with pytest.raises(ValueError):
        v.replace(c, sediment=v.Sediment())


def test_survey_is_reproduced_and_mesh_points_follow_it():
    points = [(0, -4), (10, -3.8), (15, -2), (18, -1), (25, -.5), (30, .6)]
    c = Case(**v.survey(points), hull=Hull(draft=2.), cell_y=.3)
    line = v.section(c, .5)
    y = np.linspace(0, 27, 60); order = np.argsort(line[:, 0])
    assert abs(np.interp(y, line[order, 0], line[order, 1]) - np.interp(y, *zip(*points))).max() < .3
    hull_side = np.array([[0, 1., -3.], [5, 2., 0.], [5, 2., .5]])
    assert np.allclose(v.reshape(c, hull_side)[1:], hull_side[1:])   # the water surface band is not lifted
    bank = np.array([[0, c.width / 2 + c.side_slope * z, z] for z in (-1.5, -.7)])
    assert np.allclose(v.reshape(c, bank)[:, 1], np.interp([-1.5, -.7], [p[1] for p in points[1:]], [p[0] for p in points[1:]]), atol=.35)


def test_banks_fall_when_too_tall_or_undercut():
    soil = v.Sediment(bank_strength=20000., bank_top=.5, overhang=.3)
    c = Case(sediment=soil)
    assert v.collapse(c, ())[1] == 0                                # 4.5 m of firm soil stands
    weak = v.replace(c, sediment=v.replace(soil, bank_strength=5000.))
    shape, fallen = v.collapse(weak, ())
    assert fallen > 5 and v.collapse(weak, shape)[1] < .05 * fallen  # and the new face holds
    just = v.replace(c, sediment=v.replace(soil, bank_strength=7200.))
    assert v.collapse(just, ())[1] == 0 and v.collapse(just, (), drop=2.)[1] > 0   # fast drawdown is the trigger
    undercut = ((-4., 1.), (-3., 1.), (-2.9, 0.), (.5, 0.))
    shape, fallen = v.collapse(c, undercut)
    assert np.interp(.4, *zip(*shape)) == pytest.approx(.7, abs=.02) and fallen > 0


def test_next_shape_keeps_eroded_soil_on_the_books():
    soil = v.Sediment(bank_strength=1e6, overhang=10., bed_layer=5.)
    c = Case(sediment=soil, side_slope=1.)
    bed = dict(y=np.linspace(.5, c.toe - .5, 30), profile=np.full(30, -1e-5)); z = np.linspace(-3.9, -.1, 25)
    bank = dict(z=z, profile=np.full(25, -2e-5))
    shape, fallen = v.next_shape(c, dict(bed=bed, bankPort=bank), 10000)
    new = v.replace(c, **shape)
    assert fallen == 0 and new.area - c.area == pytest.approx(2 * (.1 * c.toe + .2 * 2 ** .5 * 4), rel=.06)


def test_salt_settings_reach_the_solver():
    lock = v.Lock(length=40, width=10, floor=-4, top=2, gates=(v.Gate(-20.), v.Gate(20.)), frames=5.)
    c = Case(speed=0, width=30, depth=4, domain=(-60, 60), hull=Hull(kind='none', draft=2.), cell=.5, lock=lock, salt=v.Salt(astern=1., chamber=3., ahead=20.))
    files, _ = v.case_files(c)
    assert 'vesselSalt' in files['system/fvOptions'] and 'inletValue uniform 20.0' in files['0.orig/salt']
    assert files['0.orig/p_rgh'].count('vesselPoolPressure') == 2 and 'salinity 1.0' in files['0.orig/p_rgh']
    assert 'volScalarFieldValue salt 3 ' in files['system/setFieldsDict']
    assert 'salt' not in v.case_files(v.replace(c, salt=None))[0]['system/setFieldsDict']
    assert v.from_dict(v.json.loads(v.json.dumps(v.asdict(c)))) == c
    with pytest.raises(ValueError):
        v.replace(c, lock=None, domain=(), speed=1., hull=Hull())
    with pytest.raises(ValueError):
        v.Salt(ahead=60.)
