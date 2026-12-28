# SPDX-License-Identifier: GPL-3.0-or-later
import json
import math
from dataclasses import replace

import numpy as np
import pytest

import bank_stability as b


def upright(height, soil, **more):
    return b.Bank(face=((0., 0.), (0., height)), soils=(soil,), **{'water_table': -50., 'suction': 0., 'curved': False, **more})


def section(bank, level, table=None):
    s = b.Section(bank); s.start_water(level)
    if table is not None:
        s.table[:] = table
    return s


@pytest.mark.parametrize('friction', [0., 25.])
def test_dry_upright_bank_fails_at_culmanns_height(friction):
    soil = b.Soil(cohesion=10., friction=friction, weight=18.)
    height = 4 * 10 / 18 * math.tan(math.radians(45 + friction / 2))
    fall = section(upright(height, soil), -50.).weakest(-50.)
    assert fall['factor'] == pytest.approx(1., abs=.01) and fall['row'] == 0
    assert math.degrees(fall['angle']) == pytest.approx(45 + friction / 2, abs=1.)


def test_sloping_bank_matches_culmann():
    slope, phi = math.radians(60), math.radians(20)
    height = 4 * 10 * math.sin(slope) * math.cos(phi) / (18 * (1 - math.cos(slope - phi)))
    bank = b.Bank(face=((0., 0.), (height / math.tan(slope), height)), soils=(b.Soil(cohesion=10., friction=20., weight=18.),), water_table=-50., suction=0., curved=False)
    assert section(bank, -50.).weakest(-50.)['factor'] == pytest.approx(1., abs=.01)


def test_published_safety_factor_equation():
    """Simon and others (2000), one layer, water table and channel at different levels."""
    c, phi, phi_b, w, H, beta, stage, table = 5., 28., 15., 18.5, 3., 55., .8, 1.4
    s = section(upright(H, b.Soil(cohesion=c, friction=phi, suction_angle=phi_b, weight=w), suction=1e9), stage, table)
    f, area = s.slide(stage, 0, math.radians(beta))
    sin, cos, tan = math.sin(math.radians(beta)), math.cos(math.radians(beta)), lambda q: math.tan(math.radians(q))
    W, L = w * H * H / tan(beta) / 2, H / sin
    U, S, P = 9.81 * table ** 2 / 2 / sin, 9.81 * (H - table) ** 2 / 2 / sin, 9.81 * stage ** 2 / 2
    by_hand = (c * L + S * tan(phi_b) + (W * cos - U + P * sin) * tan(phi)) / (W * sin - P * cos)     # upright face
    assert float(f) == pytest.approx(by_hand, rel=2e-3) and float(area) == pytest.approx(W / w, rel=1e-3)


def test_drowned_bank_acts_with_its_weight_in_water():
    soil = b.Soil(cohesion=5., friction=25., weight=18.)
    wet = section(upright(4., soil), 4., 4.).weakest(4.)
    light = section(upright(4., replace(soil, weight=9.81 + 1e-6)), -50.)
    light.weight[:] = 18. - 9.81
    assert wet['factor'] == pytest.approx(light.weakest(-50.)['factor'], rel=.01)


def test_crack_load_and_roots_push_the_right_way():
    base = upright(3., b.Soil(cohesion=8., friction=25.)); f = lambda q: section(q, -50.).weakest(-50.)['factor']
    assert f(replace(base, crack=1.)) < f(base) and f(replace(base, surcharge=20.)) < f(base) < f(replace(base, roots=5., root_depth=1.))


def test_weak_lower_layer_governs():
    strong, weak = b.Soil('Strong', thickness=2., cohesion=20.), b.Soil('Weak', thickness=2., cohesion=1.)
    f = lambda *soils: section(replace(upright(4., strong), soils=soils), -50.).weakest(-50.)['factor']
    assert f(weak, weak) < f(strong, weak) < f(strong, strong)
    s = b.Section(replace(upright(4., strong), soils=(strong, weak)))
    assert s.cohesion[0] == 1. and s.cohesion[-1] == 20.


def test_undercut_block_breaks_off():
    s = section(upright(3., b.Soil(cohesion=6., friction=25., weight=18.)), -50.)
    s.y[s.z < 1.] += .5
    fall = s.weakest_overhang(-50.)
    assert fall[0] == pytest.approx(6 / (18 * .5), rel=.02) and fall[2] == pytest.approx(2 * .5, rel=.03)
    s.drop(dict(kind='overhang', row=fall[1], angle=math.pi / 2)); assert np.ptp(s.y) < 1e-9


def test_fast_fall_is_worse_than_slow_fall():
    bank = replace(upright(3., b.Soil(cohesion=7., friction=22.)), water_table=2., conductivity=1e-5, far=20., erosion=False, failures=False)
    fall = lambda seconds: b.simulate(bank, b.Record(np.r_[np.linspace(0, seconds, 60)], np.linspace(2.5, .3, 60)))['worst']['factor']
    assert fall(60.) < fall(30 * 86400.) - .05


def test_water_table_follows_a_slow_tide_and_fades_inland():
    bank = replace(upright(4., b.Soil()), water_table=2., conductivity=1e-4, far=60.); s = b.Section(bank); s.start_water(2.)
    period, seen = 86400., []
    for i in range(1, 6 * 288 + 1):
        s.seep(2 + .1 * math.sin(2 * math.pi * i * 300 / period), 300.)
        if i > 5 * 288:
            seen.append(s.table.copy())
    swing = np.ptp(seen, axis=0) / 2; decay = math.sqrt(math.pi * .05 / (period * 1e-4 * 2))
    for x in (2., 5.):
        assert np.interp(x, s.inland, swing) == pytest.approx(.1 * math.exp(-decay * x), rel=.06)


def test_erosion_rate_and_repeats():
    soil = b.Soil(cohesion=50., critical=.5, erodibility=1e-7)
    record = b.Record([0., 1800., 3600.], [1., 1., 1.], [2.5, 2.5, 2.5])
    r = b.simulate(upright(2., soil, water_table=1.), record, repeats=3, each=10.)
    y, z = np.array(r['end']), np.array(r['z'])
    assert np.allclose(y[z < .95], 1e-7 * 2. * 3600 * 30) and np.allclose(y[z > 1.05], 0)
    assert r['history']['time'][-1] == pytest.approx(3 * 3600) and not [f for f in r['falls']]


def test_sloping_face_wears_square_to_itself():
    bank = b.Bank(face=((0., 0.), (6., 3.)), soils=(b.Soil(cohesion=500., critical=.5, erodibility=1e-6),), water_table=0., failures=False)
    r = b.simulate(bank, b.Record([0., 1e5, 2e5], [5., 5., 5.], [1.5, 1.5, 1.5]))
    moved = np.array(r['end']) - np.array(r['start']); low = np.array(r['z']) < 2.5
    assert np.allclose(moved[low], .2 * math.hypot(1, 2), rtol=.01)


def test_failure_takes_the_block_and_the_bank_then_stands():
    soil = b.Soil(cohesion=3., friction=20., weight=18.)
    r = b.simulate(upright(4., soil, water_table=3.), b.Record([0., 30., 60.], [3.8, 2., .5]))
    assert r['worst']['factor'] < 1 and r['falls'] and r['history']['top'][-1] > .5
    assert r['history']['fallen'][-1] == pytest.approx(np.trapezoid(np.array(r['end']) - np.array(r['start']), r['z']) if hasattr(np, 'trapezoid') else np.trapz(np.array(r['end']) - np.array(r['start']), r['z']), rel=.05)
    assert 'falls' in b.summary(r) or 'fall' in b.summary(r)


def test_case_file_run_picture_and_bad_input(tmp_path):
    case = dict(bank=dict(face=[[20, -3], [22, 1]], soils=[dict(name='Loam', thickness=1.5, cohesion=4.3, friction=26.6), dict()]),
                water=dict(source='levels', points=[[0, 0, .2], [3600, -.4, .8], [7200, 0, .2]]), repeats=2)
    f = tmp_path / 'bank-case.json'; f.write_text(json.dumps(case)); r = b.run(f, tmp_path / 'out')
    assert (tmp_path / 'out/history.csv').read_text().count('\n') == len(r['history']['time']) + 1
    from matplotlib.figure import Figure
    fig = Figure(); assert 'safety factor' in b.plot(tmp_path / 'out', fig); b.plot(tmp_path / 'out', fig, 5)
    g = tmp_path / 'w.csv'; g.write_text('hours,level,current m/s\n0,0,.1\n1,.2,.5\n2,0,.1\n'); w = b.from_csv(g)
    assert w.time[-1] == 7200 and w.current[1] == .5 and w.on(np.array([-1., .1, .5]), .025, -3.)[1, 1] > 0 and w.on(np.array([.5]), .025, -3.).max() == 0
    for bad in (dict(source='nowhere'), dict(source='vessel', folder='missing'), dict(source='levels', points=[[0, 0], [0, 1]])):
        with pytest.raises(ValueError):
            b.water(bad, tmp_path)
    with pytest.raises(ValueError):
        b.Bank(face=((0., 1.), (0., 0.)))


def test_quick_search_finds_the_weakest_plane():
    rng = np.random.default_rng(1); marsh = replace(b.SOILS['Soft marsh (placeholder)'], thickness=1.5)
    for _ in range(12):
        bank = b.Bank(face=((20., -4.), (20. + rng.uniform(.5, 5), .6)), soils=(marsh, b.SOILS['Clay']), crack=rng.uniform(0, .5))
        s = section(bank, rng.uniform(-1.5, .3)); s.y[s.z > -.9] += rng.uniform(0, .4); s.table[1:] += .3
        every, area = s.slide(s.table[0], np.arange(0, 114)[:, None], np.radians(np.arange(8, 89.5, .5))[None, :])
        assert s.weakest_slide(s.table[0])[0] <= np.where(area > 2e-3 * 4.6 ** 2, every, np.inf).min() * 1.01


def test_tidal_day_with_passages(tmp_path, monkeypatch):
    import vessel_case as vc
    from tide import Tide
    hours = np.linspace(0, 24.84, 50); case = vc.Case(tide=Tide())
    (tmp_path / 'case.json').write_text(json.dumps(vc.asdict(case)))
    (tmp_path / 'tide.json').write_text(json.dumps(dict(day=dict(hours=list(hours), level=list(.3 * np.cos(hours / 4)), current=[.2] * 50), stages=[dict(hour=1.), dict(hour=13.)])))
    t = np.linspace(0, 60, 31); used = []
    def seen(folder):
        used.append(folder.name); return dict(time=t, level=-.2 * np.sin(np.pi * t / 60), z=np.linspace(-4, .05, 9), stress=np.full((31, 9), 3.))
    monkeypatch.setattr(b, 'passage', seen); r = b.from_tide(tmp_path, per_day=4)
    tide = np.interp(r.time / 3600, hours, .3 * np.cos(hours / 4)); drop = tide - r.level
    assert sorted(used) == ['stage1', 'stage2'] and drop.max() == pytest.approx(.2, abs=.002) and ((drop[1:] > .199) & (drop[:-1] <= .199)).sum() == 4
    s = r.on(np.array([-2.]), .025, -4.)[:, 0]; assert s.max() == pytest.approx(3.) and 0 < s.min() < .5


@pytest.mark.parametrize('slope, friction, number, cautious', [(90, 0, .261, .01), (75, 0, .219, .01), (60, 0, .191, .01), (60, 15, .116, .03), (60, 25, .079, .02), (45, 25, .044, .02), (90, 25, .166, .1)])
def test_curved_slide_matches_taylors_stability_numbers(slope, friction, number, cautious):
    soil = b.Soil(cohesion=number * 18 * 5, friction=friction, weight=18.)
    bank = b.Bank(face=((0., 0.), (5 / math.tan(math.radians(slope)), 5.)), soils=(soil,), water_table=-50., suction=0., firm=8.)
    s = section(bank, -50.); f, _, _ = s.weakest_curve(-50.)
    assert 1 - cautious <= f <= 1.01 and s.weakest(-50.)['kind'] == 'curve' and f < s.weakest_slide(-50.)[0]


def test_drowned_curved_slide_acts_with_its_weight_in_water():
    bank = b.Bank(face=((0., 0.), (4., 4.)), soils=(b.Soil(cohesion=4., friction=22., weight=18.),), water_table=9., suction=0.)
    dry = b.Section(replace(bank, soils=(replace(bank.soils[0], weight=9.81 + 1e-9),), water_table=-50.)); dry.start_water(-50.); dry.load = dry.load * (18 - 9.81) / 9.81
    shape = (np.array([0., 1., -1.]), np.array([1., 1.5, 2.]), np.array([.15, .2, .25]))
    for level in (4., 9.):                                          # just drowned, and deep under
        wet = section(bank, level, level).curve(level, *shape)[0]
        assert np.allclose(wet, dry.curve(-50., *shape)[0], rtol=.02)


def test_curved_slide_falls_and_stops_at_firm_ground():
    soft = b.Bank(face=((0., 0.), (8., 4.)), soils=(b.Soil(cohesion=10., friction=0., weight=16.),), water_table=0., suction=0., firm=10.)
    s = section(soft, 0.); deep = s.weakest_curve(0.)
    assert deep[0] < 1 and deep[1][0] < 0                           # comes out in the bed
    shallow = section(replace(soft, firm=.2), 0.).weakest_curve(0.); assert shallow[0] > deep[0]
    r = b.simulate(soft, b.Record([0., 60., 120.], [.5, .1, 0.]))
    assert [f['kind'] for f in r['falls']].count('under') == 1 and r['history']['fallen'][-1] == 0 and 'under the bed' in b.summary(r)
    toe = section(b.Bank(face=((0., 0.), (2., 4.)), soils=(b.Soil(cohesion=7., friction=15., weight=18.),), water_table=0., suction=0., firm=0.), 0.)
    w = toe.weakest(0.); before = toe.y.copy(); area = toe.drop(w)
    assert w['kind'] == 'curve' and w['factor'] < 1 and not w['under'] and area == pytest.approx(w['area'], rel=.05) and (toe.y >= before).all() and toe.weakest(0.)['factor'] > w['factor']


def test_quick_curved_search_matches_a_dense_one():
    marsh = replace(b.SOILS['Soft marsh (placeholder)'], thickness=1.5)
    for run, level in ((2.3, -.4), (11.5, .1), (11.5, -.4)):
        bank = b.Bank(face=((20., -4.), (20. + run, .6)), soils=(marsh, b.SOILS['Clay'])); s = section(bank, level); s.table[1:] = .1; least = np.inf
        for out in np.r_[np.linspace(-9, -4, 8), np.linspace(-3.95, .2, 40), -.9]:
            f, area = s.curve(level, out, 4.6 * np.geomspace(.03, 2.6, 30)[:, None], np.linspace(.02, .48, 30)[None])
            least = min(least, np.where(area > .01 * 4.6 ** 2, f, np.inf).min())
        assert s.weakest_curve(level)[0] <= 1.02 * least


def fake_passage(depth, stress):
    import vessel_case as vc
    t = np.linspace(0, 60, 31); return dict(time=t, level=-depth * np.sin(np.pi * t / 60), z=np.linspace(-4, .05, 9), stress=np.full((31, 9), stress), case=vc.Case())


def test_fleet_wears_by_how_often_each_vessel_passes(tmp_path, monkeypatch):
    for n in 'ab':
        (tmp_path / n).mkdir(); (tmp_path / n / 'attitudes.json').write_text('[]')
    monkeypatch.setattr(b, 'passage', lambda folder, points: fake_passage(*dict(a=(.1, 2.5), b=(.2, 1.5))[folder.name]))
    r = b.water(dict(source='fleet', runs=[('a', 30), ('b', 10)]), tmp_path)
    bank = replace(upright(4.6, b.Soil(cohesion=80., critical=.5, erodibility=1e-6)), face=((22.5, -4.), (22.5, .6)), water_table=0.)
    out = b.simulate(bank, r, repeats=3); back = np.array(out['end']) - np.array(out['start']); low = np.array(out['z']) < -.5
    a_day = 1e-6 * 60 * (30 * 2. + 10 * 1.)                         # each passage: 60 s at (stress - critical)
    assert np.allclose(back[low], a_day * out['history']['time'][-1] / 86400, rtol=.03)
    with pytest.raises(ValueError, match='overlap'):
        b.from_fleet([('a', 2000)], tmp_path)
    with pytest.raises(ValueError, match='No finished'):
        b.from_fleet([('c', 1)], tmp_path)


def test_fit_finds_the_wear_factor(tmp_path):
    f = tmp_path / 'bank.json'
    f.write_text(json.dumps(dict(bank=dict(face=[[20, -3], [20, 1]], curved=False, soils=[dict(cohesion=60., critical=.5, erodibility=1e-8)]), water=dict(source='levels', points=[[0, .9, 2.5], [36000, .9, 2.5]]), repeats=2, each=100)))
    q = b.fit(f, tmp_path / 'out', 3.); assert q['close'] and q['gives'] == pytest.approx(3., rel=.05) and (tmp_path / 'out/fit.json').is_file()
    one = 1e-8 * 2 * 86400 * 365.25 * .9; assert q['first'] == pytest.approx(one, rel=.1) and q['wear'] == pytest.approx(3 / one, rel=.1)
