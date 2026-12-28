# SPDX-License-Identifier: GPL-3.0-or-later
import json
import math
from dataclasses import asdict, replace

import numpy as np
import pytest

import tide as t
import vessel_case as v

GENTLE = dict(constituents=((.05, 24.84, 0.),), manning=.004)


@pytest.mark.parametrize('storage', [1., 2.])
def test_closed_canal_matches_the_standing_wave(storage):
    tide = t.Tide(distance=8000., beyond=20000., storage=storage, **GENTLE); d = t.canal(tide, 45., 4.)
    c = math.sqrt(t.G * 4 / storage); k = 2 * math.pi / (24.84 * 3600) / c
    level, flow = (.05 * f(k * 20000) / math.cos(k * 28000) for f in (math.cos, math.sin))
    assert np.ptp(d['level']) / 2 == pytest.approx(level, rel=.02)
    assert np.ptp(d['current']) / 2 == pytest.approx(flow * t.G / c, rel=.03)
    assert d['current'][np.argmax(d['level'])] == pytest.approx(0, abs=.2 * flow * t.G / c)     # slack near high water
    rising = np.gradient(d['level']) > .5 * np.gradient(d['level']).max()
    assert d['current'][rising].min() > 0                           # a rising tide runs inland


def test_river_flow_leaves_with_mannings_slope():
    d = t.canal(t.Tide(constituents=((0., 24., 0.),), river=20.), 45., 4.)
    area = 45 * (4 + d['level'][-1]); radius = area / (45 + 8)
    assert d['current'][-1] == pytest.approx(-20 / area, rel=1e-3)
    assert d['level'][-1] == pytest.approx(.025 ** 2 * (20 / 180) ** 2 / radius ** (4 / 3) * 10000, rel=.05)


def test_gauge_file_with_dates_gaps_and_heading(tmp_path):
    f = tmp_path / 'gauge.csv'
    f.write_text('Date Time, Water Level, Sigma\n' + ''.join(f'2026-01-0{1 + h // 24} {h % 24:02d}:00,{"" if h == 5 else round(.3 * math.cos(h / 4), 3)},0.01\n' for h in range(60)))
    record = t.read_gauge(f)
    assert record[0] == (0., .3) and len(record) == 59 and record[-1][0] == 59.
    assert np.ptp(t.canal(t.Tide(record=record, begin=20.), 45., 4.)['level']) > .3
    with pytest.raises(ValueError, match='cover'):
        t.Tide(record=record, begin=50.)


def test_stages_stand_for_equal_time_from_high_water():
    tide = t.Tide(**GENTLE, stages=4); s = t.stages(tide, t.canal(tide, 45., 4.))
    assert s[0]['name'] == 'High water' and s[2]['name'] == 'Low water' and s[1]['name'] == 'Falling' and s[3]['name'] == 'Rising'
    assert np.allclose(np.diff(sorted(q['hour'] for q in s)), 24.84 / 4, atol=.02)
    assert s[1]['current'] < 0 < s[3]['current']


def test_vessel_stages_keep_the_canal_bed_and_banks_in_place():
    tide = t.Tide(constituents=((.4, 24.84, 0.),), storage=4.)
    case = v.Case(width=60., side_slope=2., current=.1, tide=tide, sediment=v.Sediment(bank_top=.8), bank_shape=((-4., .1), (0., .3)))
    _, runs = v.tidal_stages(case); _, back = v.tidal_stages(replace(case, tide=replace(tide, heading='seaward')))
    for (stage, one), (_, other) in zip(runs, back):
        up = stage['level']
        assert one.tide is None and one.depth == pytest.approx(4 + up) and one.toe == pytest.approx(case.toe)
        assert one.current - .1 == pytest.approx(stage['current']) and other.current - .1 == pytest.approx(-stage['current'])
        assert one.sediment.bank_top == pytest.approx(.8 - up)
        line, was = v.section(one, 1.), v.section(case, 1.)         # same ground, measured from another water level
        z = np.linspace(-3.4, .2, 9)
        assert np.allclose(np.interp(z - up, line[60:, 1], line[60:, 0]), np.interp(z, was[60:, 1], was[60:, 0]), atol=.01)


def lock_case(**more):
    lock = v.Lock(length=60., width=12., gates=(v.Gate(-30., thickness=2.), v.Gate(30., thickness=2.)), levels=(0., .1, .1), duration=600.)
    return v.Case(speed=0., width=24., cell=1., cell_y=.9, cell_z=.12, domain=(-110., 90.), lock=lock,
                  **{'hull': v.Hull(kind='none', draft=2., freeboard=1.), 'tide': t.Tide(distance=2000., heading='seaward'), **more})


def test_lock_sea_side_follows_the_tide():
    _, runs = v.tidal_stages(lock_case())
    high, falling = runs[0], runs[1]
    assert high[1].lock.levels == pytest.approx((0., .1 + high[0]['level'], .1 + high[0]['level']), abs=1e-5)
    assert falling[1].tide_ahead[0] == (0., 0.) and falling[1].tide_ahead[-1][1] < -.005 and not falling[1].tide_astern
    files, _ = v.case_files(falling[1])
    ends = files['0.orig/alpha.water']
    assert ends.count('changes (') == 1 and 'vesselPoolLevel' in ends and 'vesselPoolPressure' in files['0.orig/p_rgh']


def test_moored_vessel_keeps_its_draft_when_the_sea_is_astern():
    case = lock_case(hull=v.Hull(length=14., beam=5., draft=1.2), rise=True, tide=t.Tide(distance=2000., heading='inland'))
    for stage, one in v.tidal_stages(case)[1]:
        assert one.lock.levels[0] == 0 and one.depth == pytest.approx(4 + stage['level'])
        assert one.lock.floor == pytest.approx(-one.depth) and one.lock.top == pytest.approx(2 - stage['level'])
        assert one.lock.levels[1] == pytest.approx(.1 - stage['level'], abs=1e-5) and one.tide_astern


def test_partly_filled_row_is_at_rest():
    case = replace(lock_case(tide=None), lock=replace(lock_case().lock, levels=(.05, .05, .05)))
    dz = v.layout(case)['surface_cell']; text = v.still_water(case)
    share = .05 / dz
    assert f'alpha.water {share:.6g} volScalarFieldValue p_rgh {999 * v.G * dz * share:.8g}' in text


def test_tide_round_trip_and_limits():
    case = v.Case(tide=t.Tide(record=((0., 0.), (10., .2), (30., 0.))))
    assert v.from_dict(json.loads(json.dumps(asdict(case)))) == case
    assert v.estimate(case)[1] == pytest.approx(4 * v.estimate(replace(case, tide=None))[1])
    with pytest.raises(ValueError, match='years'):
        v.Case(tide=t.Tide(), sediment=v.Sediment(years=5.))
    with pytest.raises(ValueError, match='Low water|Falling|Rising'):
        v.tidal_stages(v.Case(tide=t.Tide(constituents=((4., 24.84, 0.),))))


def test_older_files_and_steps():
    assert v.from_dict({'iterations': 500}).time_step == pytest.approx(.3 * 1. / 1.8)
    assert lock_case().time_step == pytest.approx(.16 / .5)
    assert v.first_guess(v.Case()) == pytest.approx(.9 * v.Case().theory()['drawdown']) and v.first_guess(v.Case(attitudes=1)) == 0


def test_towed_vessel_starts_gently_and_locks_do_not(tmp_path):
    case = v.Case(current=.2, speed=2., ); files, _ = v.case_files(case)
    for name in ('0/U', 'system/fvOptions'):
        f = tmp_path / name; f.parent.mkdir(exist_ok=True); f.write_text(files['0.orig/U'] if name == '0/U' else v.options(case, 0.))
    v.run_up(case, tmp_path); u, o = (tmp_path / '0/U').read_text(), (tmp_path / 'system/fvOptions').read_text()
    assert 'internalField uniform (0 0 0)' in u and '(0 (-0.2 0 0))' in u and f'({case.warm_up:.6g} (-2.2 0 0))' in u
    assert o.count('speeds (') == 3 and 'vesselFrame' in o            # both ends and the frame
    assert lock_case().warm_up == 0 and case.warm_up == pytest.approx(3 * case.hull.length / math.sqrt(9.81 * case.depth), rel=.01)


def test_tidal_run_carries_on_where_it_stopped(tmp_path, monkeypatch):
    ran, broken = [], [True]
    def run(case, folder, gain=1., start=None, previous=None):
        if case.tide:
            return v.run_tide(case, folder)
        if len(ran) == 2 and broken and broken.pop():
            raise RuntimeError('stopped')
        ran.append((folder.name, start)); return [dict(sinkage=.1, trim=0., step=(.01, .001))]
    monkeypatch.setattr(v, 'run', run); monkeypatch.setattr(v, 'stage_result', lambda *a: dict(sinkage=.11))
    case = v.Case(tide=t.Tide(**GENTLE))
    with pytest.raises(RuntimeError):
        v.run_tide(case, tmp_path)
    assert len(v.run_tide(case, tmp_path)) == 4 and [n for n, _ in ran] == ['stage1', 'stage2', 'stage3', 'stage4']
    assert ran[0][1] is None and ran[1][1] == pytest.approx((.11, .001))
    v.run_tide(replace(case, speed=1.5), tmp_path); assert len(ran) == 8   # new settings start again
