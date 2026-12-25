import csv
import json
import math
from datetime import datetime, timedelta
from pathlib import Path

import pytest

import ais_passages as ais
import bank_erosion as be

CASE = Path(__file__).resolve().parents[1] / 'wake_library' / 'bayou-example.json'


def test_primary_wave_satisfies_continuity_and_energy():
    c, v = be.Channel(60, 4), be.Vessel('tow', 60, 10, 2.7, 2.5)
    p = be.primary(c, v)
    left = c.area - 27 - 60 * p['drawdown']
    assert (2.5 + p['return_current']) * left == pytest.approx(2.5 * c.area)
    assert (2.5 + p['return_current']) ** 2 - 2.5 ** 2 == pytest.approx(2 * be.G * p['drawdown'])


def test_limit_speed_bounds():
    assert be.limit_speed(1e-6, 4) == pytest.approx(math.sqrt(be.G * 4), rel=.01)      # open water: critical
    speeds = [be.limit_speed(m, 4) for m in (.05, .1, .2, .4)]
    assert speeds == sorted(speeds, reverse=True)
    with pytest.raises(ValueError):
        be.primary(be.Channel(60, 2), be.Vessel('too deep', 60, 10, 2.7, 2))


def test_wave_theory_limits():
    assert be.wave_number(1, 100) == pytest.approx((2 * math.pi) ** 2 / be.G)            # deep
    assert 2 * math.pi / (60 * be.wave_number(60, 1)) == pytest.approx(math.sqrt(be.G), rel=.01)  # shallow
    t, k = be.wake_period(3, 50), None
    k = be.wave_number(t, 50)
    assert 2 * math.pi / (t * k) == pytest.approx(3 * math.cos(math.radians(35.27)), rel=1e-3)


def test_wake_grows_with_speed_and_fades_with_distance():
    heights = [be.wake_height(200, v, 4, 20)[0] for v in (2, 3, 4, 5)]
    assert heights == sorted(heights) and 0 < heights[0] < heights[-1] < 1.5
    assert be.wake_height(200, 4, 4, 80)[0] < be.wake_height(200, 4, 4, 20)[0]
    assert be.wake_height(200, 4, 4, 20)[1] and not be.wake_height(200, 8, 4, 20)[1]


def test_annual_totals_scale_with_traffic_and_calibrate():
    channel, vessels, soil, spread = be.load(CASE)
    one = be.annual(channel, vessels, soil)[0]
    two = be.annual(channel, [be.replace(v, passages=2 * v.passages) for v in vessels], soil)[0]
    assert two['wave_power_retreat'] == pytest.approx(2 * one['wave_power_retreat'])
    assert two['excess_shear_retreat'] == pytest.approx(2 * one['excess_shear_retreat'])
    assert one['wave_power_retreat'] == pytest.approx(soil.marsh_erodibility * one['mean_wave_power'])
    low, middle, high = be.uncertainty(channel, vessels, soil, spread, 60)['wave_power_retreat']
    assert 0 < low < middle < high
    slower = be.slow_down(channel, vessels, soil)
    assert slower[1] == pytest.approx(1) and slower[.7] < slower[.9] < 1


def test_strong_soil_does_not_erode_by_shear():
    channel, vessels, soil, _ = be.load(CASE)
    assert be.annual(channel, vessels, be.replace(soil, critical_stress=1e4))[0]['excess_shear_retreat'] == 0


def write_ais(path, tracks):
    start = datetime(2025, 1, 1)
    with open(path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow('MMSI,BaseDateTime,LAT,LON,SOG,VesselName,VesselType,Length,Width,Draft'.split(','))
        for mmsi, hour, lats, extra in tracks:
            for i, lat in enumerate(lats):
                w.writerow([mmsi, (start + timedelta(hours=hour, minutes=2 * i)).isoformat(), lat, -92.295, 6, 'V' + str(mmsi), *extra])


def test_ais_counts_real_crossings_once(tmp_path):
    path, gate = tmp_path / 'ais.csv', (-92.30, 29.75, -92.29, 29.75)
    write_ais(path, [(1, 0, [29.745, 29.749, 29.753], (31, 24, 8, '')),       # northbound
                     (1, 5, [29.753, 29.749, 29.745], (31, 24, 8, '')),       # returns later
                     (2, 1, [29.745, 29.749], (30, '', '', '')),              # never reaches the gate
                     (3, 2, [29.749, 29.751, 29.7499, 29.752], (99, 20, 5, 2))])  # GPS scatter
    rows = ais.read([path, path])                                             # duplicate file
    found = ais.passages(rows, gate)
    assert [(p['mmsi'], p['direction']) for p in found] == [('1', 1), ('3', 1), ('1', -1)]
    assert found[0]['speed_m_s'] == pytest.approx(6 * ais.KNOT, abs=.01)
    assert found[0]['group'] == 'tug or tow' and found[0]['assumed'] == 'draft'
    out = tmp_path / 'p.csv'
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, found[0]); w.writeheader(); w.writerows(found)
    vessels = be.read_passages(out, .5)
    assert len(vessels) == 3 and vessels[0].passages == 2


def test_ais_rejects_other_files(tmp_path):
    (tmp_path / 'x.csv').write_text('a,b\n1,2\n')
    with pytest.raises(ValueError, match='lacks AIS columns'):
        ais.read([tmp_path / 'x.csv'])
