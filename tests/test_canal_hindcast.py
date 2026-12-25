import csv
import json
import math
from pathlib import Path

import pytest

import bank_erosion as be
import canal_hindcast as ch

CASE = json.loads((Path(__file__).resolve().parents[1] / 'wake_library/freshwater-bayou.json').read_text())


@pytest.fixture(scope='module')
def canal():
    return ch.Canal(CASE)


def test_fit_reaches_the_calibration_width(canal):
    for cause in ch.CAUSES.values():
        k, years, widths, rates = ch.hindcast(canal, cause, 178)
        at_1990 = widths[abs(years - 1990).argmin()]
        assert at_1990 == pytest.approx(178, abs=.5) and min(rates) > 0


def test_later_surveys_do_not_affect_the_fit(canal):
    changed = json.loads(json.dumps(CASE))
    for c in changed['checks']:
        c['best'] *= 10
    assert ch.hindcast(ch.Canal(changed), (1, 0, 0), 178)[0] == ch.hindcast(canal, (1, 0, 0), 178)[0]


def test_power_scales_with_traffic_but_wind_does_not(canal):
    one, two = canal.power(1990, 178), canal.power(1990, 178, 2)
    assert two[:2] == pytest.approx(2 * one[:2]) and two[2] == one[2]


def test_shelf_does_not_slow_vessels_in_the_cut():
    deep = be.Channel(53, 3.7, 2)
    shelf = be.Channel(178, 3.7, 2, 53, 1.2)
    assert shelf.mean_depth == pytest.approx(deep.mean_depth)
    assert shelf.area == pytest.approx(deep.area + 125 * 1.2)
    assert be.limit_speed(20 / shelf.area, shelf.mean_depth) > be.limit_speed(20 / deep.area, deep.mean_depth)


def test_wind_power_grows_with_fetch_and_speed():
    assert be.wind_power(100, 5) < be.wind_power(200, 5) < be.wind_power(200, 6)
    # Deep-water fetch-limited theory: height ~ F^1/2 and period ~ F^1/3.
    assert be.wind_power(200, 5) / be.wind_power(100, 5) == pytest.approx(2 ** (4 / 3), rel=1e-6)


def test_scenarios_order(canal):
    k, _, widths, _ = ch.hindcast(canal, (1, 0, 0), 178)
    f = list(ch.forecast(CASE, k, (1, 0, 0), widths[-1], 2026).values())
    old, fast, _, busy, slower, six = f
    assert six < slower < old < fast and old < busy


def test_ais_fleet_replaces_assumptions(tmp_path):
    rows = [dict(group=g, length_m=30, beam_m=8, draft_m=2, block=.5, speed_m_s=v) for g, v in (('fishing', 3), ('fishing', 4), ('cargo', 5))]
    with open(tmp_path / 'p.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)
    fleet = {v['name']: v for v in ch.use_passages(CASE, tmp_path / 'p.csv')['fleet']}
    assert fleet['fishing']['share'] == pytest.approx(2 / 3) and fleet['fishing']['speed'] == 3.5
    assert math.isclose(sum(v['share'] for v in fleet.values()), 1)
