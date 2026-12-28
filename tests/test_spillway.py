# SPDX-License-Identifier: GPL-3.0-or-later
import copy
import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip('numba')
import river2d as r2
import spillway as s

CASE = Path(__file__).resolve().parents[1] / 'tutorials/bonnetCarre/opening-2011.json'


def small():
    c = copy.deepcopy(s.load(CASE)); c['river'].update(upstream_m=1500, downstream_m=2500); c['floodway']['length'] = 9000
    return c


def test_layout_follows_the_reported_sizes():
    m = s.Spillway(s.load(CASE), 100.); f = m.case['floodway']; x = m.x[:, None] * np.ones_like(m.flood)
    wide = lambda j: m.flood[:, j].sum() * 100 / s.FT
    j = np.where(m.flood.any(0))[0]; assert wide(j[0]) == pytest.approx(f['width_river'], abs=400) and wide(j[-1]) == pytest.approx(f['width_lake'], abs=700)
    assert len(j) * 100 / s.FT == pytest.approx(f['length'], abs=200) and m.m.z[30 + 80, j[0]] / s.FT == pytest.approx(12, abs=.2) and m.m.z[30 + 80, j[-1]] / s.FT == pytest.approx(0, abs=.2)
    assert m.full.sum() / s.FT == pytest.approx(7000) and sorted(set(np.round(m.m.crest / s.FT, 6))) == [15., 17.]
    m.set(350, 1.); assert m.m.leak.max() == 0; m.set(0, 1.); assert m.m.length.max() == 0 and m.m.leak.sum() / s.FT == pytest.approx(7000 * .068)


def test_short_run_keeps_its_sand_and_draws(tmp_path):
    f = tmp_path / 'c.json'; f.write_text(json.dumps(small())); got = s.run(f, tmp_path / 'out', 200., 200., days=6)
    assert abs(got['budget_error']) < 1e-9 and got['peak_flow'] > 2000 and 0 < got['sand_share'] < got['water_share']      # skimming takes less sand than water
    from matplotlib.figure import Figure
    s.draw(tmp_path / 'out', Figure(figsize=(8, 5)), 3); assert 'observed 8,950' in s.summary(tmp_path / 'out')


def test_survey_replaces_the_ground_only_where_it_reaches(tmp_path):
    x, y = np.meshgrid(np.arange(-500, 501, 50.), np.arange(100, 701, 50.)); np.savetxt(tmp_path / 'bed.csv', np.c_[x.ravel(), y.ravel(), np.full(x.size, -40.)], delimiter=',', header='x,y,z')
    c = dict(small(), survey='bed.csv'); m, plain = s.Spillway(c, 100., base=tmp_path), s.Spillway(small(), 100.); hit = m.m.z == -40.
    assert 0 < m.surveyed < .5 and hit.any() and np.array_equal(m.m.z[~hit], plain.m.z[~hit])
    np.savetxt(tmp_path / 'bed.csv', [[1e6, 1e6, 0], [1e6 + 1, 1e6, 0], [1e6, 1e6 + 1, 0]], delimiter=',')
    with pytest.raises(ValueError, match='do not reach'):
        s.Spillway(c, 100., base=tmp_path)
