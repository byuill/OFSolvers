# SPDX-License-Identifier: GPL-3.0-or-later
import math
import shutil

import numpy as np
import pytest

import creek_sph as C

gcc = pytest.mark.skipif(not shutil.which('gcc'), reason='needs gcc')


def test_the_creek_is_a_step_pool_creek():
    c = C.load({}); t = C.terrain(c); x, z = t['crest']; assert len(x) >= 5 and (np.diff(z) < 0).all() and np.polyfit(x, z, 1)[0] == pytest.approx(-.08, abs=.004)
    ground = t['rock'] + t['gravel']; mid = ground[np.arange(len(t['x'])), (t['middle'] / .05).astype(int)]; high = [z[k] - mid[(t['x'] > x[k]) & (t['x'] < x[k + 1])].min() for k in range(len(x) - 1)]; ratio = np.mean(high) / np.mean(np.diff(x)) / .08; assert 1 < ratio < 2.3          # steepness that natural step-pools settle at (Abrahams and others, 1995)
    bed = abs(t['y'][None] - t['middle'][:, None]) < 2.7; share = (t['gravel'] > .01)[bed].mean(); assert .15 < share < .6 and t['gravel'].max() <= .301          # mostly bare rock, a thin cover
    s = t['cobbles']; assert len(s) == 2200 and s[:, 3].min() >= .09 and s[:, 3].max() <= .26; again = C.terrain(c); assert np.array_equal(again['rock'], t['rock']) and np.array_equal(again['cobbles'], s)
    wet = t['level'] > -90; assert (t['level'] > ground)[wet].all() and wet[:, 0].sum() == 0


@pytest.mark.parametrize('case, word', [({'flow': 0}, 'flow'), ({'size': .5}, 'particle size'), ({'channel': {'slope': .5}}, 'slope'), ({'channel': {'across': 7.}}, 'wider'), ({'bolders': 1}, 'Unknown')])
def test_mistakes_are_named(case, word):
    with pytest.raises(ValueError, match=word):
        C.load(case)


def test_water_fills_hollows_to_the_lip():
    z = np.array([[3, 3, 3], [3, 0, 3], [3, 1, 3], [3, 2, 3], [3, -1, 3.]]); assert C.fill(z, 1.)[1:4, 1].tolist() == [2, 2, 2]


@gcc
@pytest.mark.parametrize('slope, moves', [(.01, False), (.05, True)])
def test_a_plain_flume_runs_at_the_log_law_depth_and_moves_the_right_stones(tmp_path, slope, moves):
    """0.5 m2/s down a plain bed. At 5% the depth by hand is 0.17 m. 0.1 m stones feel a Shields number of 0.024 at 1% and 0.07 at 5%; they should start to move near 0.05."""
    q = .5; c = C.load(dict(kind='plane', size=.1, flow=2 * q, channel=dict(length=20., across=6., slope=slope, width=2., step_length=2.), boulders=dict(scattered=0, blocks=0), gravel=dict(thickness=0.), time=dict(settle=8., loose=.01, run=18., frame=5.))); t = C.terrain(c); X, Y = np.meshgrid(np.arange(9, 16, .5), np.arange(2.4, 3.7, .3)); t['cobbles'] = np.c_[X.ravel(), Y.ravel(), -slope * X.ravel() + .0495, np.full(X.size, .1)]; C.write(c, tmp_path, t)
    import subprocess
    subprocess.run([str(C.program()), *(str(tmp_path / k) for k in ('settings.txt', 'terrain.bin', 'cobbles.bin', 'run'))], check=True, stdout=subprocess.DEVNULL); d = C.result(tmp_path); assert d['log'][-4:, 2].mean() == pytest.approx(2 * q, rel=.12)
    s = list(C.frames(tmp_path)); far = np.hypot(*(s[-1][2] - s[0][2])[:, :2].T) > .1; assert far.mean() > .9 if moves else far.mean() < .1
    if moves:
        by_hand = .2
        for _ in range(60):
            by_hand = q / (math.sqrt(9.81 * by_hand * slope) / .41 * math.log(11 * by_hand / .03))
        k = d['depth'][(d['x'] > 5) & (d['x'] < 9)][:, abs(d['y'] - 3) < .6].mean(); assert k == pytest.approx(by_hand, rel=.15)
