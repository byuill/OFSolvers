# SPDX-License-Identifier: GPL-3.0-or-later
import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import lock_sph as L

HERE = Path(__file__).resolve().parents[1]
gcc = pytest.mark.skipif(not shutil.which('gcc'), reason='needs gcc')


def go(tmp, case, size, end, change=lambda t: t, frame=1.):
    g = L.Grid(case, size); bed = L.first_bed(case, g); L.write_bed(tmp / 'a.start', bed); (tmp / 's.txt').write_text(change(L.settings(case, g, end=end, frame=frame))); subprocess.run([str(L.program()), str(tmp / 's.txt'), str(tmp / 'a.start'), str(tmp / 'a')], check=True); shutil.copy(tmp / 'a.frames', tmp / 'stage0.frames'); return g, bed, L.read_bed(tmp / 'a.bed', g), np.loadtxt(tmp / 'a.log')


def drop(text, *keys):
    for k in keys:
        text = re.sub(rf'(?m)^{k} .*\n', '', text)
    return text


@gcc
def test_dam_break_matches_openfoam(tmp_path):
    """4.5 m of water let go onto 4 m. After 2.6 s interFoam on fine cells gives a level of 0.283 m moving at 0.421 m/s; Stoker's wave without ripples, 0.246 and 0.380."""
    case = L.load({'gate': 'lift', 'lock': {'width': 6., 'canal': 6., 'approach': 25.}, 'sediment': {'mud': [0, 0], 'soft': 0.}}); g, _, _, log = go(tmp_path, case, .5, 2.6, lambda t: drop(t, 'opening0', 'opening1', 'hold') + 'opening0 0 1\nopening1 0 1\nramp 0\n', .5)
    _, _, m, _ = list(L.frames(tmp_path))[-1]; q = (g.x > 11) & (g.x < 18); assert m[q, :, 1].mean() == pytest.approx(.265, abs=.08) and -m[q, :, 2].mean() == pytest.approx(.40, rel=.12)
    ahead = g.x < -5; assert np.abs(m[ahead, :, 2]).mean() < .06                       # the wave has not come this far


@gcc
def test_mud_settles_and_none_is_lost(tmp_path):
    case = L.load({'lock': {'levels': [0, 0, 0]}, 'sediment': {'mud': [.2, .2], 'sand': [.01, .01], 'soft': 0.}}); g, before, after, log = go(tmp_path, case, .5, 9., lambda t: drop(t, 'opening0', 'opening1', 'hold') + 'hold 8 1200 0\n')
    q = g.wet & (abs(g.X) < 40); assert after[1][..., 0][q].mean() == pytest.approx(.2 * 5e-4 * 1205, rel=.12)
    assert after[1][..., 1][q].mean() == pytest.approx(.01 * 4, rel=.12)                # all the sand is down after 20 minutes
    b = L.balance(tmp_path / 'a.log'); assert abs(b['mud_error']) < .01 and np.abs(log[4:, 3:6]).max() < .05


@gcc
def test_chamber_fills_through_an_opening_gate(tmp_path):
    case = L.load(HERE / 'tutorials/lockSph/sector-gates.json'); g, before, after, log = go(tmp_path, case, .5, 34.); at = lambda t, k: log[np.argmin(abs(log[:, 0] - t)), k]
    assert abs(at(6, 4)) < .03 and at(33, 4) == pytest.approx(.5, abs=.08) and np.abs(log[:, 3]).max() < .06 and 8 < np.convolve(log[:, 7], np.ones(6) / 6)[:-6].max() < 25
    assert log[-1, 10] > 0 and abs(L.balance(tmp_path / 'a.log')['mud_error']) < .01     # the jet lifts mud, and all of it is accounted for
    w = [q for q in L.frames(tmp_path) if q[0] > 33.5][-1][3]; far = (w[:, 0] > 31) & (w[:, 0] < 39); assert abs(w[far & (w[:, 1] < -3), 2].mean() - w[far & (w[:, 1] > -1), 2].mean()) < .12          # the canal runs evenly, with no roll by the moving end


def test_cases_load_and_grids_fit():
    for f in (HERE / 'tutorials/lockSph').glob('*.json'):
        c = L.load(f); g = L.Grid(c, 1 / 3); assert g.wet.any() and 'gate1 20.0 ' in L.settings(c, g)
    with pytest.raises(ValueError):
        L.load({'lock': {'widht': 3}})
    g = L.Grid(L.load({}), .3); assert g.chalf == pytest.approx(5.1) and g.gate == pytest.approx(20.1) and g.nx * .3 == pytest.approx(2 * g.end)     # lengths go to whole particles
    with pytest.raises(ValueError):
        L.Grid(L.load({'lock': {'width': 3.}}), .5)


def test_repeating_lockages_never_digs_below_the_hard_floor():
    c = L.load({}); g = L.Grid(c, .5); a = L.first_bed(c, g); b = tuple(q.copy() for q in a); b[1][g.wet, 0] -= 1.; new, used = L.step_on(c, a, b, 500, most=1.); assert (new[1] >= 0).all() and (new[2] >= 0).all() and (L.height(c, new) >= new[0] - 1e-9).all() and 0 < used <= 500
    b[1][:3, :, 0] += 90.; new, used = L.step_on(c, a, b, 500, most=1., g=g); assert used > 100 and new[1][:3, :, 0].max() < 200           # mud swept up by the end wall does not hold the chain back


@gcc
@pytest.mark.parametrize('mud, seconds', [(.1, 600), (.1, 1200), (1., 300), (1., 1200)])
def test_muddy_water_creeps_in_like_a_measured_lock_exchange(mud, seconds):
    """Share of the chamber swapped is tanh(t c / 2 L) with c = sqrt(g' H) / 2 in the sea-lock formula (Deltares, libzsf)."""
    case = L.load({'lock': {'approach': 80.}, 'sediment': {'mud_settling': 0.}}); left, fell = L.wait(case, 5., 0., mud, seconds); speed = (9.81 * (1 - 1000 / 2650) * mud / 1000 * 5) ** .5 / 2
    assert left / mud == pytest.approx(np.tanh(speed * seconds / 80), rel=.12) and fell == 0


@gcc
def test_a_wait_settles_by_hand_and_a_busy_lock_repeats():
    case = L.load({}); left, fell = L.wait(case, 5., .2, .2, 600.); assert fell == pytest.approx(.2 * 5e-4 * 600, rel=.01) and left == pytest.approx(.2 - fell / 5, rel=.01)
    stirred = L.wait(case, 5., .2, .2, 600., swirl=.5)[1]; assert .7 * fell < stirred < fell                        # leftover swirl holds mud off the bed for a short while
    mud = L.routine(case); assert .1 < mud < .2 and L.routine(L.load({'cycle': {'wait': 60.}})) > mud
    alone, crept = L.shoaling(case); longer = L.shoaling(L.load({'cycle': {'wait': 1800.}})); assert crept > alone > .05 and longer[1] / longer[0] > crept / alone      # the longer the gate stands open, the more creeps in
