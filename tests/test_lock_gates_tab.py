# SPDX-License-Identifier: GPL-3.0-or-later
import json

import pytest

pytest.importorskip('PyQt6')
from PyQt6.QtWidgets import QApplication, QMessageBox

import lock_sph as ls
from lock_gates_tab import CASE_FILE, RESULTS, LockGatesTab


@pytest.fixture(scope='module')
def qapp():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def dialogs(monkeypatch):
    seen = []; monkeypatch.setattr(QMessageBox, 'warning', lambda *a: seen.append(a[-1])); return seen


def test_settings_round_trip(qapp):
    tab = LockGatesTab(); tab.values['length'].setValue(61.3); tab.values['mud_settling'].setValue(.35); tab.values['wait'].setValue(12.5); tab.gate.setCurrentIndex(1); tab.stage_text.setText('1, 20; 300'); tab.size.setCurrentIndex(2)
    data = json.loads(json.dumps(tab.settings())); other = LockGatesTab(); other.show_case(data); assert json.loads(json.dumps(other.settings())) == data
    assert data['stages'] == [1, 20, 300] and data['gate'] == 'lift' and data['size'] == .25 and data['sediment']['mud_settling'] == 3.5e-4 and ls.load(data)['cycle']['wait'] == 750


def test_mistakes_block_the_run(qapp):
    tab = LockGatesTab(); tab.refresh(); assert tab.run_button.isEnabled() and 'particles' in tab.status.text()
    for key, bad, word in (('high', -.5, 'higher side'), ('canal', 6, 'as wide'), ('top', .5, 'above')):
        old = tab.values[key].value(); tab.values[key].setValue(bad); tab.refresh(); assert not tab.run_button.isEnabled() and word in tab.status.text(); tab.values[key].setValue(old)
    tab.stage_text.setText('1, two'); tab.refresh(); assert 'whole numbers' in tab.status.text()


def test_save_and_run_in_a_case_folder(qapp, dialogs, tmp_path):
    tab = LockGatesTab(); tab.run(); assert dialogs and 'case folder' in dialogs[0]
    tab.set_case_directory(str(tmp_path)); seen = []; tab.command_requested.connect(lambda c, n: seen.append((c, n))); tab.run(); tab.resume(); tab.estimate(); assert seen[2][0][2:] == ['quick', CASE_FILE] and seen[0][0][2:] == ['run', CASE_FILE, RESULTS] and seen[1][0][-1] == '--resume' and (tmp_path / CASE_FILE).is_file()
    tab.show_results(); assert 'Run the lock first' in dialogs[-1]
    again = LockGatesTab(); again.set_case_directory(str(tmp_path)); assert again.settings() == tab.settings()
