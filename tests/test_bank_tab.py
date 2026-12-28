# SPDX-License-Identifier: GPL-3.0-or-later
import json

import numpy as np
import pytest

pytest.importorskip('PyQt6')
from PyQt6.QtWidgets import QApplication, QMessageBox

import bank_stability as bs
import vessel_case as vc
from bank_tab import CASE_FILE, RESULTS, ROOT, SOURCES, BankTab


@pytest.fixture(scope='module')
def qapp():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def dialogs(monkeypatch):
    seen = []; monkeypatch.setattr(QMessageBox, 'warning', lambda *a: seen.append(a[-1])); return seen


def test_settings_round_trip_for_every_source(qapp):
    tab = BankTab()
    for _, key in SOURCES:
        tab.source.setCurrentIndex(tab.source.findData(key)); tab.file.setText('levels.csv'); tab.fleet.setPlainText('a b/run, 3\nrun2, 1.5'); tab.values['gap'].setValue(20); tab.values['spot_y'].setValue(3)
        data = json.loads(json.dumps(tab.settings())); other = BankTab(); other.show_case(data)
        assert json.loads(json.dumps(other.settings())) == data and data['water']['source'] == key
        assert [n for n, b in tab.blocks.items() if not b.isHidden()] == [key]


def test_soil_choice_fills_its_row_and_mistakes_block_the_run(qapp):
    tab = BankTab(); box = tab.soils.table.cellWidget(0, 0); box.setCurrentText('Sand'); tab.soils.fill(box, 'Sand')
    assert tab.soils.read()[0]['friction'] == 30.3 and tab.soils.read()[0]['thickness'] == 1.5
    tab.refresh(); assert tab.run_button.isEnabled()
    tab.soils.table.item(0, 2).setText('abc'); tab.refresh()
    assert not tab.run_button.isEnabled() and 'Soil layer 1' in tab.status.text()


def test_window_runs_the_bank_and_hands_its_shape_back(qapp, tmp_path, dialogs):
    from main_window import MainWindow
    window = MainWindow(); tab = window.tab_bank; calls = []; window.tab_execution.execute_command = lambda *a: calls.append(a)
    tab.save_button.click(); assert dialogs                         # no folder yet
    dialogs.clear(); window.set_case_directory(str(tmp_path)); tab.results_button.click(); tab.copy_button.click(); assert len(dialogs) == 2
    dialogs.clear(); (tmp_path / 'vessel-case.json').write_text(json.dumps(vc.asdict(vc.Case(width=60., side_slope=1.))))
    tab.copy_button.click(); assert tab.face.read()[0] == pytest.approx((26., -4.)) and tab.face.read()[-1] == pytest.approx((31., 1.))
    tab.points.show_rows([(0, 0, 1), (12, -.5, 1), (24, 0, 1)]); tab.values['each'].setValue(1)
    tab.run_button.click(); command, operation = calls[0]
    assert command[1:] == [str(ROOT / 'bank_stability.py'), 'run', CASE_FILE, RESULTS] and operation == 'bank'
    bs.run(tmp_path / CASE_FILE, tmp_path / RESULTS)
    tab.results_button.click(); assert not dialogs and 'safety factor' in tab.result_text.text() and tab.slider.isEnabled(); tab.slider.setValue(3)
    tab.send_button.click(); case = window.tab_vessel.case()
    assert not dialogs and window.tabs.currentWidget() is window.tab_vessel and case.bank_shape and max(q for _, q in case.bank_shape) > .02
    end = json.loads((tmp_path / RESULTS / 'bank.json').read_text()); line = vc.section(case, 1.)[60:]
    assert np.allclose(np.interp(end['z'], line[:, 1], line[:, 0]), end['end'], atol=.12)
    assert window.tab_execution is not None; window.close()


def test_fleet_lines_and_fit_button(qapp, tmp_path):
    tab = BankTab(); tab.set_case_directory(str(tmp_path)); tab.source.setCurrentIndex(tab.source.findData('fleet')); tab.fleet.setPlainText('one, 2\ntwo')
    tab.refresh(); assert not tab.run_button.isEnabled() and 'Fleet line' in tab.status.text()
    tab.fleet.setPlainText('one, 2'); tab.refresh(); assert tab.run_button.isEnabled() and tab.settings()['water']['runs'] == [('one', 2.)]
    calls = []; tab.command_requested.connect(lambda *a: calls.append(a)); tab.values['rate'].setValue(2.7); tab.fit_button.click()
    assert calls[0][0][2:] == ['fit', CASE_FILE, RESULTS, '--rate', '2.7'] and calls[0][1] == 'bank_fit'
