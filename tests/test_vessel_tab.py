import json
from pathlib import Path

import pytest

import vessel_case as vc
from vessel_tab import CASE_FILE, EXAMPLES, RESULTS, ROOT, VesselTab, moves_from, timetable


def test_gate_speed_becomes_a_timetable_and_back():
    opening = timetable(0, [(20, 100, 2), (100, 25, 1.5)])
    assert opening == ((0., 0.), (20., 0.), (70., 1.), (100., 1.), (150., .25))
    start, moves = moves_from(opening)
    assert start == 0 and moves == [(20., 100., pytest.approx(2)), (100., 25., pytest.approx(1.5))]
    assert timetable(100, []) == ((0., 1.),)
    for bad in ([(0, 100, 0)], [(0, 120, 1)], [(0, 100, 1), (50, 0, 1)]):
        with pytest.raises(ValueError):
            timetable(0, bad)


@pytest.mark.parametrize('name', [n for _, n in EXAMPLES])
def test_examples_survive_the_page(qapp, name):
    tab = VesselTab()
    case = vc.load(ROOT / 'tutorials/vesselWake' / name)
    tab.show_case(case)
    assert tab.case() == case
    assert tab.run_button.isEnabled() and 'cells' in tab.status.text()


def test_page_reports_mistakes_and_blocks_running(qapp):
    tab = VesselTab()
    tab.plain['depth'].setValue(2.); tab.refresh()
    assert 'clearance' in tab.status.text() and not tab.run_button.isEnabled()
    tab.plain['depth'].setValue(4.); tab.refresh()
    assert tab.run_button.isEnabled()


def test_window_saves_runs_and_reloads(qapp, tmp_path, dialogs):
    from main_window import MainWindow
    window = MainWindow(); tab = window.tab_vessel
    tab.save_button.click()
    assert dialogs                                                  # no folder yet
    dialogs.clear(); window.set_case_directory(str(tmp_path))
    tab.example.setCurrentIndex([n for _, n in EXAMPLES].index('lock-sediment.json')); tab.load_example()
    tab.gates[1].add_move(70, 0, 5); tab.sediment['ahead'].setValue(.7)
    calls = []; window.tab_execution.execute_command = lambda *a: calls.append(a)
    tab.run_button.click()
    command, operation = calls[0]
    assert command[1:] == [str(ROOT / 'vessel_case.py'), 'run', CASE_FILE, RESULTS, '--verbose'] and operation == 'vessel'
    saved = vc.load(tmp_path / CASE_FILE)
    assert saved.sediment.ahead == .7 and saved.lock.gates[1].opening[-1] == (90., 0.)
    other = VesselTab(); other.set_case_directory(str(tmp_path))
    assert other.case() == saved
    tab.results_button.click(); tab.movie_button.click()
    assert len(dialogs) == 2                                        # nothing has run
    window.set_busy(True)
    assert not window.tabs.isTabEnabled(window.tabs.indexOf(tab))
    window.set_busy(False); window.close()


def test_sediment_settings_reach_the_solver():
    q = vc.Sediment(bed_stress=.2, bank_stress=.8, ahead=.3, astern=.1)
    files, _ = vc.case_files(vc.Case(sediment=q, width=60., side_slope=2., current=-.5))
    text = files['constant/sedimentProperties']
    assert 'bedVelocity (-1.3 0 0)' in text and 'bankPort { thetaCrit' in text
    assert float(text.split('thetaCrit ')[1].split(';')[0]) * 1650 * vc.G * q.grain == pytest.approx(.2)
    assert 'inletValue uniform 0.3' in files['0.orig/C'] and 'U (-1.3 0 0)' in files['0.orig/U'] and 'uniform (-1.8 0 0)' in files['0.orig/U']
    assert vc.from_dict(json.loads(json.dumps(vc.asdict(vc.Case(sediment=q))))).sediment == q
    with pytest.raises(ValueError):
        vc.Sediment(bed_stress=0)
