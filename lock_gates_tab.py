# SPDX-License-Identifier: GPL-3.0-or-later
"""Workbench page for shoaling and scour from working lock gates (SPH)."""
import json
import shutil
import sys
from pathlib import Path

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PyQt6.QtCore import Qt, QTimer, pyqtSignal
from PyQt6.QtWidgets import QComboBox, QFormLayout, QGroupBox, QHBoxLayout, QLabel, QLineEdit, QMessageBox, QPushButton, QScrollArea, QSlider, QSplitter, QTabWidget, QVBoxLayout, QWidget

import lock_sph as ls
from foam_io import write_case_files
from vessel_tab import add_fields, scrolled

CASE_FILE, RESULTS = 'lock-gates-case.json', 'lock-gates-results'
ROOT = Path(__file__).resolve().parent

# key, label, default, least, most, decimals, tip
LOCK = [('length', 'Chamber length between gates (m)', 40, 10, 400, 1, ''), ('width', 'Chamber width (m)', 10, 3, 60, 1, ''), ('canal', 'Canal width outside (m)', 20, 3, 200, 1, 'At least the chamber width'),
        ('floor', 'Floor (m, still water is 0)', -4, -20, -1, 2, 'The same floor is used in the lock and the canal'), ('top', 'Top of walls and gates (m)', 2, .2, 20, 2, 'Must stand above the higher water'),
        ('approach', 'Canal modelled past each end (m)', 24, 10, 200, 1, 'Longer costs more time')]
LEVELS = [('low', 'Lower side, astern (m)', 0, -10, 10, 2, 'The chamber starts at this level'), ('high', 'Higher side, ahead (m)', 1, -10, 10, 2, 'Its difference from the lower side drives the scour')]
CYCLE = [('open', 'Time to open a gate (s)', 45, 5, 600, 0, ''), ('close', 'Time to shut a gate (s)', 20, 5, 600, 0, ''), ('stand', 'Moving water followed after opening (s)', 5, 1, 300, 0, 'On top of the opening time'), ('wait', 'Wait at each level (minutes)', 10, 0, 600, 1, 'The gate stands open for boats. Mud settles, and muddy canal water creeps in along the bed. Costs almost no computing')]
WATER = [('mud_low', 'Mud in the lower canal (kg/m³)', .2, 0, 20, 3, 'Bayou water is often 0.05 to 0.5'), ('mud_high', 'Mud in the higher canal (kg/m³)', .2, 0, 20, 3, ''), ('sand_low', 'Sand in the lower canal (kg/m³)', 0, 0, 20, 3, ''), ('sand_high', 'Sand in the higher canal (kg/m³)', 0, 0, 20, 3, ''),
         ('mud_settling', 'Mud settling speed (mm/s)', .5, .001, 20, 3, 'Flocs of mud 0.1 to 1. Shoaling follows this closely'), ('sand_size', 'Sand size (mm)', .15, .06, 2, 3, '')]
BED = [('soft', 'Soft mud on the bed at the start (cm)', 5, 0, 200, 1, ''), ('fresh_moves', 'Soft mud moves above (Pa)', .15, .01, 5, 3, ''), ('fresh_rate', 'Soft mud wear rate (g/m² s)', .5, .001, 100, 3, 'Lost each second at twice that stress'), ('native_moves', 'Firm ground moves above (Pa)', .6, .05, 50, 2, ''), ('native_rate', 'Firm ground wear rate (g/m² s)', .1, .0001, 100, 4, ''),
       ('mud_share', 'Mud in the firm ground (share by weight)', .7, 0, 1, 2, ''), ('mud_density', 'Dry density of mud (kg/m³)', 500, 100, 1600, 0, 'Turns weight into depth. Fresh mud 200 to 500'), ('apron', 'Hard floor past each end of the lock (m)', 5, 0, 100, 1, 'Ground beyond it can scour'), ('loose', 'Firm ground that can wear away (m)', 2, 0, 20, 1, '')]
SIZES = [('Quick look: 0.5 m', .5), ('Normal: 0.33 m', 1 / 3), ('Fine: 0.25 m', .25), ('Very fine: 0.2 m', .2)]


class LockGatesTab(QWidget):
    command_requested = pyqtSignal(list, str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.case_dir, self.loading, self.values, self.stages = '', True, {}, 0
        root = QVBoxLayout(self); split = QSplitter(Qt.Orientation.Horizontal); root.addWidget(split, 1); self.pages = QTabWidget(); split.addWidget(self.pages); self._lock_page(); self._sediment_page(); self._run_page()
        self.views = QTabWidget(); split.addWidget(self.views); self.figure = Figure(figsize=(6, 5), layout='constrained'); self.canvas = FigureCanvasQTAgg(self.figure); self.views.addTab(scrolled(self.canvas, 460), 'Preview')
        results = QWidget(); box = QVBoxLayout(results); self.result_figure = Figure(figsize=(7, 7), layout='constrained'); self.result_canvas = FigureCanvasQTAgg(self.result_figure); box.addWidget(scrolled(self.result_canvas, 640), 1)
        row = QHBoxLayout(); self.slider = QSlider(Qt.Orientation.Horizontal); self.slider.setEnabled(False); row.addWidget(QLabel('Stage')); row.addWidget(self.slider, 1); box.addLayout(row); self.result_text = QLabel('Run the lock, then choose Show results.'); self.result_text.setWordWrap(True); box.addWidget(self.result_text); self.views.addTab(results, 'Results')
        split.setSizes([470, 640]); self.status = QLabel(); self.status.setWordWrap(True); self.status.setObjectName('diagnosticSummary'); root.addWidget(self.status)
        names = ('Save lock', self.save), ('Quick estimate', self.estimate), ('Save and run', self.run), ('Carry on a stopped run', self.resume), ('Show results', self.show_results), ('Make movie', self.make_movie); row = QHBoxLayout()
        self.save_button, self.quick_button, self.run_button, self.resume_button, self.results_button, self.movie_button = buttons = [QPushButton(n) for n, _ in names]
        for button, (_, action) in zip(buttons, names):
            button.clicked.connect(action); row.addWidget(button)
        root.addLayout(row); self.timer = QTimer(self); self.timer.setSingleShot(True); self.timer.setInterval(200); self.timer.timeout.connect(self.refresh); self.slider.valueChanged.connect(self.show_stage); self.show_case(dict(lock=dict(levels=[0, 0, 1.], top=2.)))

    # ------------------------------------------------------------ pages
    def _page(self, title):
        area = QScrollArea(); area.setWidgetResizable(True); body = QWidget(); area.setWidget(body); layout = QVBoxLayout(body); self.pages.addTab(area, title); return layout

    def _group(self, layout, title, fields=()):
        group = QGroupBox(title); form = QFormLayout(group); add_fields(form, fields, self.values, self.changed); layout.addWidget(group); return form

    def _note(self, form, text):
        note = QLabel(text); note.setWordWrap(True); form.addRow(note)

    def _lock_page(self):
        page = self._page('Lock and gates'); self._group(page, 'Lock', LOCK); self._group(page, 'Water levels', LEVELS); form = self._group(page, 'Gates'); self.gate = QComboBox(); self.gate.addItem('Sector or sliding: parts in the middle', 'sector'); self.gate.addItem('Lift: rises from the floor', 'lift'); self.gate.currentIndexChanged.connect(self.changed); form.addRow('Kind', self.gate)
        form = self._group(page, 'One lockage', CYCLE); self._note(form, 'The higher gate opens and fills the chamber, then shuts. The lower gate opens and empties it, then shuts. No vessel, salt or bank wear.'); page.addStretch()

    def _sediment_page(self):
        page = self._page('Mud and sand'); self._group(page, 'In the water', WATER); form = self._group(page, 'On the bed', BED); self._note(form, 'The starting values are typical, not measured. Samples of the canal water and the bed would improve the answer more than anything else.'); page.addStretch()

    def _run_page(self):
        page = self._page('Run'); form = self._group(page, 'Detail'); self.size = QComboBox()
        for label, value in SIZES:
            self.size.addItem(label, value)
        self.size.currentIndexChanged.connect(self.changed); form.addRow('Size of the water particles', self.size); self._note(form, 'Smaller is truer near the gates and much slower: half the size takes about 16 times as long.')
        self._note(form, 'Quick estimate gives the shoaling for shorter and longer waits in a few seconds, without the jets or a map.'); form = self._group(page, 'Many lockages', [('per_day', 'Lockages a day', 15, .1, 200, 1, 'Only used to turn counts into days')]); self.stage_text = QLineEdit(); self.stage_text.textChanged.connect(self.changed); form.addRow('Lockages in each stage', self.stage_text)
        self._note(form, 'One number is one computed lockage standing for that many. "1" is a single lockage. "1, 30, 100, 200" is four runs on a changing bed, 331 lockages in all.'); page.addStretch()

    # ------------------------------------------------------------ settings
    def settings(self):
        v = {k: b.value() for k, b in self.values.items()}; f = lambda x: float(f'{x:.10g}')
        try:
            stages = [int(q) for q in self.stage_text.text().replace(';', ',').split(',') if q.strip()]
        except ValueError:
            raise ValueError('Lockages in each stage must be whole numbers with commas between them') from None
        if not stages or min(stages) < 1:
            raise ValueError('Give at least one stage of one lockage or more')
        low, high = v['low'], v['high']; lock = dict({q[0]: v[q[0]] for q in LOCK}, levels=[low, low, high]); s = dict(mud=[v['mud_low'], v['mud_high']], sand=[v['sand_low'], v['sand_high']], mud_settling=f(v['mud_settling'] / 1000), sand_size=f(v['sand_size'] / 1000), soft=f(v['soft'] / 100), fresh_rate=f(v['fresh_rate'] / 1000), native_rate=f(v['native_rate'] / 1000), **{k: v[k] for k in ('fresh_moves', 'native_moves', 'mud_share', 'mud_density', 'apron', 'loose')})
        for bad, text in ((high <= low, 'The higher side must stand above the lower side'), (v['top'] <= high, 'Walls and gates must stand above the higher water'), (v['canal'] < v['width'], 'The canal must be at least as wide as the chamber'), (low - v['floor'] < 1, 'The water must be at least 1 m deep'), (v['length'] / 2 + 1 + v['approach'] <= v['length'] / 2 + 1 + v['apron'], 'Model more canal than the hard floor covers')):
            if bad:
                raise ValueError(text)
        case = dict(name=f"{'Sector' if self.gate.currentData() == 'sector' else 'Lift'} gates, {high - low:g} m difference in level", gate=self.gate.currentData(), lock=lock, cycle=dict(open=v['open'], close=v['close'], stand=v['stand'], wait=60 * v['wait']), sediment=s, stages=stages, lockages_per_day=v['per_day'], size=self.size.currentData()); ls.load({k: q for k, q in case.items() if k != 'size'}); return case

    def show_case(self, data):
        self.loading = True; size = data.get('size', .5); case = ls.load({k: v for k, v in data.items() if k != 'size'}); k, c, s = case['lock'], case['cycle'], case['sediment']
        for name, value in {**{q[0]: k[q[0]] for q in LOCK}, 'low': k['levels'][0], 'high': k['levels'][2], 'open': c['open'], 'close': c['close'], 'stand': c['stand'], 'wait': c['wait'] / 60, 'mud_low': s['mud'][0], 'mud_high': s['mud'][1], 'sand_low': s['sand'][0], 'sand_high': s['sand'][1], 'mud_settling': s['mud_settling'] * 1000, 'sand_size': s['sand_size'] * 1000, 'soft': s['soft'] * 100, 'fresh_rate': s['fresh_rate'] * 1000, 'native_rate': s['native_rate'] * 1000, 'per_day': case['lockages_per_day'], **{q: s[q] for q in ('fresh_moves', 'native_moves', 'mud_share', 'mud_density', 'apron', 'loose')}}.items():
            self.values[name].setValue(value)
        self.gate.setCurrentIndex(self.gate.findData(case['gate'])); self.size.setCurrentIndex(min(range(len(SIZES)), key=lambda i: abs(SIZES[i][1] - size))); self.stage_text.setText(', '.join(map(str, case['stages']))); self.loading = False; self.refresh()

    def set_case_directory(self, path):
        self.case_dir = path; file = Path(path) / CASE_FILE if path else None
        if file and file.is_file():
            try:
                self.show_case(json.loads(file.read_text()))
            except (OSError, ValueError, KeyError, TypeError) as exc:
                self.loading = False; self.status.setText(f'Could not read {CASE_FILE}: {exc}')

    # ------------------------------------------------------------ preview
    def changed(self, *_):
        if not self.loading and hasattr(self, 'timer'):
            self.timer.start()

    def refresh(self):
        if self.loading:
            return
        good = False
        try:
            data = self.settings(); case = ls.load({k: v for k, v in data.items() if k != 'size'}); g = ls.Grid(case, data['size']); need = ls.effort(case, g); good = True
        except (ValueError, TypeError, KeyError) as exc:
            self.status.setText(f'Fix this first: {exc}')
        for button in (self.save_button, self.quick_button, self.run_button, self.resume_button):
            button.setEnabled(good)
        if not good:
            return
        hours = need['hours'] * len(case['stages']); text = f"{hours * 60:.0f} minutes" if hours < 1.5 else f"{hours:.0f} hours" if hours < 48 else f"{hours / 24:.0f} days"; total = sum(case['stages']); self.status.setText(f"{need['particles']:,.0f} particles of water. {len(case['stages'])} computed lockage{'s' * (len(case['stages']) > 1)}, about {text} on this computer. Stands for {total:,} lockage{'s' * (total > 1)}, {total / case['lockages_per_day']:.1f} days." + ('' if shutil.which('gcc') else ' This page needs the gcc compiler, which was not found.')); self.figure.clear(); ls.sketch(case, g, self.figure); self.canvas.draw_idle()

    # ------------------------------------------------------------ actions
    def save(self):
        if not self.case_dir:
            QMessageBox.warning(self, 'Lock gates', 'Select a case folder at the top of the window first.'); return False
        try:
            data = self.settings(); write_case_files(self.case_dir, {CASE_FILE: json.dumps(data, indent=1) + '\n'})
        except (OSError, ValueError, TypeError) as exc:
            QMessageBox.warning(self, 'Lock gates', str(exc)); return False
        self.status.setText(f'Saved {CASE_FILE}.'); return True

    def run(self, _=False, extra=()):
        if self.save():
            self.command_requested.emit([sys.executable, str(ROOT / 'lock_sph.py'), 'run', CASE_FILE, RESULTS, *extra], 'lock_gates')

    def estimate(self):
        """Shoaling from the waits alone, in seconds; printed in the log like any run."""
        if self.save():
            self.command_requested.emit([sys.executable, str(ROOT / 'lock_sph.py'), 'quick', CASE_FILE], 'lock_gates_quick')

    def resume(self):
        self.run(extra=('--resume',))

    def _finished(self):
        folder = Path(self.case_dir or '.') / RESULTS
        if self.case_dir and (folder / 'results.json').is_file():
            return folder
        QMessageBox.warning(self, 'Lock gates', 'Run the lock first.')

    def make_movie(self):
        folder = self._finished()
        if folder:
            self.command_requested.emit([sys.executable, str(ROOT / 'lock_sph.py'), 'movie', RESULTS, str(folder.resolve() / 'lock-gates.mp4')], 'lock_gates_movie')

    def show_results(self):
        folder = self._finished()
        if folder:
            self.stages = len(json.loads((folder / 'results.json').read_text())); self.slider.blockSignals(True); self.slider.setRange(0, self.stages - 1); self.slider.setValue(self.stages - 1); self.slider.setEnabled(self.stages > 1); self.slider.blockSignals(False)
            if self.show_stage(self.stages - 1):
                self.views.setCurrentIndex(1)

    def show_stage(self, k):
        folder = Path(self.case_dir or '.') / RESULTS
        try:
            self.result_figure.clear(); ls.draw(folder, self.result_figure, k); self.result_text.setText(ls.words(folder, k)); self.result_canvas.draw_idle(); return True
        except (OSError, ValueError, KeyError, IndexError) as exc:
            QMessageBox.warning(self, 'Lock gates', f'Could not read the results: {exc}'); return False
