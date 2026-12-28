# SPDX-License-Identifier: GPL-3.0-or-later
"""Workbench page for bank stability and toe erosion through time."""
import json
import math
import sys
from dataclasses import asdict, replace
from pathlib import Path

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PyQt6.QtCore import Qt, QTimer, pyqtSignal
from PyQt6.QtWidgets import (QCheckBox, QComboBox, QFileDialog, QFormLayout, QGroupBox, QHBoxLayout, QHeaderView, QLabel, QLineEdit, QMessageBox, QPlainTextEdit,
                             QPushButton, QScrollArea, QSlider, QSplitter, QTableWidget, QTableWidgetItem, QTabWidget, QVBoxLayout, QWidget)

import bank_stability as bs
import vessel_case as vc
from foam_io import write_case_files
from vessel_tab import CASE_FILE as VESSEL_FILE, RESULTS as VESSEL_RESULTS, Table, add_fields, scrolled

CASE_FILE, RESULTS = 'bank-case.json', 'bank-results'
ROOT = Path(__file__).resolve().parent

# key, label, default, least, most, decimals, tip, scale to SI
WATER = [('water_table', 'Water table far inland (m above still water)', 0, -50, 50, 2, '', 1), ('far', 'How far inland that is (m)', 30, 1.1, 5000, 1, '', 1),
         ('conductivity', 'Bank conductivity (m/day)', .0864, 1e-6, 1e4, 6, 'How fast water seeps through. Clay about 0.0001 to 0.1, silt 0.01 to 1, sand 1 to 100', 1 / 86400),
         ('drainable', 'Share of the soil that drains', .05, .001, .5, 3, 'Clay about 0.02 to 0.05, sand 0.2 to 0.3', 1), ('suction', 'Most suction counted (kPa)', 20, 0, 500, 1, 'Suction above the water table holds soil together. 0 is cautious', 1)]
EXTRA = [('crack', 'Tension crack depth (m)', 0, 0, 20, 2, '', 1), ('roots', 'Extra cohesion from roots (kPa)', 0, 0, 100, 2, '', 1), ('root_depth', 'Root depth (m)', .5, 0, 10, 2, '', 1),
         ('surcharge', 'Load on the bank top (kPa)', 0, 0, 500, 1, 'Traffic, spoil or a levee', 1),
         ('firm', 'Depth of soft ground below the bed (m)', 5, 0, 100, 1, 'Deep curved slides stop at firm ground', 1)]
SOURCES = [('Levels typed here', 'levels'), ('Level file (CSV)', 'csv'), ('3D vessel passage', 'vessel'), ('Mixed fleet of 3D vessel runs', 'fleet'), ('Tidal day, with vessels passing', 'tide'), ('Lock run', 'lock'), ('Any saved OpenFOAM case', 'openfoam')]
HINTS = {'levels': 'Times in hours. Stress is what the flow puts on the bank; 0 if you do not know it.',
         'csv': 'Columns: time in seconds or dates, level in m, then stress in Pa. Put "hours" in the time heading for hours, and "current m/s" in the third for speed.',
         'vessel': 'Uses the finished run on the Vessels page: the fall in water and the stress on the bank as the vessel goes by.',
         'fleet': 'One vessel run on each line: its results folder, a comma, then vessels a day. All runs must share one canal.',
         'tide': 'Uses a finished run with a tide on the Vessels page. Each passing vessel brings the 3D result of the nearest stage of the tide.',
         'lock': 'Uses the water levels of a finished lock run on the Vessels page.',
         'openfoam': 'Reads the water level and speed at one spot from every saved time of a case with a free surface.'}
COLUMNS = [('thickness', 'Thick (m)', 1), ('cohesion', 'Cohesion (kPa)', 1), ('friction', 'Friction (°)', 1), ('weight', 'Weight (kN/m³)', 1),
           ('suction_angle', 'Suction (°)', 1), ('critical', 'Erodes above (Pa)', 1), ('erodibility', 'Erodibility (cm³/N s)', 1e-6)]


class SoilTable(QWidget):
    """Soil layers from the top down. Picking a soil type fills the row."""
    changed = pyqtSignal()

    def __init__(self):
        super().__init__()
        box = QVBoxLayout(self); box.setContentsMargins(0, 0, 0, 0)
        self.table = QTableWidget(0, 1 + len(COLUMNS)); self.table.setHorizontalHeaderLabels(['Soil'] + [c[1] for c in COLUMNS]); self.table.verticalHeader().hide()
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents); self.table.setMinimumHeight(170); box.addWidget(self.table)
        row = QHBoxLayout(); self.add_button, self.drop_button = QPushButton('Add a layer below'), QPushButton('Remove selected'); row.addWidget(self.add_button); row.addWidget(self.drop_button); box.addLayout(row)
        self.add_button.clicked.connect(lambda: (self.add(bs.SOILS['Clay']), self.changed.emit())); self.drop_button.clicked.connect(self.remove); self.table.itemChanged.connect(lambda *_: self.changed.emit())

    def add(self, soil):
        self.table.blockSignals(True); r = self.table.rowCount(); self.table.insertRow(r)
        names = QComboBox(); names.setEditable(True); names.addItems(bs.SOILS); names.setCurrentText(soil.name)
        names.textActivated.connect(lambda name, box=names: self.fill(box, name)); names.lineEdit().editingFinished.connect(self.changed); self.table.setCellWidget(r, 0, names)
        self._numbers(r, soil); self.table.blockSignals(False)

    def _numbers(self, r, soil, skip=()):
        for c, (key, _, scale) in enumerate(COLUMNS, 1):
            if key not in skip:
                self.table.setItem(r, c, QTableWidgetItem(f'{getattr(soil, key) / scale:.6g}'))

    def fill(self, box, name):
        for r in range(self.table.rowCount()):
            if self.table.cellWidget(r, 0) is box and name in bs.SOILS:
                self.table.blockSignals(True); self._numbers(r, bs.SOILS[name], ('thickness',)); self.table.blockSignals(False)
        self.changed.emit()

    def remove(self):
        if self.table.rowCount() > 1:
            self.table.removeRow(self.table.currentRow() if self.table.currentRow() >= 0 else self.table.rowCount() - 1); self.changed.emit()

    def show_soils(self, soils):
        self.table.setRowCount(0)
        for s in soils:
            self.add(s)
        self.changed.emit()

    def read(self):
        out = []
        for r in range(self.table.rowCount()):
            try:
                numbers = {key: float(f'{float(self.table.item(r, c).text()) * scale:.10g}') for c, (key, _, scale) in enumerate(COLUMNS, 1)}
            except (AttributeError, ValueError):
                raise ValueError(f'Soil layer {r + 1}: every cell needs a number')
            if not all(map(math.isfinite, numbers.values())):
                raise ValueError(f'Soil layer {r + 1}: every cell needs a number')
            out.append(dict(name=self.table.cellWidget(r, 0).currentText() or f'Layer {r + 1}', **numbers))
        return out


class BankTab(QWidget):
    command_requested = pyqtSignal(list, str)
    shape_ready = pyqtSignal(object)                                # a vessel case with the bank's new shape

    def __init__(self, parent=None):
        super().__init__(parent)
        self.case_dir, self.loading, self.values, self.frames = '', True, {}, 0
        root = QVBoxLayout(self); split = QSplitter(Qt.Orientation.Horizontal); root.addWidget(split, 1)
        self.pages = QTabWidget(); split.addWidget(self.pages); self._bank_page(); self._water_page(); self._time_page()
        self.views = QTabWidget(); split.addWidget(self.views)
        self.figure = Figure(figsize=(6, 4), layout='constrained'); self.canvas = FigureCanvasQTAgg(self.figure); self.views.addTab(scrolled(self.canvas, 420), 'Preview')
        results = QWidget(); box = QVBoxLayout(results); self.result_figure = Figure(figsize=(6, 8), layout='constrained'); self.result_canvas = FigureCanvasQTAgg(self.result_figure)
        box.addWidget(scrolled(self.result_canvas, 760), 1)
        row = QHBoxLayout(); self.slider = QSlider(Qt.Orientation.Horizontal); self.slider.setEnabled(False); row.addWidget(QLabel('Time')); row.addWidget(self.slider, 1); box.addLayout(row)
        self.result_text = QLabel('Run the bank, then choose Show results.'); self.result_text.setWordWrap(True); box.addWidget(self.result_text); self.views.addTab(results, 'Results')
        split.setSizes([500, 610])
        self.status = QLabel(); self.status.setWordWrap(True); self.status.setObjectName('diagnosticSummary'); root.addWidget(self.status)
        row = QHBoxLayout(); names = ('Save bank', self.save), ('Save and run', self.run), ('Show results', self.show_results), ('Make movie', self.make_movie), ('Use the new shape on the Vessels page', self.send_shape)
        self.save_button, self.run_button, self.results_button, self.movie_button, self.send_button = buttons = [QPushButton(n) for n, _ in names]
        for button, (_, action) in zip(buttons, names):
            button.clicked.connect(action); row.addWidget(button)
        root.addLayout(row)
        self.timer = QTimer(self); self.timer.setSingleShot(True); self.timer.setInterval(200); self.timer.timeout.connect(self.refresh)
        self.slider.valueChanged.connect(self.show_frame)
        self.show_case(dict(bank=dict(face=((20.5, -4.), (22.8, .6)), soils=[asdict(replace(bs.SOILS['Soft marsh (placeholder)'], thickness=1.5)), asdict(bs.SOILS['Clay'])]),
                            water=dict(source='levels', points=[[0, 0, 0], [43200, -.6, 0], [86400, 0, 0]])))

    # ------------------------------------------------------------ pages

    def _page(self, title):
        area = QScrollArea(); area.setWidgetResizable(True); body = QWidget(); area.setWidget(body); layout = QVBoxLayout(body); self.pages.addTab(area, title)
        return layout

    def _group(self, layout, title, fields=()):
        group = QGroupBox(title); form = QFormLayout(group); add_fields(form, fields, self.values, self.changed); layout.addWidget(group)
        return form

    def _bank_page(self):
        page = self._page('Bank and soil'); form = self._group(page, 'Bank face, from the toe up to the bank top')
        self.face = Table(['From canal centre (m)', 'Height (m above still water)'], []); self.face.changed.connect(self.changed); form.addRow(self.face)
        self.copy_button = QPushButton('Copy the channel from the Vessels page'); self.copy_button.clicked.connect(self.copy_channel); form.addRow(self.copy_button)
        form = self._group(page, 'Soil layers, from the top down'); self.soils = SoilTable(); self.soils.changed.connect(self.changed); form.addRow(self.soils)
        note = QLabel('Strengths are typical medians from USDA reports; stresses and marsh soil are placeholders. Use site tests for decisions. Erodibility 0 is worked out from the stress.'); note.setWordWrap(True); form.addRow(note)
        self._group(page, 'Water in the bank', WATER); self._group(page, 'Cracks, roots and loads', EXTRA); page.addStretch()

    def _water_page(self):
        page = self._page('Channel water'); form = self._group(page, 'Where the water levels come from'); self.source = QComboBox()
        for label, key in SOURCES:
            self.source.addItem(label, key)
        form.addRow('Source', self.source); self.hint = QLabel(); self.hint.setWordWrap(True); form.addRow(self.hint)
        self.blocks = {}

        def block(key):
            body = QWidget(); inner = QFormLayout(body); inner.setContentsMargins(0, 0, 0, 0); form.addRow(body); self.blocks[key] = body
            return inner
        self.points = Table(['Time (h)', 'Level (m)', 'Stress (Pa)'], []); self.points.changed.connect(self.changed); block('levels').addRow(self.points)
        self.file = QLineEdit(); self.file.textChanged.connect(self.changed); pick = QPushButton('Choose file'); pick.clicked.connect(self.choose_file); inner = block('csv'); inner.addRow('File', self.file); inner.addRow(pick)
        add_fields(block('vessel'), [('gap', 'Time between vessels (minutes)', 60, .1, 1e5, 1, 'The water is still in between, so the bank can drain')], self.values, self.changed)
        add_fields(block('tide'), [('per_day', 'Vessels a day', 10, 0, 500, 1, 'Spread evenly through the day')], self.values, self.changed)
        self.fleet = QPlainTextEdit(); self.fleet.setPlaceholderText('../crewboat/vessel-results, 15'); self.fleet.setMaximumHeight(120); self.fleet.textChanged.connect(self.changed)
        pick = QPushButton('Add a results folder'); pick.clicked.connect(self.add_run); inner = block('fleet'); inner.addRow(self.fleet); inner.addRow(pick)
        self.side = QComboBox()
        for label, key in (('Ahead of the lock', 'ahead'), ('In the chamber', 'chamber'), ('Astern of the lock', 'astern')):
            self.side.addItem(label, key)
        self.side.currentIndexChanged.connect(self.changed); block('lock').addRow('Water level', self.side)
        inner = block('openfoam'); self.folder = QLineEdit('.'); self.folder.textChanged.connect(self.changed); pick = QPushButton('Choose folder'); pick.clicked.connect(self.choose_folder)
        inner.addRow('Case folder', self.folder); inner.addRow(pick)
        add_fields(inner, [('spot_y', 'Spot, y in that model (m)', 0, -1e6, 1e6, 2, 'Somewhere wet, close to the bank'), ('spot_x', 'Spot, x in that model (m)', 0, -1e6, 1e6, 2, ''),
                           ('z_offset', 'Add to its heights (m)', 0, -1e4, 1e4, 3, 'To match still water = 0 on this page')], self.values, self.changed)
        add_fields(form, [('manning', 'Bank roughness (Manning n)', .025, .005, .2, 3, 'Turns speed into stress when the source gives a speed')], self.values, self.changed)
        self.source.currentIndexChanged.connect(self._toggle); self.source.currentIndexChanged.connect(self.changed); page.addStretch()

    def _time_page(self):
        page = self._page('Time'); form = self._group(page, 'Playing the water record', [
            ('repeats', 'Play the record (times)', 1, 1, 10000, 0, 'A 3D run lasts minutes. Play it again and again to cover days'),
            ('each', 'Wear counted for each play (times)', 1, .001, 1e5, 3, 'Speeds up erosion only: 30 makes one day wear the bank like 30')])
        fit = self._group(page, 'Match a measured bank', [('wear', 'Wear factor', 1, 0, 1e5, 4, 'Multiplies the wear. 1 trusts the soil table'),
                                                         ('rate', 'Measured retreat (m a year)', 2, .001, 1000, 3, 'From surveys or dated air photos')])
        self.fit_button = QPushButton('Find the wear factor for this retreat'); self.fit_button.clicked.connect(self.fit); fit.addRow(self.fit_button)
        self.fit_text = QLabel('This runs the bank several times. The answer appears in the log and here.'); self.fit_text.setWordWrap(True); fit.addRow(self.fit_text)
        note = QLabel('The water table and safety factor follow the record in its own time, down to the seconds of a passing vessel. Only wear is multiplied. Keep the wear per play to a few centimetres.'); note.setWordWrap(True); form.addRow(note)
        form = self._group(page, 'What may happen'); self.curved, self.erosion, self.failures = QCheckBox('Deep curved slides, common in soft marsh and clay'), QCheckBox('Water wears the bank face'), QCheckBox('Blocks fall away when the safety factor drops below 1')
        for box in (self.curved, self.erosion, self.failures):
            box.toggled.connect(self.changed); form.addRow(box)
        page.addStretch()

    def _toggle(self, *_):
        key = self.source.currentData(); self.hint.setText(HINTS[key])
        for name, body in self.blocks.items():
            body.setVisible(name == key)
        self.values['manning'].setEnabled(key in ('csv', 'openfoam'))

    # ------------------------------------------------------------ settings

    def settings(self):
        v = {k: b.value() for k, b in self.values.items()}; key = self.source.currentData()
        bank = {f[0]: float(f'{v[f[0]] * f[7]:.10g}') for f in WATER + EXTRA}
        bank.update(face=self.face.read(), soils=self.soils.read(), manning=v['manning'], wear=v['wear'], curved=self.curved.isChecked(), erosion=self.erosion.isChecked(), failures=self.failures.isChecked())
        water = dict(source=key, **{'levels': lambda: dict(points=[(round(3600 * t, 3), z, s) for t, z, s in self.points.read()]), 'csv': lambda: dict(file=self.file.text()),
                                    'vessel': lambda: dict(gap=60 * v['gap']), 'fleet': lambda: dict(runs=self.runs()), 'tide': lambda: dict(per_day=v['per_day']), 'lock': lambda: dict(side=self.side.currentData()),
                                    'openfoam': lambda: dict(folder=self.folder.text() or '.', y=v['spot_y'], x=v['spot_x'], z_offset=v['z_offset'])}[key]())
        return dict(bank=bank, water=water, repeats=int(v['repeats']), each=v['each'])

    def runs(self):
        out = []
        for line in filter(str.strip, self.fleet.toPlainText().splitlines()):
            folder, _, number = line.rpartition(',')
            try:
                out.append((folder.strip(), float(number)))
            except ValueError:
                out.append(('', 0))
            if not folder.strip() or not 0 < out[-1][1] < math.inf:
                raise ValueError(f'Fleet line "{line}" needs a folder, a comma and vessels a day')
        return out

    def add_run(self):
        path = QFileDialog.getExistingDirectory(self, 'Finished vessel results', self.case_dir)
        if path:
            self.fleet.appendPlainText(f'{path}, 1')

    def fit(self):
        if self.save():
            self.command_requested.emit([sys.executable, str(ROOT / 'bank_stability.py'), 'fit', CASE_FILE, RESULTS, '--rate', f"{self.values['rate'].value():g}"], 'bank_fit')

    def showEvent(self, event):
        super().showEvent(event); file = Path(self.case_dir or '.') / RESULTS / 'fit.json'
        if self.case_dir and file.is_file():
            try:
                q = bs.load(file); self.fit_text.setText(f"Last fit: a wear factor of {q['wear']:.3g} gives {q['gives']:.2f} m a year, for {q['measured']:g} measured." + ('' if q['close'] else ' That is not a close match.'))
            except (OSError, ValueError, KeyError):
                pass

    def show_case(self, data):
        self.loading = True; bank, water = bs.bank_from(data.get('bank', {})), dict(data.get('water', {}))
        self.face.show_rows(bank.face); self.soils.show_soils(bank.soils)
        for f in WATER + EXTRA:
            self.values[f[0]].setValue(getattr(bank, f[0]) / f[7])
        for key, value in (('manning', bank.manning), ('wear', bank.wear), ('repeats', data.get('repeats', 1)), ('each', data.get('each', 1)), ('gap', water.get('gap', 3600) / 60), ('per_day', water.get('per_day', 10)),
                           ('spot_y', water.get('y', 0)), ('spot_x', water.get('x') or 0), ('z_offset', water.get('z_offset', 0))):
            self.values[key].setValue(value)
        self.curved.setChecked(bank.curved); self.erosion.setChecked(bank.erosion); self.failures.setChecked(bank.failures)
        if water.get('points'):
            self.points.show_rows([(p[0] / 3600, p[1], p[2] if len(p) > 2 else 0.) for p in water['points']])
        self.fleet.setPlainText('\n'.join(f'{f}, {n:g}' for f, n in water.get('runs', ()))); self.file.setText(water.get('file', '')); self.folder.setText(water.get('folder', '.')); self.side.setCurrentIndex(self.side.findData(water.get('side', 'ahead')))
        self.source.setCurrentIndex(self.source.findData(water.get('source', 'levels')))
        self.loading = False; self._toggle(); self.refresh()

    def set_case_directory(self, path):
        self.case_dir = path; file = Path(path) / CASE_FILE if path else None
        if file and file.is_file():
            try:
                self.show_case(bs.load(file))
            except (OSError, ValueError, KeyError, TypeError) as exc:
                self.loading = False; self.status.setText(f'Could not read {CASE_FILE}: {exc}')

    def copy_channel(self):
        file = Path(self.case_dir or '.') / VESSEL_FILE
        try:
            bs.require(self.case_dir and file.is_file(), 'Save a case on the Vessels page first.'); case = vc.load(file)
            face = bs.face_of(case, case.sediment.bank_top if case.sediment else 1.)
            self.face.show_rows(face if case.bank_shape else (face[0], face[-1]))
        except (OSError, ValueError, KeyError, TypeError) as exc:
            QMessageBox.warning(self, 'Bank stability', str(exc))

    def choose_file(self):
        path, _ = QFileDialog.getOpenFileName(self, 'Water levels', self.case_dir, 'CSV files (*.csv *.txt)')
        if path:
            self.file.setText(path)

    def choose_folder(self):
        path = QFileDialog.getExistingDirectory(self, 'OpenFOAM case', self.case_dir)
        if path:
            self.folder.setText(path)

    # ------------------------------------------------------------ preview

    def changed(self, *_):
        if not self.loading and hasattr(self, 'timer'):
            self.timer.start()

    def refresh(self):
        if self.loading:
            return
        good = False
        try:
            data = self.settings(); bank = bs.bank_from(data['bank'])
            level = data['water']['points'][0][1] if data['water']['source'] == 'levels' and data['water']['points'] else 0.
            if data['water']['source'] == 'levels':
                bs.water(data['water'])
            s = bs.Section(bank); s.start_water(level); weak = s.weakest(level); good = True
        except (ValueError, TypeError, KeyError, IndexError) as exc:
            self.status.setText(f'Fix this first: {exc}')
        self.run_button.setEnabled(good); self.save_button.setEnabled(good)
        if not good:
            return
        f = weak['factor']
        text = 'No block could fail on this bank as it stands.' if f == math.inf else f'Safety factor at the start: {f:.2f}, with the water at {level:+.2f} m.' + (' It is already below 1, so the bank would fail before anything happens. Check its shape and soil.' if f < 1 else '')
        self.status.setText(text); self.figure.clear(); ax = self.figure.subplots()
        bs.draw_section(ax, bank, s.z, s.y, level, s.plane(weak) if f < math.inf else (), s.table, s.inland); ax.set_title('Bank at the start'); ax.title.set_size(10); ax.tick_params(labelsize=8); self.canvas.draw_idle()

    # ------------------------------------------------------------ actions

    def save(self):
        if not self.case_dir:
            QMessageBox.warning(self, 'Bank stability', 'Select a case folder at the top of the window first.'); return False
        try:
            data = self.settings(); bs.bank_from(data['bank']); write_case_files(self.case_dir, {CASE_FILE: json.dumps(data, indent=1) + '\n'})
        except (OSError, ValueError, TypeError) as exc:
            QMessageBox.warning(self, 'Bank stability', str(exc)); return False
        self.status.setText(f'Saved {CASE_FILE}.'); return True

    def run(self):
        if self.save():
            self.command_requested.emit([sys.executable, str(ROOT / 'bank_stability.py'), 'run', CASE_FILE, RESULTS], 'bank')

    def _finished(self):
        folder = Path(self.case_dir or '.') / RESULTS
        if self.case_dir and (folder / 'bank.json').is_file():
            return folder
        QMessageBox.warning(self, 'Bank stability', 'Run the bank first.')

    def make_movie(self):
        folder = self._finished()
        if folder:
            self.command_requested.emit([sys.executable, str(ROOT / 'bank_stability.py'), 'movie', RESULTS, str(folder.resolve() / 'bank.mp4')], 'bank_movie')

    def show_results(self):
        folder = self._finished()
        if folder:
            try:
                self.result_text.setText(bs.plot(folder, self.result_figure)); self.frames = len(bs.load(folder / 'bank.json')['frames'])
            except (OSError, ValueError, KeyError, IndexError) as exc:
                QMessageBox.warning(self, 'Bank stability', f'Could not read the results: {exc}'); return
            self.slider.blockSignals(True); self.slider.setRange(0, self.frames - 1); self.slider.setValue(0); self.slider.setEnabled(True); self.slider.blockSignals(False)
            self.result_canvas.draw_idle(); self.views.setCurrentIndex(1)

    def show_frame(self, i):
        try:
            bs.plot(Path(self.case_dir) / RESULTS, self.result_figure, i); self.result_canvas.draw_idle()
        except (OSError, ValueError, KeyError):
            pass

    def send_shape(self):
        folder = self._finished()
        if folder:
            try:
                file = Path(self.case_dir) / VESSEL_FILE; bs.require(file.is_file(), 'Save a case on the Vessels page first.')
                self.shape_ready.emit(bs.reshape(vc.load(file), bs.load(folder / 'bank.json')))
            except (OSError, ValueError, KeyError, TypeError) as exc:
                QMessageBox.warning(self, 'Bank stability', str(exc))
