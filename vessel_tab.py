# SPDX-License-Identifier: GPL-3.0-or-later
"""Workbench page for vessel wakes, lock gates, sediment, erosion and shoaling."""
import json
import math
import sys
from dataclasses import asdict
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from matplotlib.patches import Polygon, Rectangle
from PyQt6.QtCore import Qt, QTimer, pyqtSignal
from PyQt6.QtWidgets import (QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QFormLayout, QGroupBox, QHBoxLayout, QLabel, QHeaderView,
                             QMessageBox, QPushButton, QScrollArea, QSlider, QSpinBox, QSplitter, QTableWidget,
                             QTableWidgetItem, QTabWidget, QVBoxLayout, QWidget)

import tide as tides
import vessel_case as vc
from foam_io import write_case_files

CASE_FILE, RESULTS = 'vessel-case.json', 'vessel-results'
ROOT = Path(__file__).resolve().parent
WATER, LAND, WALL, GATE, HULL, INK = '#cfe3ec', '#c9b48f', '#8d8a80', '#d9691e', '#5b4a48', '#1d2b33'

# key, label, default, least, most, decimals, tip
CHANNEL = [('width', 'Width at the water surface (m)', 45, 2, 1000, 2, ''),
           ('depth', 'Water depth (m)', 4, .5, 50, 2, ''),
           ('side_slope', 'Bank slope (metres across per metre up)', 3, 0, 10, 2, 'Used for the trapezoid shape'),
           ('roughness', 'Bed and bank roughness height (m)', .002, 0, .5, 4, 'Height of the bumps the flow feels')]
MOTION = [('speed', 'Speed through the water (m/s)', 2.2, 0, 15, 2, '0 holds the vessel still, for filling a lock'),
          ('current', 'River or tide current (m/s)', 0, -5, 5, 2, 'Positive when it follows the vessel. Not used with a lock'),
          ('offset', 'Sailing line off the centreline (m)', 0, -200, 200, 2, 'Anything but 0 models both sides of the canal')]
VESSEL = [('length', 'Length (m)', 59.4, 2, 500, 2, ''), ('beam', 'Beam (m)', 10.7, 1, 80, 2, ''),
          ('draft', 'Draft (m)', 2.7, .2, 20, 2, ''), ('freeboard', 'Hull height above water (m)', 1.5, .2, 20, 2, '')]
RESHAPE = [('years', 'Years to cover', 0, 0, 1000, 2, '0 keeps the channel shape', 1), ('steps', 'Steps along the way', 4, 1, 100, 0, 'The flow is worked out again at each step. Fast change adds up to twice as many more', 1),
           ('bank_strength', 'Bank strength, undrained (kPa)', 5, .1, 500, 2, 'Weak marsh soils are often only a few kPa', 1e3), ('bank_weight', 'Wet density of the bank (kg/m³)', 1500, 1001, 2600, 0, '', 1),
           ('bank_top', 'Bank height above water (m)', .5, .01, 20, 2, '', 1), ('overhang', 'Undercut that stands before falling (m)', .3, 0, 10, 2, '', 1),
           ('debris', 'Share of fallen soil left at the toe', .5, 0, 1, 2, '', 1)]
SALT = [('astern', 'Astern of the lock (g/kg)', 0, 0, 45, 2, 'Fresh water is 0 and the open sea about 35'), ('chamber', 'In the chamber at the start (g/kg)', 0, 0, 45, 2, ''),
        ('ahead', 'Ahead of the lock (g/kg)', 20, 0, 45, 2, ''), ('lockages', 'Lockages like this per day', 10, 0, 500, 1, 'Only scales the daily average')]
PROPELLER = [('radius', 'Propeller radius (m)', .9, .1, 5, 2, ''), ('depth', 'Shaft depth below still water (m)', 1.6, .1, 20, 2, ''),
             ('spacing', 'Distance between two shafts (m)', 0, 0, 30, 2, '0 for a single propeller'),
             ('thrust', 'Thrust per propeller (kN)', 0, 0, 5000, 1, '0 makes thrust follow the hull drag')]
LOCK = [('length', 'Chamber length, gate to gate (m)', 182.9, 5, 2000, 2, ''), ('width', 'Chamber width (m)', 25.6, 2, 200, 2, ''),
        ('floor', 'Chamber floor, below still water (m)', 4, .5, 50, 2, 'Must match the channel depth when sediment is on'),
        ('top', 'Wall and gate top, above still water (m)', 2, .2, 20, 2, ''),
        ('centre', 'Chamber centre at the start, ahead of the vessel (m)', 140, -5000, 5000, 1, ''),
        ('duration', 'Time to simulate (s)', 165, 1, 86400, 1, ''), ('frames', 'Save the flow every (s), for a movie', 2, 0, 3600, 1, '0 saves only the end')]
SEDIMENT = [('grain', 'Grain size (mm)', .03, .0005, 50, 4, '', 1e-3), ('settling', 'Settling speed (mm/s)', .5, 0, 500, 4, 'Include clumping for mud. 0 uses the grain size', 1e-3),
            ('duration', 'Time to follow the sediment (s)', 0, 0, 86400, 1, '0 follows it until the ground has passed the whole model', 1),
            ('exponent', 'Erosion exponent', 1, .1, 5, 2, '1 for mud, about 1.5 for sand', 1),
            ('grain_density', 'Grain density (kg/m³)', 2650, 1001, 8000, 0, '', 1)]
SUPPLY = [('initial', 'Already in the water (kg/m³)', .05, 0, 500, 4, '', 1), ('ahead', 'Arriving from ahead (kg/m³)', .05, 0, 500, 4, 'Carried in through the open boundary ahead', 1),
          ('astern', 'Arriving from astern (kg/m³)', .05, 0, 500, 4, 'Used whenever water flows in through that end', 1)]
BED = [('bed_stress', 'Bed: stress that starts erosion (Pa)', .2, .001, 1000, 3, '', 1), ('bed_rate', 'Bed: erosion at twice that stress (g/m²/s)', .1, 0, 1e5, 4, '', 1e-3),
       ('bank_stress', 'Banks: stress that starts erosion (Pa)', .5, .001, 1000, 3, '', 1), ('bank_rate', 'Banks: erosion at twice that stress (g/m²/s)', .05, 0, 1e5, 4, '', 1e-3),
       ('bed_layer', 'Erodible thickness (m)', .1, .0001, 50, 4, '', 1), ('dry_density', 'Dry density of the deposit (kg/m³)', 500, 50, 2600, 0, 'Turns mass into thickness', 1),
       ('passages', 'Passages per year', 1000, 0, 1e6, 0, 'Only scales the yearly figures', 1)]
TIDE = [('mean', 'Mean sea level above still water (m)', 0, -10, 10, 2, 'The channel depth is measured from still water'),
        ('distance', 'Canal from the sea to this site or lock (km)', 10, .1, 500, 2, '', 1e3), ('beyond', 'Canal from this site to its inland end (km)', 10, 0, 500, 2, 'Not used with a lock, which shuts the canal', 1e3),
        ('storage', 'Water surface the tide fills, over the canal alone', 1, 1, 1000, 1, 'Side bayous, ponds and open marsh make this larger. It largely sets how strong the current is', 1),
        ('manning', 'Canal roughness (Manning n)', .025, .005, .2, 3, '', 1), ('river', 'Steady flow towards the sea (m³/s)', 0, 0, 1e5, 1, 'Not used with a lock or a lake', 1),
        ('begin', 'Tidal day starts at hour', 0, -1e5, 1e6, 1, 'Counted from the start of a gauge record', 1), ('stages', 'Moments of the tide to run in 3D', 4, 1, 24, 0, 'Run time grows with each one', 1)]
MESH = [('cell', 'Cell length (m)', 1.5, .02, 50, 3, ''), ('cell_y', 'Cell width beside the hull (m)', .7, .02, 50, 3, ''),
        ('cell_z', 'Cell height at the water surface (m)', .1, .005, 5, 3, ''), ('settle', 'Longest settling time (s)', 0, 0, 1e5, 1, '0 chooses it from the canal length. The run stops sooner once the forces hold still'),
        ('domain_aft', 'Lock model: starts at (m)', -275, -1e4, 0, 1, 'Behind the vessel; used only with a lock'),
        ('domain_fore', 'Lock model: ends at (m)', 260, 0, 1e4, 1, 'Ahead of the vessel; used only with a lock')]
KINDS = [('Sector', 'sector'), ('Miter', 'miter'), ('Sliding', 'slide'), ('Lift', 'lift')]
HULLS = [('Barge', 'barge'), ('Pushed tow', 'tow'), ('Workboat', 'workboat'), ('No vessel (lock only)', 'none')]
EXAMPLES = [('Barge in a canal', 'barge.json'), ('Workboat, sloping banks', 'workboat.json'), ('Workboat through a lock', 'lock-passage.json'),
            ('Full lockage: enter, rise, leave', 'lock-full-cycle.json'), ('Saltwater through a lock', 'lock-salt.json'), ('Lock filling', 'lock-filling.json'), ('Lock filling with sediment', 'lock-sediment.json'), ('Barge eroding a canal', 'barge-sediment.json'), ('Canal reshaped over years', 'barge-reshaping.json'),
            ('Barge through a tidal day', 'barge-tide.json'), ('Salt lock on a tide', 'lock-tide.json')]


def timetable(start, moves):
    """Gate opening against time from a starting opening and (time, target, speed) moves; percent and percent per second."""
    points, now, clock = [(0., start / 100)], start, 0.
    for begin, target, speed in sorted(moves):
        if speed <= 0:
            raise ValueError('Gate speed must be above zero')
        if not 0 <= target <= 100:
            raise ValueError('Gate opening must be between 0 and 100%')
        if begin < clock - 1e-9:
            raise ValueError(f'A gate is told to move at {begin:g} s, before its last move ends at {clock:g} s')
        if target == now:
            continue
        if begin > points[-1][0]:
            points.append((float(begin), now / 100))
        clock = begin + abs(target - now) / speed
        clock = round(clock, 3); points.append((float(clock), target / 100)); now = target
    return tuple(points)


def moves_from(opening):
    """The reverse of `timetable`."""
    points = [(t, 100 * o) for t, o in opening]
    return points[0][1], [(t0, o1, abs(o1 - o0) / (t1 - t0)) for (t0, o0), (t1, o1) in zip(points, points[1:]) if o1 != o0]


class Table(QWidget):
    """A short list of numbers with buttons to add and remove rows."""
    changed = pyqtSignal()

    def __init__(self, columns, rows):
        super().__init__()
        layout = QVBoxLayout(self); layout.setContentsMargins(0, 0, 0, 0); self.columns = columns
        self.table = QTableWidget(0, len(columns)); self.table.setHorizontalHeaderLabels(columns); self.table.verticalHeader().hide()
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch); self.table.setMinimumHeight(150); layout.addWidget(self.table)
        row = QHBoxLayout(); add, drop = QPushButton('Add a row'), QPushButton('Remove selected'); row.addWidget(add); row.addWidget(drop); layout.addLayout(row)
        add.clicked.connect(self.add); drop.clicked.connect(self.remove); self.table.itemChanged.connect(self.changed); self.show_rows(rows)

    def show_rows(self, rows):
        self.table.blockSignals(True); self.table.setRowCount(0)
        for values in rows:
            self.table.insertRow(self.table.rowCount())
            for c, value in enumerate(values):
                self.table.setItem(self.table.rowCount() - 1, c, QTableWidgetItem(f'{value:.8g}'))
        self.table.blockSignals(False); self.changed.emit()

    def add(self):
        at = self.table.currentRow() + 1 or self.table.rowCount(); self.table.blockSignals(True); self.table.insertRow(at)
        for c in range(len(self.columns)):
            above = self.table.item(at - 1, c) if at else None
            self.table.setItem(at, c, QTableWidgetItem(above.text() if above else '0'))
        self.table.blockSignals(False); self.changed.emit()

    def remove(self):
        if self.table.rowCount():
            self.table.removeRow(self.table.currentRow() if self.table.currentRow() >= 0 else self.table.rowCount() - 1); self.changed.emit()

    def read(self):
        try:
            rows = [tuple(float(self.table.item(r, c).text()) for c in range(len(self.columns))) for r in range(self.table.rowCount())]
        except (AttributeError, ValueError):
            raise ValueError('Every table cell needs a number')
        if not all(math.isfinite(q) for row in rows for q in row):
            raise ValueError('Every table cell needs a number')
        return rows


class GateEditor(QGroupBox):
    changed = pyqtSignal()

    def __init__(self, title, side):
        super().__init__(title)
        self.side = side                                            # -1 astern, 1 ahead
        form = QFormLayout(self)
        self.kind = QComboBox()
        for label, key in KINDS:
            self.kind.addItem(label, key)
        self.thickness = spin(3, .05, 50, 2); self.start = spin(100 if side < 0 else 0, 0, 100, 1)
        self.facing = QComboBox(); self.facing.addItem('Ahead', 1); self.facing.addItem('Astern', -1)
        self.facing.setToolTip('The side the leaves bulge or point towards; normally the higher water')
        form.addRow('Gate type', self.kind); form.addRow('Modelled thickness (m)', self.thickness)
        form.addRow('Leaves point', self.facing); form.addRow('Open at the start (%)', self.start)
        self.moves = QTableWidget(0, 3)
        self.moves.setHorizontalHeaderLabels(['Starts at (s)', 'Moves to (% open)', 'Speed (% per s)'])
        self.moves.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.moves.setMinimumHeight(110); self.moves.verticalHeader().hide()
        form.addRow(self.moves)
        row = QHBoxLayout()
        add, drop = QPushButton('Add a move'), QPushButton('Remove selected')
        add.clicked.connect(lambda: self.add_move(*self._next())); drop.clicked.connect(self.remove)
        row.addWidget(add); row.addWidget(drop); form.addRow(row)
        self.info = QLabel(); self.info.setWordWrap(True); form.addRow(self.info)
        self.kind.currentIndexChanged.connect(self.changed); self.facing.currentIndexChanged.connect(self.changed)
        self.thickness.valueChanged.connect(self.changed); self.start.valueChanged.connect(self.changed)
        self.moves.itemChanged.connect(self.changed)

    def _next(self):
        try:
            opening = timetable(self.start.value(), self.read())
            return opening[-1][0] + 10, 0 if opening[-1][1] > .5 else 100, 2
        except ValueError:
            return 0, 100, 2

    def add_move(self, begin, target, speed):
        self.moves.blockSignals(True)
        row = self.moves.rowCount(); self.moves.insertRow(row)
        for column, value in enumerate((begin, target, speed)):
            self.moves.setItem(row, column, QTableWidgetItem(f'{value:.8g}'))
        self.moves.blockSignals(False); self.changed.emit()

    def remove(self):
        row = self.moves.currentRow() if self.moves.currentRow() >= 0 else self.moves.rowCount() - 1
        if row >= 0:
            self.moves.removeRow(row); self.changed.emit()

    def read(self):
        out = []
        for row in range(self.moves.rowCount()):
            try:
                out.append(tuple(float(self.moves.item(row, c).text()) for c in range(3)))
            except (AttributeError, ValueError):
                raise ValueError(f'{self.title()}: every move needs a start time, an opening and a speed')
        if not all(math.isfinite(q) and q >= 0 for move in out for q in move):
            raise ValueError(f'{self.title()}: times, openings and speeds cannot be negative')
        return out

    def gate(self, length):
        opening = timetable(self.start.value(), self.read())
        return dict(x=self.side * length / 2, kind=self.kind.currentData(), thickness=self.thickness.value(),
                    facing=self.facing.currentData(), opening=opening)

    def show_gate(self, gate):
        self.blockSignals(True)
        self.kind.setCurrentIndex(self.kind.findData(gate.kind)); self.facing.setCurrentIndex(self.facing.findData(gate.facing))
        self.thickness.setValue(gate.thickness)
        start, moves = moves_from(gate.opening)
        self.start.setValue(start); self.moves.setRowCount(0)
        for move in moves:
            self.add_move(*move)
        self.blockSignals(False)


def spin(value, low, high, decimals):
    box = QDoubleSpinBox(); box.setDecimals(decimals); box.setRange(low, high); box.setValue(value)
    box.setSingleStep(max(10. ** -decimals, abs(value) / 20)); box.setKeyboardTracking(False)
    return box


def scrolled(canvas, height):
    """Keep plots readable in a short window."""
    canvas.setMinimumHeight(height); area = QScrollArea(); area.setWidgetResizable(True); area.setWidget(canvas)
    return area


def add_fields(form, fields, store, changed):
    for key, label, value, low, high, decimals, tip, *_ in fields:
        box = spin(value, low, high, decimals); box.setToolTip(tip); box.valueChanged.connect(changed)
        store[key] = box; form.addRow(label, box)


class VesselTab(QWidget):
    case_prepared = pyqtSignal(str, str)
    command_requested = pyqtSignal(list, str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.case_dir, self.loading, self.plain = '', False, {}
        root = QVBoxLayout(self)
        top = QHBoxLayout()
        self.example = QComboBox()
        for label, name in EXAMPLES:
            self.example.addItem(label, name)
        self.load_button = QPushButton('Load this example')
        self.load_button.clicked.connect(self.load_example)
        top.addWidget(QLabel('Start from:')); top.addWidget(self.example); top.addWidget(self.load_button); top.addStretch()
        root.addLayout(top)
        split = QSplitter(Qt.Orientation.Horizontal); root.addWidget(split, 1)
        self.pages = QTabWidget(); split.addWidget(self.pages)
        self._channel_page(); self._vessel_page(); self._lock_page(); self._tide_page(); self._sediment_page(); self._mesh_page()
        right = QTabWidget(); self.views = right; split.addWidget(right)
        preview = QWidget(); box = QVBoxLayout(preview)
        self.figure = Figure(figsize=(6, 5), layout='constrained'); self.canvas = FigureCanvasQTAgg(self.figure)
        box.addWidget(scrolled(self.canvas, 520), 1)
        clock = QHBoxLayout(); self.slider = QSlider(Qt.Orientation.Horizontal); self.slider.setRange(0, 200)
        self.clock = QLabel('0 s'); clock.addWidget(QLabel('Time')); clock.addWidget(self.slider, 1); clock.addWidget(self.clock)
        box.addLayout(clock); right.addTab(preview, 'Preview')
        results = QWidget(); box = QVBoxLayout(results)
        self.result_figure = Figure(figsize=(6, 6), layout='constrained'); self.result_canvas = FigureCanvasQTAgg(self.result_figure)
        box.addWidget(scrolled(self.result_canvas, 700), 1)
        self.result_text = QLabel('Run the case, then choose Show results.'); self.result_text.setWordWrap(True); box.addWidget(self.result_text)
        right.addTab(results, 'Results')
        split.setSizes([470, 640])
        self.status = QLabel(); self.status.setWordWrap(True); self.status.setObjectName('diagnosticSummary'); root.addWidget(self.status)
        row = QHBoxLayout()
        self.save_button, self.run_button = QPushButton('Save case'), QPushButton('Save and run')
        self.results_button, self.movie_button = QPushButton('Show results'), QPushButton('Make movie')
        for button, action in ((self.save_button, self.save), (self.run_button, self.run), (self.results_button, self.show_results), (self.movie_button, self.make_movie)):
            button.clicked.connect(action); row.addWidget(button)
        root.addLayout(row)
        self.timer = QTimer(self); self.timer.setSingleShot(True); self.timer.setInterval(150); self.timer.timeout.connect(self.refresh)
        self.slider.valueChanged.connect(self.changed)
        self.refresh()

    # ------------------------------------------------------------ pages

    def _page(self, title):
        scroll = QScrollArea(); scroll.setWidgetResizable(True); body = QWidget(); scroll.setWidget(body)
        layout = QVBoxLayout(body); self.pages.addTab(scroll, title)
        return layout

    def _group(self, layout, title, fields, store):
        group = QGroupBox(title); form = QFormLayout(group); add_fields(form, fields, store, self.changed); layout.addWidget(group)
        return form

    def _channel_page(self):
        page = self._page('Channel'); self.shape = QComboBox(); self.shape.addItems(['Trapezoid', 'Rectangle', 'Surveyed']); self.shape.setCurrentIndex(1)
        group = QGroupBox('Channel section'); form = QFormLayout(group); form.addRow('Shape', self.shape)
        add_fields(form, CHANNEL, self.plain, self.changed); page.addWidget(group)
        self.survey_group = QGroupBox('Surveyed half section, from the centreline to above water'); form = QFormLayout(self.survey_group)
        self.survey = Table(['From centre (m)', 'Level (m, below water is minus)'], [(0, -4), (10, -3.9), (14, -3.2), (18, -1.6), (21, -.6), (22.5, 0), (24, .6)])
        self.survey.changed.connect(self.changed); form.addRow(self.survey); page.addWidget(self.survey_group)
        self.shape.currentIndexChanged.connect(self._toggle); self.shape.currentIndexChanged.connect(self.changed)
        page.addStretch()

    def _vessel_page(self):
        page = self._page('Vessel'); self.hull = {}; self.prop = {}
        group = QGroupBox('Hull'); form = QFormLayout(group); self.hull_kind = QComboBox()
        for label, key in HULLS:
            self.hull_kind.addItem(label, key)
        form.addRow('Type', self.hull_kind); add_fields(form, VESSEL, self.hull, self.changed); page.addWidget(group)
        form = self._group(page, 'Motion', MOTION, self.plain)
        self.rise = QCheckBox('Let the vessel rise, sink and trim with the chamber (lock only)'); form.addRow(self.rise)
        self.stops_group = QGroupBox('Speed timetable (lock only): slow, stop and set off again'); inner = QFormLayout(self.stops_group)
        self.stops = Table(['Time (s)', 'Speed (m/s)'], []); self.stops.changed.connect(self.changed); inner.addRow(self.stops)
        page.addWidget(self.stops_group)
        self.balance = QCheckBox('Let the vessel sink and trim until it balances'); self.balance.setChecked(True); form.addRow(self.balance)
        self.balance.setToolTip('Without a lock. Takes about three times as long')
        self.use_prop = QCheckBox('Include propellers'); page.addWidget(self.use_prop)
        self.prop_group = QGroupBox('Propellers'); form = QFormLayout(self.prop_group); add_fields(form, PROPELLER, self.prop, self.changed); page.addWidget(self.prop_group)
        for signal in (self.hull_kind.currentIndexChanged, self.balance.toggled, self.rise.toggled, self.use_prop.toggled):
            signal.connect(self._toggle); signal.connect(self.changed)
        page.addStretch()

    def _lock_page(self):
        page = self._page('Lock and gates'); self.lock = {}; self.levels = {}
        self.use_lock = QCheckBox('Include a lock'); page.addWidget(self.use_lock)
        self.lock_body = QWidget(); body = QVBoxLayout(self.lock_body); body.setContentsMargins(0, 0, 0, 0); page.addWidget(self.lock_body)
        self._group(body, 'Chamber', LOCK, self.lock)
        self._group(body, 'Starting water levels, above still water', [(k, label, 0, -20, 20, 2, 'Levels must be equal for a moving vessel') for k, label in
                    (('astern', 'Astern of the lock (m)'), ('chamber', 'In the chamber (m)'), ('ahead', 'Ahead of the lock (m)'))], self.levels)
        self.use_salt = QCheckBox('Include saltwater intrusion'); body.addWidget(self.use_salt); self.salt = {}
        self._group(body, 'Salinity', SALT, self.salt); self.salt_group = body.itemAt(body.count() - 1).widget()
        self.use_salt.toggled.connect(self._toggle); self.use_salt.toggled.connect(self.changed)
        self.gates = [GateEditor('Gate astern (the vessel enters here)', -1), GateEditor('Gate ahead', 1)]
        for gate in self.gates:
            gate.changed.connect(self.changed); body.addWidget(gate)
        self.gates[0].add_move(60, 0, 100 / 60); self.gates[1].add_move(40, 100, 100 / 70)
        self.use_lock.toggled.connect(self._toggle); self.use_lock.toggled.connect(self.changed); page.addStretch()

    def _tide_page(self):
        page = self._page('Tide'); self.tide, self.record = {}, ()
        self.use_tide = QCheckBox('Include a tide'); page.addWidget(self.use_tide)
        self.tide_body = QWidget(); body = QVBoxLayout(self.tide_body); body.setContentsMargins(0, 0, 0, 0); page.addWidget(self.tide_body)
        note = QLabel('A quick model of the whole canal finds the water level and current here through a tidal day. The 3D model then runs at several moments of it.')
        note.setWordWrap(True); body.addWidget(note)
        group = QGroupBox('Tide at the sea'); form = QFormLayout(group)
        self.parts = Table(['Height above mean (m)', 'Period (h)', 'High water at (h)'], [(.27, 24.84, 0), (.1, 12.42, 3)]); self.parts.changed.connect(self.changed); form.addRow(self.parts)
        row = QHBoxLayout(); self.gauge_button, self.gauge_clear = QPushButton('Use a gauge record (CSV)'), QPushButton('Go back to the table')
        self.gauge_button.setToolTip('Two columns: time, in hours or as dates, and level in metres above still water')
        self.gauge_button.clicked.connect(self.choose_gauge); self.gauge_clear.clicked.connect(lambda: self.use_record(())); row.addWidget(self.gauge_button); row.addWidget(self.gauge_clear); form.addRow(row)
        self.gauge_text = QLabel(); self.gauge_text.setWordWrap(True); form.addRow(self.gauge_text); body.addWidget(group)
        form = self._group(body, 'Canal and timing', TIDE, self.tide)
        self.inland = QComboBox(); self.inland.addItem('Closed', 'closed'); self.inland.addItem('Lake that holds its level', 'lake'); form.addRow('Inland end of the canal', self.inland)
        self.heading = QComboBox(); self.heading.addItem('Inland', 'inland'); self.heading.addItem('Towards the sea', 'seaward'); form.addRow('Vessel heads', self.heading)
        self.heading.setToolTip('With a lock this also says where the sea is: ahead when heading towards it, otherwise astern')
        for box in (self.inland, self.heading):
            box.currentIndexChanged.connect(self.changed)
        self.use_tide.toggled.connect(self._toggle); self.use_tide.toggled.connect(self.changed); page.addStretch()

    def use_record(self, record):
        self.record = tuple(record); self.parts.setEnabled(not self.record); self.gauge_clear.setEnabled(bool(self.record))
        self.gauge_text.setText(f'Gauge record: {len(self.record):,} readings over {self.record[-1][0] - self.record[0][0]:.0f} hours.' if self.record else ''); self.changed()

    def choose_gauge(self):
        path, _ = QFileDialog.getOpenFileName(self, 'Gauge record', self.case_dir, 'CSV files (*.csv *.txt)')
        if path:
            try:
                self.use_record(tides.read_gauge(path))
            except (OSError, ValueError) as exc:
                QMessageBox.warning(self, 'Vessel and lock', str(exc))

    def _sediment_page(self):
        page = self._page('Sediment and bed'); self.sediment = {}
        self.use_sediment = QCheckBox('Include sediment, erosion and shoaling'); page.addWidget(self.use_sediment)
        self.sediment_body = QWidget(); body = QVBoxLayout(self.sediment_body); body.setContentsMargins(0, 0, 0, 0); page.addWidget(self.sediment_body)
        note = QLabel('Defaults are placeholders for soft mud, not measurements. Use values from your site before relying on amounts.'); note.setWordWrap(True); body.addWidget(note)
        self._group(body, 'Sediment', SEDIMENT, self.sediment); self._group(body, 'Supply through the water and open ends', SUPPLY, self.sediment)
        form = self._group(body, 'Bed and banks as a source', BED, self.sediment)
        self.rolling = QCheckBox('Grains also roll along the bed (sand and gravel)'); self.rolling.toggled.connect(self.changed); form.addRow(self.rolling)
        self.reshape_group = QGroupBox('Reshape the channel over time (without a lock)'); form = QFormLayout(self.reshape_group)
        add_fields(form, RESHAPE, self.sediment, self.changed); body.addWidget(self.reshape_group)
        self.use_sediment.toggled.connect(self._toggle); self.use_sediment.toggled.connect(self.changed); page.addStretch()

    def _mesh_page(self):
        page = self._page('Mesh and run'); self._group(page, 'Resolution', MESH, self.plain)
        group = QGroupBox('Computer'); form = QFormLayout(group); self.cores = QSpinBox(); self.cores.setRange(1, 256); self.cores.setValue(2)
        self.cores.valueChanged.connect(self.changed); form.addRow('Processor cores', self.cores); page.addWidget(group); page.addStretch()
        self._toggle()

    def _toggle(self, *_):
        if not hasattr(self, 'cores'):
            return
        self.plain['side_slope'].setEnabled(self.shape.currentText() == 'Trapezoid'); surveyed = self.shape.currentText() == 'Surveyed'
        self.survey_group.setVisible(surveyed); self.plain['width'].setEnabled(not surveyed); self.plain['depth'].setEnabled(not surveyed)
        lock = self.use_lock.isChecked(); self.rise.setEnabled(lock); self.stops_group.setVisible(lock); self.reshape_group.setEnabled(not lock)
        vessel = self.hull_kind.currentData() != 'none'
        for box in self.hull.values():
            box.setEnabled(vessel)
        self.use_prop.setEnabled(vessel); self.prop_group.setVisible(vessel and self.use_prop.isChecked())
        self.salt_group.setVisible(self.use_salt.isChecked()); self.lock_body.setVisible(self.use_lock.isChecked()); self.sediment_body.setVisible(self.use_sediment.isChecked())
        tide = self.use_tide.isChecked(); self.tide_body.setVisible(tide); self.reshape_group.setEnabled(not lock and not tide)
        self.tide['beyond'].setEnabled(not lock); self.tide['river'].setEnabled(not lock); self.inland.setEnabled(not lock)
        self.plain['current'].setEnabled(not self.use_lock.isChecked()); self.balance.setEnabled(vessel and not self.use_lock.isChecked())

    # ------------------------------------------------------------ settings

    def settings(self):
        """Case settings in the form `vessel_case.py` reads."""
        p, lock = self.plain, self.use_lock.isChecked()
        kind = self.hull_kind.currentData()
        hull = dict(kind=kind, **({k: b.value() for k, b in self.hull.items()} if kind != 'none' else
                                  dict(draft=round(.5 * p['depth'].value(), 3), freeboard=1.)))
        speed = p['speed'].value() if kind != 'none' else 0.
        case = dict(self.extras, speed=speed, current=0. if lock else p['current'].value(), width=p['width'].value(), depth=p['depth'].value(),
                    side_slope=p['side_slope'].value() if self.shape.currentText() == 'Trapezoid' else 0., roughness=p['roughness'].value(),
                    hull=hull, offset=p['offset'].value(), full=bool(p['offset'].value()) or self.extras.get('full', False),
                    cell=p['cell'].value(), cell_y=p['cell_y'].value(), cell_z=p['cell_z'].value(), settle=p['settle'].value(),
                    attitudes=5 if self.balance.isChecked() else 1, processors=self.cores.value(), propeller=None, lock=None, sediment=None, salt=None, tide=None, domain=())
        if self.shape.currentText() == 'Surveyed':
            points = self.survey.read()
            case.update(self.loaded_shape[1] if points == self.loaded_shape[0] else vc.survey(points))
        if lock and kind != 'none' and speed:
            case['speeds'] = tuple(self.stops.read())
        case['rise'] = bool(lock and kind != 'none' and self.rise.isChecked())
        if kind != 'none' and self.use_prop.isChecked():
            q, s = self.prop, self.prop['spacing'].value() / 2
            case['propeller'] = dict(radius=q['radius'].value(), depth=q['depth'].value(), thrust=1000 * q['thrust'].value(),
                                     offsets=((-s, s) if case['full'] else (s,)) if s else (0.,))
        if lock:
            case['domain'] = (p['domain_aft'].value(), p['domain_fore'].value())
            q = {k: b.value() for k, b in self.lock.items()}; q['floor'] = -q['floor']
            if case['speed'] == 0:
                q['centre'] = 0.
            case['lock'] = dict(q, levels=tuple(self.levels[k].value() for k in ('astern', 'chamber', 'ahead')), gates=[g.gate(q['length']) for g in self.gates])
        if lock and self.use_salt.isChecked():
            case['salt'] = dict(self.salt_extras, **{k: b.value() for k, b in self.salt.items()})
        if self.use_sediment.isChecked():
            case['sediment'] = {f[0]: float(f'{self.sediment[f[0]].value() * f[7]:.10g}') for f in SEDIMENT + SUPPLY + BED + RESHAPE}
            case['sediment'].update(rolling=self.rolling.isChecked(), steps=int(self.sediment['steps'].value()), years=0. if lock or self.use_tide.isChecked() else self.sediment['years'].value())
        if self.use_tide.isChecked():
            case['tide'] = {f[0]: float(f'{self.tide[f[0]].value() * (f[7] if len(f) > 7 else 1):.10g}') for f in TIDE}
            case['tide'].update(stages=int(self.tide['stages'].value()), constituents=() if self.record else self.parts.read(), record=self.record,
                                inland=self.inland.currentData(), heading=self.heading.currentData())
        return case

    extras, loaded_shape, salt_extras = {}, (None, None), {}

    def case(self):
        return vc.from_dict(json.loads(json.dumps(self.settings())))

    def show_case(self, case):
        """Fill the page from a case. Settings this page does not show are kept."""
        self.loading = True
        shown = {'speed', 'current', 'width', 'depth', 'side_slope', 'roughness', 'hull', 'offset', 'cell', 'cell_y', 'cell_z', 'settle',
                 'attitudes', 'processors', 'propeller', 'lock', 'sediment', 'domain', 'speeds', 'rise', 'bed_shape', 'bank_shape', 'salt', 'tide'}
        self.extras = {k: v for k, v in asdict(case).items() if k not in shown}
        for key in ('speed', 'current', 'width', 'depth', 'roughness', 'offset', 'cell', 'cell_y', 'cell_z', 'settle'):
            self.plain[key].setValue(getattr(case, key))
        self.shape.setCurrentText('Surveyed' if case.bed_shape or case.bank_shape else 'Trapezoid' if case.side_slope else 'Rectangle')
        if case.bed_shape or case.bank_shape:
            self.survey.show_rows([tuple(round(float(q), 4) for q in row) for row in vc.section(case)[::4]])
            self.loaded_shape = (self.survey.read(), {k: getattr(case, k) for k in ('width', 'depth', 'side_slope', 'bed_shape', 'bank_shape')})
        self.stops.show_rows(case.speeds); self.rise.setChecked(case.rise)
        if case.side_slope:
            self.plain['side_slope'].setValue(case.side_slope)
        if case.domain:
            self.plain['domain_aft'].setValue(case.domain[0]); self.plain['domain_fore'].setValue(case.domain[1])
        self.balance.setChecked(case.attitudes > 1); self.cores.setValue(case.processors)
        self.hull_kind.setCurrentIndex(self.hull_kind.findData(case.hull.kind))
        for key, box in self.hull.items():
            box.setValue(getattr(case.hull, key))
        self.use_prop.setChecked(bool(case.propeller))
        if case.propeller:
            q = case.propeller
            for key, value in (('radius', q.radius), ('depth', q.depth), ('thrust', q.thrust / 1000), ('spacing', 2 * max(q.offsets))):
                self.prop[key].setValue(value)
        self.use_lock.setChecked(bool(case.lock))
        if case.lock:
            for key, box in self.lock.items():
                box.setValue(-case.lock.floor if key == 'floor' else getattr(case.lock, key))
            for key, value in zip(('astern', 'chamber', 'ahead'), case.lock.levels):
                self.levels[key].setValue(value)
            for editor, gate in zip(self.gates, case.lock.gates):
                editor.show_gate(gate)
        self.use_salt.setChecked(bool(case.salt))
        if case.salt:
            self.salt_extras = dict(contraction=case.salt.contraction)
            for key, box in self.salt.items():
                box.setValue(getattr(case.salt, key))
        self.use_tide.setChecked(bool(case.tide))
        if case.tide:
            for f in TIDE:
                self.tide[f[0]].setValue(getattr(case.tide, f[0]) / (f[7] if len(f) > 7 else 1))
            self.parts.show_rows(case.tide.constituents); self.use_record(case.tide.record)
            self.inland.setCurrentIndex(self.inland.findData(case.tide.inland)); self.heading.setCurrentIndex(self.heading.findData(case.tide.heading))
        self.use_sediment.setChecked(bool(case.sediment))
        if case.sediment:
            self.rolling.setChecked(case.sediment.rolling)
            for f in SEDIMENT + SUPPLY + BED + RESHAPE:
                self.sediment[f[0]].setValue(getattr(case.sediment, f[0]) / f[7])
        self.loading = False; self._toggle(); self.refresh()

    def load_example(self):
        try:
            self.show_case(vc.load(ROOT / 'tutorials/vesselWake' / self.example.currentData()))
        except (OSError, ValueError, KeyError, TypeError) as exc:
            self.loading = False; QMessageBox.warning(self, 'Vessel and lock', f'Could not load the example: {exc}')

    def set_case_directory(self, path):
        self.case_dir = path
        file = Path(path) / CASE_FILE if path else None
        if file and file.is_file():
            try:
                self.show_case(vc.load(file))
            except (OSError, ValueError, KeyError, TypeError) as exc:
                self.loading = False; self.status.setText(f'Could not read {CASE_FILE}: {exc}')

    # ------------------------------------------------------------ preview

    def changed(self, *_):
        if not self.loading and hasattr(self, 'timer'):
            self.timer.start()

    def refresh(self):
        if self.loading:
            return
        try:
            case = self.case(); cells, seconds = vc.estimate(case); notes = vc.warnings(case); plan = None
            if case.tide:
                day, runs = plan = vc.tidal_stages(case)
        except (ValueError, TypeError, KeyError, ZeroDivisionError, OverflowError) as exc:
            self.status.setText(f'Fix this first: {exc}'); self.run_button.setEnabled(False); self.save_button.setEnabled(False)
            return
        self.run_button.setEnabled(True); self.save_button.setEnabled(True)
        length = f'{max(seconds / 60, 1):.0f} min' if seconds < 5400 else f'{seconds / 3600:.1f} hours'
        lines = [f'About {cells:,} cells. Rough run time on two ordinary cores: {length}.']
        if not case.lock:
            t = case.theory(); lines.append(f"Canal theory: water falls {100 * t['drawdown']:.0f} cm beside the vessel; speed limit {t['limit_speed']:.1f} m/s.")
        if plan:
            lines.append(f"Tide here: {np.ptp(day['level']):.2f} m" + ('.' if case.lock else f", currents up to {abs(day['current']).max():.2f} m/s.") + f' {len(runs)} separate 3D runs, each over a few minutes of the tide.')
        self.status.setText('\n'.join(lines + ['Note: ' + n for n in notes]))
        self.draw(case, plan)

    def draw(self, case, tide_plan=None):
        t = self.slider.value() / 200 * (case.duration if case.lock else 1); self.slider.setEnabled(bool(case.lock)); self.clock.setText(f'{t:.0f} s' if case.lock else 'steady')
        fig = self.figure; fig.clear(); rows = 2 + bool(case.lock) + bool(tide_plan)
        axes = fig.subplots(rows, 1, height_ratios=[1.3, 1, .9, .9][:rows])
        plan, cross = axes[0], axes[1]; half = case.width / 2; h, k = case.hull, case.lock
        lay = vc.layout(case)['x']; x0, x1 = lay[:2]; at = k.centre - case.distance(t) if k else 0
        # Along the canal, in the frame of the lock so that the vessel is seen to move.
        shift = -at if k and case.speed else 0
        low, high = ((-k.length / 2 - k.wall - 40, k.length / 2 + k.wall + 40) if k and case.speed else (x0, x1))
        plan.add_patch(Rectangle((low, -half), high - low, 2 * half, color=WATER))
        pad = .15 * case.width
        for side in (1, -1):
            plan.add_patch(Rectangle((low, side * half if side > 0 else -half - pad), high - low, pad, color=LAND))
            if case.side_slope:
                plan.plot([low, high], [side * case.toe] * 2, color='white', lw=1, ls='--')
        if k:
            from visualize_lock import leaves
            a, w = k.length / 2 + k.wall, k.width / 2; c = 0 if case.speed else k.centre
            for side in (1, -1):
                plan.add_patch(Rectangle((c - a, w if side > 0 else -half), 2 * a, half - w, color=WALL))
            for g in k.gates:
                times, open_ = np.array(g.opening).T
                now = smooth(t, times, open_)
                for outline, z0, _ in leaves(g, k, now):
                    if g.kind == 'lift' and z0 > max(k.levels):
                        continue
                    plan.add_patch(Polygon(outline + [c, 0], color=GATE, zorder=4))
        if h.kind != 'none':
            v, _ = vc.hull_surface(h); xs = np.unique(v[:, 0]); top = [np.abs(v[np.isclose(v[:, 0], q), 1]).max() for q in xs]
            outline = np.vstack([np.column_stack([xs, top]), np.column_stack([xs, np.negative(top)])[::-1]])
            plan.add_patch(Polygon(outline + [shift, case.offset], color=HULL, zorder=5))
        plan.set(xlim=(low, high), ylim=(-half - pad, half + pad), title='From above', xlabel='m', ylabel='m')
        if (high - low) / (2 * (half + pad)) < 8:
            plan.set_aspect('equal', adjustable='box')
        s, d = case.side_slope, case.depth; top = max(1.5, h.freeboard if h.kind != 'none' else 0, k.top if k else 0) + .3
        cross.add_patch(Rectangle((-half - s * top - 2, -d - .15 * d - .2), 2 * half + 2 * s * top + 4, d + .15 * d + .2 + top, color=LAND))
        line = vc.section(case, top); line = np.vstack([line, line[::-1] * [-1, 1]]); cross.add_patch(Polygon(line, color='white', lw=0))
        cross.add_patch(Polygon(np.column_stack([line[:, 0], np.minimum(line[:, 1], 0)]), color=WATER, lw=0)); half = max(half, line[line[:, 1] <= 0.01, 0].max())
        if k:
            for side in (1, -1):
                cross.add_patch(Rectangle((k.width / 2 if side > 0 else -half - s * top, -d), half + s * top - k.width / 2, d + k.top, color=WALL, alpha=.55))
        if h.kind != 'none':
            c = h.bilge * h.beam; b = h.beam / 2
            cross.add_patch(Polygon(np.array([(-b, h.freeboard), (-b, c - h.draft), (c - b, -h.draft), (b - c, -h.draft), (b, c - h.draft), (b, h.freeboard)]) + [case.offset, 0], color=HULL))
            for q in case.propeller.offsets if case.propeller else ():
                for y in {q, q if case.full else -q}:
                    cross.add_patch(__import__('matplotlib.patches', fromlist=['Circle']).Circle((case.offset + y, -case.propeller.depth), case.propeller.radius, fill=False, color=GATE, lw=1.8))
        cross.set(xlim=(-half - s * top - 1, half + s * top + 1), ylim=(-d - .1 * d - .2, top), title='Across the canal, looking ahead' + ('' if not k else ' (lock walls shaded)'), xlabel='m', ylabel='m')
        if k:
            ax = axes[2]; grid = np.linspace(0, k.duration, 300)
            for g, name, style in zip(k.gates, ('astern', 'ahead'), ('-', '--')):
                times, open_ = np.array(g.opening).T
                ax.plot(grid, [100 * smooth(q, times, open_) for q in grid], style, color=GATE if style == '-' else INK, label=f'Gate {name}')
            ax.axvline(t, color='#9aa5ab', lw=1); ax.set(ylim=(-5, 105), xlim=(0, k.duration), xlabel='Seconds', ylabel='% open', title='Gate operation'); ax.legend(frameon=False, fontsize=8)
        if tide_plan:
            day, runs = tide_plan; ax = axes[-1]; start = day['hours'][0]; blue = '#1f6fb2'
            ax.plot(day['hours'] - start, day['level'], color=blue); ax.plot([q['hour'] - start for q, _ in runs], [q['level'] for q, _ in runs], 'o', color=GATE)
            ax.set(title='Tide here' + ('' if case.lock else ': level (line) and inland current (dashed)') + '; dots are the 3D runs', xlabel='Hours', ylabel='m'); ax.set_xlim(0, tides.DAY)
            if not case.lock:
                other = ax.twinx(); other.plot(day['hours'] - start, day['current'], '--', color=INK, lw=1.1); other.set_ylabel('m/s', fontsize=8); other.tick_params(labelsize=8); other.spines['top'].set_visible(False)
        for ax in axes:
            ax.title.set_size(10); ax.tick_params(labelsize=8); ax.xaxis.label.set_size(8); ax.yaxis.label.set_size(8)
            for spine in ('top', 'right'):
                ax.spines[spine].set_visible(False)
        self.canvas.draw_idle()

    # ------------------------------------------------------------ actions

    def save(self):
        if not self.case_dir:
            QMessageBox.warning(self, 'Vessel and lock', 'Select a case folder at the top of the window first.'); return False
        try:
            self.case(); write_case_files(self.case_dir, {CASE_FILE: json.dumps(self.settings(), indent=1) + '\n'})
        except (OSError, ValueError, TypeError) as exc:
            QMessageBox.warning(self, 'Vessel and lock', str(exc)); return False
        self.status.setText(f'Saved {CASE_FILE}.\n' + self.status.text().split('Saved')[-1].split('\n', 1)[-1] if 'Saved' in self.status.text() else f'Saved {CASE_FILE}.\n' + self.status.text())
        return True

    def run(self):
        done = Path(self.case_dir or '.') / RESULTS
        if self.case_dir and done.exists():
            answer = QMessageBox.question(self, 'Vessel and lock', 'This folder already holds results. Running again replaces them. Continue?')
            if answer != QMessageBox.StandardButton.Yes:
                return
        if self.save():
            self.command_requested.emit([sys.executable, str(ROOT / 'vessel_case.py'), 'run', CASE_FILE, RESULTS, '--verbose'], 'vessel')

    def make_movie(self):
        folder = Path(self.case_dir or '.') / RESULTS
        if not (folder / 'case.json').is_file():
            QMessageBox.warning(self, 'Vessel and lock', 'Run the case first.'); return
        case = vc.load(folder / 'case.json'); source = RESULTS
        if case.tide:
            source = f'{RESULTS}/stage1'                            # high water
            if not (Path(self.case_dir) / source / 'case.json').is_file():
                QMessageBox.warning(self, 'Vessel and lock', 'No stage of the tide has finished yet.'); return
        if case.lock and not case.lock.frames:
            QMessageBox.warning(self, 'Vessel and lock', 'Set how often to save the flow on the Lock page, then run again.'); return
        script = 'visualize_salt.py' if case.salt else 'visualize_lock.py' if case.lock else 'visualize_vessel.py'
        self.command_requested.emit([sys.executable, str(ROOT / script), source, '--output', str(folder.resolve() / 'movie.mp4')], 'vessel_movie')

    def show_results(self):
        folder = Path(self.case_dir or '.') / RESULTS
        try:
            text = vc.plot_results(folder, self.result_figure)
        except (OSError, ValueError, KeyError, IndexError, ImportError) as exc:
            QMessageBox.warning(self, 'Vessel and lock', f'No finished results to show yet: {exc}'); return
        self.result_text.setText(text); self.result_canvas.draw_idle(); self.views.setCurrentIndex(1)


def smooth(t, times, values):
    """Gate opening with the solver's gentle start and stop."""
    i = int(np.searchsorted(times, t))
    if i == 0 or i == len(times):
        return float(values[min(i, len(times) - 1)])
    r = (t - times[i - 1]) / (times[i] - times[i - 1])
    return float(values[i - 1] + (values[i] - values[i - 1]) * r * r * (3 - 2 * r))
