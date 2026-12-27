# SPDX-License-Identifier: GPL-3.0-or-later
"""Tide in a canal: water level and current at a site, from the tide at the sea end.

A tide lasts hours and a 3D vessel run minutes, so the two are paired: this quick model of the whole
canal gives the level and current at the site, and `vessel_case.py` runs the 3D model at several
stages of the tide. The tide is long, so the flow is averaged over the section (x inland from the sea):

    storage * width * d(level)/dt + dQ/dx = 0
    dQ/dt + g A d(level)/dx + g n^2 |Q| Q / (A R^(4/3)) = 0

The small momentum-advection term is left out. Wind, rain and density currents are not included."""
import csv, math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded

G = 9.81
DAY = 24.84                          # hours; a lunar day


def require(ok, message):
    if not ok:
        raise ValueError(message)


@dataclass(frozen=True)
class Tide:
    constituents: tuple = ((.25, 24.84, 0.),)   # (height above mean, m; period, hours; hour of high water) at the sea end
    record: tuple = ()               # or a gauge: (hour, level in m above still water); replaces the constituents
    begin: float = 0.                # hour at which the tidal day studied starts
    mean: float = 0.                 # mean sea level above still water, m
    distance: float = 10000.         # canal from the sea to the site or lock, m
    beyond: float = 10000.           # canal from the site to its inland end, m; not used with a lock, which shuts the canal
    inland: str = 'closed'           # inland end: 'closed', or 'lake' whose level stays at the mean
    storage: float = 1.              # water surface filled by the tide, side bayous and ponds included, over the canal's own
    manning: float = .025            # roughness of the canal
    river: float = 0.                # steady flow from inland towards the sea, m3/s
    stages: int = 4                  # moments of the tidal day to run in 3D, evenly spaced from high water
    heading: str = 'inland'          # which way the vessel goes: 'inland' or 'seaward'

    def __post_init__(self):
        require(self.record or self.constituents, 'Give the tide as constituents or a gauge record')
        require(all(len(c) == 3 and c[0] >= 0 and c[1] > 0 for c in self.constituents), 'Each tidal constituent needs a height, a period above zero and an hour of high water')
        if self.record:
            hours = [t for t, _ in self.record]
            require(len(hours) > 2 and hours == sorted(set(hours)), 'Gauge hours must rise')
            require(hours[0] <= self.begin and self.begin + DAY <= hours[-1] + 1e-6, f'The gauge record must cover {DAY} hours from the starting hour')
        require(self.distance > 0 and self.beyond >= 0 and self.manning > 0 and self.storage >= 1, 'Check canal lengths, roughness and storage (1 or more)')
        require(self.inland in ('closed', 'lake') and self.heading in ('inland', 'seaward'), 'Check the inland end and the vessel heading')
        require(self.inland == 'closed' or self.beyond > 0, 'A lake needs some canal between it and the site')
        require(self.inland == 'closed' or not self.river, 'River flow needs a closed inland end; a lake sets its own flow')
        require(self.stages >= 1 and self.river >= 0, 'Run at least one stage; river flow cannot be negative')

    def sea(self, hour):
        hour = np.asarray(hour, float)
        if self.record:
            t, z = np.array(self.record).T
            return self.mean + np.interp(hour, t, z)
        return self.mean + sum(a * np.cos(2 * math.pi * (hour - high) / period) for a, period, high in self.constituents)


def read_gauge(path):
    """(hour, level) from a CSV with a time and a level column. Times are hours, or dates as NOAA writes them."""
    from datetime import datetime
    rows = []
    with open(path, newline='', encoding='utf-8-sig') as f:
        for row in csv.reader(f):
            if len(row) < 2 or not row[1].strip():
                continue
            try:
                level = float(row[1])
            except ValueError:
                continue                                            # heading, or a gap in the record
            try:
                when = float(row[0])
            except ValueError:
                when = datetime.fromisoformat(row[0].strip().replace('/', '-')).timestamp() / 3600
            rows.append((when, level))
    require(len(rows) > 2, f'{Path(path).name}: no time and level columns found')
    start = rows[0][0]
    return tuple((round(t - start, 5), z) for t, z in rows)


def canal(tide, width, depth, side_slope=0., shut=False, spacing=250., step=60.):
    """Level (m above still water) and current (m/s, inland positive) at the site over a tidal day.

    `shut` closes the canal at the site, as a lock does. Returns hours, level, current and the sea level."""
    length = tide.distance + (0 if shut else tide.beyond)
    n = max(int(math.ceil(length / spacing)), 20); dx = length / n
    site = min(int(round(tide.distance / dx)), n)
    warm = max(48., 6 * length / math.sqrt(G * depth) / 3600)
    hours = tide.begin - warm + np.arange(int(round((warm + DAY) * 3600 / step)) + 1) * step / 3600
    ease = np.clip((hours - hours[0]) / (.6 * warm), 0, 1); ease = ease * ease * (3 - 2 * ease)   # start gently, or the canal sloshes
    sea = tide.mean + ease * (tide.sea(hours) - tide.mean)
    lake, river = tide.inland == 'lake' and not shut, 0. if shut else tide.river
    level, flow = np.full(n + 1, sea[0]), np.full(n, -river)        # levels at nodes, flow between them
    if lake:
        level[-1] = tide.mean
    store = tide.storage * dx * np.r_[1., np.ones(n - 1), .5]
    out = np.empty((len(hours), 2)); theta = .55
    for i, now in enumerate(sea):
        if i:
            z = (level[1:] + level[:-1]) / 2
            require((depth + z).min() > .1 * depth and (width + 2 * side_slope * level).min() > 0, 'The canal runs dry at low tide')
            deep, top = depth + z, width + 2 * side_slope * z
            area = deep * (top - side_slope * deep)
            radius = area / (top - 2 * side_slope * deep + 2 * deep * math.hypot(1, side_slope))
            drag = 1 + step * G * tide.manning ** 2 * abs(flow) / (area * radius ** (4 / 3))
            push = step * G * area / dx / drag
            known = flow / drag - (1 - theta) * push * np.diff(level)   # flow = known - theta push d(new level)
            fill = store * (width + 2 * side_slope * level) / step
            east = np.r_[flow[1:], -river]                          # flow leaving each node but the first
            low, high = theta ** 2 * push, theta ** 2 * push
            main = fill[1:] + low + np.r_[high[1:], 0.]
            right = fill[1:] * level[1:] + theta * known - theta * np.r_[known[1:], -river] + (1 - theta) * (flow - east)
            upper, lower = -np.r_[high[1:], 0.], -low
            right[0] += low[0] * now
            if lake:
                main[-1], lower[-1], right[-1] = 1., 0., tide.mean
            new = np.r_[now, solve_banded((1, 1), [np.r_[0., upper[:-1]], main, np.r_[lower[1:], 0.]], right)]
            flow = known - theta * push * np.diff(new); level = new
        # Flow through the site's node, between its two neighbours
        q = 0. if shut else (flow[site - 1] + (flow[site] if site < n else (flow[-1] if lake else -river))) / 2
        deep = depth + level[site]
        out[i] = level[site], q / (deep * (width + 2 * side_slope * level[site] - side_slope * deep))
    keep = hours >= tide.begin - 1e-9
    return dict(hours=hours[keep], level=out[keep, 0], current=out[keep, 1], sea=sea[keep])


def wrap(tide, hour):
    """Hours within the studied day; the next day is taken as its repeat."""
    return tide.begin + (np.asarray(hour) - tide.begin) % DAY


def stages(tide, day):
    """Moments to run: evenly spaced through the tidal day from high water, so each stands for the same time."""
    t, level = day['hours'], day['level']
    high = t[int(np.argmax(level))]; out = []
    for i in range(tide.stages):
        hour = wrap(tide, high + i * DAY / tide.stages)
        now, before, after = (float(np.interp(wrap(tide, hour + d), t, level)) for d in (0., -.5, .5))
        reach = (now - level.min()) / max(np.ptp(level), 1e-9)
        name = 'High water' if reach > .97 else 'Low water' if reach < .03 else 'Rising' if after > before else 'Falling'
        out.append(dict(name=name, hour=float(hour), level=now, current=float(np.interp(hour, t, day['current']))))
    return out
