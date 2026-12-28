#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Did the 2011 opening leave the ground at the Bonnet Carre weir lower? Compares two USGS ground maps, in m NAVD88.

    python scripts/compare_bank_surveys.py OLD.tif NEW.tif

OLD: https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/historical/n31w091/USGS_13_n31w091_20081001.tif
NEW: https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/1m/Projects/LA_2021GreaterNewOrleans_C22/TIFF/USGS_1M_15_x74y333_LA_2021GreaterNewOrleans_C22.tif
OLD stops at 30 N, so it misses the river end of the bank along part of the weir.
"""
import math
import sys

import numpy as np
import rasterio
from pyproj import Transformer

turn = math.atan2(-290, 2360); c, s = math.cos(turn), math.sin(turn); x, y = np.arange(5, 2378, 10.), np.arange(-395, 3000, 10.); X, Y = np.meshgrid(x, y, indexing='ij'); east, north = 745650 + c * X - s * Y, 3321930 + s * X + c * Y


def sample(path):
    with rasterio.open(path) as r:
        a, b = Transformer.from_crs(26915, r.crs, always_xy=True).transform(east, north); col, row = ~r.transform * (a.ravel(), b.ravel()); c0, r0 = max(int(col.min()) - 2, 0), max(int(row.min()) - 2, 0)
        d = r.read(1, window=((r0, min(int(row.max()) + 3, r.height)), (c0, min(int(col.max()) + 3, r.width)))).astype(float); d[d < -100] = np.nan; i, j = np.floor(row - r0).astype(int), np.floor(col - c0).astype(int)
        ok = (i >= 0) & (j >= 0) & (i < d.shape[0]) & (j < d.shape[1]); out = np.full(X.size, np.nan); out[ok] = d[i[ok], j[ok]]; return out.reshape(X.shape)


old, new = sample(sys.argv[1]), sample(sys.argv[2]); print('m from the weir (river side negative)   old   new   change   share covered')
for lo, hi in ((-300, -200), (-200, -100), (-100, -30), (30, 200), (200, 600), (600, 1000), (1000, 1500), (1500, 2500)):
    q = (y > lo) & (y < hi); both = np.isfinite(old[:, q]) & np.isfinite(new[:, q]); a, b = old[:, q][both], new[:, q][both]; print(f'{lo:6d} to {hi:5d} {a.mean():28.2f} {b.mean():5.2f} {(b - a).mean():+7.2f} {both.mean():12.0%}')
