# SPDX-License-Identifier: GPL-3.0-or-later
"""Rebuild sites/bonnet-carre.npz: ground and river bed on axes lined up with the weir.

    python scripts/make_bonnet_carre_site.py TILES_FOLDER [--cell 25]

TILES_FOLDER holds the 1 m tiles named in TILES, 1.6 GB, from the 2022 USGS CoNED topobathymetric model (1885-2021),
https://coast.noaa.gov/htdata/raster5/elevation/CoNED_NGOM2_DEM_2022_9562/ . Heights are NAVD88, metres; NAD83(2011) UTM 15N.
x runs along the weir, down river; y runs from the river through the weir towards the lake; the weir is y = 0, x = 0 to 2,378 m."""
import argparse
import math
import warnings
from pathlib import Path

import numpy as np

TILES = [f'NGOM2_CoNED_Topobathy_DEM_1m_cog_{r:03d}_{c:03d}.tif' for r in range(28, 33) for c in range(82, 88)]
START, END = (745650., 3321930.), (748010., 3321640.)                # ends of the weir, read from the 1 m ground
BOX = (-8000., 10600., -8200., 10800.)                              # x and y covered, m
THIN = 5                                                            # metres; the finest the source is read


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('tiles'); p.add_argument('--cell', type=float, default=25.); p.add_argument('--output', default='sites/bonnet-carre.npz'); a = p.parse_args()
    import rasterio
    west, north, wide, high = 736476, 3333078, 6 * 4096, 5 * 4096; low, top = (np.full((high // 4, wide // 4), np.nan, np.float32) for _ in range(2))
    for name in TILES:
        with rasterio.open(Path(a.tiles) / name) as s:
            z = s.read(1).astype(np.float32); z[(z == s.nodata) | (abs(z) > 200)] = np.nan; i, j = int(north - s.bounds.top) // 4, int(s.bounds.left - west) // 4; q = z.reshape(1024, 4, 1024, 4)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore'); low[i:i + 1024, j:j + 1024], top[i:i + 1024, j:j + 1024] = np.nanmean(q, axis=(1, 3)), np.nanmax(q, axis=(1, 3))
    turn = math.atan2(END[1] - START[1], END[0] - START[0]); c, s = math.cos(turn), math.sin(turn); n = int(round(a.cell / THIN)); x = np.arange(BOX[0] + THIN / 2, BOX[1], THIN); y = np.arange(BOX[2] + THIN / 2, BOX[3], THIN)
    X, Y = np.meshgrid(x, y, indexing='ij'); e, f = START[0] + c * X - s * Y, START[1] + s * X + c * Y; i, j = ((north - f) / 4).astype(int), ((e - west) / 4).astype(int)
    inside = (i >= 0) & (i < low.shape[0]) & (j >= 0) & (j < low.shape[1]); i, j = i.clip(0, low.shape[0] - 1), j.clip(0, low.shape[1] - 1)
    block = lambda g: np.where(inside, g[i, j], np.nan).reshape(len(x) // n, n, len(y) // n, n)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore'); mean, peak = np.nanmean(block(low), axis=(1, 3)), np.nanmax(block(top), axis=(1, 3))
    np.savez_compressed(a.output, x=x.reshape(-1, n).mean(1), y=y.reshape(-1, n).mean(1), mean=np.round(mean, 2).astype(np.float32), peak=np.round(peak, 2).astype(np.float32), turn=turn, origin=START)
    print(mean.shape, Path(a.output).stat().st_size)


if __name__ == '__main__':
    main()
