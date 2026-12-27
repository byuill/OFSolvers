# SPDX-License-Identifier: GPL-3.0-or-later
"""Salt moving through a lock: a slice along the canal, and how much salt has passed.

    python visualize_salt.py FOLDER --output salt.mp4             # needs pyvista, matplotlib, ffmpeg
    python visualize_salt.py FOLDER --still 60 --output frame.png

FOLDER is a `vessel_case.py run` result with salt and lock.frames set. Height is drawn enlarged.
"""
import argparse
import math
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import vessel_case as vc
from visualize_vessel import INK, MUTED, PAPER

SALT = matplotlib.colors.LinearSegmentedColormap.from_list('salt', ['#cfe6ee', '#8fc1c9', '#4b8f9c', '#2a5d78', '#3a2a5e'])


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('folder'); a.add_argument('--output', default='salt.mp4'); a.add_argument('--still', type=float)
    a.add_argument('--speedup', type=float, default=12.); a.add_argument('--fps', type=int, default=30); a = a.parse_args()
    folder = Path(a.folder); case = vc.load(folder / 'case.json'); lock = case.lock; h = vc.lock_history(folder / 'passage')
    d = vc.salt_slices(case, folder); times, x, z, S, wet = (d[k] for k in ('times', 'x', 'z', 'salt', 'water'))
    budget = vc.salt_history(case, folder)
    top = max(case.salt.values); fig = plt.figure(figsize=(10.8, 10.8), dpi=100, facecolor=PAPER)
    fig.text(.04, .965, 'Salt water moving through a lock', size=23, weight='bold', color=INK, va='top')
    fig.text(.04, .912, f'Slice along the middle of a {lock.length:.0f} m chamber, {-lock.floor:.0f} m deep. Gates in orange. Height enlarged.', size=14.5, color=MUTED, va='top')
    ax = fig.add_axes([.09, .47, .87, .36], facecolor='#fbfaf6'); low = -case.depth
    low_x, high_x = max(x[0], -lock.length / 2 - 45), min(x[-1], lock.length / 2 + 45)
    mesh = ax.pcolormesh(x, z, np.ma.masked_where(wet[0].T < .5, S[0].T), cmap=SALT, vmin=0, vmax=top, shading='gouraud')
    ax.set(xlim=(low_x, high_x), ylim=(low, lock.top + .5), xlabel='m from the chamber centre', ylabel='m')
    gates = [ax.axvspan(g.x + g.line(0., lock.width / 2) - g.x - .006 * (high_x - low_x), g.x + g.line(0., lock.width / 2) - g.x + .006 * (high_x - low_x), color='#d9691e', alpha=.9) for g in lock.gates]
    hull = None
    if case.hull.kind != 'none':
        v, _ = vc.hull_surface(case.hull); xs = np.unique(v[:, 0].round(6)); keel = np.array([v[np.isclose(v[:, 0], q), 2].min() for q in xs])
        outline = np.vstack([np.column_stack([xs, keel]), [(xs[-1], case.hull.freeboard), (xs[0], case.hull.freeboard)]])
        hull = ax.add_patch(plt.Polygon(outline, color='#5b4a48', zorder=5)); rise = vc.rise_history(folder / 'passage') if case.rise else None
    bar = fig.colorbar(mesh, cax=fig.add_axes([.66, .855, .3, .014]), orientation='horizontal'); bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=11.5, colors=MUTED, length=0); bar.set_ticks([0, top], labels=['Fresh', f'{top:g} g/kg'])
    b = fig.add_axes([.09, .08, .87, .27], facecolor=PAPER); y = budget['passed'] / 1000
    fig.text(.04, .37, 'Salt that has reached the fresher side of the lock, tonnes', size=14, color=INK, weight='bold')
    b.ticklabel_format(useOffset=False, style='plain'); b.set(xlim=(0, times[-1]), ylim=(min(y.min(), 0) - .03 * np.ptp(y), max(y.max() * 1.15, .1))); b.set_xlabel('Seconds', color=MUTED, size=12.5)
    line, = b.plot([], [], color='#3a2a5e', lw=3); dot, = b.plot([], [], 'o', color='#3a2a5e', ms=9); stamp = ax.text(.99, .95, '', transform=ax.transAxes, ha='right', va='top', color=INK, size=14)
    for q in (ax, b):
        q.tick_params(colors=MUTED, labelsize=12, length=0)
        for s in q.spines.values():
            s.set_visible(False)

    def frame(t):
        i = min(max(np.searchsorted(times, t, side='right') - 1, 0), len(times) - 2); f = float(np.clip((t - times[i]) / (times[i + 1] - times[i]), 0, 1))
        s = (1 - f) * S[i] + f * S[i + 1]; w = (1 - f) * wet[i] + f * wet[i + 1]
        mesh.set_array(np.ma.masked_where(w.T < .5, s.T))
        for n, g in enumerate(lock.gates):
            o = float(np.interp(t, h['time'], h['gates'][n]['opening']))
            r = gates[n]; full = lock.top + .4 - lock.floor
            r.set_alpha(.95 if o < .02 or g.kind == 'lift' else .18 * (1 - o) + .04)
            if g.kind == 'lift':
                share = (o * full) / (lock.top + .5 - low); r.set_transform(ax.get_xaxis_transform()); r.set_y(share); r.set_height(1 - share)
        if hull is not None:
            up, trim = (float(np.interp(t, rise[0], q)) for q in rise[1:3]) if rise is not None else (0., 0.)
            p = vc.place(np.column_stack([outline[:, 0], 0 * outline[:, 0], outline[:, 1]]), -up, trim); hull.set_xy(p[:, [0, 2]] + [case.distance(t) - lock.centre, 0])
        at = np.append(budget['time'][budget['time'] < t], t); line.set_data(at, np.interp(at, budget['time'], y)); dot.set_data([t], [np.interp(t, budget['time'], y)]); stamp.set_text(f'{t:.0f} s')
        fig.canvas.draw(); return np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
    if a.still is not None:
        plt.imsave(a.output, frame(a.still)); return
    out = Path(a.output); part = out.with_name(out.stem + '.part.mp4')
    pipe = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', '1080x1080', '-r', str(a.fps), '-i', '-', '-vf', 'tpad=stop_mode=clone:stop_duration=1.5',
                             '-c:v', 'libx264', '-crf', '18', '-preset', 'veryfast', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', str(part)], stdin=subprocess.PIPE)
    for i in range(math.ceil(times[-1] / a.speedup * a.fps)):
        pipe.stdin.write(frame(i / a.fps * a.speedup).tobytes())
    pipe.stdin.close()
    if pipe.wait():
        raise RuntimeError('ffmpeg failed')
    part.rename(out)


if __name__ == '__main__':
    main()
