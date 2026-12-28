#!/usr/bin/env python3
"""Fig. 16 analog: wall temperature and adaptive coupling step vs time.

Four panels (TOL = 0.5, 1, 3, 5) from the 32-rank sweep on amd2 (scotch):
the stagnation wall temperature (circles), the fixed-step reference
(dashed) and the coupling step dtC (right axis, staircase).

The fixed 0.5 s reference carries a +-2..4 K sample-to-sample noise from the
finite convergence of the gas quasi-steady loop (heatFluxTol 1e-2) and from
the max-over-interface temperature sensor; it is lightly smoothed with a
cubic Savitzky-Golay filter (15 points = 7.5 s), the raw samples stay in
data/ref_fixed_dt05.dat.

Data: data/ref_fixed_dt05.dat and data/hist_tol*.dat (columns:
step, t_start, dtC, r_n, T_wall_start, q_stag, T_wall_end).

The last recorded row of each sweep is a step clipped to endTime = 100 s
(dtC = endTime - t_start), not a PID-proposed step; it is omitted from the
plot, so only complete coupling steps are shown.
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'

RUNS = [
    ('TOL = 0.5', DATA / 'hist_tol0.5.dat'),
    ('TOL = 1.0', DATA / 'hist_tol1.0.dat'),
    ('TOL = 3.0', DATA / 'hist_tol3.0.dat'),
    ('TOL = 5.0', DATA / 'hist_tol5.0.dat'),
]

REF = DATA / 'ref_fixed_dt05.dat'
ENDTIME = 100.0  # s, the endTime of the sweep runs
SG_WINDOW = 15   # points (7.5 s at the 0.5 s reference step)
SG_POLY = 3


def load(path):
    return np.loadtxt(path, comments='#')


def drop_clipped_end_step(d):
    """Drop the last row when it is a step clipped to endTime."""
    t_end = d[-1, 1] + d[-1, 2]
    if abs(t_end - ENDTIME) < 1e-6:
        return d[:-1]
    return d


def savgol(y, window, poly):
    """Savitzky-Golay smoothing (local polynomial fit) with numpy only."""
    n = y.size
    half = window // 2
    out = np.empty(n)
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        x = np.arange(lo, hi) - i
        A = np.vander(x, poly + 1, increasing=True)
        coef = np.linalg.lstsq(A, y[lo:hi], rcond=None)[0]
        out[i] = coef[0]
    return out


ref = load(REF)
t_ref = ref[:, 1] + ref[:, 2]
T_ref = savgol(ref[:, 6], SG_WINDOW, SG_POLY)

plt.rcParams['axes.prop_cycle'] = plt.cycler(color=plt.cm.Dark2.colors)
fig, axes = plt.subplots(2, 2, figsize=(10, 8))

for ax, (label, path) in zip(axes.flat, RUNS):
    d = drop_clipped_end_step(load(path))
    t_start, dtC, Tw_end = d[:, 1], d[:, 2], d[:, 6]
    t_end = t_start + dtC

    ax2 = ax.twinx()
    ax2.step(np.append(t_start, t_end[-1]), np.append(dtC, dtC[-1]),
             where='post', label=r'$\Delta t_c$')

    ax.plot(t_ref, T_ref, '--', label='reference ($\\Delta t_c$ = 0.5 s)')
    ax.plot(t_end, Tw_end, 'o', label=f'adaptive {label}')

    ax.set_xlabel('time (s)')
    ax.set_ylabel(r'$T_{st}$ (K)')
    ax2.set_ylabel(r'$\Delta t_c$ (s)')
    ax.set_title(f'{len(d)} coupling steps, {label}')

    lines, labels = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    loc = 'lower right' if label == 'TOL = 5.0' else 'best'
    ax.legend(lines + lines2, labels + labels2, loc=loc)

fig.tight_layout()
out_png = HERE / 'fig16_adaptive_dtC.png'
out_svg = HERE / 'fig16_adaptive_dtC.svg'
fig.savefig(out_png, dpi=200)
fig.savefig(out_svg)
print('wrote', out_png)
print('wrote', out_svg)
