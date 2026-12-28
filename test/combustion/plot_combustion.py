#!/usr/bin/env python3
"""Combustion wave over the 13-ball packing: front coordinate and coupling step.

Top panel: front centroid (CH4 progress variable c in [0.4, 0.6]) for the
monolithic LTS reference (dt = 1e-3 s, and dt = 1e-4 s as far as it ran, to
99 s) and three LC-CHT runs:
  single-pass, dtMax = 1 s
  two-pass,   dtMax = 1 s (same TOL = 0.02, drop 0.05 s)
  single-pass, dtMax = 0.05 s
Bottom panel: the adaptive coupling step dtC of the three LC-CHT runs.
The last row of each LC-CHT history is a step clipped to endTime (not a
PID-proposed step), so it is omitted from the dtC staircase.

Data (in data/):
  lts_1e3_front.dat, lts_1e4_front.dat            time, y_cent
  lccht_*_front.dat                               time, y_cent
  lccht_*_history.dat                             couplingHistory.dat
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'

plt.rcParams['axes.prop_cycle'] = plt.cycler(color=plt.cm.Dark2.colors)
COLORS = plt.cm.Dark2.colors

LTS = [
    ('LTS $10^{-3}$ s', 'lts_1e3_front.dat', '--'),
    ('LTS $10^{-4}$ s (to 99 s)', 'lts_1e4_front.dat', ':'),
]
# label, front file, history file, colour, endTime of the run [s]
RUNS = [
    ('LCCHT single-pass, dtMax=1', 'lccht_dtmax1_front.dat',
     'lccht_dtmax1_history.dat', COLORS[1], 600.0),
    ('LCCHT two-pass, dtMax=1', 'lccht_twopass_dtmax1_front.dat',
     'lccht_twopass_dtmax1_history.dat', COLORS[2], 200.0),
    ('LCCHT single-pass, dtMax=0.05', 'lccht_dtmax0.05_front.dat',
     'lccht_dtmax0.05_history.dat', COLORS[4], 200.0),
]


def load_front(name):
    a = np.loadtxt(DATA / name, comments='#')
    return a[:, 0], a[:, 1]


def load_dtc(name, end_time):
    a = np.loadtxt(DATA / name, comments='#', usecols=(1, 2))
    t, dt = a[:, 0], a[:, 1]
    clipped = np.abs(t + dt - end_time) < 1e-4
    return t[~clipped], dt[~clipped]


fig, (ax_y, ax_dt) = plt.subplots(
    2, 1, figsize=(8, 8), sharex=True,
    gridspec_kw={'height_ratios': [1.25, 0.85], 'hspace': 0.08},
)

for label, name, style in LTS:
    t, y = load_front(name)
    ax_y.plot(t, y, style, color=COLORS[0], label=label, linewidth=1.3)

for label, front_name, hist_name, color, end_time in RUNS:
    t, y = load_front(front_name)
    ax_y.plot(t, y, color=color, label=label, linewidth=1.1)

    td, dt = load_dtc(hist_name, end_time)
    ax_dt.step(np.append(td, td[-1] + dt[-1]), np.append(dt, dt[-1]),
               where='post', color=color, linewidth=1.1)

ax_y.set_ylabel('front coordinate $y$ (mm)')
ax_y.set_title(r'front centroid ($c\in[0.4,0.6]$)')
ax_y.set_ylim(35, 54)
ax_y.legend(loc='lower left', fontsize=9)

ax_dt.set_ylabel(r'$\Delta t_c$ (s)')
ax_dt.set_xlabel('time (s)')
ax_dt.set_title(r'coupling step $\Delta t_c$')
ax_dt.set_xlim(0, 200)
ax_dt.set_ylim(0, 1.05)

fig.tight_layout()
out_png = HERE / 'front_dtc.png'
out_svg = HERE / 'front_dtc.svg'
fig.savefig(out_png, dpi=200)
fig.savefig(out_svg)
print('wrote', out_png)
print('wrote', out_svg)
