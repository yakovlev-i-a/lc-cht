#!/usr/bin/env python3
"""LC-CHT 10 mm ZrO2 cylinder in 2250 K air, U = 10 m/s.

Four panels: wall temperature and adaptive coupling step for TOL = 0.05, 0.5
and 1.0 against the monolithic `foamMultiRun` + `coupledTemperature`
reference (cyl10mm_euler_ref, Euler ddt, dt = 5e-5 s), and the stagnation-point
heat flux.  Legend labels carry the wall-clock time of each run on 32 cores.

Data (all in data/):
  lccht_tol0.05_history.dat   couplingHistory.dat of cyl10mm_lccht_tol005
  lccht_tol0.5_history.dat    couplingHistory.dat of cyl10mm_lccht
  lccht_tol1_history.dat      couplingHistory.dat of cyl10mm_lccht_tol1_dtmax10
  lccht_tol*_cylinderT.dat    fluid/cylinderT surfaceFieldValue (areaAverage T)
  ref_cylinderT.dat           same for the monolithic reference
  ref_wallHeatFlux.dat        fluid/wallHeatFlux1 of the monolithic reference

History columns: step, t_start, dtC, r_n, T_wall_start, q_stag, T_wall_end.
The function object writes the fluid-side wall temperature (the Dirichlet
value used during the coupling step) at the end of the step, so row i+1 is the
wall temperature at t_start of step i; it is plotted at t_start_i.  The last
step of each run is clipped to endTime = 10 s (dtC = endTime - t_start), so
its dtC is omitted from the staircase, while its start-of-step T and q are
kept.  The reference wall heat flux at t = 0 is the initial-condition spike
and is omitted.
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'
ENDTIME = 10.0

plt.rcParams['axes.prop_cycle'] = plt.cycler(color=plt.cm.Dark2.colors)
COLORS = plt.cm.Dark2.colors

# all LC-CHT variants share one colour; the TOL is in the panel title and
# marker, never in the colour
REF_WALL_S = 6261.0
RUNS = [
    # label, history, cylinderT, marker, wall clock [s], 32 cores
    ('TOL = 0.05', 'lccht_tol0.05_history.dat',
     'lccht_tol0.05_cylinderT.dat', '^', 1082.0),
    ('TOL = 0.5', 'lccht_tol0.5_history.dat',
     'lccht_tol0.5_cylinderT.dat', 'o', 491.0),
    ('TOL = 1', 'lccht_tol1_history.dat',
     'lccht_tol1_cylinderT.dat', 's', 407.0),
]


def load_run(hist_name, cylT_name):
    h = np.loadtxt(DATA / hist_name, comments='#')
    a = np.loadtxt(DATA / cylT_name, comments='#')
    t_start = h[:, 1]
    q = h[:, 5]/1e3  # W/m^2 -> kW/m^2
    T = a[1:1 + h.shape[0], 1]
    complete = np.abs(t_start + h[:, 2] - ENDTIME) > 1e-6
    return h, t_start, T, q, h[complete]


def load_wall_flux(path):
    t, q = [], []
    for line in open(path, encoding='utf-8'):
        s = line.strip()
        if not s or s.startswith('#'):
            continue
        p = s.split()
        t.append(float(p[0]))
        q.append(-float(p[2])/1e3)  # |min| in kW/m^2
    t = np.asarray(t)
    q = np.asarray(q)
    return t[t > 0], q[t > 0]  # drop the t = 0 initial-condition spike


DATA_RUNS = []
for label, hist_name, cylT_name, marker, wall_s in RUNS:
    if wall_s <= 0:
        continue
    h, t_start, T, q, hc = load_run(hist_name, cylT_name)
    DATA_RUNS.append(dict(label=label, marker=marker, wall_s=wall_s,
                          h=h, t_start=t_start, T=T, q=q, hc=hc))

ref_T = np.loadtxt(DATA / 'ref_cylinderT.dat', comments='#')
ref_t, ref_Tval = ref_T[:, 0], ref_T[:, 1]
ref_qt, ref_q = load_wall_flux(DATA / 'ref_wallHeatFlux.dat')

fig = plt.figure(figsize=(10, 8))
gs = fig.add_gridspec(2, 2, left=0.075, right=0.925, top=0.94,
                      bottom=0.09, hspace=0.32, wspace=0.42)
panels = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]),
          fig.add_subplot(gs[1, 0])]
ax_q = fig.add_subplot(gs[1, 1])

for ax, run in zip(panels, DATA_RUNS):
    h, t_start, T, hc = run['h'], run['t_start'], run['T'], run['hc']
    label, marker = run['label'], run['marker']

    ax2 = ax.twinx()
    t0c, dtc = hc[:, 1], hc[:, 2]
    ax2.step(np.append(t0c, t0c[-1] + dtc[-1]), np.append(dtc, dtc[-1]),
             where='post', label=r'$\Delta t_c$')

    ax.plot(ref_t, ref_Tval, '--', color=COLORS[0],
            label=f'monolithic reference (wall {REF_WALL_S:.0f} s)')
    ax.plot(t_start, T, marker, color=COLORS[1],
            label=f'{label} (wall {run["wall_s"]:.0f} s)')

    ax.set_xlabel('time (s)')
    ax.set_ylabel(r'area-average $T_w$ (K)')
    ax2.set_ylabel(r'$\Delta t_c$ (s)')
    ax.set_title(f'{len(h)} coupling steps, {label}')

    lines, labels = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines + lines2, labels + labels2, fontsize=8, loc='lower right')

ax_q.plot(ref_qt, ref_q, '--', color=COLORS[0],
          label=f'monolithic reference (wall {REF_WALL_S:.0f} s)')
for run in DATA_RUNS:
    ax_q.plot(run['t_start'], run['q'], run['marker'], color=COLORS[1],
              label=f'{run["label"]} (wall {run["wall_s"]:.0f} s)')

ax_q.set_xlabel('time (s)')
ax_q.set_ylabel(r'$q_{\mathrm{stag}}$ (kW/m$^2$)')
ax_q.set_title('stagnation heat flux')
ax_q.legend(fontsize=8, loc='lower left')

fig.text(0.5, 0.005, 'wall clock on 32 cores (SC-amd-2)',
         ha='center', va='bottom', fontsize=8, color='0.35')
out_png = HERE / 'cyl10mm_lccht.png'
out_svg = HERE / 'cyl10mm_lccht.svg'
fig.savefig(out_png, dpi=200)
fig.savefig(out_svg)
print('wrote', out_png)
print('wrote', out_svg)
