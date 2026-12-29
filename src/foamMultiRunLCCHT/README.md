# LC-CHT — time-adaptive, loosely coupled conjugate heat transfer

A partitioned conjugate-heat-transfer driver for OpenFOAM that couples a
**quasi-steady fluid** with a **transient solid** and chooses its own coupling
time step $\Delta t_c$ from a PID controller on the interface-temperature change.
Built for problems where the two zones evolve on widely separated time scales —
high-velocity aero-heating and combustion waves over a heat-recirculating porous
packing.

## How it works

One coupling step is:

1. **Solid → fluid**: the interface temperature $T_w$ is mapped from the solid
   patch onto the fluid wall as a Dirichlet condition.
2. **Fluid**: the gas is advanced (pseudo-time) until the area-weighted interface
   flux stops changing (`heatFluxTol` on `heatFluxNorm`) for the current $T_w$.
3. **Fluid → solid**: the converged wall flux $q_w$ (including radiation `qr`, if
   present) is mapped onto the solid patch as a Neumann condition.
4. **Solid**: the solid is advanced over the coupling interval $\Delta t_c$ in
   sub-steps.
5. **Adaptation**: the relative change of the interface temperature, $r_n$, is
   measured and the PID controller updates $\Delta t_c$:
   $$\mathrm{factor}=\left(\frac{r_{n-1}}{r_n}\right)^{K_p}
   \left(\frac{\mathrm{TOL}}{r_n}\right)^{K_i}
   \left(\frac{r_{n-1}^2}{r_n r_{n-2}}\right)^{K_d},\qquad
   \Delta t_c\leftarrow\mathrm{clip}(\Delta t_c\cdot\mathrm{factor},\Delta t_{\min},\Delta t_{\max}).$$
   The sensor is either the local smoothed maximum of per-face relative change
   (`rNorm linf`, default) or the area-weighted L2 norm (`rNorm l2`).
6. **Event detector** (optional): a resolved flashback/flux jump resets
   $\Delta t_c$ to `qJumpDt`, then the normal PID takes over again.

The two regions are solved in memory by one executable (`foamMultiRunLCCHT`) —
no `reconstructPar` or file exchange between coupling steps. Interface values are
transferred with inverse-distance interpolation (`mapK`).

**Optional two-pass coupling** (`twoPass yes`, fixed `split` scheme): the fluid is
solved once at $T_w^n$, the solid is advanced by $\Delta t_c/2$, the fluid is
solved again at the new wall temperature $T_w^{n+1/2}$, and the second half of the
solid interval uses the refreshed flux. This is the main accuracy lever after
`TOL`/`dtMax`.

## What is validated

1. **High-velocity blunt body** (Zhang 2014 cylinder, Ma 6.47): stagnation wall
   temperature $T_{st}=1221.6$ K against the paper's 1221 K (**0.05 %**), serial
   and 32-rank results identical.
2. **Combustion wave in a ball packing**: CH₄/air with a reduced mechanism and
   fvDOM thermal radiation (specular walls), compared against a **monolithic LTS
   reference** ($\Delta t=10^{-3}$ s). Front centroid error $c\in[0.4,0.6]$ vs the
   reference:

   | scheme | RMS, mm | wall time |
   |---|---|---|
   | single pass, $\Delta t_c^{\max}=1$ s | 1.20 | 5.1 h / 600 s |
   | two-pass split, $\Delta t_c^{\max}=1$ s | 0.73 | 2.95 h / 200 s |
   | two-pass split, $\mathrm{TOL}=0.0125$ | 0.69 | 2.53 h / 200 s |
   | two-pass split, $\mathrm{TOL}=0.005$ | 0.32 | 5.96 h / 200 s |
   | single pass, $\Delta t_c^{\max}=0.05$ s | 0.15 | 21.5 h / 200 s |

   The LTS reference itself was cross-checked at $\Delta t=10^{-4}$ s
   (RMS 0.16 mm up to 99 s).

## Results

Representative figures (all files, including vector SVG versions, are in
[`test/`](../test/README.md)):

**High-velocity blunt body** — adaptive coupling step and wall temperature for
several `TOL`:

![High-velocity adaptive coupling step](../test/high_velocity/fig16_adaptive_dtC.png)

**Single 10 mm cylinder (2-D)** — wall temperature and adaptive coupling step
for `TOL = 0.05`, `0.5` and `1`, and the stagnation-point heat flux, against
the monolithic `coupledTemperature` reference:

![Cylinder LC-CHT](../test/cylinder/cyl10mm_lccht.png)

**Combustion wave** — front coordinate vs monolithic LTS reference and the
adaptive coupling step:

![Combustion front and dtC](../test/combustion/front_dtc.png)

The full summary poster: [`test/summary_poster.png`](../test/summary_poster.png).

## Repository layout

This solver lives in `src/foamMultiRunLCCHT/` of the repository; the test cases
and result figures are in the top-level [`test/`](../test/README.md) directory.
See the repository root `README.md` for the full layout, build and license.

```
src/foamMultiRunLCCHT/   driver sources (this directory)
├── lcchtCoupling.H/.C    coupling logic (partitioned steps, PID, mapping, events)
├── foamMultiRunLCCHT.C   thin driver: region solvers + coupling loop
├── regionSolvers/        unmodified copies from OpenFOAM foamMultiRun
├── setDeltaT.H/.C        unmodified copies from OpenFOAM foamMultiRun
├── Make/                 wmake build rules
└── README.md
```

`test/` (repository root) contains the canonical cases, the result figures (see
[`../test/README.md`](../test/README.md)) and the canonical test cases; the full
experiment sweep is not shipped and can be reproduced from the parameters in the
table above.

## Requirements

- **OpenFOAM.org v14** (built against the `foamMultiRun` /
  `multicomponentFluid` / `solid` modules of that release).
- Two **external libraries** are referenced but **not shipped** here:
  - [`TwoSCH4BferOrg`](https://github.com/Foredvel/TwoSCH4BferOrg) — the reduced
    CH₄/air combustion-chemistry library used by the combustion test cases;
  - [`specularRadiation`](https://github.com/yakovlev-i-a/specularRadiationOrg) — a
    symmetric/specular mixed boundary condition for the fvDOM radiation model
    (the author's own library).
  Build them separately and load them from the case with `libs (...)`.

## Build

```bash
cd foamMultiRunLCCHT
wmake -j8
# executable: $(FOAM_USER_APPBIN)/foamMultiRunLCCHT
```

If `$(FOAM_USER_APPBIN)` is read-only, point `FOAM_USER_APPBIN` at a writable
directory for the build and launch the binary from there.

## Quick start

```bash
# high-velocity blunt-body validation
foamMultiRunLCCHT -case ../test/cases/high_velocity_zhang2014

# single 10 mm cylinder (2-D, parallel)
foamMultiRunLCCHT -parallel -case ../test/cases/cylinder_10mm_lccht

# combustion wave in a ball packing (needs the two external libs on libs path)
foamMultiRunLCCHT -parallel -case ../test/cases/combustion_lccht
```

Each case is a standard OpenFOAM multi-region case: run `blockMesh`, `snappyHexMesh`
or `decomposePar` as usual, then launch the driver. The coupling is configured
entirely in `system/controlDict`.

## Configuration

The public interface is a handful of keys in `system/controlDict`. Region
classification and gas-loop parameters live in `regionTime`:

```c
regionTime
{
    fluid
    {
        mode          quasiSteady;   // gas: quasi-steady per coupling step
        deltaT        1e-6;          // gas pseudo-step upper bound
        maxIter       1000;          // inner-iteration cap
        heatFluxTol   0.05;          // relative flux-change criterion
        heatFluxNorm  l2;            // l2 | linf
        averageWindow 50;            // iterations per flux-averaging window
        patch         fluid_to_solid;
        field         T;
        coupledRegion solid;
        coupledPatch  solid_to_fluid;
    }
    solid
    {
        mode          transient;     // solid: advanced in real time
        deltaT        0.004;         // max solid sub-step
        interval      0.05;          // initial coupling interval
        kappa         10;            // W/m/K (fallback if no transport model)
        patch         solid_to_fluid;
        coupledPatch  solid_to_fluid;
    }
}

maxCo   0.6;      // fluid CFL cap in the quasi-steady loop

// coupling time step (PID, paper Eqs. 12-13)
adaptive yes;
TOL      0.02;
Kp 0.075;  Ki 0.5;  Kd 0.02;
dtMin 1e-5;  dtMax 2.0;
mMin 0.1;    mMax 4.0;
mapK 2;           // interface mapping: 1 = nearest face, 2 = IDW

// PID sensor
rNorm linf;       // l2 | linf (local smoothed max)
rSmoothK 7;
rTreg 1e-3;

// gas-side PID (qPid): drives the interface-flux rate r_q to qTol and is
// allowed to grow and shrink dtC; it replaces the solid-side PID when enabled
qPid     no;       // yes: use r_q instead of r_n as the PID sensor
qKp 0.2;  qKi 0.5;  qKd 0;   // gas-side gains (defaults: Kp/Ki/Kd)
qTol     0.1;      // target of r_q
qNorm    linf;     // r_q norm: linf (smoothed local max) | l2 (area-weighted)
qPidDtMin 0.01;    // floor of the gas-PID step
qPidDeadband 0.0;  // half-width: keep factor=1 while |r_q/qTol-1| <= deadband
qPidSlew   1e9;    // max factor change per step (factor limited to [1/slew, slew])
qPidQuant  0.0;    // quantize dtC to multiples of this value (0 = off)
                  // dtC(base) is the step just used in this coupling step,
                  // i.e. the advance that produced r_q at its start

// event detector (flashback / flux jump)
eventDetector yes;
qJumpTol     1;
qJumpTreg    0.1;
qJumpDt      0.25;   // step right after an event
qJumpSmoothK 7;
qJumpIterTol 2.5;    // inner-loop iter-spike threshold (1e9 = off)
qJumpHold    1;

// optional two-pass coupling (re-solve gas at mid-step wall temperature)
twoPass yes;         // scheme is fixed to "split"
```

### Recommended recipes

| goal | key settings |
|---|---|
| fast / robust default | `twoPass no`, `TOL 0.02`, `dtMax 1–2`, `rNorm linf` |
| accurate | `twoPass yes`, `TOL 0.0125` (or `0.005`), `dtMax 5`, `dtMin 0.25` |
| flashback tracking | `eventDetector yes`, `qJumpDt 0.25`, `qJumpIterTol 2.5`, `qJumpHold 1` |
| gas-side PID (qPid) | `qPid yes`, `qTol 0.05`, `qNorm l2`, `qKp 0`, `qKi 0.5`, `qKd 0`, `qPidDtMin 0.01`, `qPidDeadband 0.3`, `qPidSlew 1.5`, `qPidQuant 0.05` |

### Not part of this release

These branches were implemented and evaluated, then dropped because they did not
beat the baseline:

- `qSensor` (one-sided gas-side flux limiter): superseded by `qPid`;
- `qBand` (active-band L2 norm of `r_q`): no gain over the full-interface `l2`;
- `qPidModel secant` (two-point log-log feedforward extrapolation of r_q(dtC)),
  `qSignal robin` (near-cell flux reconstruction), and the `qPidFill`/`qPidSmooth`
  startup/EMA variants: tested, no long-run accuracy or step-count advantage over
  the smoothed qPid configuration above; removed from the solver;
- `robin` (exact-wall-flux Robin BC) and `secantRobin` (measured
  $\partial q/\partial T_w$): worse than the Neumann/Dirichlet baseline;
- `tightCoupling` (interface fixed-point iteration): removes only part of the
  error at a 2–3× cost;
- `twoPassScheme midpoint | heun` (order-2 correctors): no gain over `split`;
- flux-relocation / heat-release event criteria: never fired in the test cases;
- `conservativeCorrection` (Radenac energy-deficit correction): useful for Robin,
  only a few percent on the Neumann baseline, and pulls in the solid-solver
  dependency.

## Known limitations

The fluid is assumed **quasi-steady within each coupling step**. While the flame
sits on a sphere and heats it, the front is effectively frozen, so a residual
front-position bias grows with $\Delta t_c$. Shrinking `TOL`/`dtMax` reduces it,
but only a transient or hybrid fluid treatment can remove it — that is planned
for a later version.

## License

GNU General Public License v3.0 (GPL-3.0) — see [../../LICENSE](../../LICENSE)
and the header of each source file.

## Reference

The temperature PID controller and the test case are analogous to:

> Zhang S., Chen F., Liu H. *J. Thermophysics and Heat Transfer*,
> 28(4):635–646, 2014.
> [doi:10.2514/1.T4278](https://doi.org/10.2514/1.T4278)
