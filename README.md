# LC-CHT — time-adaptive, loosely coupled conjugate heat transfer

A partitioned conjugate-heat-transfer driver for [OpenFOAM.org v14](https://openfoam.org)
that couples a **quasi-steady fluid** with a **transient solid** and chooses its
own coupling time step $\Delta t_c$. Built for problems where the two zones
evolve on widely separated time scales — high-velocity aero-heating and combustion
waves over a heat-recirculating porous packing.

The two regions are solved in memory by one executable (`foamMultiRunLCCHT`) —
no `reconstructPar` or file exchange between coupling steps.

## Two controllers

| | Zhang PID (interface temperature $r_n$) | qPID (interface flux rate $r_q$) |
|---|---|---|
| sensor | relative interface-temperature change, `rNorm linf`/`l2` | relative interface-flux change between steps, `qNorm linf`/`l2` |
| update | $\Delta t_c \leftarrow \Delta t_c\cdot\left(\tfrac{r_{n-1}}{r_n}\right)^{K_p}\left(\tfrac{\mathrm{TOL}}{r_n}\right)^{K_i}\left(\tfrac{r_{n-1}^2}{r_n r_{n-2}}\right)^{K_d}$ | same multiplicative PID with $r_q$, target `qTol`, plus deadband/slew/quant limits |
| optimal settings | `TOL 0.02, Kp 0.075, Ki 0.175, Kd 0.01, dtMax 1, rNorm linf` + `eventDetector yes` | `qPid yes, qKp 0, qKi 0.5, qKd 0, qTol 0.05, qNorm l2, qPidDtMin 0.01, qPidDeadband 0.3, qPidSlew 1.5, qPidQuant 0.05` |

Accuracy levers that ship with the PID path: the optional **event detector**
(flashback / flux jump → step reset) and **two-pass coupling** (split scheme).

## Validation

1. **High-velocity blunt body** (Zhang 2014 cylinder, Ma 6.47): stagnation wall
   temperature $T_{st}=1221.6$ K against the paper's 1221 K (**0.05 %**).
2. **Single 10 mm cylinder** (2-D, low-speed hot cross-flow): area-average
   interface temperature and coupling step vs a monolithic `coupledTemperature`
   reference.
3. **Combustion wave in a ball packing** (CH₄/air, fvDOM radiation): flame-front
   coordinate vs a monolithic LTS reference. 600 s head-to-head:

   | scheme | steps | wall time | front RMS |
   |---|---|---|---|
   | Zhang PID + event detector | 775 | 5.1 h | 2.46 mm |
   | qPID (champion) | 627 | 3.9 h | 2.69 mm |

Figures and raw data are in [`test/`](test/README.md).

## Test results

**High-velocity blunt body** (Zhang 2014, Ma 6.47) — stagnation wall temperature
$T_{st}(t)$ and the adaptive coupling step $\Delta t_c(t)$ for several `TOL`:

![High-velocity: wall temperature and adaptive coupling step](test/high_velocity/fig16_adaptive_dtC.png)

**Single 10 mm cylinder** (2-D, low-speed hot cross-flow) — area-average interface
temperature and adaptive coupling step for `TOL = 0.05/0.5/1`, plus stagnation
heat flux, against a monolithic `coupledTemperature` reference:

![Cylinder: interface temperature and coupling step](test/cylinder/cyl10mm_lccht.png)

**Combustion wave over the ball packing** (CH₄/air, fvDOM radiation) — flame-front
coordinate and adaptive coupling step against the monolithic LTS reference:

![Combustion: front coordinate and coupling step](test/combustion/front_dtc.png)

## Repository layout

```
src/foamMultiRunLCCHT/   the solver (coupling logic + thin driver + Make/)
test/
├── cases/               canonical cases: high_velocity_zhang2014, cylinder_10mm_lccht,
│                        combustion_lccht (PID), combustion_lccht_qpid (qPID)
├── high_velocity/ cylinder/ combustion/   figures + data + plot scripts
├── summary_poster.png   one-page summary (PDF in vector/)
└── README.md
```

See [`src/foamMultiRunLCCHT/README.md`](src/foamMultiRunLCCHT/README.md) for the
full configuration reference and [`test/README.md`](test/README.md) for the test
cases and figures.

## Build

```bash
cd src/foamMultiRunLCCHT
wmake -j8
# executable: $(FOAM_USER_APPBIN)/foamMultiRunLCCHT
```

## Run

```bash
# high-velocity blunt-body validation
foamMultiRunLCCHT -case test/cases/high_velocity_zhang2014

# single 10 mm cylinder (2-D, parallel)
foamMultiRunLCCHT -parallel -case test/cases/cylinder_10mm_lccht

# combustion wave, Zhang PID (two-pass split)
foamMultiRunLCCHT -parallel -case test/cases/combustion_lccht

# combustion wave, gas-side qPID
foamMultiRunLCCHT -parallel -case test/cases/combustion_lccht_qpid
```

The combustion cases need two **external libraries** (not shipped here):

- [`TwoSCH4BferOrg`](https://github.com/Foredvel/TwoSCH4BferOrg) — reduced CH₄/air
  combustion-chemistry library;
- [`specularRadiation`](https://github.com/yakovlev-i-a/specularRadiationOrg) — a
  symmetric/specular mixed BC for the fvDOM radiation model.

Build them separately and load them from the case with `libs (...)`.

## License

[GNU General Public License v3.0](LICENSE) (OpenFOAM links GPL, so this driver is
GPL-3.0 too). Copyright and license headers are in every source file.

## Reference

The temperature PID controller and the high-velocity test case are analogous to:

> Zhang S., Chen F., Liu H. *J. Thermophysics and Heat Transfer*,
> 28(4):635–646, 2014.
> [doi:10.2514/1.T4278](https://doi.org/10.2514/1.T4278)
