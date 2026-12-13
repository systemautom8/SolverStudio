You are working on SolverStudio (C:\Users\MMATT\Documents\SolverStudio), a PySide6 SOLIDWORKS-Simulation-style
multi-solver CAE app (Windows 11, Python venv at .venv). Your task is close-out item **C9 "Acoustics coupled to
structure"** (docs/plan_closeout_2026-12-10.md, section C). The owner's words: "Implement ... Acoustics coupled to
structure".

## What exists
"Acoustic modes" (scikit-fem, FEniCSx: rigid room within 0.037 %, tubes exact) and "Acoustic response (driven
sweep)" (rigid / anechoic / open-end ducts exact), structural Frequency and Harmonic studies (scikit-fem, CalculiX,
FEniCSx; B12 harmonic response with modal damping). Find the code (`modules/...acoustic...`, `gui/...`).

## Goal
Sound coupled two-way to a vibrating structure in one study:
* interior: a cavity (air or water) bounded partly by flexible structure (plates / shells / solids from CAD) -
  coupled modes and the driven response (a force or a pressure source), the structure moving the fluid and the fluid
  pressure loading the structure (u-p formulation with the interface coupling matrix, or modal coupling - state it);
* exterior: a structure radiating into open air / water (absorbing boundary or PML, or a boundary-element method if
  one is available) - radiated power, sound pressure level at points, directivity;
* outputs: coupled natural frequencies, frequency response (structure displacement, sound pressure, SPL), radiated
  power; GUI consistent with the existing acoustic and harmonic studies (fluid domain picked or made automatically).
* Two independent solvers (e.g. scikit-fem monolithic u-p + FEniCSx monolithic u-p, or Elmer's coupled Helmholtz /
  elasticity if this Elmer build supports it); the verdict compares them on every output.

## Benchmarks (exact / published)
* piston (rigid mass on a spring) closing an air column: the coupled resonance equation (exact, derive and cite);
* baffled circular piston: radiation impedance (Rayleigh: R1(2ka), X1(2ka) Bessel / Struve forms, exact) and the
  on-axis pressure (exact);
* pulsating sphere: radiated pressure and power (exact);
* a published cavity-backed plate or fluid-loaded plate case with numbers (e.g. a rectangular cavity with one
  flexible wall - Pretlove, Dowell, or a vendor verification manual with reference values quoted).
Add `tests/bench_vibroacoustics.py` and a GUI smoke test to `tests/run_all.py`.
