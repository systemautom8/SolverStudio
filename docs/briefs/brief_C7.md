You are working on SolverStudio (C:\Users\MMATT\Documents\SolverStudio), a PySide6 SOLIDWORKS-Simulation-style
multi-solver CAE app (Windows 11, Python venv at .venv). Your task is close-out item **C7 "Full-wave electromagnetics
on any CAD shape"** (docs/plan_closeout_2026-12-10.md, section C). The owner's words: "Implement ... Full-wave
electromagnetics on any CAD shape".

## What exists
* "RF cavity resonances" study (catalog key em_cavity): FEniCSx N1curl degree 2 + scikit-fem lower-order edge
  elements, eigenfrequencies of a closed metal cavity (E1 WR-90 cavity within 0.016 % / 1.09 %) - on simple shapes.
* Antennas (wire MoM: NEC-2 + own Galerkin MoM; Meep / openEMS for some cases), "rf_wall" (plane wave through walls,
  Meep 1-D + openEMS TEM cell) in `modules/systems/domains.py` and `modules/antenna/`.
* The mesher (`solverstudio/core/mesher.py`, Gmsh OpenCASCADE) meshes STEP / IGES / BREP / STL into tetrahedra with
  face and body tags; Elmer (native Windows) is installed; FEniCSx runs in WSL (another agent is making the app
  WSL-free - keep your solver adapters behind the same `run_*` pattern so they can be switched).

## Goal
A frequency-domain full-wave study on meshed CAD (any STEP shape), with:
* bodies: perfect conductor (or lossy metal by surface impedance), dielectrics (eps_r, loss tangent), the air box
  around them made automatically (size from the wavelength) with an absorbing boundary (first-order ABC or a PML);
* excitations: waveguide / coaxial ports on a selected face (port modes), a lumped port between two faces, or an
  incident plane wave (scattering);
* outputs: S-parameters over a frequency sweep, resonances of a closed or open structure (eigen, with Q), the fields
  on the model and on a cut plane, far-field pattern / gain for antennas, radar cross-section for scattering;
* two independent solvers: e.g. Elmer's vector Helmholtz (VectorHelmholtz module, Nedelec elements; check what this
  Elmer build ships) and FEniCSx N1curl (or scikit-fem edge elements); openEMS FDTD from the CAD's STL is a welcome
  third. The verdict compares them on every output; mesh: elements per wavelength set automatically (state the rule).

## Benchmarks (exact / published)
* closed cavities of CAD shapes with exact modes: rectangular (TE101 etc.), circular cylinder (TM010 with the Bessel
  zero), a sphere (exact spherical cavity modes);
* Mie scattering from a PEC sphere and a dielectric sphere: RCS against the exact Mie series (write it, check it
  against published values);
* a waveguide discontinuity with published S-parameters (e.g. an inductive iris in WR-90, or a step) - quote the
  source's numbers; a patch antenna with published / measured resonance (quote).
Add `tests/bench_fullwave.py` and a GUI smoke test to `tests/run_all.py`.
