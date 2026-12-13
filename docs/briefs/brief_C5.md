You are working on SolverStudio (C:\Users\MMATT\Documents\SolverStudio), a PySide6 SOLIDWORKS-Simulation-style
multi-solver CAE app (Windows 11, Python venv at .venv). Your task is close-out item **C5 "Manufacturing simulation"**
(docs/plan_closeout_2026-12-10.md, section C). The owner's words: "Implement ... Manufacturing simulation".

## What exists
Transient thermal with latent heat (README "Accurate actual views": melting data, liquid fraction from the solvers),
nonlinear static (plasticity + large deflection on CalculiX), thermal -> stress coupling, impact / drop on
OpenRadioss, Flow (OpenFOAM, SU2). Find the code before designing.

## Goal: a "Manufacturing" study family, one process per sub-type, each on two independent solvers
1. Casting solidification: pour temperature, mould (sand / steel) as a body with its properties, interface heat
   transfer coefficient; outputs: solidification time map, last-to-freeze region (shrinkage risk), cooling curves.
   Exact: Neumann's solution of the one-phase / two-phase Stefan problem (front position s = 2 lambda sqrt(alpha t))
   and Chvorinov's rule as a sanity check. Published: a casting benchmark with numbers (e.g. a sand-mould plate from a
   paper) if public.
2. Welding: a moving heat source (Goldak double ellipsoid or Gaussian) along a path on the CAD; transient thermal then
   thermo-elastic-plastic residual stress and distortion. Exact: Rosenthal's moving point source (thick plate) and
   line source (thin plate) temperature fields. Published: a bead-on-plate benchmark with measured distortion /
   residual stress (e.g. the NeT TG1 single bead on a 316L plate, if its numbers are public) - quote them.
3. Additive manufacturing (powder bed / DED, part-scale): layer-by-layer element activation with a layer heat input,
   residual stress and distortion, the part cut from the build plate. Published: NIST AM-Bench 2018 bridge
   (cantilever) distortion if its numbers are public; an exact check of the activation machinery (one layer = known
   transient).
4. Sheet forming springback: bending of a sheet over a die (elastic-plastic, large rotation), springback after
   unloading. Exact: pure bending of an elastic - perfectly plastic (and linear-hardening) strip, moment-curvature and
   springback ratio (closed form). Published: NUMISHEET'93 U-channel draw-bend (springback angles) if public.
Two independent solvers per process (CalculiX, Elmer, FEniCSx, scikit-fem, OpenRadioss for forming - say which pairs
are independent). Ship the processes in this order and report the state of each; one sub-type fully done beats four
half done. Add `tests/bench_manufacturing.py` and a GUI smoke test to `tests/run_all.py`.
