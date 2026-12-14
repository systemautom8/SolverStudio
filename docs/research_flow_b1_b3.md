# Research: flow items B1, B2, B3 (2026-12-14)

The reference values of B1 and B2 were researched on 2026-12-10 and are quoted, with URLs, in
`docs/research_closeout_flow_fracture_battery.md`:
* B1 - van Driest II with the Karman-Schoenherr law on Re_theta, adiabatic wall, recovery factor 0.89, section 1.5
  (NASA TMR 2DZPH page, https://tmbwg.github.io/turbmodels/ZPGflatplateSS_val.html, and its data file
  https://tmbwg.github.io/turbmodels/ZPGflatplateSS_validation/cf_vandriestII.dat). `flowstudio.plate2d.cf_vd2_theta`
  implements the quoted formulas; with the TMR's Sutherland factor F_Rtheta = 0.678768 it returns 1.954528e-3 at
  Re_theta = 10,000 and 2.349762e-3 at 4,000 - the file's lines ` 1.000000000E+04 1.954528037E-03` and
  ` 4.000000000E+03 2.349761780E-03` (checked 2026-12-14). The benchmark gas has a constant viscosity, so
  F_Rtheta = mu_inf / mu_w = 1 (the quoted definition "F_{Re\theta}=\frac{\mu_\infty}{\mu_w}").
  The TMR's verified SST codes (CFL3D SST-Vm) land 1.4-4.3 % below van Driest II at Mach 2 (section 1.5 table).
* B2 - the compressible similarity solution, section 2.2 (method A); `flowstudio.gas.flat_plate_laminar` is the
  constant-viscosity version of it (C = 1 / G), which gives 0.6641 at every Mach number (the Chapman-Rubesin limit
  quoted there: "with C = 1 it gives 0.66411 at every Mach number").

B3 has no published reference: it asks for agreement of the two solvers (plan: "OpenFOAM and SU2 within 5 % at mesh
level 3"). The tolerance is the application's cross-check tolerance (`solverstudio/modules/cfd/crosscheck.py`,
TOL = 0.05).

## OpenFOAM v2412: what the viscous-heating source adds (why rhoPimpleFoam was dropped for gas)

Source: OpenFOAM v2412 API listing of `viscousDissipation.C`, https://api.openfoam.com/2412/viscousDissipation_8C_source.html
(read 2026-12-14). Verbatim code lines:

> `const volScalarField D("D", devRhoReff() && tgradU.ref());`
>
> `eqn -= D;`

and, for a compressible turbulence model,

> `return tmp<volSymmTensorField>(turbPtr->devRhoReff());`

So the source is the dissipation tau : grad(U) only. ESI's rhoPimpleFoam solves the internal energy with the kinetic
energy terms (ddt(rho, K) + div(phi, K)) and the pressure work div(p U), i.e. a total-energy balance, whose viscous
term is div(tau . U) = tau : grad(U) + U . div(tau); without any source the friction work is lost (measured: adiabatic
Mach 2 plate wall 416 K against 480 K), with this source the U . div(tau) part is still missing and the layer
over-heats (measured: 630-659 K after 20 steps, then the run failed: "Negative initial temperature"). rhoCentralFoam
has the full term in its total-energy equation, so the viscous and turbulent gas runs stay on rhoCentralFoam.
(The measurements are the coarse structured grid of `tests/bench_gas_plate.py --coarse`, 2026-12-14; my reading of the
energy equation structure, not a quote.)

## Sources tried and dropped

* Shah's developing-laminar-flow correlation for the pipe example (would give an absolute reference for B3; my calc
  9.78 Pa): the public copies found were behind a browser check (pmc.ncbi.nlm.nih.gov), a login redirect
  (link.springer.com / idp.springer.com), images only (help.altair.com) or a navigation page only. Not used; B3 is
  judged on solver agreement as the plan says.
* develop.openfoam.com (raw source) did not answer within 30 s; the API listing above was used instead.
