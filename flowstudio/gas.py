"""Compressible flow of an ideal gas - sub- to supersonic, with shocks. Frictionless (Euler equations) unless the study
switches "Viscous gas" on (laminar Navier-Stokes).

Solver: OpenFOAM v2412 rhoCentralFoam (density-based, Kurganov-Tadmor central scheme, van Leer limiter), marched
in time until the goals stop changing. The independent second solver is SU2 (steady implicit, Roe upwind;
solverstudio.modules.cfd.su2). The results are pressures, shock positions, Mach numbers, mass flows and pressure (wave)
forces.

Pressures are absolute (Pa), temperatures in K.

Boundary conditions in gas mode
    inlet_velocity     supersonic inlet: speed (m/s) normal to the face, static pressure and temperature of the gas
                       state; everything is fixed, which is only correct when the inlet Mach number is above 1
    inlet_total        reservoir inlet: total pressure (the value), total temperature = gas temperature
    outlet_pressure    static pressure (absolute) where the gas leaves slower than sound; where it leaves faster nothing
                       is imposed, as in SU2 and in reality (a nozzle blowing into the open)
    outlet_supersonic  supersonic outlet: nothing is imposed
    walls              frictionless; viscous gas: no slip, adiabatic
    slip_wall          always frictionless (cut planes of a half or quarter model)
External flow: free stream (speed, static pressure and temperature) on the upstream face, non-reflecting pressure
on the other outer faces.

Exact relations used by the benchmarks and the GUI are at the end of the file.
"""
from __future__ import annotations

import json
import math
import os

import numpy as np

R_UNIVERSAL = 8314.462618            # J/(kmol K)
MAX_CO = 0.3
# Wall-resolved grids of viscous gas (study.wall_resolved, set by plate2d): at 0.3 such a grid never became steady in
# the layer, and refining it made the wall colder and the friction worse. Mach 2 laminar plate, first cell 4 -> 2 um,
# 40 -> 80 cells across, at 0.1 (2026-12-15): c_f +17 -> +4 % of the similarity solution, wall temperature -0.4 ->
# -0.03 % (at 0.3 on the finer grid: 36-45 K cold, c_f +40 % and more). NOT for the meshes of ordinary studies (first
# cell ~10 um and more): there both steps settle at the same friction (tests/verify_flow_plate.py continued to 22,000
# iterations, 2026-12-16: +5.2 % at 0.3, +5.0 % at 0.1), and 0.1 needs three times the iterations.
MAX_CO_WALL_RESOLVED = 0.1
MAX_CO_EXTERNAL = 0.15               # external flow: see the note at fluxScheme in write_esi_case
MIN_FLOW_THROUGHS = 3.0              # no "converged" stop before about this many flow-through times
START_VACUUM = 0.01                  # far-field pressure of a supersonic outlet / reservoir pressure
MIN_MACH_EXTERNAL = 1.1              # flow around a part: slower, a frictionless gas gives no drag worth having
# "Maximum iterations" a gas study gets at least (explicit marching: thousands of cheap steps; flow around a part runs at
# half the Courant number). SU2's own limit grows with it when the user raises it (su2.gas_iterations).
ITERATIONS = {"internal": 8000, "external": 16000}
OUTLET_BLEND = 0.02                  # static-pressure outlet: imposed below Mach 0.98, released at Mach 1 (see outlet_p)


def state(study) -> dict:
    g = study.gas
    rho = g.pressure / (g.R * g.temperature)
    return dict(gamma=g.gamma, R=g.R, T=g.temperature, p=g.pressure, rho=rho,
                a=math.sqrt(g.gamma * g.R * g.temperature), cp=g.gamma * g.R / (g.gamma - 1.0),
                W=R_UNIVERSAL / g.R)


# Turbulent gas (k-omega SST with the standard wall functions) is built but SWITCHED OFF: it failed its benchmark
# (tests/verify_flow_plate_turb.py, 2026-12-09): Mach 2 adiabatic plate, Re 2e6, wall shear 28 % below van Driest II
# and the near-wall total temperature 408 K against 518 K. The standard (incompressible) wall functions do not hold
# for a supersonic layer whose wall density is 1.7 x lower than the free stream; a wall-resolved layer (y+ ~ 1, prism
# layers) is needed. Until that passes, a study asking for it is refused (TURBULENT_GAS = True to develop it).
# Second attempt, same day (code kept, inactive while switched off): wall-resolved layers sized by layer_spec
# (first layer ~1.15 um, 21 layers) - rhoCentralFoam diverged on step 2 (explicit viscous terms, diffusion number ~8
# in the layer cells), so turbulent runs were moved to rhoPimpleFoam (_write_pimple_case); but snappyHexMesh added
# the layers on only 41 % of the plate and left 54 inverted cells (skewness ~1100) on the snapped thin slab, and the
# run blew up after 8 steps. Wall-resolved supersonic layers need a different meshing route (e.g. extruded layers
# on a clean surface mesh) - not done.
# 2026-12-14 (B1): the solver set-up is benchmarked on a structured wall-resolved grid shared with SU2
# (flowstudio/plate2d.py, tests/bench_gas_plate.py turbulent); rhoPimpleFoam was found to lack the viscous work
# (see write_esi_case), so turbulent runs are on rhoCentralFoam again. The option stays off until users' CAD walls can
# be meshed to y+ ~ 1 (snappyHexMesh's layers failed on the plate).
TURBULENT_GAS = False


def turbulent(study) -> bool:
    g = study.gas
    return bool(getattr(g, "viscous", False)) and getattr(g, "turbulence", "laminar") == "kOmegaSST"


# Wall-resolved turbulent layers: prism layers on every no-slip wall, the first one thin enough for y+ ~ 1.5 (its
# centre ~ 0.75), growing by EXPANSION up to about half the wall cell. Sized from the highest wall shear the flow can
# have: a turbulent flat plate 10 % of the part's length from its leading edge, compressible through Eckert's
# reference temperature (T* = Te (1 + 0.032 M^2 + 0.58 (Tw/Te - 1)), adiabatic wall Tw = Te (1 + 0.89 (g-1)/2 M^2)),
# c_f* = 0.0592 Re*_x^-0.2 (Schlichting). Constant viscosity, as the gas model has.
LAYER_YPLUS = 1.5
LAYER_EXPANSION = 1.2
LAYER_MAX = 30


def layer_spec(study, pl) -> dict | None:
    """Prism layers for a wall-resolved turbulent gas run: dict(n, first_m, total_m, yplus, tau_est) or None."""
    if not turbulent(study):
        return None
    s = state(study)
    U = float(pl.get("U") or 0.0) or s["a"]
    M = U / s["a"]
    g = s["gamma"]
    Te, p, R, mu = s["T"], s["p"], s["R"], float(study.gas.mu)
    Tw = Te * (1.0 + 0.89 * (g - 1.0) / 2.0 * M * M)
    Ts = Te * (1.0 + 0.032 * M * M + 0.58 * (Tw / Te - 1.0))
    rs, rw = p / (R * Ts), p / (R * Tw)
    lo, hi = pl["bbox"]
    x = 0.1 * float(np.max(np.asarray(hi) - np.asarray(lo))) * 1e-3
    re_x = max(rs * U * x / mu, 1e3)
    tau = 0.0592 * re_x ** -0.2 * 0.5 * rs * U * U
    u_tau = math.sqrt(tau / rw)
    first = LAYER_YPLUS * (mu / rw) / u_tau
    h_wall = float(pl["cell_mm"]) * 1e-3 * 0.5            # aim the last layer at half the wall cell
    n = 1 + int(math.ceil(math.log(max(h_wall / first, 1.0)) / math.log(LAYER_EXPANSION)))
    n = int(min(max(n, 3), LAYER_MAX))
    total = first * (LAYER_EXPANSION ** n - 1.0) / (LAYER_EXPANSION - 1.0)
    return dict(n=n, first_m=first, total_m=total, yplus=LAYER_YPLUS, tau_est=tau, mach=M, re_x=re_x)


def too_slow(study, speed) -> str:
    """Why flow around a part at this speed is refused ('' = it is fast enough). The window's panel and check() ask here."""
    a = state(study)["a"]
    if speed >= MIN_MACH_EXTERNAL * a:
        return ""
    return (f"Compressible gas flow around a part needs Mach {MIN_MACH_EXTERNAL:g} or more, {MIN_MACH_EXTERNAL * a:.0f} m/s here (Flow Around "
            "the Part > Speed): slower, a gas without friction gives a drag near zero. Below about Mach 0.3 switch Compressible "
            "gas off (Fluid); speeds between are not covered.")


def check(study, surf=None):
    """Raise ValueError with a message for the user when the gas set-up cannot be solved."""
    g = study.gas
    if not (1.0 < g.gamma < 2.0) or g.R <= 0 or g.temperature <= 0 or g.pressure <= 0:
        raise ValueError("Gas properties: the ratio of specific heats must be between 1 and 2, and the gas constant, "
                         "temperature (K) and pressure (Pa absolute) must be positive.")
    a = state(study)["a"]
    if getattr(g, "viscous", False) and (g.mu <= 0 or g.Pr <= 0):
        raise ValueError("Viscous gas: the viscosity (Pa s) and the Prandtl number must be positive.")
    if turbulent(study) and not TURBULENT_GAS:
        raise ValueError("Turbulent gas flow is not available yet: with the standard wall functions it failed its "
                         "Mach 2 flat-plate benchmark (wall friction 28 % low), so it is switched off. Use laminar "
                         "viscous gas, or the inviscid gas solver.")
    if turbulent(study) and not (0.0 < float(getattr(g, "turb_intensity", 0.01)) <= 0.2):
        raise ValueError("Turbulent gas flow: the free-stream turbulence intensity must be between 0 and 20 %.")
    if study.type == "external":
        # (until 2026-12-25 only the window asked for this Mach number: a study run from a script got a subsonic flow without
        # friction, whose drag is an error of the mesh)
        slow = too_slow(study, study.external.speed)
        if slow:
            raise ValueError(slow)
        return
    kinds = [b.kind for b in study.boundaries]
    for b in study.boundaries:
        if b.kind in ("inlet_volume_flow", "inlet_mass_flow", "outlet_volume_flow"):
            raise ValueError("Compressible gas flow: use a total-pressure inlet (subsonic inflow) or an inlet "
                             "velocity above Mach 1 (supersonic inflow); flow-rate conditions are not available.")
        if b.kind == "inlet_velocity" and b.value <= a:
            raise ValueError(f"Compressible gas flow: an inlet velocity fixes the whole inlet state, which is only "
                             f"correct for supersonic inflow (above {a:.0f} m/s here; given {b.value:.4g} m/s). "
                             f"For subsonic inflow use a total-pressure inlet.")
        if b.kind in ("inlet_total", "outlet_pressure") and b.value <= 0:
            raise ValueError("Compressible gas flow: pressures are absolute and must be positive "
                             "(ambient is 101325 Pa, not 0).")
    if not any(k in ("inlet_velocity", "inlet_total") for k in kinds):
        raise ValueError("Add an inlet (total pressure, or a supersonic inlet velocity).")
    if not any(k in ("outlet_pressure", "outlet_supersonic") for k in kinds):
        raise ValueError("Add an outlet (static pressure for subsonic outflow, or a supersonic outlet).")


def _v(x):
    return "(" + " ".join(f"{float(c):.9g}" for c in x) + ")"


def write_esi_case(study, pl, groups, case_dir, threads, surf):
    """case/esi_case for rhoCentralFoam + case/gas_run.json (run parameters read by foam.Job)."""
    from . import case as C
    s = state(study)
    e = os.path.join(case_dir, "esi_case")
    g, p0, T0 = s["gamma"], s["p"], s["T"]
    ext = study.type == "external"
    visc = bool(getattr(study.gas, "viscous", False))
    turb = turbulent(study)
    lo, hi = pl["domain"] if ext else pl["bbox"]
    if ext:
        d = np.zeros(3)
        d[pl["axis"]] = pl["sign"] * study.external.speed
        U_int, p_int = d, p0
        L_flow = float((hi - lo)[pl["axis"]]) * 1e-3
        U_ref = study.external.speed
    else:
        U_int, p_int = np.zeros(3), p0
        L_flow = float(np.max(hi - lo)) * 1e-3
        U_ref = s["a"]
        sup = [b for b in study.boundaries if b.kind == "inlet_velocity"]
        if sup:            # start from the supersonic inlet state: the solution is then reached in ~1 flow-through
            n_out = C.face_normal(surf, sup[0].faces, np.asarray(pl["inside_mm"]))
            U_int = -n_out * abs(sup[0].value)
            U_ref = abs(sup[0].value)
        else:
            # reservoir inlets: the part starts at rest at the gas (ambient) pressure and the reservoir pressure
            # is applied at once - a starting shock runs through and flushes the part in about one flow-through.
            # (Starting at the reservoir pressure instead takes ten times longer: measured on the Laval nozzle.)
            p_int = min([p0] + [b.value for b in study.boundaries if b.kind in ("inlet_total", "outlet_pressure")])
    # Supersonic outlet fed by a reservoir: with nothing at all imposed, a Laval nozzle started from ambient
    # pressure keeps a normal shock in its diverging part for ever (found 2026-12-07: exit Mach 0.47 instead of
    # 2.0) - a valid steady state of the equations with a subsonic outlet, just not the fully expanded flow the
    # user asked for. (Starting the part at 1 % of the reservoir pressure instead makes rhoCentralFoam fail in its
    # first step.) So the outlet is non-reflecting towards a near vacuum (START_VACUUM x reservoir pressure): while
    # the outflow is subsonic it pulls the pressure down and the shock out; once it is supersonic nothing travels
    # upstream and the condition imposes nothing. Enough for design exit Mach numbers up to about 7.
    p_low = None
    if not ext and any(b.kind == "outlet_supersonic" for b in study.boundaries):
        res = [b.value for b in study.boundaries if b.kind == "inlet_total"]
        if res:
            p_low = START_VACUUM * max(res)

    def fixed(v):
        return f"        type fixedValue;\n        value uniform {v};"

    zg = "        type zeroGradient;"
    slip = "        type slip;"

    def io(v):
        return f"        type inletOutlet;\n        inletValue uniform {v};\n        value uniform {v};"

    def wave(pinf, linf):
        return (f"        type waveTransmissive;\n        field p;\n        psi thermo:psi;\n        gamma {g:.9g};\n"
                f"        fieldInf {pinf:.9g};\n        lInf {linf:.6g};\n        value uniform {pinf:.9g};")

    def outlet_p(pout):
        """Static-pressure outlet: the pressure is imposed where the gas leaves slower than sound. Where it leaves faster,
        nothing outside can act on the flow inside and the pressure is the one that arrives. Until 2026-12-25 the value was
        fixed at any speed: a nozzle blowing into the open at Mach 2 showed the outside pressure in its opening (101 kPa
        instead of 38), and the second solver, which does it right, "disagreed" with a correct set-up."""
        c2 = f"{g * s['R']:.9g}"
        out = f"(internalField(U) & face()) / area() / sqrt({c2} * internalField(T))"
        return (f"        type exprMixed;\n        valueExpr \"{pout:.9g}\";\n        gradientExpr \"0\";\n"
                f"        fractionExpr \"min(1, max(0, (1 - {out}) / {OUTLET_BLEND:g}))\";\n"
                f"        value uniform {pout:.9g};")

    bc = {"U": [], "p": [], "T": [], "k": [], "omega": [], "nut": [], "alphat": []}
    # turbulence (k-omega SST): free-stream k from the intensity, omega from an eddy-viscosity ratio of 10
    U_turb = max(float(np.linalg.norm(U_int)), U_ref, 1e-6)
    k0 = 1.5 * (float(getattr(study.gas, "turb_intensity", 0.01)) * U_turb) ** 2
    nu0 = float(study.gas.mu) / s["rho"] if visc else 1e-5
    om0 = k0 / (10.0 * nu0)

    def kom(kind):
        """(k, omega, nut, alphat) boundary entries for a patch kind."""
        calc = "        type calculated;\n        value uniform 0;"
        if kind == "noslip":
            # wall-resolved layer (layer_spec: first cell y+ ~ 0.75) with conditions that stay right at any y+:
            # k zero-gradient, omega blended between its viscous-sublayer and log-layer values, nut from Spalding's
            # continuous law of the wall (~0 in the sublayer), alphat = rho nut / Prt from it
            return (f"        type kqRWallFunction;\n        value uniform {k0:.9g};",
                    f"        type omegaWallFunction;\n        value uniform {om0:.9g};",
                    "        type nutUSpaldingWallFunction;\n        value uniform 0;",
                    "        type compressible::alphatWallFunction;\n        Prt 0.85;\n        value uniform 0;")
        if kind == "in":
            return fixed(f"{k0:.9g}"), fixed(f"{om0:.9g}"), calc, calc
        if kind == "out":
            return io(f"{k0:.9g}"), io(f"{om0:.9g}"), calc, calc
        return zg, zg, calc, calc                                 # slip walls

    def add(patch, U, p, T, tk="slip"):
        for f, v in (("U", U), ("p", p), ("T", T)):
            bc[f].append(f"    {patch}\n    {{\n{v}\n    }}")
        for f, v in zip(("k", "omega", "nut", "alphat"), kom(tk)):
            bc[f].append(f"    {patch}\n    {{\n{v}\n    }}")

    for name, grp in groups.items():
        kind, val = grp["kind"], grp["value"]
        if kind == "wall" and visc:
            add(name, "        type noSlip;", zg, zg, "noslip")   # no-slip, adiabatic
        elif kind in ("wall", "slip_wall"):
            add(name, slip, zg, zg)
        elif kind == "inlet_velocity":
            add(name, f"        type surfaceNormalFixedValue;\n        refValue uniform {-abs(val):.9g};\n"
                      f"        value uniform (0 0 0);", fixed(f"{p0:.9g}"), fixed(f"{T0:.9g}"), "in")
        elif kind == "inlet_total":
            # velocity taken from the first cell: in rhoCentralFoam the boundary mass flux is built from the
            # boundary velocity, so a flux-based inlet velocity (pressureInletVelocity) stays at zero for ever
            add(name, zg,
                f"        type totalPressure;\n        p0 uniform {val:.9g};\n        gamma {g:.9g};\n"
                f"        psi thermo:psi;\n        value uniform {val:.9g};",
                f"        type totalTemperature;\n        T0 uniform {T0:.9g};\n        gamma {g:.9g};\n"
                f"        psi thermo:psi;\n        value uniform {T0:.9g};", "in")
        elif kind == "outlet_pressure":
            add(name, zg, outlet_p(val), io(f"{T0:.9g}"), "out")
        elif kind == "outlet_supersonic":
            add(name, zg, wave(p_low, L_flow) if p_low else zg, zg, "out")
        else:
            raise C.CaseError(f"Boundary type '{kind}' is not available for compressible gas flow.")
    if ext:
        Uv = _v(U_int)
        add("inlet", fixed(Uv), fixed(f"{p0:.9g}"), fixed(f"{T0:.9g}"), "in")
        for name in ("outlet", "farfield"):
            add(name, io(Uv), wave(p0, L_flow), io(f"{T0:.9g}"), "out")
    fields = [("U", "volVectorField", "[0 1 -1 0 0 0 0]", f"uniform {_v(U_int)}"),
              ("p", "volScalarField", "[1 -1 -2 0 0 0 0]", f"uniform {p_int:.9g}"),
              ("T", "volScalarField", "[0 0 0 1 0 0 0]", f"uniform {T0:.9g}")]
    if turb:
        fields += [("k", "volScalarField", "[0 2 -2 0 0 0 0]", f"uniform {k0:.9g}"),
                   ("omega", "volScalarField", "[0 0 -1 0 0 0 0]", f"uniform {om0:.9g}"),
                   ("nut", "volScalarField", "[0 2 -1 0 0 0 0]", "uniform 0"),
                   ("alphat", "volScalarField", "[1 -1 -1 0 0 0 0]", "uniform 0")]
    for f, cls, dim, internal in fields:
        C._write(os.path.join(e, "0", f), cls, f, f"""
dimensions      {dim};
internalField   {internal};
boundaryField
{{
    #includeEtc "caseDicts/setConstraintTypes"
{chr(10).join(bc[f])}
}}""")
    C._write(os.path.join(e, "constant", "thermophysicalProperties"), "dictionary", "thermophysicalProperties", f"""
thermoType
{{
    type            hePsiThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState perfectGas;
    specie          specie;
    energy          sensibleInternalEnergy;
}}
mixture
{{
    specie {{ molWeight {s['W']:.9g}; }}
    thermodynamics {{ Cp {s['cp']:.9g}; Hf 0; }}
    transport {{ mu {float(study.gas.mu) if visc else 0.0:.9g}; Pr {float(study.gas.Pr) if visc else 1.0:.9g}; }}
}}""")
    C._write(os.path.join(e, "constant", "turbulenceProperties"), "dictionary", "turbulenceProperties",
             "simulationType RAS;\nRAS\n{\n    RASModel kOmegaSST;\n    turbulence on;\n    printCoeffs off;\n}"
             if turb else "simulationType laminar;")
    C._write(os.path.join(e, "system", "decomposeParDict"), "dictionary", "decomposeParDict",
             f"numberOfSubdomains {threads};\nmethod scotch;")
    # External flow uses the more dissipative Tadmor flux and half the Courant number: the strong expansion behind a
    # blunt base drives the temperature negative soon after the impulsive start. Measured 2026-12-07 on the Mach 2
    # cone (two meshes): Kurganov fails at Courant 0.3, 0.2 and 0.1 (either limiter); Tadmor fails at 0.3 on one of
    # the meshes (step 184) and runs at 0.2 and 0.1 -> Tadmor at MAX_CO_EXTERNAL = 0.15.
    co = MAX_CO_EXTERNAL if ext else MAX_CO
    if visc and getattr(study, "wall_resolved", False):
        co = min(co, MAX_CO_WALL_RESOLVED)
    if visc and PIMPLE_VISCOUS:
        # 2026-12-09 the turbulent runs were moved to rhoPimpleFoam after rhoCentralFoam diverged on step 2 of a
        # snappyHexMesh layer mesh. Found 2026-12-14 on the structured plate grid (flowstudio/plate2d.py): ESI's
        # pressure-based solvers have NO viscous work in their energy equation (rhoCentralFoam has div(sigma . U)),
        # so the adiabatic Mach 2 wall came out at 416 K against 480 K; ESI's viscousDissipation source adds
        # tau:grad(U) only, which with their kinetic-energy terms over-heats (630 K, then diverged). So every
        # viscous gas run is on rhoCentralFoam again; rhoPimpleFoam stays as a development switch only.
        return _write_pimple_case(study, pl, groups, case_dir, e, ext, p0, L_flow, visc)
    C._write(os.path.join(e, "system", "fvSchemes"), "dictionary", "fvSchemes", """
fluxScheme      FLUX;
ddtSchemes      { default localEuler; }
gradSchemes     { default Gauss linear; }
divSchemes      { default none; div(tauMC) Gauss linear;TURBDIV }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes
{
    default         linear;
    reconstruct(rho) vanLeer;
    reconstruct(U)  vanLeerV;
    reconstruct(T)  vanLeer;
}
snGradSchemes   { default corrected; }
wallDist        { method meshWave; }""".replace("FLUX", "Tadmor" if ext else "Kurganov").replace(
        "TURBDIV", " div(phi,k) Gauss upwind; div(phi,omega) Gauss upwind; "
                   "div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;" if turb else ""))
    C._write(os.path.join(e, "system", "fvSolution"), "dictionary", "fvSolution", """
solvers
{
    "(rho|rhoU|rhoE)" { solver diagonal; }
    "(U|e|k|omega)" { solver smoothSolver; smoother GaussSeidel; nSweeps 2; tolerance 1e-10; relTol 0; }
}""")
    fo = _gas_functions(pl, groups, ext, p0, visc, _behind(pl, groups, ext, surf))
    # Local time stepping: every cell advances with its own time step (Courant number MAX_CO), so one
    # "iteration" moves information about MAX_CO cells. Time-accurate marching is limited by the smallest
    # snapped cell (5 x smaller than the nominal size on the Laval nozzle: 30 000 steps instead of 3 000).
    n_end = int(study.solve.max_iterations)
    n_flow = L_flow / (pl["cell_mm"] * 1e-3) / co               # iterations for one pass through the domain
    C._write(os.path.join(e, "system", "controlDict"), "dictionary", "controlDict", f"""
application     rhoCentralFoam;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {n_end};
deltaT          1;
writeControl    timeStep;
writeInterval   {max(n_end, 1)};
purgeWrite      1;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;
maxCo           {co};
rDeltaTSmoothingCoeff 0.1;
rDeltaTDampingCoeff 1;
maxDeltaT       1;
functions
{{
""" + "\n".join(fo) + "\n}")
    run = dict(app="rhoCentralFoam", min_iter=int(max(MIN_FLOW_THROUGHS * n_flow, 200)), viscous=visc)
    with open(os.path.join(case_dir, "gas_run.json"), "w", encoding="utf-8") as fh:
        json.dump(run, fh)
    return run


def _behind(pl, groups, ext, surf) -> dict:
    """{patch: up to five points (m) one and a half cells behind it}: every supersonic inlet of a duct and the upstream face of
    the box. A gas slower than sound there means that a shock stands in the inlet (gas_notes.behind_inlets)."""
    if ext:
        (dlo, dhi), ax, h0 = pl["domain"], int(pl["axis"]), float(pl["h0_mm"])
        at = 0.5 * (np.asarray(pl["bbox"][0], float) + np.asarray(pl["bbox"][1], float)) + 0.013 * h0
        at[ax] = dlo[ax] + 0.5 * h0 if pl["sign"] > 0 else dhi[ax] - 0.5 * h0
        return {"inlet": [at * 1e-3]}
    from . import case as C
    P, T, F = np.asarray(surf.nodes, float), np.asarray(surf.tris, int)[:, :3], np.asarray(surf.tri_face)
    out = {}
    for name, grp in groups.items():
        if grp["kind"] != "inlet_velocity":
            continue
        mine = np.isin(F, grp["faces"])
        c = P[T[mine]].mean(axis=1)
        rim = P[np.intersect1d(np.unique(T[mine]), np.unique(T[~mine]))]
        far = np.array([np.linalg.norm(rim - x, axis=1).min() for x in c]) if len(rim) else np.ones(len(c))
        pick = [int(np.argmax(far))]                      # the middle of the opening, then points far from it and from the rim
        while len(pick) < min(5, len(c)):
            d = np.min([np.linalg.norm(c - c[k], axis=1) for k in pick] + [2.0 * far], axis=0)
            pick.append(int(np.argmax(d)))
        n_in = -np.asarray(C.face_normal(surf, grp["faces"], np.asarray(pl["inside_mm"])), float)
        out[name] = [(c[k] + 1.5 * float(pl["cell_mm"]) * n_in) * 1e-3 for k in dict.fromkeys(pick)]
    return out


def _gas_functions(pl, groups, ext, p0, visc, behind=None):
    """Function objects of a gas run: patch averages and flows, forces on the walls, wall shear stress, the lowest and highest
    pressure and temperature, the state behind supersonic inlets, stop file."""
    fo = ["""    limits
    {
        type            fieldMinMax;
        libs            (fieldFunctionObjects);
        fields          (p T);
        location        true;
        writeControl    timeStep;
        writeInterval   20;
        log             false;
    }"""]
    for name, pts in (behind or {}).items():
        fo.append(f"""    behind_{name}
    {{
        type            probes;
        libs            (sampling);
        fields          (p T U);
        interpolationScheme cell;
        probeLocations  ({" ".join(_v(q) for q in pts)});
        writeControl    timeStep;
        writeInterval   20;
    }}""")
    for name, grp in groups.items():
        if grp["kind"] in ("wall", "slip_wall"):
            continue
        for tag, op, flds in (("avg", "areaAverage", "(p T U)"), ("flow", "sum", "(phi)")):
            fo.append(f"""    {tag}_{name}
    {{
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        regionType      patch;
        name            {name};
        operation       {op};
        fields          {flds};
        writeFields     false;
        log             true;
    }}""")
    # The force on the part, and apart from it the force on Ideal walls: those are the cut planes of a half or quarter model,
    # and until 2026-12-25 the pressure on them was added to "Force on walls" (SU2's sum never had it).
    walls = [n for n, grp in groups.items() if grp["kind"] == "wall"]
    ideal = [n for n, grp in groups.items() if grp["kind"] == "slip_wall"]
    opens = ["inlet", "outlet", "farfield"] if ext else [n for n, grp in groups.items()
                                                         if grp["kind"] not in ("wall", "slip_wall")]
    cofr = _v((pl["bbox"][0] + pl["bbox"][1]) * 0.5e-3)
    for name, patches in (("forces_walls", walls), ("forces_ideal", ideal), ("balance_open", opens)):
        if not patches:
            continue
        log = name == "forces_walls" or (name == "forces_ideal" and not walls)      # the run's force goal (foam.GoalMonitor)
        fo.append(f"""    {name}
    {{
        type            forces;
        libs            (forces);
        patches         ({' '.join(patches)});
        rho             rho;
        pRef            {p0 if ext else 0.0:.9g};
        CofR            {cofr};
        log             {"true" if log else "false"};
    }}""")
    # what crosses the openings (balance.py): the mass flow (phi of this solver, kg/s), its amount in both directions, and
    # the momentum it carries. Around a part the sides of the box are open too: waves leave through them.
    sums = [("mom", "weightedSum;\n        weightField     phi", "U"), ("abs", "sumMag", "phi")] + (
        [("flow", "sum", "phi")] if ext else [])
    for name in opens:
        for tag, op, field in sums:
            fo.append(f"""    balance_{tag}_{name}
    {{
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        regionType      patch;
        name            {name};
        operation       {op};
        fields          ({field});
        writeFields     false;
        log             false;
    }}""")
    if visc and walls:
        # wall shear stress (Pa) on the walls, written with the results - the turbulent model's wall functions
        # included (a first-cell velocity gradient alone is wrong there)
        fo.append(f"""    wallShear
    {{
        type            wallShearStress;
        libs            (fieldFunctionObjects);
        patches         ({' '.join(walls)});
        writeControl    writeTime;
        log             false;
    }}""")
    if not visc:
        # a running average of the fields: the results of a flow that swings around a steady average (foam.GoalMonitor.swing)
        from .foam import SWING_WINDOW
        mean = f"{{ mean on; prime2Mean off; base iteration; window {SWING_WINDOW}; windowType approximate; }}"
        fo.append("""    averages
    {
        type            fieldAverage;
        libs            (fieldFunctionObjects);
        writeControl    writeTime;
        log             false;
        fields
        (
""" + "\n".join(f"            {f} {mean}" for f in ("p", "U", "T", "rho")) + """
        );
    }""")
    fo.append("""    stopAtFile
    {
        type            abort;
        libs            (utilityFunctionObjects);
        file            "$FOAM_CASE/../stop";
        action          writeNow;
    }""")
    return fo


PIMPLE_CO = 0.5            # local Courant number of the pressure-based turbulent runs (implicit: no viscous limit)
PIMPLE_VISCOUS = False     # True: laminar viscous gas also on rhoPimpleFoam (development switch of the benchmarks)


def _write_pimple_case(study, pl, groups, case_dir, e, ext, p0, L_flow, visc):
    """fvSchemes / fvSolution / controlDict of a turbulent gas run with rhoPimpleFoam (transonic, local time
    stepping) - fields, thermophysics and boundary conditions are the ones write_esi_case wrote."""
    from . import case as C
    C._write(os.path.join(e, "system", "fvSchemes"), "dictionary", "fvSchemes", """
ddtSchemes      { default localEuler; }
gradSchemes     { default cellLimited Gauss linear 1; }
divSchemes
{
    default         none;
    div(phi,U)      bounded Gauss linearUpwind limited;
    div(phi,e)      bounded Gauss linearUpwind limited;
    div(phi,K)      bounded Gauss linearUpwind limited;
    div(phiv,p)     bounded Gauss linearUpwind limited;
    div(phid,p)     Gauss linearUpwind limited;
    div(phi,k)      bounded Gauss upwind;
    div(phi,omega)  bounded Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear limited corrected 0.5; }
interpolationSchemes { default linear; }
snGradSchemes   { default limited corrected 0.5; }
wallDist        { method meshWave; }""")
    # rhoPimpleFoam's energy equation has no viscous heating (rhoCentralFoam's has, div(sigma . U)): without it the
    # adiabatic wall of the Mach 2 plate came out at 416 K against 480 K (2026-12-14, structured grid) - the boundary
    # layer's friction heat simply vanished. ESI's viscousDissipation source puts it back.
    C._write(os.path.join(e, "system", "fvOptions"), "dictionary", "fvOptions", """
viscousHeating
{
    type            viscousDissipation;
    enabled         true;
    fields          (e);
}""")
    C._write(os.path.join(e, "system", "fvSolution"), "dictionary", "fvSolution", f"""
solvers
{{
    "rho.*"         {{ solver diagonal; }}
    "p.*"           {{ solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0.01; }}
    "(U|e|k|omega).*" {{ solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01; }}
}}
PIMPLE
{{
    momentumPredictor yes;
    transonic       yes;
    nOuterCorrectors 1;
    nCorrectors     2;
    nNonOrthogonalCorrectors 1;
    maxCo           {PIMPLE_CO};
    rDeltaTSmoothingCoeff 0.1;
    rDeltaTDampingCoeff 1;
    maxDeltaT       1;
}}
relaxationFactors
{{
    equations {{ ".*" 1; }}
}}""")
    fo = _gas_functions(pl, groups, ext, p0, visc)
    n_end = int(study.solve.max_iterations)
    n_flow = L_flow / (pl["cell_mm"] * 1e-3) / PIMPLE_CO
    C._write(os.path.join(e, "system", "controlDict"), "dictionary", "controlDict", f"""
application     rhoPimpleFoam;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {n_end};
deltaT          1;
writeControl    timeStep;
writeInterval   {max(n_end, 1)};
purgeWrite      1;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;
functions
{{
""" + "\n".join(fo) + "\n}")
    run = dict(app="rhoPimpleFoam", min_iter=int(max(MIN_FLOW_THROUGHS * n_flow, 200)), viscous=visc)
    with open(os.path.join(case_dir, "gas_run.json"), "w", encoding="utf-8") as fh:
        json.dump(run, fh)
    return run

# ------------------------------------------------------------------------------------------- reading results
def mach_isentropic(pt_over_p, g=1.4):
    """Mach number at which total pressure / pressure has this value (NACA Report 1135, eq. 44)."""
    return math.sqrt(2.0 / (g - 1.0) * (max(pt_over_p, 1.0) ** ((g - 1.0) / g) - 1.0))


def part_drag(parts, direction, p_inf):
    """(front, rear, highest possible rear) pressure drag in N of a part in a gas flow, from its surfaces (pyvista, in m, with
    the pressure of their faces): what pushes on the faces that meet the flow, what the low pressure on the faces behind
    pulls, and what it would pull with a vacuum there. None without the pressure."""
    P, tri, p, n0 = [], [], [], 0
    for m in parts:
        t = m.triangulate()
        if "p" not in t.cell_data:
            return None
        P.append(np.asarray(t.points, float))
        tri.append(np.asarray(t.faces).reshape(-1, 4)[:, 1:] + n0)
        p.append(np.asarray(t.cell_data["p"], float))
        n0 += t.n_points
    if not P:
        return None
    P, tri, p = np.vstack(P), np.vstack(tri), np.concatenate(p)
    return (*facing_drag(P, tri, p, direction, p_inf), facing_drag(P, tri, np.zeros(len(p)), direction, p_inf)[1])


def facing_drag(P, tri, p, direction, p_inf):
    """(front, rear) pressure drag in N on a closed surface: the force of p - p_inf along the flow on the faces that meet
    the flow, and on those that look away from it. P: points (m), tri: triangles, p: pressure on each of them (Pa)."""
    a, b, c = P[tri[:, 0]], P[tri[:, 1]], P[tri[:, 2]]
    S = 0.5 * np.cross(b - a, c - a)
    if np.einsum("ij,ij->", S, a + b + c) < 0:         # out of the part: its volume must come out positive
        S = -S
    d = np.asarray(direction, float)
    s = S @ (d / np.linalg.norm(d))
    f = -(np.asarray(p, float) - p_inf) * s
    return float(f[s < 0].sum()), float(f[s > 0].sum())


# ------------------------------------------------------------------------------------------- exact relations
def normal_shock(M1, g=1.4):
    """(M2, p2/p1, rho2/rho1, T2/T1, p02/p01) across a normal shock."""
    m2 = math.sqrt((1 + 0.5 * (g - 1) * M1 ** 2) / (g * M1 ** 2 - 0.5 * (g - 1)))
    pr = 1 + 2 * g / (g + 1) * (M1 ** 2 - 1)
    rr = (g + 1) * M1 ** 2 / ((g - 1) * M1 ** 2 + 2)
    tr = pr / rr
    p0r = (rr ** (g / (g - 1))) * (pr ** (-1 / (g - 1)))
    return m2, pr, rr, tr, p0r


def oblique_shock(M1, theta_deg, g=1.4):
    """Weak solution for a flow turned by theta: (beta in degrees, M2, p2/p1). ValueError if the shock detaches."""
    th = math.radians(theta_deg)

    def f(b):
        return 2 / math.tan(b) * (M1 ** 2 * math.sin(b) ** 2 - 1) / (M1 ** 2 * (g + math.cos(2 * b)) + 2) - math.tan(th)

    lo = math.asin(1 / M1) + 1e-9
    bs = np.linspace(lo, math.pi / 2, 20001)
    fv = np.array([f(b) for b in bs])
    if fv.max() < 0:
        raise ValueError("the shock is detached at this Mach number and angle")
    hi = float(bs[int(np.argmax(fv))])                 # f rises from the Mach angle to the maximum deflection
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    b = 0.5 * (lo + hi)
    mn1 = M1 * math.sin(b)
    mn2, pr, _, _, _ = normal_shock(mn1, g)
    return math.degrees(b), mn2 / math.sin(b - th), pr


def area_ratio(M, g=1.4):
    """A / A* for isentropic flow at Mach M."""
    return (1 / M) * ((2 / (g + 1)) * (1 + 0.5 * (g - 1) * M ** 2)) ** ((g + 1) / (2 * (g - 1)))


def mach_from_area(ar, supersonic, g=1.4):
    lo, hi = (1.0, 50.0) if supersonic else (1e-9, 1.0)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if (area_ratio(mid, g) > ar) == supersonic:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def isentropic_p(M, g=1.4):
    """p / p0."""
    return (1 + 0.5 * (g - 1) * M ** 2) ** (-g / (g - 1))


def choked_mass_flow(p0, T0, A_throat, g=1.4, R=287.05):
    return p0 * A_throat * math.sqrt(g / (R * T0)) * (2 / (g + 1)) ** ((g + 1) / (2 * (g - 1)))


def cone_shock(M1, half_angle_deg, g=1.4):
    """Taylor-Maccoll solution for a cone at zero incidence: (shock angle in degrees, surface Mach number,
    surface pressure / free-stream pressure)."""
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq
    tc = math.radians(half_angle_deg)

    def cone_angle(beta):
        mn1 = M1 * math.sin(beta)
        mn2, pr, rr, _, _ = normal_shock(mn1, g)
        delta = math.atan(2 / math.tan(beta) * (mn1 ** 2 - 1) / (M1 ** 2 * (g + math.cos(2 * beta)) + 2))
        M2 = mn2 / math.sin(beta - delta)
        V = 1 / math.sqrt(1 + 2 / ((g - 1) * M2 ** 2))            # velocity / maximum velocity
        y0 = [V * math.cos(beta - delta), -V * math.sin(beta - delta)]

        def rhs(th, y):
            vr, vt = y
            k = 0.5 * (g - 1) * (1 - vr * vr - vt * vt)
            return [vt, (vt * vt * vr - k * (2 * vr + vt / math.tan(th))) / (k - vt * vt)]

        ev = lambda th, y: y[1]                                    # noqa: E731
        ev.terminal, ev.direction = True, 1
        sol = solve_ivp(rhs, (beta, 1e-6), y0, events=ev, rtol=1e-11, atol=1e-13, max_step=1e-3)
        th_c = float(sol.t_events[0][0]) if len(sol.t_events[0]) else float(sol.t[-1])
        vr = float(sol.y_events[0][0][0]) if len(sol.t_events[0]) else float(sol.y[0, -1])
        Mc = math.sqrt(2 / (g - 1) * vr * vr / (1 - vr * vr))
        p0r = normal_shock(mn1, g)[4]
        ps = p0r * isentropic_p(Mc, g) / isentropic_p(M1, g)
        return th_c, Mc, ps

    mu = math.asin(1 / M1)
    beta = brentq(lambda b: cone_angle(b)[0] - tc, mu + 1e-6, mu + 0.9 * (math.pi / 2 - mu) if tc < 0.6 else 1.5)
    _, Mc, ps = cone_angle(beta)
    return math.degrees(beta), Mc, ps


# ------------------------------------------------------------------------------------------- example geometry
def flat_plate_laminar(M, Pr=0.71, g=1.4, law=None):
    """Laminar compressible boundary layer on an adiabatic flat plate, constant viscosity (as the solvers use); law:
    mu / mu_e as a function of T / T_e, for the comparison with E. R. van Driest, NACA TN 2597, 1952, fig. 7
    (https://ntrs.nasa.gov/citations/19930083425), which tests/check_gas.py makes: within 0.005 from Mach 0 to 12.

    Similarity solution (Levy-Lees variables; White, Viscous Fluid Flow, sec. 7-3), f' = u / u_e, G = T / T_e,
    C = rho mu / (rho_e mu_e) = 1 / G for constant viscosity:
        (C f'')' + f f'' = 0
        (C G' / Pr)' + f G' + (g - 1) M^2 C f''^2 = 0
        f(0) = f'(0) = 0, G'(0) = 0, f'(inf) = 1, G(inf) = 1
    solved as a boundary-value problem. Returns dict(cf_sqrt_re = C_f sqrt(Re_x) (= 0.664 at M = 0),
    taw = T_wall / T_e, eta, fp = u / u_e, G, y_scale = y sqrt(rho_e u_e / (2 mu_e x)) at each eta,
    d_star = displacement thickness / x * sqrt(Re_x) (= 1.7208 at M = 0))."""
    from scipy.integrate import solve_bvp, cumulative_trapezoid
    k = (g - 1.0) * M * M
    mu = law or (lambda t: 1.0)

    def rhs(eta, y):
        f, fp, s, G, q = y                       # s = C f'', q = C G' / Pr, C = mu / G
        C = mu(np.maximum(G, 0.2)) / G
        fpp = s / C
        return np.vstack([fp, fpp, -f * fpp, q * Pr / C, -f * q * Pr / C - k * fpp * fpp * C])

    def bc(a, b):
        return np.array([a[0], a[1], a[4], b[1] - 1.0, b[3] - 1.0])
    eta = np.linspace(0.0, 10.0, 401)
    r = 1.0 + np.sqrt(Pr) * 0.5 * k
    y0 = np.vstack([eta - 1 + np.exp(-eta), 1 - np.exp(-eta), 0.47 * np.exp(-eta), 1 + (r - 1) * np.exp(-eta),
                    np.zeros_like(eta)])
    sol = solve_bvp(rhs, bc, eta, y0, tol=1e-8, max_nodes=200000)
    if not sol.success:
        raise RuntimeError("flat-plate similarity solution did not converge")
    e = np.linspace(0.0, 10.0, 2001)
    f, fp, s, G, q = sol.sol(e)
    return dict(cf_sqrt_re=float(np.sqrt(2.0) * s[0]), taw=float(G[0]), eta=e, fp=fp, G=G,
                y_scale=cumulative_trapezoid(G, e, initial=0.0),
                d_star=float(np.sqrt(2.0) * cumulative_trapezoid(G - fp, e)[-1]))


def plate_friction(M, re_x, Pr=0.71, g=1.4, sol=None):
    """(C_f, wall pressure / free-stream pressure) of a laminar supersonic flat plate at the length Reynolds number re_x, with
    the pressure that the growing layer makes itself. The layer pushes the outer flow aside like a thin wedge; the pressure
    that follows falls along the plate and adds to the friction what S. H. Maslen, "Second Approximation to Laminar
    Compressible Boundary Layer on Flat Plate in Slip Flow", NACA TN 2818, 1952, gives in eq. (4) p. 6 with the table on p. 8
    (https://ntrs.nasa.gov/citations/19930083597):
        C_f sqrt(Re_x) = C_0 + D^2 / (2 sqrt(M^2 - 1) sqrt(Re_x)),   D = displacement thickness / x * sqrt(Re_x)
    (the same follows from the layer's momentum balance, so it holds for an insulated wall too). First order in
    M / sqrt(Re_x): not for the leading edge. sol: the result of flat_plate_laminar, if it is there already.
    Added 2026-12-25: at Re_x = 7 425 and Mach 2 it is 4.6 % of the friction, which the plate tests had booked as an error of
    the solvers."""
    r = sol or flat_plate_laminar(M, Pr, g)
    b, root = math.sqrt(M * M - 1.0), np.sqrt(re_x)
    return ((r["cf_sqrt_re"] + 0.5 * r["d_star"] ** 2 / (b * root)) / root,
            1.0 + g * M * M / b * 0.5 * r["d_star"] / root)


RAMP = dict(theta=10.0, x0=20.0, lx=100.0, ly=70.0, lz=10.0)                  # mm, degrees
NOZZLE = dict(ri=15.0, rt=10.0, xt=20.0, length=60.0, area_ratio=1.6875)      # exit Mach 2.0


def nozzle_radius(x):
    """Wall radius (mm) of the example Laval nozzle: cosine sections, zero slope at inlet, throat and exit."""
    n = NOZZLE
    re = n["rt"] * math.sqrt(n["area_ratio"])
    x = np.asarray(x, float)
    conv = 0.5 * (n["ri"] + n["rt"]) + 0.5 * (n["ri"] - n["rt"]) * np.cos(np.pi * x / n["xt"])
    div = n["rt"] + (re - n["rt"]) * 0.5 * (1 - np.cos(np.pi * (x - n["xt"]) / (n["length"] - n["xt"])))
    return np.where(x <= n["xt"], conv, div)


def example_step(kind, path):
    """Write the STEP file of an example fluid volume: 'ramp' (channel with a 10 degree ramp) or 'nozzle'."""
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    if kind == "ramp":
        r = RAMP
        yr = (r["lx"] - r["x0"]) * math.tan(math.radians(r["theta"]))
        ps = [occ.addPoint(x, y, 0) for x, y in ((0, 0), (r["x0"], 0), (r["lx"], yr), (r["lx"], r["ly"]), (0, r["ly"]))]
        ls = [occ.addLine(ps[i], ps[(i + 1) % len(ps)]) for i in range(len(ps))]
        occ.extrude([(2, occ.addPlaneSurface([occ.addCurveLoop(ls)]))], 0, 0, r["lz"])
    elif kind == "nozzle":
        n = NOZZLE
        xs = np.linspace(0, n["length"], 61)
        pts = [occ.addPoint(float(x), float(nozzle_radius(x)), 0) for x in xs]
        a0, a1 = occ.addPoint(0, 0, 0), occ.addPoint(n["length"], 0, 0)
        loop = occ.addCurveLoop([occ.addLine(a0, pts[0]), occ.addSpline(pts), occ.addLine(pts[-1], a1),
                                 occ.addLine(a1, a0)])
        occ.revolve([(2, occ.addPlaneSurface([loop]))], 0, 0, 0, 1, 0, 0, 2 * math.pi)
    else:
        raise ValueError(kind)
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


if __name__ == "__main__":
    import sys
    example_step(sys.argv[1], sys.argv[2])
