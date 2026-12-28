"""Two-way coupled electric current + heat + structure in ONE study (close-out item C4).

The fields of a Coupled (thermal -> stress) study are solved together, to convergence, in one run:

* electric current <-> heat: div(sigma(T) grad V) = 0 with the resistivity rho(T) = rho0 (1 + beta (T - T0))
  (sigma = 1 / rho), and div(k(T) grad T) + sigma(T) |grad V|^2 = rho c dT/dt with k(T) = k0 (1 + gamma (T - T0)):
  the current and its Joule heat are recomputed from the temperature at every iteration (Picard iteration with
  under-relaxation); steady state, or over time (backward Euler, the coupling iterated within every step);
* heat -> structure: E(T) and the thermal strain eps_th(T) = integral_{T_ref}^{T} alpha(s) ds (alpha(T) the
  instantaneous coefficient, as a table), stress = C(E(T), nu) : (eps - eps_th(T) I) (the total, secant form of
  thermoelasticity with temperature-dependent moduli - path independent; the incremental form
  sigma = -integral E alpha dT differs when E changes with T, see tests/bench_coupled_twoway.py C2);
* structure -> current and heat (optional, "deform"): the current and heat are solved on the deformed shape (the
  length and the cross-sections the expansion gives), the stress on the undeformed one (small strain).
Not fed back: the stress does not change the resistivity (no piezoresistance) or the conductivity; no
thermoelastic heating; the current has no magnetic field (DC, no skin effect, no Lorentz force).

Two independent implementations (the verdict compares every output):
* scikit-fem (mp_skfem.py): SolverStudio's own staggered loop, P2 tetrahedra, properties at the integration
  points;
* Elmer (mp_elmer.py): Elmer's own StatCurrentSolver + HeatSolver + StressSolver in Elmer's own coupled
  (steady-state) iteration, properties given to Elmer as functions of its Temperature variable.
A run that does not converge is reported as such (red banner), never as a silent last iterate.
"""
from __future__ import annotations

import numpy as np

SOLVERS = ("scikit-fem", "Elmer")
DEFAULTS = {"iterations": 200, "tol": 1e-6, "relax": 1.0, "rho_beta": 0.0, "t0": 20.0, "k_beta": 0.0,
            "E_table": [], "alpha_table": [], "deform": False}


def settings(st) -> dict:
    """The coupling settings of a study with the defaults filled in; ValueError for values that cannot be solved."""
    c = dict(DEFAULTS)
    c.update({k: v for k, v in (getattr(st, "coupling", None) or {}).items() if v is not None})
    c["iterations"], c["tol"], c["relax"] = int(c["iterations"]), float(c["tol"]), float(c["relax"])
    if not 1 <= c["iterations"] <= 2000:
        raise ValueError("Two-way coupling: use 1-2000 iterations.")
    if not 0.0 < c["tol"] < 1.0:
        raise ValueError("Two-way coupling: the tolerance must be between 0 and 1 (e.g. 1e-6).")
    if not 0.0 < c["relax"] <= 1.0:
        raise ValueError("Two-way coupling: the relaxation factor must be above 0 and at most 1.")
    for key, unit in (("E_table", "GPa"), ("alpha_table", "1/K")):
        tab = [[float(a), float(b)] for a, b in (c[key] or [])]
        if tab:
            ts = [a for a, _ in tab]
            if any(t2 <= t1 for t1, t2 in zip(ts, ts[1:])):
                raise ValueError(f"Two-way coupling: the temperatures of the {key.split('_')[0]}(T) table must rise "
                                 "from row to row.")
            if key == "E_table" and any(b <= 0 for _, b in tab):
                raise ValueError("Two-way coupling: every E in the E(T) table must be positive (GPa).")
        c[key] = tab
    c["rho_beta"], c["k_beta"], c["t0"] = float(c["rho_beta"]), float(c["k_beta"]), float(c["t0"])
    return c


def depends_on_T(st) -> bool:
    """A material property of the study changes with temperature."""
    c = getattr(st, "coupling", None) or {}
    return bool(float(c.get("rho_beta") or 0) or float(c.get("k_beta") or 0) or c.get("E_table")
                or c.get("alpha_table"))


def is_twoway(st) -> bool:
    """The study is solved by the two-way coupled solvers: a Coupled study with 'Two-way coupling' on (on by
    default when a property depends on temperature)."""
    if getattr(st, "type", "") != "thermal_stress":
        return False
    c = getattr(st, "coupling", None) or {}
    on = c.get("on")
    return bool(depends_on_T(st) or c.get("deform") or st.transient) if on is None else bool(on)


def issues(st) -> list:
    """What stops a two-way coupled run (plain words for the preflight)."""
    out = []
    if st.type != "thermal_stress":
        return out
    c = getattr(st, "coupling", None) or {}
    if (depends_on_T(st) or c.get("deform") or st.transient) and c.get("on") is False:
        out.append("A property depends on temperature (or the deformed shape is fed back, or the study is solved over "
                   "time): this needs the two-way coupled solve - switch 'Two-way coupling' on (Thermal Properties), or remove the temperature "
                   "dependence.")
    if not is_twoway(st):
        return out
    try:
        settings(st)
    except ValueError as e:
        out.append(str(e))
    from .model import has_body_materials, ELECTRIC_LOADS
    if has_body_materials(st):
        out.append("Two-way coupling needs one material for all bodies.")
    if st.ortho or st.element == "hex" or st.tcr or st.contact_pairs or st.fsi or st.adaptive:
        out.append("Two-way coupling runs on plain tetrahedra with one isotropic material: switch composite, hexahedra, "
                   "contact, contact resistance, flow coupling and adaptive refinement off.")
    if any(l.kind == "pressure_field" for l in st.loads):
        out.append("Two-way coupling: a flow pressure field is not taken - use forces / pressures.")
    if c.get("deform") and st.transient:
        out.append("Two-way coupling: the deformed shape is fed back in steady studies only (switch 'Over time' "
                   "or 'Deformed shape fed back' off).")
    el = [l for l in st.loads if l.kind in ELECTRIC_LOADS]
    if el and not any(l.kind == "voltage" for l in el):
        out.append("Give a voltage to at least one face (the electrical reference).")
    return out


# review 2026-12-24: steady Joule heat with no way out has no steady state; without thermal loads scikit-fem then
# skipped the current (the part at its uniform temperature) while Elmer solved it - different outputs. run() refuses
# it before either solver starts, as the one-way chain does (solvers.run_thermal_stress); the window's preflight says
# the same words for every Coupled study (gui/structural_ws.py), so issues() does not repeat them
JOULE_TRAPPED = ("Joule heating needs a temperature or convection condition that carries the heat away (or solve "
                 "over time: Thermal Properties > Over time).")


def joule_trapped(st) -> bool:
    """A steady study with Joule heat and no temperature / convection condition to carry it away."""
    from .model import ELECTRIC_LOADS
    return (any(l.kind in ELECTRIC_LOADS for l in st.loads) and not st.transient
            and not any(l.kind in ("temperature", "convection") for l in st.loads))


# ------------------------------------------------------------------------------------- material laws (shared)
def resist_factor(c, T):
    """1 + beta (T - T0): rho(T) / rho0 = sigma0 / sigma(T)."""
    return 1.0 + c["rho_beta"] * (np.asarray(T, float) - c["t0"])


def sigma_of(c, sigma0, T):
    """Electrical conductivity S/m at T (NaN where the resistivity law gives rho <= 0)."""
    f = resist_factor(c, T)
    return np.where(f > 0, sigma0 / np.where(f > 0, f, 1.0), np.nan)


def k_of(c, k0, T):
    """Thermal conductivity W/(m K) at T (NaN where it would be <= 0)."""
    f = 1.0 + c["k_beta"] * (np.asarray(T, float) - c["t0"])
    return np.where(f > 0, k0 * f, np.nan)


def E_of(c, E0_gpa, T):
    """Young's modulus GPa at T: the table, linear between its rows and held at the end values outside; else E0."""
    tab = c["E_table"]
    if not tab:
        return np.full(np.shape(T), float(E0_gpa))
    t, e = np.array(tab, float).T
    return np.interp(np.asarray(T, float), t, e)


def eps_th(c, alpha0, tref, T):
    """Thermal strain integral_{tref}^{T} alpha(s) ds; alpha(T) is the table (linear between rows, held outside),
    else the constant alpha0."""
    T = np.asarray(T, float)
    tab = c["alpha_table"]
    if not tab:
        return alpha0 * (T - tref)
    return _A(tab, T) - _A(tab, np.array(float(tref)))


def _A(tab, T):
    """Antiderivative of the piecewise-linear (held at the ends) alpha(T), zero at the first table temperature."""
    t, a = np.array(tab, float).T
    if len(t) == 1:
        return a[0] * (T - t[0])
    F = np.concatenate([[0.0], np.cumsum(0.5 * (a[1:] + a[:-1]) * np.diff(t))])
    out = np.where(T <= t[0], a[0] * (T - t[0]), 0.0)
    out = np.where(T >= t[-1], F[-1] + a[-1] * (T - t[-1]), out)
    i = np.clip(np.searchsorted(t, T) - 1, 0, len(t) - 2)
    s = (a[i + 1] - a[i]) / (t[i + 1] - t[i])
    x = T - t[i]
    inner = F[i] + a[i] * x + 0.5 * s * x * x
    return np.where((T > t[0]) & (T < t[-1]), inner, out)


def alpha_secant(c, alpha0, tref, T):
    """Mean (secant) coefficient from tref: eps_th(T) / (T - tref) (alpha(tref) at tref) - the form Elmer takes."""
    T = np.asarray(T, float)
    d = T - tref
    near = np.abs(d) < 1e-9
    a_ref = (np.interp(tref, *np.array(c["alpha_table"], float).T) if c["alpha_table"] else alpha0)
    return np.where(near, a_ref, eps_th(c, alpha0, tref, T) / np.where(near, 1.0, d))


def frame_every(n) -> int:
    """Steps between saved frames over time: about 60 frames, and a divisor of n so the last step is a frame (the same
    rule in both solvers, so their frames are at the same times)."""
    n = max(int(n), 1)
    e = max(n // 60, 1)
    while n % e:
        e -= 1
    return e


# ------------------------------------------------------------------------------------- solvers
def available():
    """The installed two-way solvers."""
    import importlib.util
    out = []
    if importlib.util.find_spec("skfem") is not None:
        out.append("scikit-fem")
    try:
        from .run_elmer import available as _ea
        if _ea():
            out.append("Elmer")
    except Exception:  # noqa: BLE001
        pass
    return out


MODULES = {"scikit-fem": "solverstudio.modules.structural.mp_skfem",
           "Elmer": "solverstudio.modules.structural.mp_elmer"}


def run(name, study, mesh, workdir, log=None):
    """One solver's coupled solve -> StructResult (temp, volt, disp, vm, reaction, joule_w, current_a, coupling)."""
    from .common import run_child
    settings(study)                                     # refuse bad values before a child is started
    if joule_trapped(study):
        raise ValueError(JOULE_TRAPPED)
    return run_child(MODULES[name], study, mesh.path, workdir, log=log)


def not_converged(results) -> list:
    """[(solver, message)] of the results whose coupled iteration did not converge."""
    return [(r.solver, (r.coupling or {}).get("message", "not converged")) for r in results
            if r.coupling is not None and not r.coupling.get("converged", False)]


def summary(st) -> str:
    """One line for the study tree."""
    c = settings(st)
    bits = []
    if c["rho_beta"]:
        bits.append(f"rho(T) beta {c['rho_beta']:g} /K")
    if c["k_beta"]:
        bits.append(f"k(T) {c['k_beta']:g} /K")
    if c["E_table"]:
        bits.append(f"E(T) {len(c['E_table'])} rows")
    if c["alpha_table"]:
        bits.append(f"alpha(T) {len(c['alpha_table'])} rows")
    if c["deform"]:
        bits.append("deformed shape fed back")
    head = "Two-way coupling" + (" over time" if st.transient else "")
    return f"{head}: {', '.join(bits) or 'no temperature-dependent property'}; up to {c['iterations']} iterations, " \
           f"tolerance {c['tol']:g}"
