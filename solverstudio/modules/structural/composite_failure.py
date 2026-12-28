"""First-failure check of an orthotropic (composite) part from the stresses in material axes.

Strengths (MPa, all positive) in the study's ortho dict:
    Xt, Xc   tension / compression along the fibre (axis 1)
    Yt, Yc   tension / compression across the fibre in the plane of the ply (axis 2)
    S12      shear along the fibre in the plane of the ply
and, when they are known (0 = the value of a unidirectional ply, which is the same in every direction across its fibres):
    Zt, Zc   tension / compression through the thickness (axis 3); 0 = Yt, Yc. A fabric needs them: it is far weaker
             across its plane than in it (issues() asks for them)
    S13      shear 13; 0 = S12
    S23      shear 23, across the fibres; 0 = sqrt(Yt Yc / 3) for Tsai-Wu and Yt for the maximum-stress rule, never more
             than the other shear strengths
Criteria (ortho["criterion"]):
    tsai_wu     F1 s1 + F2 s2 + F3 s3 + F11 s1^2 + F22 s2^2 + F33 s3^2 + F44 t23^2 + F55 t13^2 + F66 t12^2
                + 2 F12 s1 s2 + 2 F13 s1 s3 + 2 F23 s2 s3 = 1
                F1 = 1/Xt - 1/Xc, F11 = 1/(Xt Xc) and so on, F44 = 1/S23^2, F55 = 1/S13^2, F66 = 1/S12^2,
                F12 = -0.5 sqrt(F11 F22), F13 = -0.5 sqrt(F11 F33), F23 = -0.5 sqrt(F22 F33)
    max_stress  each stress component against its own strength, no interaction
Interaction terms and automatic S23: S. Li, M. Xu, E. Sitnikova, "The Formulation of the Quadratic Failure Criterion for
Transversely Isotropic Materials", J. Compos. Sci. 6 (2022) 82, eqs. 6, 24, 25 (https://www.mdpi.com/2504-477X/6/3/82).
A ply that is the same in every direction across its fibres must fail at the same load however its axes 2 and 3 are
turned about the fibres; that needs F44 = 2 (F22 - F23) = 3 F22. Until 2026-12-25 S23 = 0 meant S12, and the same ply
under the same +40 / -40 MPa across its fibres had the strength ratio 1.41 with direction 2 along the stress and 1.98
with direction 2 turned by 45 degrees (AS4/3501-6). The maximum-stress rule: shear across the fibres is a tension and a
compression of the same size at 45 degrees, so it cannot be allowed more than Yt.
Result: the strength ratio R = factor by which the loads can grow before first failure (failure when R < 1), and the
failure index 1 / R that is plotted. For Tsai-Wu R is the positive root of a R^2 + b R - 1 = 0 (a = quadratic terms,
b = linear terms), so it is a true load factor, not the raw polynomial value.
This is a first-failure estimate for a homogenised part: no progressive damage, no delamination, no free-edge
effects. No strength values are built in - enter the supplier's or measured values.
"""
from __future__ import annotations

import numpy as np

CRITERIA = {"tsai_wu": "Tsai-Wu", "max_stress": "Maximum stress"}
STRENGTH_KEYS = ("Xt", "Xc", "Yt", "Yc", "S12")
MORE_KEYS = ("Zt", "Zc", "S13", "S23")          # 0 = the value of a unidirectional ply: strengths()
R_MAX = 1e6                      # strength ratio reported for an (almost) unloaded point


def has_strengths(o) -> bool:
    return bool(o) and all(float(o.get(k, 0) or 0) > 0 for k in STRENGTH_KEYS)


def strengths(o) -> dict:
    """The nine strengths the check uses, MPa: as typed, and a unidirectional ply's value for the ones left at 0."""
    f = {k: float(o.get(k, 0) or 0) for k in STRENGTH_KEYS + MORE_KEYS}
    f["Zt"], f["Zc"], f["S13"] = f["Zt"] or f["Yt"], f["Zc"] or f["Yc"], f["S13"] or f["S12"]
    across = ((min(f["Yt"], f["Yc"]), min(f["Zt"], f["Zc"])) if o.get("criterion") == "max_stress" else
              (np.sqrt(f["Yt"] * f["Yc"] / 3), np.sqrt(f["Zt"] * f["Zc"] / 3)))
    f["S23"] = f["S23"] or float(min(f["S12"], f["S13"], *across))
    return f


def issues(o) -> list:
    """What is still missing for the check (plain words, before the run). A unidirectional ply has E2 = E3; more than a
    quarter apart is a fabric, wood or a homogenised stack, whose strengths through the thickness are not Yt, Yc and S12."""
    missing = [k for k in ("Zt", "Zc", "S13") if not float(o.get(k, 0) or 0) > 0]
    e2, e3 = float(o["E2"]), float(o["E3"])
    if not has_strengths(o) or not missing or max(e2, e3) <= 1.25 * min(e2, e3):
        return []
    return [f"Composite: this material differs between directions 2 and 3 (E2 {e2:g}, E3 {e3:g} GPa), so the strength "
            f"check also needs {', '.join(missing)}: how strong it is through its thickness (Zt tension, Zc compression) "
            "and against sliding between its layers (S13). A fabric is far weaker there than in its plane. Enter them in "
            "the Composite panel, or set all strengths to 0 to run without the check."]


def material_stress(sig, o):
    """Rotate global stress tensors (N, 3, 3) into material axes (1 = fibre)."""
    from .ortho import axes
    R = axes(o)
    return np.einsum("ip,npq,jq->nij", R, np.asarray(sig, float), R)


def strength_ratio(sig_mat, o):
    """Strength ratio R (N,) for stresses in material axes (N, 3, 3), MPa."""
    s = np.asarray(sig_mat, float)
    Xt, Xc, Yt, Yc, S12, Zt, Zc, S13, S23 = strengths(o).values()
    s1, s2, s3 = s[:, 0, 0], s[:, 1, 1], s[:, 2, 2]
    t23, t13, t12 = s[:, 1, 2], s[:, 0, 2], s[:, 0, 1]
    crit = o.get("criterion", "tsai_wu")
    if crit == "max_stress":
        idx = np.max(np.stack([np.where(s1 >= 0, s1 / Xt, -s1 / Xc), np.where(s2 >= 0, s2 / Yt, -s2 / Yc),
                               np.where(s3 >= 0, s3 / Zt, -s3 / Zc), np.abs(t12) / S12, np.abs(t13) / S13,
                               np.abs(t23) / S23]), axis=0)
        with np.errstate(divide="ignore"):
            return np.minimum(1.0 / idx, R_MAX)             # (a stress that is not a number stays one)
    if crit != "tsai_wu":
        raise ValueError(f"Unknown failure criterion '{crit}'")
    x, y, z = s1 / np.sqrt(Xt * Xc), s2 / np.sqrt(Yt * Yc), s3 / np.sqrt(Zt * Zc)
    a = (0.5 * ((x - y) ** 2 + (y - z) ** 2 + (z - x) ** 2)       # F11 s1^2 + ... + 2 F23 s2 s3 with the terms above
         + (t12 / S12) ** 2 + (t13 / S13) ** 2 + (t23 / S23) ** 2)
    b = (1 / Xt - 1 / Xc) * s1 + (1 / Yt - 1 / Yc) * s2 + (1 / Zt - 1 / Zc) * s3
    # The surface is a paraboloid: a = 0 for a stress along x = y = z. There R = 1 / b in tension, and compression from
    # all sides never fails. The textbook root (-b + sqrt(b^2 + 4 a)) / (2 a) is 0 / 0 on that line: until 2026-12-25
    # such a tension (849, 49, 49 MPa on AS4/3501-6, exact ratio 0.71) counted as unloaded (ratio 1e6).
    d = np.sqrt(b * b + 4 * a)
    with np.errstate(divide="ignore", invalid="ignore"):
        R = np.where(b >= 0, 2.0 / (b + d), np.where(a > 0, (d - b) / (2 * a), np.where(a == 0, np.inf, np.nan)))
    return np.minimum(R, R_MAX)


def failure_index(nodes, tets, disp, o):
    """Nodal failure index 1 / R of a static solution (displacements -> stress with the orthotropic stiffness)."""
    from .ortho import C_tensor
    from .stress import nodal_stress
    sig, _ = nodal_stress(nodes, tets, disp, 1.0, 0.3, C_tensor(o))
    return 1.0 / strength_ratio(material_stress(sig, o), o)


def add_index(study, mesh, results) -> None:
    """The failure index of every solver's result (r.fidx) with the study as it was solved. solvers.run calls it: one place
    for the window, the mesh convergence check and the design study."""
    if study.type != "static" or getattr(mesh, "is_hex", False) or not has_strengths(study.ortho):
        return
    from . import laminate
    for r in results:
        if r.disp is not None and r.fidx is None:
            r.fidx = (laminate.failure_index(mesh, r.disp, study.ortho) if study.ortho.get("layup") else
                      failure_index(mesh.nodes, mesh.tets, r.disp, study.ortho))


def lowest_ratio(results):
    """The lowest strength ratio of all solvers, or None."""
    v = [1.0 / float(np.max(r.fidx)) for r in results if getattr(r, "fidx", None) is not None]
    return min(v) if v else None


def under_results(study, results) -> tuple:
    """(colour of the box: "bad" | "good" | "open", sentences) that say what a static result means for this part."""
    if not has_strengths(study.ortho):
        return "open", ["No strengths are entered (Composite), so this result does not say whether the part holds. The von "
                        "Mises stress is no measure of it: a composite is strong along its fibres and weak across them."]
    R = lowest_ratio(results)
    if R is None or not np.isfinite(R):
        return "open", ["The first failure could not be judged: no solver gave a usable stress."]
    say = ["First failure is predicted at " + (f"{R:.3g} times these loads" if R < 1000 else "more than 1000 times these "
           "loads") + (": the part fails before the full load is reached." if R < 1 else ".")
           + f" ({CRITERIA[study.ortho.get('criterion', 'tsai_wu')]}, lowest value of the solvers.)",
           "At sharp corners, fixtures and cut edges the value rises as the mesh gets finer: check it with Mesh Convergence."]
    if study.ortho.get("layup"):
        say.append("Not checked: plies that come apart (delamination).")
    if study.ortho.get("layup_kind") == "torisphere":
        # M. Muscat, D. Camilleri, Comparison between different design approaches to prevent buckling of torispherical heads
        # under internal pressure, Int. J. Pressure Vessels and Piping 108-109 (2013) 61-66 (abstract)
        say.append("Not checked either: the knuckle of such a dome is squeezed round its circumference by a pressure inside, "
                   "and a thin one can buckle.")
    return ("bad" if R < 1 else "good"), say
