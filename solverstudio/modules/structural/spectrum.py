"""Response spectrum (shock) analysis: the problem definition shared by the solver adapters and the post-processing
that is the same for every solver (sources: docs/research_response_spectrum.md, sections quoted as RS n).

The fixtures are the base. The base moves with the acceleration a_g(t) along a unit direction d; relative to the base
the free dofs obey M_II u'' + K_II u = -(M r)_I a_g, where r is the rigid-body translation along d (1 in every dof of
that component, the fixtures included) - the full consistent mass matrix, so the coupling M_ID r_D of the free dofs to
the moving fixed dofs is part of the load (RS 3). With mass-normalised modes (phi^T M phi = 1):

    participation factor     Gamma_i = phi_i^T (M r)_I                   (Irvine eq. 3-4, CalculiX eq. 522; RS 1, 4)
    effective modal mass     m_eff,i = Gamma_i^2                         (Irvine eq. 5; CalculiX "defined by Pi^2")
    peak modal coordinate    q_i = Gamma_i Sa(f_i) / w_i^2               (Wilson 15.2: Sa = w^2 y_max, RS 2)

and every result of mode i is q_i times that result of phi_i (displacement, stress components, support reaction).
Combination over the modes, for each result component separately (RS 2):
    SRSS  R = sqrt(sum_i R_i^2)
    CQC   R = sqrt(sum_i sum_j R_i rho_ij R_j),  rho_ij = 8 z^2 (1 + r) r^1.5 / ((1 - r^2)^2 + 4 z^2 r (1 + r)^2),
          r = w_i / w_j <= 1 (Wilson eq. 15.10, Der Kiureghian; equal damping z in every mode).
The von Mises stress is that of the combined stress components (Ansys Mechanical: "Equivalent stress is a derived
stress calculated using component stresses", RS 5). Three directions (the same spectrum along X, Y and Z): the
directional results are combined by SRSS (Wilson eq. 15.17, RS 2). Missing mass (optional): the part of the mass the
computed modes leave out responds statically to the zero-period acceleration (the spectrum's value at its last
frequency), u_mm = (K^-1 (M r) - sum_i phi_i Gamma_i / w_i^2) Sa_ZPA, combined with the modal result by SRSS (Ansys
theory 15.7.16: "in phase with the imposed acceleration but out of phase with the modal responses", RS 5).

Every solver computes its own modes, participation factors, effective masses, modal support reactions and the static
field under a unit base acceleration (scikit-fem run_skfem.spectrum_modes, FEniCSx fenicsx_wsl.spectrum, CalculiX
run_calculix.spectrum_run - CalculiX's participation factors and effective masses are the ones it prints itself).
"""
from __future__ import annotations

import numpy as np

G_MM = 9806.65                                   # 1 g in mm/s^2 (standard gravity)
UNITS = {"g": ("g", G_MM), "ms2": ("m/s²", 1000.0)}
MODES_MIN, MODES_MAX, MODES_LIMIT = 6, 100, 200
MASS_WARN = 0.90                                  # effective mass captured below this: warn, offer more modes (Irvine)
SOLVER_KEYS = ("rs_f", "rs_phi", "rs_gam", "rs_meff", "rs_mtot", "rs_react", "rs_static", "rs_sreact")
COMBINE = {"srss": "SRSS (square root of the sum of the squares)", "cqc": "CQC (Der Kiureghian)"}


def table(study):
    """(n, 2) array [f Hz, Sa in the study's unit] of the spectrum, or None."""
    t = getattr(study, "rs_table", None) or []
    if not len(t):
        return None
    return np.asarray(t, float).reshape(-1, 2)


def scale(study):
    """mm/s^2 per unit of the spectrum table."""
    return UNITS.get(getattr(study, "rs_unit", "g"), UNITS["g"])[1]


def sa_value(tab, f):
    """Sa(f) from the table: straight lines on log-log axes between the points (as the PSD table, harmonic.psd_value;
    Ansys theory 15.7.5 "log-log interpolation"), linear where a value is 0; outside the table the end values are held
    (my choice - no source states it; modes outside the table are listed in the results)."""
    t = np.asarray(tab, float)
    f = np.atleast_1d(np.asarray(f, float))
    out = np.empty_like(f)
    out[f <= t[0, 0]] = t[0, 1]
    out[f >= t[-1, 0]] = t[-1, 1]
    for (f0, s0), (f1, s1) in zip(t[:-1], t[1:]):
        # both ends included: a frequency exactly on an inner table point was in no segment and kept the
        # uninitialised value of np.empty_like (review 2026-12-24)
        sel = (f >= f0) & (f <= f1)
        if not sel.any() or f1 <= f0:
            continue
        x = f[sel]
        if f0 > 0 and s0 > 0 and s1 > 0:
            out[sel] = s0 * np.exp(np.log(s1 / s0) * np.log(x / f0) / np.log(f1 / f0))
        else:
            out[sel] = s0 + (s1 - s0) * (x - f0) / (f1 - f0)
    return out


def directions(study):
    """Unit excitation directions: [d] for one direction, or X, Y, Z (combined by SRSS afterwards)."""
    if getattr(study, "rs_three", False):
        return [np.eye(3)[k] for k in range(3)]
    d = np.asarray(getattr(study, "rs_dir", None) or [0.0, 1.0, 0.0], float)
    return [d / np.linalg.norm(d)]


def mode_rule(study):
    """(fixed count or 0, cut-off Hz, minimum, maximum): automatic = every mode up to the spectrum's last frequency."""
    n = int(getattr(study, "rs_modes", 0) or 0)
    t = table(study)
    top = float(t[-1, 0]) if t is not None else 0.0
    return (min(n, MODES_LIMIT), top, MODES_MIN, MODES_MAX)


def modes_to_use(freqs, study):
    """How many of a solver's lowest modes the combination takes, and whether more must be computed first."""
    fixed, cut, lo, hi = mode_rule(study)
    f = np.sort(np.asarray(freqs, float))
    if fixed:
        return min(fixed, len(f)), len(f) < fixed
    n = int(np.sum(f <= cut))
    more = n == len(f) and len(f) < hi
    return int(min(max(n, lo), hi, len(f))), more


def rho_cqc(f, zeta):
    """Der Kiureghian's cross-modal coefficients for equal damping (Wilson eq. 15.10), (n, n), 1 on the diagonal."""
    w = np.asarray(f, float)
    a, b = np.minimum.outer(w, w), np.maximum.outer(w, w)
    r = np.where(b > 0, a / np.where(b > 0, b, 1.0), 1.0)
    z = float(zeta)
    den = (1 - r * r) ** 2 + 4 * z * z * r * (1 + r) ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        rho = np.where(den > 0, 8 * z * z * (1 + r) * r ** 1.5 / den, 1.0)
    return np.clip(rho, 0.0, 1.0)


def combine(R, f, zeta, method):
    """Combine peak modal values R (n_modes, ...) over the modes: SRSS or CQC -> (...), >= 0."""
    R = np.asarray(R, float)
    if R.shape[0] == 0:
        return np.zeros(R.shape[1:])
    if method == "cqc":
        rho = rho_cqc(f, zeta)
        flat = R.reshape(R.shape[0], -1)
        s = np.einsum("ik,ik->k", flat, rho @ flat)
        return np.sqrt(np.maximum(s, 0.0)).reshape(R.shape[1:])
    return np.sqrt(np.sum(R * R, axis=0))


def part_mass(study, mesh):
    """Mass of the part (t): density x volume of every tetrahedron (straight-edged: the corner volume), each body
    with its own material. The effective mass captured is given as a share of this ("at least 90% of the actual
    mass", Irvine, RS 1) - the same denominator for every solver."""
    from .model import body_material, has_body_materials
    X = mesh.nodes[mesh.tets[:, :4]]
    vol = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6.0
    if not has_body_materials(study):
        return float(vol.sum()) * study.material["density"] * 1e-12
    rho = np.array([body_material(study, int(b))["density"] for b in mesh.tet_body], float) * 1e-12
    return float(np.sum(vol * rho))


def _groups(study, mesh):
    """(tets, E MPa, nu) per material: the whole mesh, or one group per body with its own material."""
    from .model import body_material, has_body_materials
    if not has_body_materials(study):
        m = study.material
        return [(mesh.tets, m["E"] * 1000.0, m["nu"])]
    out = []
    for b in sorted({int(x) for x in mesh.tet_body}):
        mb = body_material(study, b)
        out.append((mesh.tets[mesh.tet_body == b], mb["E"] * 1000.0, mb["nu"]))
    return out


_IDX = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0))


def _comp6(nodes, tets, u, E, nu):
    from .stress import nodal_stress
    S, _vm = nodal_stress(nodes, tets, u, E, nu)
    return np.stack([S[:, i, j] for i, j in _IDX], axis=1)          # (N, 6): xx yy zz xy yz zx


def vm6(s):
    """von Mises stress of (..., 6) stress components."""
    return np.sqrt(np.maximum(0.5 * ((s[..., 0] - s[..., 1]) ** 2 + (s[..., 1] - s[..., 2]) ** 2
                                     + (s[..., 2] - s[..., 0]) ** 2)
                              + 3 * (s[..., 3] ** 2 + s[..., 4] ** 2 + s[..., 5] ** 2), 0.0))


def finish(study, mesh, r):
    """Post-processing after a solver ran (the same for every solver), from its own modes, participation factors,
    modal reactions and static field: peak modal responses, the combination (SRSS / CQC), the missing mass, the three
    directions. Sets r.disp (combined displacement components, mm), r.vm (von Mises of the combined stress components,
    MPa), r.reaction (combined support reaction components, N) and the result tables in r.shock."""
    s = r.shock
    f = np.asarray(s["rs_f"], float)
    n = len(f)
    w = 2 * np.pi * f
    phi = np.asarray(s["rs_phi"], float)                          # (n, N, 3)
    gam = np.asarray(s["rs_gam"], float).reshape(n, 3)
    meff = np.asarray(s["rs_meff"], float).reshape(n, 3)
    msolver = np.ravel(s["rs_mtot"])[:3].copy()                  # the solver's own total (CalculiX: as printed)
    mtot = part_mass(study, mesh)
    react = np.asarray(s["rs_react"], float).reshape(n, 3)
    tab = table(study)
    sc = scale(study)
    sa = sa_value(tab, f) * sc                                   # mm/s^2
    zpa = float(tab[-1, 1]) * sc
    z = float(study.rs_zeta)
    meth = study.rs_comb
    mm = bool(getattr(study, "rs_missing", False)) and "rs_static" in s
    groups = _groups(study, mesh)
    P = mesh.nodes
    # stress components of every mode shape, per material group (linear: mode i's stress = q_i x this)
    sphi = [np.stack([_comp6(P, t, phi[i], E, nu) for i in range(n)]) for t, E, nu in groups]   # (n, N, 6) each
    dirs = directions(study)
    U2, R2 = np.zeros((len(P), 3)), np.zeros(3)
    S2 = [np.zeros((len(P), 6)) for _ in groups]
    q_all, frac, mm_share = [], [], []
    for d in dirs:
        g = gam @ d                                              # participation factors along d (linear in r)
        md = meff @ (d * d) if np.allclose(np.abs(d), np.round(np.abs(d))) else g * g
        q = g * sa / np.maximum(w * w, 1e-300)                   # peak modal coordinates (mm sqrt(t))
        q_all.append(q)
        frac.append(float(np.sum(md)) / mtot if mtot > 0 else float("nan"))
        U = combine(q[:, None, None] * phi, f, z, meth)
        Rc = combine(q[:, None] * react, f, z, meth)
        Sc = [combine(q[:, None, None] * sp, f, z, meth) for sp in sphi]
        if mm:                                                   # missing mass: static remainder at the ZPA, SRSS
            st_d = np.tensordot(d, np.asarray(s["rs_static"], float), axes=(0, 0))      # (N, 3) per unit accel
            c = g / np.maximum(w * w, 1e-300)
            umm = (st_d - np.tensordot(c, phi, axes=(0, 0))) * zpa
            rmm = (np.asarray(s["rs_sreact"], float).reshape(3, 3).T @ d - c @ react) * zpa
            U = np.sqrt(U ** 2 + umm ** 2)
            Rc = np.sqrt(Rc ** 2 + rmm ** 2)
            Sc = [np.sqrt(a ** 2 + _comp6(P, t, umm, E, nu) ** 2) for a, (t, E, nu) in zip(Sc, groups)]
            mm_share.append(float(np.max(np.linalg.norm(umm, axis=1))))
        U2 += U ** 2                                             # directions: SRSS (Wilson 15.17)
        R2 += Rc ** 2
        for k in range(len(S2)):
            S2[k] += Sc[k] ** 2
    r.disp = np.sqrt(U2)
    r.reaction = np.sqrt(R2)
    vm = np.zeros(len(P))
    for (t, _E, _nu), s2 in zip(groups, S2):
        nodes_g = np.unique(t)
        vm[nodes_g] = np.maximum(vm[nodes_g], vm6(np.sqrt(s2))[nodes_g])
    r.vm = vm
    s.pop("rs_phi", None)                                        # the mode shapes are not kept after the combination
    s.pop("rs_static", None)
    s.update(rs_sa=sa, rs_q=np.array(q_all), rs_frac=np.array(frac), rs_mtot=np.array([mtot]), rs_msolver=msolver,
             rs_mm=np.array(mm_share), rs_zpa=np.array([zpa]),
             rs_out=np.array([float(x) for x in f if x < tab[0, 0] or x > tab[-1, 0]]))
    return r


def mode_table(study, r):
    """Rows (mode, f Hz, Gamma along each excited direction, effective mass t, share of the total mass %, Sa) for the
    results panel and the report; one Gamma / mass per direction (X, Y, Z when three)."""
    s = r.shock or {}
    f = np.asarray(s.get("rs_f", []), float)
    gam = np.asarray(s.get("rs_gam", np.zeros((0, 3))), float).reshape(-1, 3)
    meff = np.asarray(s.get("rs_meff", np.zeros((0, 3))), float).reshape(-1, 3)
    mtot = float(np.ravel(s.get("rs_mtot", [1.0]))[0]) or 1.0
    sa = np.asarray(s.get("rs_sa", np.zeros(len(f))), float) / scale(study)
    rows = []
    for i in range(len(f)):
        g, m = [], []
        for d in directions(study):
            gi = float(gam[i] @ d)
            g.append(gi)
            m.append(float(meff[i] @ (d * d)) if np.allclose(np.abs(d), np.round(np.abs(d))) else gi * gi)
        rows.append((i + 1, float(f[i]), g, m, [100.0 * x / mtot for x in m], float(sa[i])))
    return rows


def direction_label(study):
    if getattr(study, "rs_three", False):
        return "X, Y and Z (SRSS of the three)"
    d = directions(study)[0]
    for k, a in enumerate("XYZ"):
        if abs(abs(d[k]) - 1.0) < 1e-12:
            return ("-" if d[k] < 0 else "") + a
    return "(" + ", ".join(f"{x:.3g}" for x in d) + ")"


def issues(study):
    """What is wrong with the response spectrum set-up (empty = ready)."""
    out = []
    t = table(study)
    if t is None or len(t) < 2 or np.any(np.diff(t[:, 0]) <= 0) or t[0, 0] <= 0 or np.any(t[:, 1] < 0) \
            or not np.any(t[:, 1] > 0) or not np.all(np.isfinite(t)):
        out.append("Response spectrum: give at least two spectrum points with rising frequencies above 0 Hz and "
                   "accelerations of 0 or more (not all 0).")
    if not 0 < float(study.rs_zeta) < 1:
        out.append("Response spectrum: the damping ratio must be above 0 and below 100 % (the spectrum is the one for "
                   "this damping).")
    if not 0 <= int(study.rs_modes) <= MODES_LIMIT:
        out.append(f"Response spectrum: the number of modes must be 0 (automatic) to {MODES_LIMIT}.")
    if study.rs_comb not in COMBINE:
        out.append("Response spectrum: choose SRSS or CQC.")
    d = np.asarray(study.rs_dir or [0, 0, 0], float)
    if not getattr(study, "rs_three", False) and not (np.all(np.isfinite(d)) and np.linalg.norm(d) > 0):
        out.append("Response spectrum: give the direction of the base excitation.")
    if not study.fixtures:
        out.append("Response spectrum: add fixtures - they are the base that shakes.")
    if study.loads:
        out.append("Response spectrum: the base motion is the only load - remove the External Loads.")
    if study.ortho:
        out.append("Response spectrum: orthotropic / laminate materials are not available for this study (isotropic "
                   "materials only).")
    return out
