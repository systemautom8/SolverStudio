"""CalculiX (ccx) adapter: static, frequency, buckling, steady thermal.

ccx runs natively on Windows when the Windows solver pack has it (conda-forge calculix 2.24, core/native.py), else
in WSL (Ubuntu's calculix-ccx 2.21). Independent of the other adapters where it matters: pressure, gravity and
convection use CalculiX's own *DLOAD / *FILM element-face loads; reactions and heat flows are CalculiX's own
*NODE PRINT totals. A uniform traction ("force" load) or face heat is applied as consistent nodal loads: the integrals
of the shape functions over the 6-node (curved) surface triangles (mesher.tri6_integrals).

    python -m solverstudio.modules.structural.run_calculix job.json
"""
from __future__ import annotations

import os
import re
import shutil
import sys

import numpy as np

from ...core import native, wsl
from .common import load_job, face_tri6, face_node_ids, throughput
from .model import mm_units, plastic_params

# Single-threaded on purpose: CalculiX 2.21 (Ubuntu package) with OMP/stiffness/SPOOLES all at 8 threads returned
# silently wrong displacements in 2 of 10 identical runs (0.1176 and 0.2055 mm instead of 0.2006, found by the
# cross-check 2026-12-05); 1 thread was correct in every repeat. The Windows build is run the same way.
CCX_ENV = {"OMP_NUM_THREADS": "1", "CCX_NPROC_STIFFNESS": "1", "CCX_NPROC_EQUATION_SOLVER": "1",
           "CCX_NPROC_RESULTS": "1"}


def available():
    """CalculiX is installed: the Windows-native build of the solver pack, or ccx in WSL."""
    return native.has("calculix") or wsl.has("ccx")


def thin_frd(path, every, n_steps):
    """Keep every k-th displacement block (and the last) of a transient .frd - the awk filter of the WSL path in
    Python: lines before the first step block, the blocks k with k % every == 0 or k == n_steps, and the end line."""
    out, k, keep = [], 0, True
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("    1PSTEP"):
                k += 1
                keep = (k % every == 0) or k == n_steps
            if k == 0 or keep or line.startswith(" 9999"):
                out.append(line)
    with open(path + ".thin", "w", encoding="latin-1") as fh:
        fh.writelines(out)
    os.replace(path + ".thin", path)


SINGULAR = "matrix found to be singular"        # SPOOLES' words, in spooles.out


def run_ccx(deck="job", thin=None, timeout=None, cwd=None):
    """Run CalculiX on <deck>.inp in the folder `cwd` (default: the current folder); <deck>.dat / .frd and ccx.log
    end up there. Returns (ok, log text, solver note). thin=(every, n_steps): thin the .frd of a transient run
    afterwards. Code that runs inside the window's own process passes cwd instead of os.chdir: the working folder
    belongs to the whole process, and solvers and studies run side by side in threads."""
    wd = os.path.abspath(cwd) if cwd else os.getcwd()

    def at(name):
        return os.path.join(wd, name)
    exe = native.path("calculix")
    if exe:
        if os.path.exists(at("spooles.out")):           # (an earlier run's)
            os.remove(at("spooles.out"))
        try:
            r = native.run([exe, "-i", deck], cwd=wd, timeout=timeout, extra_env=CCX_ENV)
        except OSError as e:
            return False, f"*ERROR CalculiX (Windows build) did not start: {e}", "native"
        log = (r.stdout or "") + (r.stderr or "")
        if r.returncode and os.path.exists(at("spooles.out")):      # its equation solver gives its reason only there
            with open(at("spooles.out"), encoding="latin-1") as fh:
                if SINGULAR in fh.read():
                    log += f"\n*ERROR in the equation solver: {SINGULAR}\n"
        if r.returncode and "*ERROR" not in log:       # it stopped without a reason (what it last wrote may be lost)
            log += (f"\nCalculiX ended without giving a reason: exit code {r.returncode} (0x{r.returncode & 0xffffffff:08x}); "
                    "the lines above are the last it wrote, perhaps not the last it reached.\n")
        with open(at("ccx.log"), "w", encoding="latin-1", errors="replace") as fh:
            fh.write(log)
        ok = r.returncode == 0 and os.path.exists(at(deck + ".dat"))
        if ok and thin and os.path.exists(at(deck + ".frd")):
            thin_frd(at(deck + ".frd"), *thin)
        return ok, log, "native"
    distro = wsl.distro_for("ccx")
    if not distro:
        raise SystemExit("CalculiX (ccx) is not installed: neither the Windows solver pack nor WSL has it")
    here = wsl.path(wd)
    envs = " ".join(f"{k}={v}" for k, v in CCX_ENV.items())
    awk = ""
    if thin:
        awk = ("awk -v e=%d -v n=%d '/^    1PSTEP/{k++; keep=(k%%e==0||k==n)} k==0||keep||/^ 9999/' %s.frd "
               "> %s.thin && mv %s.thin %s.frd; " % (thin[0], thin[1], deck, deck, deck, deck))
    r = wsl.native_run(distro, here, f"export {envs}; ccx -i {deck} > ccx.log 2>&1; rc=$?; {awk}echo rc=$rc",
                       inputs=(deck + ".inp",), timeout=timeout)
    if os.path.exists(at("ccx.log")):
        with open(at("ccx.log"), encoding="latin-1") as fh:
            log = fh.read()
    else:
        log = r.stdout
    return "rc=0" in r.stdout, log, "wsl"

# C3D10 / C3D4 face numbering (CalculiX manual): F1 = 1-2-3, F2 = 1-4-2, F3 = 2-4-3, F4 = 3-4-1
FACES = ((0, 1, 2), (0, 3, 1), (1, 3, 2), (2, 3, 0))


def _face_lookup(tets):
    lut = {}
    for e, t in enumerate(tets[:, :4]):
        for k, f in enumerate(FACES):
            lut[tuple(sorted(int(t[i]) for i in f))] = (e + 1, k + 1)
    return lut


HELD = {}      # "mask": (N,3) bool - dofs held by fixtures (filled by write_inp, used for the reaction sum)
#                "load": (3,) the part of the applied loads that acts directly on held dofs (see _load_on_held)
HELD_HEAT = {}  # thermal: held set name -> W applied directly on its nodes (filled by write_inp, used by the reader)
HELD_FILM = []  # thermal: (held set name, its nodes, face triangles, h W/(mm^2 K), ambient) of convection faces there
HELD_CAP = {}   # transient thermal: "sets" = {held set name: its nodes}, "stored" = function(dT) -> J of every node
HARM = {}      # harmonic: "model" = deck lines up to the steps, "loads" = the load lines (filled by write_inp)


def _load_on_held(st, mesh, held, nf):
    """The part of the applied loads whose consistent nodal forces fall on dofs that a fixture holds, summed (3,).

    CalculiX's RF at a held dof is the internal force only: a load applied directly on a held node (the edge where
    a pressure face meets a fixed face) goes into the support without appearing in RF, so the RF total is short by
    exactly this amount (0.6 % on a slender part, several % on a short, coarsely meshed one - enough to make a
    correct result look as if the solvers disagreed). The support reaction is RF minus this vector.
    Consistent nodal forces: 6-node face - a third of the face load on each mid-side node, none on the corners;
    3-node face - a third on each corner; 10-node tetrahedron body force - corners -1/20, mid-side nodes 1/5 of the
    element's weight; 4-node - a quarter each. `nf` holds the nodal forces of the "force" loads (already built).
    Pressure: CalculiX integrates it over the face's own (curved, 6-node) triangles - so is the part on held nodes
    (mesher.tri6_integrals; flat triangles: the thirds above). Nonlinear studies too (review 2026-12-24: their
    reaction left the load on held nodes out, while Kratos' REACTION has it): exact for the dead loads (*CLOAD, GRAV);
    a pressure with large deflection follows the deformed face and is taken here on the undeformed one."""
    if getattr(mesh, "is_hex", False) or st.type not in ("static", "contact", "nonlinear"):
        return None                                  # tetrahedra; the study types whose reaction the verdict compares
    from ...core.mesher import tri6_integrals
    P = mesh.nodes
    quad = mesh.quadratic
    f = np.array(nf, float)
    for ld in st.loads:
        if ld.kind in ("pressure", "pressure_field"):
            t6 = face_tri6(mesh, ld.faces)
            t3 = mesh.face_tris(ld.faces)
            if ld.kind == "pressure":
                p = np.full(len(t3), float(ld.value))
            else:
                pn = np.asarray(st.pfield, float) * ld.value
                p = pn[t6[:, 3:6]].mean(axis=1) if quad else pn[t3].mean(axis=1)
            # int N_i n dA of every node of the face triangles (outward area vectors), pushed into the face
            np.add.at(f, t6, -p[:, None, None] * tri6_integrals(P, t6, normal=True))
        elif ld.kind == "gravity":
            d = np.asarray(ld.direction, float)
            g = d / np.linalg.norm(d) * ld.value * 1000.0                                # mm/s^2
            from .model import element_materials, has_body_materials
            # the densities of the deck: each body its own where write_inp gives each body a material (contact, or
            # several materials in a linear isotropic study), else the study material's everywhere
            if st.type == "contact" or (has_body_materials(st) and not st.ortho and st.type != "nonlinear"):
                rho = element_materials(st, mesh)["rho"]
            else:
                rho = np.full(len(mesh.tets), mm_units(st.material)[2])
            T = mesh.tets
            X = P[T[:, :4]]
            vol = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6.0
            w = (rho * vol)[:, None] * g[None, :]
            if quad:
                for j in range(4):
                    np.add.at(f, T[:, j], -w / 20.0)
                for j in range(4, 10):
                    np.add.at(f, T[:, j], w / 5.0)
            else:
                for j in range(4):
                    np.add.at(f, T[:, j], w / 4.0)
    return np.where(held, f, 0.0).sum(axis=0)


def _film_heat(P, t, T, h, amb):
    """W entering each node through the convection faces t (6-node, curved, or 3-node): int N_i h (amb - T) dA with
    CalculiX's own points on such a face (three; one on a 3-node face), so that it is the share it solved with (the
    7-point rule left the balance of a coarse linear mesh open; 2026-12-24)."""
    if t.shape[1] == 6:
        L, w = np.full((3, 3), 1 / 6) + 0.5 * np.eye(3), np.full(3, 1 / 6)
    else:
        L, w = np.full((1, 3), 1 / 3), np.array([0.5])
    out = np.zeros(len(P))
    D = np.array([[-1.0, 1, 0], [-1, 0, 1]])                       # dL/dxi, dL/deta
    for l_, w_ in zip(L, w):
        if t.shape[1] == 6:
            pr = [(0, 1), (1, 2), (2, 0)]
            N = np.r_[l_ * (2 * l_ - 1), [4 * l_[i] * l_[j] for i, j in pr]]
            dN = np.c_[D * (4 * l_ - 1), np.array([4 * (D[:, i] * l_[j] + D[:, j] * l_[i]) for i, j in pr]).T]
        else:
            N, dN = l_, D
        g = np.einsum("kn,mnx->kmx", dN, P[t])
        dA = np.linalg.norm(np.cross(g[0], g[1]), axis=1) * w_
        q = h * (amb - T[t] @ N) * dA
        for j in range(t.shape[1]):
            np.add.at(out, t[:, j], q * N[j])
    return out


def _capacity(st, mesh, near):
    """Function(dT) -> J taken up by every node when the nodal temperatures rise by dT: int rho c N_i (sum N_j dT_j) dV
    over the elements that touch the nodes `near`. At CalculiX's own integration points (4 in a 10-node element, 1 in a
    4-node one; its printed flows give them to 1e-7), so that it is the share it solved with: the exact integral left
    0.5 % of the heat of a suddenly heated face open on a coarse linear mesh (2026-12-25)."""
    from .model import element_materials
    m_ = element_materials(st, mesh)
    P, T = mesh.nodes, mesh.tets
    hit = np.zeros(len(P), bool)
    hit[near] = True
    e = np.nonzero(hit[T].any(axis=1))[0]
    T, rc = T[e], (m_["dens"] * m_["cp"])[e] * 1e-9                    # J/(mm^3 K)
    dL = np.array([[-1, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    if T.shape[1] == 10:
        from ...core.mesher import TET10_EDGES
        a = (5 - 5 ** 0.5) / 20
        L, W = np.full((4, 4), a) + (1 - 4 * a) * np.eye(4), 1 / 24
        N = np.array([L[:, i] * (2 * L[:, i] - 1) for i in range(4)] +
                     [4 * L[:, i] * L[:, j] for i, j in TET10_EDGES]).T
        dN = np.array([(4 * L[:, i] - 1)[:, None] * dL[i] for i in range(4)] +
                      [4 * (L[:, i][:, None] * dL[j] + L[:, j][:, None] * dL[i]) for i, j in TET10_EDGES])
    else:
        N, dN, W = np.full((1, 4), 0.25), dL[:, None, :], 1 / 6
    dV = np.abs(np.linalg.det(np.einsum("nqa,enx->eqax", dN, P[T]))) * W * rc[:, None]

    def stored(dT):
        out = np.zeros(len(P))
        np.add.at(out, T, np.einsum("eq,qn->en", dV * (dT[T] @ N.T), N))
        return out
    return stored


def write_inp(st, mesh, path):
    from ...core.mesher import tri6_integrals
    P = mesh.nodes
    quad = mesh.quadratic
    E, nu, rho = mm_units(st.material)
    L = ["*HEADING", "SolverStudio", "*NODE, NSET=NALL"]
    L += [f"{i + 1}, {p[0]:.12e}, {p[1]:.12e}, {p[2]:.12e}" for i, p in enumerate(P)]
    etype = ("DC3D10" if quad else "DC3D4") if st.type == "thermal" else ("C3D10" if quad else "C3D4")
    L.append(f"*ELEMENT, TYPE={etype}, ELSET=EALL")
    # C3D10 node order: corners, then edges (1-2)(2-3)(3-1)(1-4)(2-4)(3-4) = mesher's canonical order
    L += [f"{k + 1}, " + ", ".join(str(int(x) + 1) for x in t) for k, t in enumerate(mesh.tets)]
    from .model import has_body_materials
    multi = st.type != "contact" and has_body_materials(st) and not st.ortho and st.type != "nonlinear"
    if st.type == "contact":
        _contact_materials(st, mesh, L)
    elif multi:
        _body_materials(st, mesh, L)                 # each body its own material, element set and section
    else:
        L += ["*MATERIAL, NAME=M1"]
    if st.type == "contact" or multi:
        pass
    elif st.type == "thermal":
        L += ["*CONDUCTIVITY", f"{st.conductivity * 1e-3:.9e}"]
        if st.transient:
            # Heat is in W here (conductivity W/(mm K), fluxes in W), so the capacity rho c must be J/(mm^3 K):
            # with rho in t/mm^3 (= 1e-12 x kg/m^3) the specific heat is cp x 1e3. (cp x 1e6, the mm-N-s-tonne
            # value, would be mJ and made heat diffuse 1000 x too slowly - caught by the TT1 benchmark.)
            L += ["*DENSITY", f"{st.material['density'] * 1e-12:.9e}", "*SPECIFIC HEAT", f"{st.cp * 1e3:.9e}"]
    else:
        if st.ortho:
            from .ortho import axes
            o = st.ortho
            g = [o[k] * 1000.0 for k in ("E1", "E2", "E3")] + [o["nu12"], o["nu13"], o["nu23"]] + \
                [o[k] * 1000.0 for k in ("G12", "G13", "G23")]
            L += ["*ELASTIC, TYPE=ENGINEERING CONSTANTS", ", ".join(f"{x:.9e}" for x in g[:8]), f"{g[8]:.9e}",
                  "*DENSITY", f"{rho:.9e}"]
        elif st.type == "nonlinear" and st.hyper:
            # CalculiX: U = C10 (I1bar - 3) + C01 (I2bar - 3) + (J - 1)^2 / D1
            from .model import hyper_params
            c10, c01, d1 = hyper_params(st)
            if c01:
                L += ["*HYPERELASTIC, MOONEY-RIVLIN", f"{c10:.9e}, {c01:.9e}, {d1:.9e}"]
            else:
                L += ["*HYPERELASTIC, NEO HOOKE", f"{c10:.9e}, {d1:.9e}"]
            L += ["*DENSITY", f"{rho:.9e}"]
        else:
            L += ["*ELASTIC", f"{E:.9e}, {nu:.9e}", "*DENSITY", f"{rho:.9e}"]
        if st.type == "dynamic" and (st.damp_alpha or st.damp_beta):
            L += [f"*DAMPING, ALPHA={st.damp_alpha:.9e}, BETA={st.damp_beta:.9e}"]
        if st.temp_field and st.type == "static":
            L += [f"*EXPANSION, ZERO={st.t_ref:.9e}", f"{st.alpha:.9e}"]
        if st.type == "nonlinear" and st.plastic and not st.hyper:
            sy, et, H = plastic_params(st, E)
            L += ["*PLASTIC", f"{sy:.9e}, 0.0", f"{sy + H * 1.0:.9e}, 1.0"]      # linear isotropic hardening
        if st.type == "creep":
            # Norton creep rate A q^n t^m in the units of creep.units() (main); with no *PLASTIC card CalculiX takes a
            # zero yield surface, i.e. pure creep (CalculiX manual, *CREEP)
            L += ["*CREEP, LAW=NORTON", f"{st.creep_A:.9e}, {st.creep_n:.9e}, {st.creep_m:.9e}"]
    if st.type == "contact" or multi:
        pass
    elif st.ortho and st.type != "thermal" and st.ortho.get("layup") and st.ortho.get("layup_kind") in (
            "cylinder", "sphere", "ellipsoid", "torisphere"):
        # plies wound on a cylinder: CalculiX's own cylindrical orientation (local 1 = radial, 2 = hoop, 3 = axial)
        # and, per ply, the fully anisotropic stiffness in those axes (a ply at an angle is not orthotropic there)
        from . import laminate
        tp = laminate.tet_ply(mesh, st.ortho)
        pa, za = laminate.cyl_axis(st.ortho)
        idx = ((0, 0, 0, 0), (0, 0, 1, 1), (1, 1, 1, 1), (0, 0, 2, 2), (1, 1, 2, 2), (2, 2, 2, 2), (0, 0, 0, 1),
               (1, 1, 0, 1), (2, 2, 0, 1), (0, 1, 0, 1), (0, 0, 0, 2), (1, 1, 0, 2), (2, 2, 0, 2), (0, 1, 0, 2),
               (0, 2, 0, 2), (0, 0, 1, 2), (1, 1, 1, 2), (2, 2, 1, 2), (0, 1, 1, 2), (0, 2, 1, 2), (1, 2, 1, 2))
        for k, Ck in enumerate(laminate.ply_tensors_rtz(st.ortho)):
            d = [float(Ck[i]) for i in idx]            # D1111, D1122, D2222, D1133, ... (CalculiX manual order)
            L += [f"*MATERIAL, NAME=MP{k + 1}", "*ELASTIC, TYPE=ANISO", ", ".join(f"{x:.9e}" for x in d[:8]),
                  ", ".join(f"{x:.9e}" for x in d[8:16]), ", ".join(f"{x:.9e}" for x in d[16:]),
                  "*DENSITY", f"{rho:.9e}"]
        if laminate.is_sphere(st.ortho) or laminate.is_dome(st.ortho):
            # on a sphere or a dome (normal, hoop, meridian): CalculiX has no spherical system - every element gets its own local axes (radial, hoop,
            # meridian at its centroid) through a *DISTRIBUTION
            _r, rh, th, _m = laminate.cyl_frames(st.ortho, mesh.nodes[mesh.tets[:, :4]].mean(axis=1))
            L += ["*DISTRIBUTION, NAME=DSPH", ", 1., 0., 0., 0., 1., 0."]
            L += [f"{k + 1}, " + ", ".join(f"{x:.12e}" for x in np.r_[rh[k], th[k]]) for k in range(len(rh))]
            L += ["*ORIENTATION, NAME=ORC", "DSPH"]
        else:
            L += ["*ORIENTATION, NAME=ORC, SYSTEM=CYLINDRICAL", ", ".join(f"{x:.9e}" for x in np.r_[pa, pa + za])]
        for k in range(len(laminate.plies(st.ortho))):
            ids = np.nonzero(tp == k)[0] + 1
            L.append(f"*ELSET, ELSET=EPLY{k + 1}")
            L += [", ".join(str(int(i)) for i in ids[j:j + 12]) for j in range(0, len(ids), 12)]
            L.append(f"*SOLID SECTION, ELSET=EPLY{k + 1}, MATERIAL=MP{k + 1}, ORIENTATION=ORC")
    elif st.ortho and st.type != "thermal" and st.ortho.get("layup"):
        # laminate: one element set, orientation and section per ply (same material, turned fibre direction)
        from . import laminate
        from .ortho import axes
        tp = laminate.tet_ply(mesh, st.ortho)
        for k, q in enumerate(laminate.ply_orthos(st.ortho)):
            ids = np.nonzero(tp == k)[0] + 1
            L.append(f"*ELSET, ELSET=EPLY{k + 1}")
            L += [", ".join(str(int(i)) for i in ids[j:j + 12]) for j in range(0, len(ids), 12)]
            R = axes(q)
            L += [f"*ORIENTATION, NAME=OR{k + 1}, SYSTEM=RECTANGULAR",
                  ", ".join(f"{x:.9e}" for x in np.r_[R[0], R[1]]),
                  f"*SOLID SECTION, ELSET=EPLY{k + 1}, MATERIAL=M1, ORIENTATION=OR{k + 1}"]
    elif st.ortho and st.type != "thermal":
        from .ortho import axes
        R = axes(st.ortho)
        L += ["*ORIENTATION, NAME=OR1, SYSTEM=RECTANGULAR",
              ", ".join(f"{x:.9e}" for x in np.r_[R[0], R[1]])]       # point on local 1, point in local 1-2 plane
        L += ["*SOLID SECTION, ELSET=EALL, MATERIAL=M1, ORIENTATION=OR1"]
    else:
        L += ["*SOLID SECTION, ELSET=EALL, MATERIAL=M1"]
    lut = _face_lookup(mesh.tets)

    def faces_of(faces):
        return [lut[tuple(sorted(int(x) for x in t))] for t in mesh.face_tris(faces)]

    def nset(name, ids):
        L.append(f"*NSET, NSET={name}")
        ids = [int(i) + 1 for i in ids]
        for k in range(0, len(ids), 12):
            L.append(", ".join(str(i) for i in ids[k:k + 12]))

    step, bc, loads, prints, tail = [], [], [], [], []
    if st.type == "thermal":
        fixed_sets = []
        HELD_HEAT.clear()
        HELD_FILM.clear()
        HELD_CAP.clear()
        # a node on the edge of two held faces: the later one's temperature is the one it gets, and its heat counts
        # there only (in both totals it made the heat of two adjacent held faces too large; 2026-12-24)
        own, seen = {}, np.zeros(len(P), bool)
        for i, ld in reversed(list(enumerate(st.loads))):
            if ld.kind == "temperature":
                ids = face_node_ids(mesh, ld.faces)
                own[i] = ids[~seen[ids]]
                seen[ids] = True
        onto = np.zeros(len(P))                          # W applied on each node (face heat, volume source)
        for i, ld in enumerate(st.loads):
            if ld.kind == "temperature":
                nset(f"T{i}", face_node_ids(mesh, ld.faces))
                bc.append(f"T{i}, 11, 11, {ld.value:.9e}")
                if len(own[i]):
                    nset(f"Q{i}", own[i])                     # the nodes whose heat is this face's
                    fixed_sets.append(f"Q{i}")
            elif ld.kind == "heat_flux":
                tris = face_tri6(mesh, ld.faces)
                w = tri6_integrals(P, tris)              # per node of each (curved) triangle, as the force below
                fl = np.zeros(len(P))
                np.add.at(fl, tris, w / w.sum() * ld.value)
                onto += fl
                loads.append("*CFLUX")
                loads += [f"{n + 1}, 11, {fl[n]:.12e}" for n in np.nonzero(fl)[0]]
            elif ld.kind == "convection":
                loads.append("*FILM")
                loads += [f"{e}, F{k}, {ld.value2:.9e}, {ld.value * 1e-6:.9e}" for e, k in faces_of(ld.faces)]
        if st.heat_source:                               # volumetric source per element (its volume mean)
            qn = np.asarray(st.heat_source, float)
            T_ = mesh.tets
            # mean of the quadratic field over the 10-node element: corners -1/20, mid-side nodes 1/5 (the
            # integrals of the shape functions; found 2026-12-13: an equal-weight mean of the 10 nodes was used)
            qe = (qn[T_[:, :4]].sum(1) * -0.05 + qn[T_[:, 4:10]].sum(1) * 0.2) if T_.shape[1] == 10 else qn[T_].mean(1)
            loads.append("*DFLUX")
            loads += [f"{e + 1}, BF, {q_:.9e}" for e, q_ in enumerate(qe)]
            X = P[T_[:, :4]]
            w = qe * np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0],
                                                                              X[:, 3] - X[:, 0]))) / 6.0
            for j in range(T_.shape[1]):                 # consistent nodal shares, as in _load_on_held
                np.add.at(onto, T_[:, j], w * (0.25 if T_.shape[1] == 4 else -0.05 if j < 4 else 0.2))
        # CalculiX's RFL at a held node is the conducted heat only: what is applied directly on it (the edge where a
        # heated face meets a held one) goes into the support unseen - 10 W into a tube's bore read 9.66 W (2026-12-24)
        for i, ids in own.items():
            HELD_HEAT[f"Q{i}"] = float(onto[ids].sum())
            for c in st.loads:                           # convection there: needs the temperatures, done by the reader
                if c.kind == "convection":
                    HELD_FILM.append((f"Q{i}", ids, P, face_tri6(mesh, c.faces) if quad else mesh.face_tris(c.faces),
                                      c.value * 1e-6, c.value2))
        if st.transient and own:
            # nor has RFL the heat the held nodes' share of the elements takes up (the last step's; 2026-12-24)
            HELD_CAP["sets"] = {f"Q{i}": ids for i, ids in own.items()}
            HELD_CAP["stored"] = _capacity(st, mesh, np.nonzero(seen)[0])
            HELD_CAP["dt"], HELD_CAP["t_init"] = st.t_end / max(int(st.n_steps), 1), st.t_init
        for i, tc in enumerate(getattr(st, "tcr", None) or []):
            # thermal contact resistance: the two sides of the split interface as a tied surface-to-surface pair
            # with a gap conductance (CalculiX 2.21 manual 7.65: with a TIED pressure-overclosure "a contact spring
            # element is generated no matter the size of the clearance"; conductance [energy]/([time][area][temp]))
            for side, nm in (("b", "S"), ("a", "M")):
                L.append(f"*SURFACE, NAME=R{i}{nm}, TYPE=ELEMENT")
                for tri in mesh.face_tris(tc[side]):
                    e, k = lut[tuple(sorted(int(x) for x in tri))]
                    L.append(f"{e}, S{k}")
            L += [f"*CONTACT PAIR, INTERACTION=RI{i}, TYPE=SURFACE TO SURFACE", f"R{i}S, R{i}M",
                  f"*SURFACE INTERACTION, NAME=RI{i}", "*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=TIED", "1e6",
                  "*GAP CONDUCTANCE", f"{float(tc['h']):.9e},,0."]
        step = ["*STEP", "*HEAT TRANSFER, STEADY STATE", "1., 1."]
        fq = ""
        if st.transient:
            nst = max(int(st.n_steps), 1)
            L += ["*INITIAL CONDITIONS, TYPE=TEMPERATURE", f"NALL, {st.t_init:.9e}"]
            dt = st.t_end / nst
            step = [f"*STEP, INC={nst + 10}", "*HEAT TRANSFER, DIRECT", f"{dt:.9e}, {st.t_end:.9e}"]
            # the temperatures of the ~60 frames kept (main), not of every increment: CalculiX prints every N-th
            # increment and always the last one (review 2026-12-24: N nodes x every step went into the .dat)
            fq = f", FREQUENCY={max(nst // 60, 1)}"
        prints = [f"*NODE PRINT, NSET=NALL{fq}", "NT"] + sum(
            ([f"*NODE PRINT, NSET={s}, TOTALS=ONLY{fq}", "RFL"] for s in fixed_sets), [])
        if st.transient and nst // 60 > 1:
            # the last increment as a step of its own: the one before it, the end of the first step, is printed too
            # (the heat stored over the last step needs both)
            step[2] = f"{dt:.9e}, {st.t_end - dt:.9e}"
            tail = ["*END STEP", "*STEP, INC=10", "*HEAT TRANSFER, DIRECT", f"{dt:.9e}, {dt:.9e}"] + prints
    else:
        held = np.zeros((len(P), 3), bool)
        for i, fx in enumerate(st.fixtures):
            ids_fx = face_node_ids(mesh, fx.faces)
            nset(f"F{i}", ids_fx)
            if fx.kind == "fixed":
                bc.append(f"F{i}, 1, 3")
                held[ids_fx] = True
            else:
                if fx.kind == "roller":
                    from .common import roller_axis
                    ax = roller_axis(mesh, fx.faces)
                else:
                    ax = "xyz".index(fx.kind[-1])
                bc.append(f"F{i}, {ax + 1}, {ax + 1}")
                held[ids_fx, ax] = True
        HELD["mask"] = held
        if st.fixtures:      # union of all fixture nodes: reaction total without double counting shared nodes
            nset("FALL", np.unique(np.concatenate([face_node_ids(mesh, fx.faces) for fx in st.fixtures])))
        nf = np.zeros((len(P), 3))
        dl = []
        for ld in st.loads:
            if ld.kind == "gravity":
                d = np.asarray(ld.direction, float)
                d = d / np.linalg.norm(d)
                dl.append(f"EALL, GRAV, {ld.value * 1000.0:.9e}, {d[0]:.9e}, {d[1]:.9e}, {d[2]:.9e}")
            elif ld.kind == "pressure":
                dl += [f"{e}, P{k}, {ld.value:.9e}" for e, k in faces_of(ld.faces)]
            elif ld.kind == "pressure_field":
                pn = np.asarray(st.pfield, float) * ld.value
                t6 = face_tri6(mesh, ld.faces)
                for t3, t in zip(mesh.face_tris(ld.faces), t6):
                    e, k = lut[tuple(sorted(int(x) for x in t3))]
                    # 6-node face: the mid-side nodes carry the integral of a quadratic field; 3-node: the corners
                    pm = pn[t[3:6]].mean() if quad else pn[t3].mean()
                    dl.append(f"{e}, P{k}, {pm:.9e}")
            elif ld.kind == "force":
                tris = face_tri6(mesh, ld.faces)
                d = np.asarray(ld.direction, float)
                # the shape functions' integrals over the 6-node triangles themselves: a third of the flat corner
                # triangle on each mid-side node is right for straight edges only (a flat face with a curved rim: +1.7 %
                # largest displacement of a tube pulled at its end, 21 elements around it; 2026-12-24)
                w = tri6_integrals(P, tris)
                np.add.at(nf, tris, (w / w.sum())[:, :, None] * (d / np.linalg.norm(d) * ld.value)[None, None, :])
        HELD["load"] = _load_on_held(st, mesh, held, nf)
        if np.abs(nf).sum() > 0:
            loads.append("*CLOAD")
            for n in np.nonzero(np.abs(nf).sum(1))[0]:
                for c in range(3):
                    if nf[n, c] != 0:
                        loads.append(f"{n + 1}, {c + 1}, {nf[n, c]:.12e}")
        if dl:
            loads = ["*DLOAD"] + dl + loads
        if st.type == "contact":
            _contact_pairs(st, mesh, L, lut)
            n = max(int(st.increments_contact), 1)
            step = ["*STEP, INC=1000", "*STATIC", f"{1.0 / n:.9e}, 1.0, {1e-5:.1e}, {1.0 / n:.9e}"]
            prints = ["*NODE PRINT, NSET=NALL", "U"] + (["*NODE PRINT, NSET=FALL", "RF"] if st.fixtures else []) + \
                ["*NODE FILE", "U", "*EL FILE", "S", "*CONTACT FILE", "CDIS, CSTR"]
        elif st.type == "nonlinear":
            n = max(int(st.increments), 1)
            if st.plastic and st.nlgeom and not st.hyper:
                # plasticity with large deflection: CalculiX's integration depends on the increment size - 20 steps
                # left the exact bar 1.5 % short, 400 gave -0.8 % (bench_nl_plastic_large P1; FEniCSx's exponential
                # map is exact at any step) - at least 400 here (2026-12-14)
                n = max(n, 400)
            step = [f"*STEP{', NLGEOM' if st.nlgeom or st.hyper else ''}, INC=10000", "*STATIC",
                    f"{1.0 / n:.9e}, 1.0, {1e-6:.1e}, {1.0 / n:.9e}"]
            # the end of the step only (CalculiX always writes the last increment; FREQUENCY above the increment
            # limit skips the others): U of every node at every increment (>= 400 with plasticity and large
            # deflection) made .dat / .frd files of GB, read whole (review 2026-12-24)
            fq = ", FREQUENCY=100000"
            prints = [f"*NODE PRINT, NSET=NALL{fq}", "U"] + ([f"*NODE PRINT, NSET=FALL{fq}", "RF"] if st.fixtures
                                                             else []) + \
                [f"*NODE FILE{fq}", "U", f"*EL FILE{fq}", "S, PEEQ"]
        elif st.type == "static":
            step = ["*STEP", "*STATIC"]
            if st.temp_field:                 # thermal expansion: nodal temperatures (CalculiX's own *TEMPERATURE)
                L += ["*INITIAL CONDITIONS, TYPE=TEMPERATURE", f"NALL, {st.t_ref:.9e}"]
                loads += ["*TEMPERATURE"] + [f"{i + 1}, {t:.9e}" for i, t in enumerate(st.temp_field)]
            prints = ["*NODE PRINT, NSET=NALL", "U"] + (["*NODE PRINT, NSET=FALL", "RF"] if st.fixtures else [])
        elif st.type == "dynamic":
            # implicit direct integration; ALPHA=0 turns CalculiX's HHT scheme into Newmark average acceleration
            # (beta 1/4, gamma 1/2), the same scheme as the other two solvers. Every load follows amplitude A1.
            from .model import dyn_amplitude, dyn_times, dyn_probe_node
            tt = dyn_times(st)
            g = dyn_amplitude(st, tt)
            nst = len(tt) - 1
            L += ["*AMPLITUDE, NAME=A1"] + [f"{a:.12e}, {b_:.12e}" for a, b_ in zip(tt, g)]
            loads = [l + ", AMPLITUDE=A1" if l in ("*CLOAD", "*DLOAD") else l for l in loads]
            nset("PROBE", [dyn_probe_node(st, mesh)])
            step = [f"*STEP, INC={nst + 10}", "*DYNAMIC, DIRECT, ALPHA=0.", f"{tt[1] - tt[0]:.12e}, {tt[-1]:.12e}"]
            # Both outputs at every increment: CalculiX has ONE output interval (the last FREQUENCY given applies
            # to *NODE PRINT and *NODE FILE alike, checked 2026-12-07) and TIME POINTS are refused with DIRECT.
            # The frame file is thinned to ~60 frames on the Linux side before it is copied back (see main).
            prints = ["*NODE PRINT, NSET=PROBE", "U", "*NODE FILE", "U"]
        elif st.type == "creep":
            # ONE *VISCO step: the loads ramp on over the first 1e-6 h (amplitude AC; creep in that time is
            # negligible) and are held for the hours asked; CalculiX picks the increments from the creep strain
            # tolerance; frames at 60 time points. A *STATIC load step followed by a *VISCO step failed at the step
            # change ("*VISCO procedure is mandatory ... ISOTROPIC", thick cylinder 2026-12-10), as did two *VISCO steps.
            # CalculiX refuses increments below a millionth of the step ("increment size smaller than one millionth
            # of step size"): the first increment is 2e-6 of the run and the loads ramp on over exactly that one
            th = float(st.creep_hours)
            dt0 = 2e-6 * th
            L += ["*AMPLITUDE, NAME=AC", f"0., 0., {dt0:.9e}, 1., {th:.9e}, 1."]
            loads = [l + ", AMPLITUDE=AC" if l in ("*CLOAD", "*DLOAD") else l for l in loads]
            step = ["*STEP, INC=1000000", f"*VISCO, CETOL={CREEP['cetol']:.3e}",
                    f"{dt0:.9e}, {th:.9e}, {1.1e-6 * th:.9e}, {CREEP['longest'] * th:.9e}"]
            prints = ["*NODE FILE, TIME POINTS=TP", "U", "*EL FILE, TIME POINTS=TP", "S, CEEQ"]
        elif st.type == "harmonic":
            # the decks (*FREQUENCY, STORAGE=YES + *STEADY STATE DYNAMICS) are composed by harmonic_run from the model
            # part and the load lines kept here; the response point is node set PROBE
            from .model import dyn_probe_node
            nset("PROBE", [dyn_probe_node(st, mesh)])
            HARM["loads"] = list(loads)                  # *DLOAD (pressures) and *CLOAD (forces) lines
        elif st.type == "shock":
            pass                                         # the steps are added by spectrum_run (no External Loads)
        elif st.type == "frequency":
            step = ["*STEP", "*FREQUENCY", f"{int(st.n_modes)}"]
            prints = ["*NODE FILE", "U"]
            loads = []
        elif st.type == "buckling":
            step = ["*STEP", "*BUCKLE", f"{int(st.n_buckling)}"]
            prints = ["*NODE FILE", "U"]
    L += ["*BOUNDARY"] + bc if bc else []
    if st.type in ("harmonic", "shock"):             # model part only; the steps are added by harmonic_run / spectrum_run
        HARM["model"] = list(L)
        with open(path, "w", encoding="ascii") as fh:
            fh.write("\n".join(L) + "\n")
        return
    if st.type == "creep":
        # the end of the first increment (loads on, nothing crept yet: the elastic state), then 60 equal times
        tp = st.creep_hours * np.concatenate([[2e-6], [x for x in CREEP["frames"] if x > 1e-5]])
        L += ["*TIME POINTS, NAME=TP"] + [", ".join(f"{x:.9e}" for x in tp[i:i + 6]) for i in range(0, len(tp), 6)]
    L += step + loads + prints + tail + ["*END STEP"]
    with open(path, "w", encoding="ascii") as fh:
        fh.write("\n".join(L) + "\n")


CREEP_CETOL = 2e-5            # *VISCO creep strain tolerance per increment (sets CalculiX's time steps), at most this
# ... and at most this share of the elastic strain at the stress that creeps 0.1 % in the run: an absolute 2e-5 is
# 4 MPa of steel, too coarse for a lightly stressed part (2026-12-25)
CREEP_REL = 0.02
CREEP = {"cetol": CREEP_CETOL, "frames": np.linspace(1 / 60.0, 1.0, 60), "longest": 1 / 60.0}      # set by creep_deck for write_inp


def creep_deck(st, mesh):
    """Write and run the creep job; (log, way back to MPa and hours). The study goes in the units of creep.units():
    CalculiX raises a creep coefficient A t^m below 1e-20 to 1e-20 without a word (incplas.f, version 2.24) and takes
    t^m at the end of each increment. Found 2026-12-25: the library's own law for 316 (A 1.6e-34 per hour) became 6e13
    times as fast and stopped with "increment size smaller than minimum"; a bar whose law has a time exponent crept
    1.9 to 3.2 % too little (m -0.33 and -0.5) or 1.6 % too much (m 1). A tolerance the first increments cannot meet
    (the smallest increment is a millionth of the step) is made ten times wider, twice at most, and said.
    Under a constant stress nothing limits the increments but the longest one allowed, and CalculiX does not take a
    shorter one when its matrix becomes singular, it ends (NAFEMS R0027 10(a): 4 to 5 % of the time in one increment of
    19 % strain, 2026-12-28): then the longest one is made four times shorter, three times at most."""
    from .creep import units, step_factor
    su, back = units(st)
    E = mm_units(su.material)[0]                                    # in units of the stress of creep.units()
    CREEP["frames"] = (np.arange(1, 61) / 60.0) ** (st.creep_m + 1.0)          # equal times in hours, not in tau
    k = shorter = 0
    while True:
        CREEP["cetol"] = min(CREEP_CETOL, CREEP_REL / E) * step_factor() * 10.0 ** k
        CREEP["longest"] = 1 / 60.0 / 4 ** shorter
        write_inp(su, mesh, "job.inp")
        ok, log, _where = run_ccx("job")
        if not ok and SINGULAR in log and shorter < 3:
            shorter += 1
        elif "increment size smaller than minimum" in log and k < 2:
            k += 1
        else:
            break
    back.note = [] if k == 0 else [f"CalculiX: the stress changes so fast after loading that its time steps had to be "
                                   f"{10 ** k} times coarser there; the end of the run is not affected."]
    return ok, log, back


def _body_materials(st, mesh, L):
    """A different material per body: one element set, material and solid section each (the properties the study
    type needs: conductivity and heat capacity for thermal, elasticity, density, damping, expansion otherwise)."""
    from .model import body_material, body_conductivity, body_expansion, body_cp
    for b in sorted(set(int(x) for x in mesh.tet_body)):
        m = body_material(st, b)
        E, nu, rho = mm_units(m)
        ids = np.nonzero(mesh.tet_body == b)[0] + 1
        L.append(f"*ELSET, ELSET=B{b}")
        L += [", ".join(str(int(i)) for i in ids[k:k + 12]) for k in range(0, len(ids), 12)]
        L.append(f"*MATERIAL, NAME=M{b}")
        if st.type == "thermal":
            L += ["*CONDUCTIVITY", f"{body_conductivity(st, m) * 1e-3:.9e}"]
            if st.transient:
                L += ["*DENSITY", f"{m['density'] * 1e-12:.9e}", "*SPECIFIC HEAT", f"{body_cp(st, m) * 1e3:.9e}"]
        else:
            L += ["*ELASTIC", f"{E:.9e}, {nu:.9e}", "*DENSITY", f"{rho:.9e}"]
            if st.type == "dynamic" and (st.damp_alpha or st.damp_beta):
                L += [f"*DAMPING, ALPHA={st.damp_alpha:.9e}, BETA={st.damp_beta:.9e}"]
            if st.temp_field and st.type == "static":
                L += [f"*EXPANSION, ZERO={st.t_ref:.9e}", f"{body_expansion(st, m):.9e}"]
        L.append(f"*SOLID SECTION, ELSET=B{b}, MATERIAL=M{b}")


def _contact_materials(st, mesh, L):
    from .model import body_material
    for b in sorted(set(int(x) for x in mesh.tet_body)):
        E, nu, rho = mm_units(body_material(st, b))
        ids = np.nonzero(mesh.tet_body == b)[0] + 1
        L.append(f"*ELSET, ELSET=B{b}")
        for k in range(0, len(ids), 12):
            L.append(", ".join(str(int(i)) for i in ids[k:k + 12]))
        L += [f"*MATERIAL, NAME=M{b}", "*ELASTIC", f"{E:.9e}, {nu:.9e}", "*DENSITY", f"{rho:.9e}",
              f"*SOLID SECTION, ELSET=B{b}, MATERIAL=M{b}"]


def _contact_pairs(st, mesh, L, lut):
    """Surface-to-surface penalty contact (CalculiX's recommended formulation). Penalty slope = 50 x the
    stiffer body's E / (element size near the contact), so penetration is ~1e-3 of the elastic strain."""
    from .model import body_material
    P = mesh.nodes
    Emax = max(mm_units(body_material(st, b))[0] for b in set(int(x) for x in mesh.tet_body))
    for i, pr in enumerate(st.contact_pairs):
        for side in ("slave", "master"):
            L.append(f"*SURFACE, NAME=C{i}{side[0].upper()}, TYPE=ELEMENT")
            for t in mesh.face_tris(pr[side]):
                e, k = lut[tuple(sorted(int(x) for x in t))]
                L.append(f"{e}, S{k}")
        t = mesh.face_tris(pr["slave"])
        h = float(np.mean(np.linalg.norm(P[t[:, 1]] - P[t[:, 0]], axis=1)))
        K = 50.0 * Emax / h
        # ADJUST: slave nodes within h/1000 of the master surface start exactly on it, so parts that touch at
        # t = 0 are in contact from the first iteration (otherwise a part held only by the contact is a
        # rigid-body mode: "too many cutbacks", found on the Hertz benchmark)
        L += [f"*CONTACT PAIR, INTERACTION=I{i}, TYPE=SURFACE TO SURFACE, ADJUST={h * 1e-3:.6e}", f"C{i}S, C{i}M",
              f"*SURFACE INTERACTION, NAME=I{i}", "*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR",
              f"{K:.9e}, 0.0"]
        if st.friction > 0:
            L += ["*FRICTION", f"{st.friction:.9e}, {K / 10:.9e}"]


_NUM = r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?"


def parse_dat(path, n_nodes, held=None):
    txt = open(path, encoding="latin-1").read()
    out = {}
    ms = list(re.finditer(r"displacements \(vx,vy,vz\) for set NALL.*?\n\s*\n(.*?)(?:\n\s*\n|\Z)", txt, re.S))
    m = ms[-1] if ms else None          # nonlinear runs print every increment: take the last
    if m:
        u = np.zeros((n_nodes, 3))
        for line in m.group(1).splitlines():
            v = re.findall(_NUM, line)
            if len(v) >= 4:
                u[int(v[0]) - 1] = [float(x) for x in v[1:4]]
        out["disp"] = u
    # the last printed temperatures (a transient run prints many) and the ones before them
    Ts = []
    for m in list(re.finditer(r"temperatures for set NALL.*?\n\s*\n(.*?)(?:\n\s*\n|\Z)", txt, re.S))[-2:]:
        T = np.zeros(n_nodes)
        for line in m.group(1).splitlines():
            v = re.findall(_NUM, line)
            if len(v) >= 2:
                T[int(v[0]) - 1] = float(v[1])
        Ts.append(T)
    if Ts:
        out["temp"] = Ts[-1]
    # reactions: per-node table of the union fixture set, last time; only the dofs a node is actually held in
    # count (CalculiX's RF at a free dof of a loaded node is minus the applied load, not a reaction)
    fb = list(re.finditer(r"forces \(fx,fy,fz\) for set FALL and time.*?\n\s*\n(.*?)(?:\n\s*\n|\Z)", txt, re.S))
    if fb and held is not None:
        Rn = np.zeros(3)
        for line in fb[-1].group(1).splitlines():
            v = re.findall(_NUM, line)
            if len(v) >= 4:
                k = int(v[0]) - 1
                Rn += np.where(held[k], [float(x) for x in v[1:4]], 0.0)
        out["reaction"] = Rn
    times = re.findall(r"total force \(fx,fy,fz\) for set \w+ and time\s+(" + _NUM + ")", txt)
    tlast = times[-1] if times else None
    R = np.zeros(3)
    for m in re.finditer(r"total force \(fx,fy,fz\) for set \w+ and time.*?\n\s*\n\s*(" + _NUM + r")\s+(" + _NUM +
                         r")\s+(" + _NUM + r")", txt, re.S):
        tm = re.search(r"and time\s+(" + _NUM + ")", txt[m.start():m.start() + 200])
        if tlast is None or (tm and tm.group(1) == tlast):
            R += [float(m.group(i)) for i in (1, 2, 3)]
    if "total force" in txt and "reaction" not in out:
        out["reaction"] = R
    # heat through the held faces at the LAST printed time (a transient run prints every increment)
    if "temp" in out:
        for nm, ids, P_, t_, h_, amb in HELD_FILM:
            HELD_HEAT[nm] = HELD_HEAT.get(nm, 0.0) + float(_film_heat(P_, t_, out["temp"], h_, amb)[ids].sum())
        HELD_FILM.clear()
        if HELD_CAP:
            r = HELD_CAP["stored"](Ts[-1] - (Ts[0] if len(Ts) > 1 else HELD_CAP["t_init"])) / HELD_CAP["dt"]
            for nm, ids in HELD_CAP["sets"].items():
                HELD_HEAT[nm] = HELD_HEAT.get(nm, 0.0) - float(r[ids].sum())
            HELD_CAP.clear()
    hg = [(m.group(2), float(m.group(3)) - HELD_HEAT.get(m.group(1).upper(), 0.0)) for m in re.finditer(
        r"heat generation for set (\w+) and time\s+(" + _NUM + r").*?\n\s*\n\s*(" + _NUM + ")", txt, re.S)]
    flows = [v for t_, v in hg if t_ == hg[-1][0]] if hg else []
    if flows:
        out["heat"] = throughput(flows)          # W through the held faces (entering, or leaving when all are sinks)
    def table(header, col):
        """Numeric rows after `header` (first field an integer mode number) until the next section."""
        i = txt.find(header)
        if i < 0:
            return None
        vals = []
        for line in txt[i + len(header):].splitlines():
            v = re.findall(_NUM, line)
            if v and v[0].isdigit() and len(v) > col:
                vals.append(float(v[col]))
            elif vals and line.strip() and not v:
                break                                  # next section title
        return np.array(vals)
    f = table("E I G E N V A L U E   O U T P U T", 3)
    if f is not None:
        out["freqs"] = f
    b = table("B U C K L I N G   F A C T O R   O U T P U T", 1)
    if b is not None:
        out["factors"] = b
    return out


def parse_dat_temp_history(path, n_nodes):
    """Every 'temperatures for set NALL and time t' block of the .dat file -> (frames (K, N), times (K,))."""
    txt = open(path, encoding="latin-1").read()
    frames, times = [], []
    for mt in re.finditer(r"temperatures for set NALL and time\s+(" + _NUM + r")\s*\n\s*\n(.*?)(?:\n\s*\n|\Z)", txt, re.S):
        T = np.zeros(n_nodes)
        for line in mt.group(2).splitlines():
            v = re.findall(_NUM, line)
            if len(v) >= 2:
                T[int(v[0]) - 1] = float(v[1])
        frames.append(T)
        times.append(float(mt.group(1)))
    return np.array(frames), np.array(times)


def parse_dat_probe_history(path):
    """Every 'displacements (vx,vy,vz) for set PROBE and time t' block (one node) -> (times (K,), u (K,3))."""
    txt = open(path, encoding="latin-1").read()
    ts, us = [], []
    for mt in re.finditer(r"displacements \(vx,vy,vz\) for set PROBE and time\s+(" + _NUM + r")\s*\n\s*\n\s*\d+\s+(" +
                          _NUM + r")\s+(" + _NUM + r")\s+(" + _NUM + ")", txt):
        ts.append(float(mt.group(1)))
        us.append([float(mt.group(k)) for k in (2, 3, 4)])
    return np.array(ts), np.array(us).reshape(-1, 3)


def parse_frd_history(path, n_nodes):
    """Every DISP block of the .frd file with its time -> (frames (K, n_nodes, 3), times (K,))."""
    frames, times, cur, t = [], [], None, 0.0
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("  100CL"):
                t = float(line[12:24])
            elif line.startswith(" -4  "):
                cur = np.zeros((n_nodes, 3)) if line[5:13].strip() == "DISP" else None
            elif cur is not None and line.startswith(" -1"):
                cur[int(line[3:13]) - 1] = [float(line[13 + 12 * k: 25 + 12 * k]) for k in range(3)]
            elif cur is not None and line.startswith(" -3"):
                frames.append(cur)
                times.append(t)
                cur = None
    return np.array(frames), np.array(times)


def parse_frd_last(path, n_nodes, name, ncomp, first=False):
    """Last (or first) nodal block called `name` (e.g. STRESS, PE) from the .frd file -> (n_nodes, ncomp)."""
    out, cur = None, None
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith(" -4  "):
                cur = np.zeros((n_nodes, ncomp)) if line[5:13].strip() == name else None
            elif cur is not None and line.startswith(" -1"):
                nid = int(line[3:13])
                cur[nid - 1] = [float(line[13 + 12 * k: 25 + 12 * k]) for k in range(ncomp)]
            elif cur is not None and line.startswith(" -3"):
                out, cur = cur, None
                if first:
                    break
    return out


def parse_frd_modes(path, n_nodes):
    """Mode shapes (DISP blocks) from the .frd result file."""
    modes, cur = [], None
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith(" -4  DISP"):
                cur = np.zeros((n_nodes, 3))
            elif cur is not None and line.startswith(" -1"):
                nid = int(line[3:13])
                vals = [float(line[13 + 12 * k: 25 + 12 * k]) for k in range(3)]
                cur[nid - 1] = vals
            elif cur is not None and line.startswith(" -3"):
                modes.append(cur / (np.abs(cur).max() or 1))
                cur = None
    return modes


# ---------------------------------------------------------------------------------------------- harmonic response
HARM_BIAS = 3.0     # *STEADY STATE DYNAMICS bias (CalculiX's default): points concentrated about the eigenfrequencies
HARM_CHECK = 1e-4   # largest relative misfit allowed between CalculiX's printed response and its own modes (see below)


def parse_eigenvalues(txt):
    """Eigenvalues (rad^2/time^2) of the first EIGENVALUE OUTPUT table of a .dat file."""
    i = txt.find("E I G E N V A L U E   O U T P U T")
    vals = []
    if i < 0:
        return np.array(vals)
    for line in txt[i:].splitlines()[1:]:
        v = re.findall(_NUM, line)
        if v and v[0].isdigit() and len(v) >= 4:
            vals.append(float(v[1]))
        elif vals and line.strip() and not v:
            break
    return np.array(vals)


def parse_probe_modes(txt):
    """Mode shapes at the probe from the *NODE PRINT of the *FREQUENCY step (CalculiX: "All output of the eigenmodes is
    normalized by means of the mass matrix, i.e. the generalized mass is one") -> (n_modes, 3)."""
    rows = re.findall(r"E I G E N V A L U E\s+N U M B E R\s+\d+\s*\n.*?displacements \(vx,vy,vz\) for set PROBE and time"
                      r"\s+\S+\s*\n\s*\n\s*\d+\s+(" + _NUM + r")\s+(" + _NUM + r")\s+(" + _NUM + ")", txt, re.S)
    return np.array(rows, float).reshape(-1, 3)


def parse_ssd(txt):
    """Every frequency of a *STEADY STATE DYNAMICS step in the .dat file: the frequency (cycles/time), the modal
    coordinates CalculiX prints as "P A R T I C I P A T I O N   F A C T O R S   F O R   F R E Q U E N C Y" (complex,
    one per mode) and the probe displacement - two blocks per frequency, "first the real part ..., then the imaginary
    part" (ccx manual 6.9.6). Returns (f (k,), q (k, n) complex, u (k, 3) complex)."""
    fs, qs, us = [], [], []
    for part in re.split(r"P A R T I C I P A T I O N   F A C T O R S   F O R   F R E Q U E N C Y", txt)[1:]:
        f = float(re.match(r"\s*(" + _NUM + ")", part).group(1))
        head, _sep, rest = part.partition("displacements")
        q = []
        for line in head.splitlines()[1:]:
            v = re.findall(_NUM, line)
            if len(v) >= 4 and v[0].isdigit():
                q.append(complex(float(v[2]), float(v[3])))
        blk = re.findall(r"for set PROBE and time\s+\S+\s*\n\s*\n\s*\d+\s+(" + _NUM + r")\s+(" + _NUM + r")\s+(" + _NUM
                         + ")", rest)
        if len(blk) < 2:
            raise SystemExit(f"CalculiX: no real and imaginary probe displacement at {f:g} Hz in the .dat file")
        fs.append(f)
        qs.append(q)
        us.append(np.array(blk[0], float) + 1j * np.array(blk[1], float))
    if not fs or len({len(q) for q in qs}) != 1:
        raise SystemExit("CalculiX: the steady state dynamics output could not be read")
    return np.array(fs), np.array(qs, complex), np.array(us)


def parse_frd_complex(path, n_nodes):
    """The first DISP (real part) and DISPI (imaginary part) blocks of a steady state dynamics .frd -> (N, 3) complex."""
    got, cur, name = {}, None, None
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith(" -4  "):
                name = line[5:13].strip()
                cur = np.zeros((n_nodes, 3)) if name in ("DISP", "DISPI") and name not in got else None
            elif cur is not None and line.startswith(" -1"):
                cur[int(line[3:13]) - 1] = [float(line[13 + 12 * k: 25 + 12 * k]) for k in range(3)]
            elif cur is not None and line.startswith(" -3"):
                got[name], cur = cur, None
    if "DISP" not in got or "DISPI" not in got:
        raise SystemExit("CalculiX: no complex displacement (DISP / DISPI) in the .frd file")
    return got["DISP"] + 1j * got["DISPI"]


class _Scratch:
    """A scratch folder kept for the several CalculiX runs of one harmonic job: the steady state deck at the peak
    reads the modes the main deck stored in job.eig ("either in the same input deck, or in an input deck run
    previously", ccx manual 6.9.6). Results come back as <tag>.dat / .frd / .log; close() removes it.
    Windows-native ccx: a sub-folder of the job folder; WSL: a folder on the Linux disk (much faster than /mnt/c)."""

    def __init__(self):
        self.exe = native.path("calculix")
        if self.exe:
            self.t = os.path.abspath("ccx_scratch")
            shutil.rmtree(self.t, ignore_errors=True)
            os.makedirs(self.t)
            return
        self.distro = wsl.distro_for("ccx")
        if not self.distro:
            raise SystemExit("CalculiX (ccx) is not installed: neither the Windows solver pack nor WSL has it")
        self.here = wsl.path(os.getcwd())
        r = wsl.run(self.distro, 'mktemp -d "$HOME/.solverstudio_tmp.XXXXXXXX"', timeout=120)
        self.t = r.stdout.strip()
        if r.returncode != 0 or ".solverstudio_tmp." not in self.t:
            raise SystemExit("CalculiX: could not make a scratch folder in WSL")

    def _native(self, deck, tag):
        shutil.copyfile(deck, os.path.join(self.t, "job.inp"))
        for f in ("job.dat", "job.frd"):
            if os.path.exists(os.path.join(self.t, f)):
                os.remove(os.path.join(self.t, f))
        r = native.run([self.exe, "-i", "job"], cwd=self.t, extra_env=CCX_ENV)
        log = (r.stdout or "") + (r.stderr or "")
        with open(tag + ".log", "w", encoding="latin-1", errors="replace") as fh:
            fh.write(log)
        for ext in (".dat", ".frd"):
            if os.path.exists(os.path.join(self.t, "job" + ext)):
                shutil.copyfile(os.path.join(self.t, "job" + ext), tag + ext)
        return r.returncode == 0, log

    def ccx(self, deck, tag):
        for ext in (".dat", ".frd", ".log"):
            if os.path.exists(tag + ext):
                os.remove(tag + ext)
        if self.exe:
            ok, log = self._native(deck, tag)
        else:
            import shlex
            envs = " ".join(f"{k}={v}" for k, v in CCX_ENV.items())
            # every path quoted for bash (shlex, as wsl.q): a folder name with an apostrophe broke the '...' quoting
            # (review 2026-12-24)
            q, h, t = shlex.quote, self.here, self.t
            cmd = (f"cp {q(h + '/' + deck)} {q(t + '/job.inp')} && cd {q(t)} && rm -f job.dat job.frd && "
                   f"export {envs}; ccx -i job > ccx.log 2>&1;"
                   f" rc=$?; cp -f job.dat {q(h + '/' + tag + '.dat')} 2>/dev/null; cp -f ccx.log {q(h + '/' + tag + '.log')}; "
                   f"if [ -f job.frd ]; then cp -f job.frd {q(h + '/' + tag + '.frd')}; fi; echo rc=$rc")
            r = wsl.run(self.distro, cmd)
            log = open(tag + ".log", encoding="latin-1").read() if os.path.exists(tag + ".log") else r.stdout
            ok = "rc=0" in r.stdout
        if not ok or "*ERROR" in log or not os.path.exists(tag + ".dat"):
            err = [l for l in log.splitlines() if "ERROR" in l][:10]
            raise SystemExit("CalculiX failed:\n" + "\n".join(err or log.splitlines()[-15:]))
        return log

    def close(self):
        if self.exe:
            shutil.rmtree(self.t, ignore_errors=True)
        elif ".solverstudio_tmp." in self.t:
            import shlex
            wsl.run(self.distro, f"rm -rf {shlex.quote(self.t)}", timeout=120)


def _ssd_step(lo, hi, npt, bias, nmod, zeta, loads, extra=()):
    """A *STEADY STATE DYNAMICS step over [lo, hi] Hz: npt points between fixed points (bounds and eigenfrequencies),
    the same viscous damping ratio in every mode (*MODAL DAMPING, MODAL=DIRECT: "lowest mode of the range, highest mode
    of the range, viscous damping factor"), the loads as amplitudes, the probe printed."""
    return (["*STEP", "*STEADY STATE DYNAMICS", f"{lo:.13e}, {hi:.13e}, {int(npt)}, {bias:g}", "*MODAL DAMPING",
             f"1, {int(nmod)}, {zeta:.9e}"] + list(loads) + ["*NODE PRINT, NSET=PROBE", "U"] + list(extra) + ["*END STEP"])


def harmonic_run(st, mesh, out):
    """Harmonic response on CalculiX: *FREQUENCY, STORAGE=YES (mass-normalised modes, printed at the probe) then
    *STEADY STATE DYNAMICS over the sweep with *MODAL DAMPING, the loads as amplitudes.

    CalculiX prints, at each of its frequencies, the complex modal coordinates q_i(f) and the probe displacement. Its
    generalised forces follow as Gamma_i = q_i(f) (w_i^2 - w^2 + 2 i zeta w_i w) - they must come out real and the same at
    every frequency - and the sum over its own modes, sum_i phi_i(probe) Gamma_i / (w_i^2 - w^2 + 2 i zeta w_i w), must
    reproduce the printed displacement at every point. Both are checked (HARM_CHECK); if either fails the run stops
    ("cannot be parsed reliably") instead of guessing. That sum - CalculiX's own transfer function at the probe - gives
    the peak (refined between CalculiX's points) and the random response (dense integration; CalculiX's own points
    are too sparse at a resonance for an integral). A second steady state deck at the peak frequency gives the whole
    complex field from CalculiX itself (.frd DISP / DISPI)."""
    from . import harmonic as hm
    from .model import dyn_probe_node
    write_inp(st, mesh, "model.inp")
    model_lines, loads = HARM["model"], HARM["loads"]
    probe = dyn_probe_node(st, mesh)
    z = float(st.harm_zeta)
    fixed, _cut, _lo, hi = hm.mode_rule(st)

    def write(name, lines):
        with open(name, "w", encoding="ascii") as fh:
            fh.write("\n".join(lines) + "\n")
    sc = _Scratch()
    try:
        n = fixed
        if not fixed:                      # automatic: count the modes below the cut-off on a frequency-only deck
            k = 20
            while True:
                write("count.inp", model_lines + ["*STEP", "*FREQUENCY", f"{k}", "*END STEP"])
                sc.ccx("count.inp", "count")
                fr = np.sqrt(np.maximum(parse_eigenvalues(open("count.dat", encoding="latin-1").read()), 0)) / (2 * np.pi)
                n, more = hm.modes_to_use(fr, st)
                if not more or k >= hi:
                    break
                k = min(2 * k, hi)
        npt = min(max(int(st.n_freq), 10), 200)
        write("job.inp", model_lines + ["*STEP", "*FREQUENCY, STORAGE=YES", f"{n}", "*NODE PRINT, NSET=PROBE", "U",
                                        "*END STEP"]
              + _ssd_step(st.f_start, st.f_end, npt, HARM_BIAS, n, z, loads))
        log = sc.ccx("job.inp", "job")
        txt = open("job.dat", encoding="latin-1").read()
        lam = parse_eigenvalues(txt)
        php = parse_probe_modes(txt)
        fs, q, U = parse_ssd(txt)
        if len(lam) < n or len(php) < n or q.shape[1] < n:
            raise SystemExit(f"CalculiX: expected {n} modes, found {len(lam)} eigenvalues, {len(php)} mode shapes, "
                             f"{q.shape[1]} modal coordinates")
        w = np.sqrt(np.maximum(lam[:n], 0.0))
        nat = w / (2 * np.pi)
        for i in range(n):                 # an eigenfrequency inside the sweep is one of the points: 13 digits there
            j = int(np.argmin(np.abs(fs - nat[i])))
            if abs(fs[j] - nat[i]) <= 2e-6 * nat[i]:
                nat[i] = fs[j]
        w = 2 * np.pi * nat
        php, q = php[:n], q[:, :n]
        om = 2 * np.pi * fs[:, None]
        G = q * (w[None, :] ** 2 - om ** 2 + 2j * z * w[None, :] * om)        # generalised force at every point
        gam = G[np.argmax(np.abs(q), axis=0), np.arange(n)].real
        spread = float(np.max(np.abs(G - gam[None, :]))) / max(float(np.max(np.abs(gam))), 1e-300)

        def H(fq):
            o = 2 * np.pi * np.asarray(fq, float)[:, None]
            return (gam[None, :] / (w[None, :] ** 2 - o ** 2 + 2j * z * w[None, :] * o)) @ php

        misfit = float(np.max(np.abs(H(fs) - U))) / max(float(np.max(np.abs(U))), 1e-300)
        if spread > HARM_CHECK or misfit > HARM_CHECK:
            raise SystemExit(f"CalculiX's harmonic output cannot be parsed reliably: generalised forces differ by "
                             f"{spread:.2e} between frequencies, the sum over its modes misses its printed response by "
                             f"{misfit:.2e} (allowed {HARM_CHECK:g})")
        g = hm.grid(st, nat)
        fpk, _a = hm.peak_refine(H, g, hm.amplitude(H(g)))
        write("peak.inp", model_lines + _ssd_step(fpk, fpk * (1.0 + 1e-9), 2, 1.0, n, z, loads, ["*NODE FILE", "U"]))
        sc.ccx("peak.inp", "peak")
    finally:
        sc.close()
    f2, _q2, U2 = parse_ssd(open("peak.dat", encoding="latin-1").read())
    field = parse_frd_complex("peak.frd", len(mesh.nodes))
    up = U2[0]
    if float(np.max(np.abs(field[probe] - up))) > 1e-4 * max(float(np.max(np.abs(up))), 1e-300):
        raise SystemExit("CalculiX: the field at the peak (.frd) does not match the printed probe displacement")
    hf = np.append(fs, f2[0])
    hu = np.vstack([U, up[None, :]])
    hf, keep = np.unique(hf, return_index=True)
    res = dict(freqs=nat, h_f=hf, h_u=hu[keep], h_peak=np.array([f2[0], float(hm.amplitude(up))]), h_field=field,
               h_probe=np.array([probe]), h_nat=nat, nodes=mesh.nodes)
    if hm.psd_table(st) is not None:
        res.update(hm.random_response(st, H, nat))
    ver = re.search(r"Version\s+(\S+)", log)
    res["solver"] = "CalculiX " + ("C3D10" if mesh.quadratic else "C3D4") + \
        f" ({ver.group(1).rstrip(',') if ver else '2.x'})"
    res["notes"] = np.array([f"CalculiX: {n} modes ({nat[0]:.5g} to {nat[-1]:.5g} Hz), *STEADY STATE DYNAMICS with "
                             f"*MODAL DAMPING {z:g}; its printed response matches the sum over its own modes to "
                             f"{max(misfit, spread):.1e}."])
    np.savez_compressed(out, **res)


# ---------------------------------------------------------------------------------------------- response spectrum
G_STATIC = 9806.65   # base acceleration of the static steps (mm/s^2): a size that prints well; divided out after


def parse_participation(txt, n):
    """CalculiX's own participation factors and effective modal masses for X, Y, Z (the first three columns of its
    "P A R T I C I P A T I O N   F A C T O R S" and "E F F E C T I V E   M O D A L   M A S S" tables of a *FREQUENCY
    step, ccx manual 6.9.2 eq. 522-523) and its total effective mass {R}^T [M] {R} for X, Y, Z (eq. 524)."""
    def tab(title):
        i = txt.find(title)
        if i < 0:
            raise SystemExit(f"CalculiX: no '{title}' table in the .dat file")
        rows = []
        for line in txt[i + len(title):].splitlines():
            v = re.findall(_NUM, line)
            if v and v[0].isdigit() and len(v) >= 4 and "." not in v[0]:
                rows.append([float(x) for x in v[1:4]])
                if len(rows) == n:
                    break
            elif rows and line.strip():
                break
        return np.array(rows, float)
    gam = tab("P A R T I C I P A T I O N   F A C T O R S")
    meff = tab("E F F E C T I V E   M O D A L   M A S S")
    i = txt.find("T O T A L   E F F E C T I V E   M A S S")
    if i < 0:
        raise SystemExit("CalculiX: no total effective mass in the .dat file")
    tot = [float(x) for x in re.findall(_NUM, txt[i + 40:i + 800])[:3]]
    if len(gam) < n or len(meff) < n or len(tot) < 3:
        raise SystemExit(f"CalculiX: participation output incomplete ({len(gam)} / {len(meff)} of {n} modes)")
    return gam, meff, np.array(tot)


def parse_frd_disp_blocks(path, n_nodes):
    """Every DISP block of a .frd file in order, raw (no scaling) -> list of (N, 3)."""
    blocks, cur = [], None
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith(" -4  "):
                cur = np.zeros((n_nodes, 3)) if line[5:13].strip() == "DISP" else None
            elif cur is not None and line.startswith(" -1"):
                cur[int(line[3:13]) - 1] = [float(line[13 + 12 * k: 25 + 12 * k]) for k in range(3)]
            elif cur is not None and line.startswith(" -3"):
                blocks.append(cur)
                cur = None
    return blocks


def parse_rf_blocks(txt, held):
    """Every 'forces (fx,fy,fz) for set FALL' table of the .dat file in order, summed over the held dofs -> (k, 3)."""
    out = []
    for m in re.finditer(r"forces \(fx,fy,fz\) for set FALL and time.*?\n\s*\n(.*?)(?:\n\s*\n|\Z)", txt, re.S):
        R = np.zeros(3)
        for line in m.group(1).splitlines():
            v = re.findall(_NUM, line)
            if len(v) >= 4:
                R += np.where(held[int(v[0]) - 1], [float(x) for x in v[1:4]], 0.0)
        out.append(R)
    return np.array(out).reshape(-1, 3)


def spectrum_run(st, mesh, out):
    """Response spectrum, CalculiX's side: *FREQUENCY (mass-normalised modes - "All output of the eigenmodes is
    normalized by means of the mass matrix" - with its own participation factors, effective modal masses and total
    effective mass printed in the .dat file, and the reaction forces RF of every mode at the fixture nodes), then three
    *STATIC steps with the base acceleration as a body load (*DLOAD GRAV along X, Y, Z: the static field K u = M r for
    the missing mass). The combination is the shared post-processing (structural/spectrum.finish)."""
    from . import spectrum as sp
    if not st.fixtures:
        raise SystemExit("Response spectrum: the fixtures are the base - add at least one")
    write_inp(st, mesh, "model.inp")
    model_lines = open("model.inp", encoding="ascii").read().splitlines()
    held = HELD["mask"]
    fixed, _cut, _lo, hi = sp.mode_rule(st)

    def write(name, lines):
        with open(name, "w", encoding="ascii") as fh:
            fh.write("\n".join(lines) + "\n")
    sc = _Scratch()
    try:
        n = fixed
        if not fixed:                      # automatic: count the modes below the cut-off on a frequency-only deck
            k = 20
            while True:
                write("count.inp", model_lines + ["*STEP", "*FREQUENCY", f"{k}", "*END STEP"])
                sc.ccx("count.inp", "count")
                fr = np.sqrt(np.maximum(parse_eigenvalues(open("count.dat", encoding="latin-1").read()), 0)) / (2 * np.pi)
                n, more = sp.modes_to_use(fr, st)
                if not more or k >= hi:
                    break
                k = min(2 * k, hi)
        steps = ["*STEP", "*FREQUENCY", f"{n}", "*NODE PRINT, NSET=FALL", "RF", "*NODE FILE", "U", "*END STEP"]
        for d in np.eye(3):
            steps += ["*STEP", "*STATIC", "*DLOAD, OP=NEW",
                      f"EALL, GRAV, {G_STATIC:.9e}, {d[0]:.1f}, {d[1]:.1f}, {d[2]:.1f}",
                      "*NODE PRINT, NSET=FALL", "RF", "*NODE FILE", "U", "*END STEP"]
        write("job.inp", model_lines + steps)
        log = sc.ccx("job.inp", "job")
    finally:
        sc.close()
    txt = open("job.dat", encoding="latin-1").read()
    lam = parse_eigenvalues(txt)
    if len(lam) < n:
        raise SystemExit(f"CalculiX: expected {n} modes, found {len(lam)}")
    fr = np.sqrt(np.maximum(lam[:n], 0.0)) / (2 * np.pi)
    gam, meff, tot = parse_participation(txt, n)
    blocks = parse_frd_disp_blocks("job.frd", len(mesh.nodes))
    rf = parse_rf_blocks(txt, held)
    if len(blocks) != n + 3 or len(rf) != n + 3:
        raise SystemExit(f"CalculiX: expected {n} mode shapes and 3 static fields, found {len(blocks)} displacement "
                         f"and {len(rf)} reaction blocks")
    res = dict(freqs=fr, rs_f=fr, rs_phi=np.array(blocks[:n]), rs_gam=gam, rs_meff=meff, rs_mtot=tot,
               rs_react=rf[:n], rs_static=np.array(blocks[n:]) / G_STATIC, rs_sreact=rf[n:] / G_STATIC,
               nodes=mesh.nodes)
    ver = re.search(r"Version\s+(\S+)", log)
    res["solver"] = "CalculiX " + ("C3D10" if mesh.quadratic else "C3D4") + \
        f" ({ver.group(1).rstrip(',') if ver else '2.x'})"
    res["notes"] = np.array([f"CalculiX: {n} modes ({fr[0]:.5g} to {fr[-1]:.5g} Hz); participation factors, effective "
                             "modal masses and total mass as CalculiX prints them; modal reactions = its RF."])
    np.savez_compressed(out, **res)


def main(job_path):
    st, mesh, out = load_job(job_path)
    if getattr(mesh, "is_hex", False):
        from .calculix_hex import run as run_hex
        run_hex(st, mesh, out)
        return
    if st.type == "harmonic":
        harmonic_run(st, mesh, out)
        return
    if st.type == "shock":
        spectrum_run(st, mesh, out)
        return
    if st.type == "creep":
        ok, log, back = creep_deck(st, mesh)
    else:
        write_inp(st, mesh, "job.inp")
        thin = None
        if st.type == "dynamic":                 # keep every k-th displacement block (and the last) of job.frd
            nst = max(int(st.n_steps), 1)
            thin = (max(nst // 60, 1), nst)
        ok, log, _where = run_ccx("job", thin=thin)
    if not ok or "*ERROR" in log:
        err = [l for l in log.splitlines() if "ERROR" in l][:10]
        raise SystemExit("CalculiX failed:\n" + "\n".join(err or log.splitlines()[-15:]))
    res = parse_dat("job.dat", len(mesh.nodes), HELD.get("mask"))
    if st.type == "thermal" and st.transient:
        fr, tm = parse_dat_temp_history("job.dat", len(mesh.nodes))
        nst = max(int(st.n_steps), 1)
        # every max(nst // 60, 1)-th increment and the last, by the printed times (write_inp asks CalculiX for just
        # those; a build printing every increment gives the same frames)
        inc = np.rint(tm / (st.t_end / nst)).astype(int)
        keep = [i for i in range(len(tm)) if inc[i] % max(nst // 60, 1) == 0 or i == len(tm) - 1]
        res["frames"] = np.vstack([np.full((1, len(mesh.nodes)), st.t_init), fr[keep]])
        res["times"] = np.concatenate([[0.0], tm[keep]])
        res["temp"] = fr[-1]
    if st.type == "dynamic":
        from .model import dyn_times
        tt = dyn_times(st)
        ht, hu = parse_dat_probe_history("job.dat")
        if len(ht) != len(tt) - 1 or np.abs(ht - tt[1:]).max() > 1e-6 * tt[-1]:
            raise SystemExit(f"CalculiX did not keep the fixed time step ({len(ht)} of {len(tt) - 1} increments)")
        fr, ft = parse_frd_history("job.frd", len(mesh.nodes))
        if not len(fr):
            raise SystemExit("CalculiX wrote no displacement frames")
        z3 = np.zeros((1, len(mesh.nodes), 3))
        if ft[0] > 1e-9 * tt[-1]:                        # no frame for t = 0 in the file: the model starts at rest
            fr, ft = np.concatenate([z3, fr]), np.concatenate([[0.0], ft])
        res.update(disp=fr[-1], frames=fr, times=ft, hist_t=tt, hist_u=np.vstack([np.zeros((1, 3)), hu]))
    res["solver"] = "CalculiX " + ("C3D10" if mesh.quadratic else "C3D4") + " (" + \
        (re.search(r"Version\s+(\S+)", log).group(1) if re.search(r"Version\s+(\S+)", log) else "2.x") + ")"
    res["nodes"] = mesh.nodes
    if st.type == "contact":
        res["notes"] = np.array(["CalculiX surface-to-surface penalty contact (linear pressure-overclosure)."])
    if st.type in ("static", "contact", "nonlinear"):
        corr = HELD.get("load")
        if corr is not None and "reaction" in res and np.abs(corr).sum() > 0:
            res["reaction"] = np.asarray(res["reaction"], float) - corr
            follow = st.type == "nonlinear" and (st.nlgeom or st.hyper) and any(
                l.kind in ("pressure", "pressure_field") for l in st.loads)
            res["notes"] = np.array(["CalculiX reaction = sum of RF over the held directions of the fixture nodes, "
                                     "plus the part of the loads applied directly on held nodes (which CalculiX's "
                                     f"RF leaves out: {np.linalg.norm(corr):.4g} N here" +
                                     ("; for the pressure taken on the undeformed faces" if follow else "") + ")."])
        else:
            res["notes"] = np.array(["CalculiX reaction = sum of RF over the held directions of the fixture nodes."])
        if st.type == "contact":
            res["notes"] = np.array(["CalculiX surface-to-surface penalty contact (linear pressure-overclosure). " +
                                     str(res["notes"][0])])
    if st.type == "creep":
        fr, ft = parse_frd_history("job.frd", len(mesh.nodes))
        if not len(fr):
            raise SystemExit("CalculiX wrote no creep frames")
        t_h = back.hours(ft)
        if ft[0] < 1e-5:
            t_h[0] = 0.0                                             # the state as the loads go on
        res.update(disp=fr[-1], frames=fr, times=t_h, notes=np.array(back.note, dtype=str))
        for key_, S in (("vm0", parse_frd_last("job.frd", len(mesh.nodes), "STRESS", 6, first=True)),
                        ("vm", parse_frd_last("job.frd", len(mesh.nodes), "STRESS", 6))):
            if S is None:
                continue
            sx, sy_, sz, txy, tyz, tzx = S.T
            res[key_] = back.stress * np.sqrt(0.5 * ((sx - sy_) ** 2 + (sy_ - sz) ** 2 + (sz - sx) ** 2)
                                              + 3 * (txy ** 2 + tyz ** 2 + tzx ** 2))
        pe = parse_frd_last("job.frd", len(mesh.nodes), "PE", 1)     # CalculiX writes the creep strain as PEEQ
        if pe is not None:
            res["ceeq"] = pe[:, 0]
    if st.type == "nonlinear" and os.path.exists("job.frd"):
        S = parse_frd_last("job.frd", len(mesh.nodes), "STRESS", 6)
        if S is not None:
            sx, sy_, sz, txy, tyz, tzx = S.T
            res["vm"] = np.sqrt(0.5 * ((sx - sy_) ** 2 + (sy_ - sz) ** 2 + (sz - sx) ** 2) + 3 * (txy ** 2 + tyz ** 2 + tzx ** 2))
        pe = parse_frd_last("job.frd", len(mesh.nodes), "PE", 1)
        if pe is not None:
            res["peeq"] = pe[:, 0]
    if st.type in ("frequency", "buckling") and os.path.exists("job.frd"):
        modes = parse_frd_modes("job.frd", len(mesh.nodes))
        if modes:
            res["modes"] = np.array(modes)
    np.savez_compressed(out, **res)


if __name__ == "__main__":
    main(sys.argv[1])
