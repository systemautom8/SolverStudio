"""Thermo-elastic-plastic stage of the Manufacturing study (welding and additive manufacturing): residual stress and
distortion from the temperature history of the thermal stage. Two independent chains:
  scikit-fem thermal -> scikit-fem J2 (mech_skfem.py)          result "scikit-fem"
  FEniCSx thermal    -> CalculiX *PLASTIC (mech_calculix.py)   result "FEniCSx + CalculiX"
Units: mm, N, MPa, degC. Properties per body, temperature-independent (room-temperature values of each material).
"""
from __future__ import annotations

import copy
import json
import os
import subprocess
import sys

import numpy as np

ELASTIC_SY = 1e30            # a material without a yield strength stays elastic


def element_mech(st, mesh):
    """Per element: E (MPa), nu, alpha (1/K), yield sy (MPa), hardening H (MPa) of its body's material."""
    from ..structural.model import element_materials, body_material, plastic_params
    em = element_materials(st, mesh)
    tb = np.asarray(mesh.tet_body)
    sy = np.full(len(tb), ELASTIC_SY)
    H = np.zeros(len(tb))
    for b in np.unique(tb):
        m = body_material(st, int(b))
        s2 = copy.deepcopy(st)
        s2.material = m
        s2.yield_mpa = 0.0 if m is not st.material else st.yield_mpa
        E = float(m["E"]) * 1000.0
        y, _et, h = plastic_params(s2, E) if float(m.get("yield_mpa") or 0) > 0 or s2.yield_mpa else (0.0, 0.0, 0.0)
        if y > 0:
            sy[tb == b], H[tb == b] = y, h
    return dict(E=em["E"], nu=em["nu"], alpha=em["alpha"], sy=sy, H=H)


def prepare(st, mesh, frames, times, t_on, workdir, T_ref=None, mat=None):
    """Write the mechanical job (frames: (K, N) temperatures at `times`, frame 0 = the start)."""
    from ..structural.common import face_node_ids
    os.makedirs(workdir, exist_ok=True)
    mat = mat or element_mech(st, mesh)
    npz = os.path.abspath(os.path.join(workdir, "mfg_mech.npz"))
    np.savez(npz, X=mesh.nodes, tets=mesh.tets, frames=np.asarray(frames, float), times=np.asarray(times, float),
             t_on=np.asarray(t_on, float), **{k: np.asarray(v, float) for k, v in mat.items()})
    fx = [{"kind": f.kind, "nodes": [int(i) for i in face_node_ids(mesh, f.faces)]} for f in st.fixtures
          if f.kind in ("fixed", "fix_x", "fix_y", "fix_z")]
    job = {"npz": npz, "out": os.path.abspath(os.path.join(workdir, "mfg_mech_out.npz")), "fixtures": fx,
           "T_ref": float(st.t_init if T_ref is None else T_ref)}
    jp = os.path.join(workdir, "mfg_mech.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(job, fh)
    return jp


def run(name, jp, workdir, log=None):
    """name: 'scikit-fem' or 'CalculiX' -> result dict (disp, frames, vm, peeq, stress)."""
    from ...core import runctl
    jp = os.path.abspath(jp)
    workdir = os.path.abspath(workdir)
    job = json.load(open(jp, encoding="utf-8"))
    if name == "scikit-fem":
        here = os.path.dirname(os.path.abspath(__file__))
        root = os.path.dirname(os.path.dirname(os.path.dirname(here)))
        flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
        if os.path.exists(job["out"]):
            os.remove(job["out"])
        p = runctl.run([sys.executable, "-u", "-m", "solverstudio.modules.manufacturing.mech_skfem", jp],
                       capture_output=True, text=True, cwd=workdir, creationflags=flags,
                       env={**os.environ, "PYTHONPATH": root})
        txt = (p.stdout or "") + (p.stderr or "")
        with open(os.path.join(workdir, "mech_scikit-fem.log"), "w", encoding="utf-8", errors="replace") as fh:
            fh.write(txt)
        if log:
            log(txt[-1500:])
        if p.returncode != 0 or not os.path.exists(job["out"]):
            raise RuntimeError("scikit-fem (thermo-plastic) failed:\n" + "\n".join(txt.strip().splitlines()[-12:]))
        z = np.load(job["out"])
        return {k: z[k] for k in z.files}
    if name == "CalculiX":
        from .mech_calculix import solve
        return solve(job, os.path.join(workdir, "ccx"))
    raise ValueError(f"unknown thermo-plastic solver {name}")


# ---------------------------------------------------------------------------------------------- exact (uniaxial)
def uniaxial_constrained(E, alpha, sy, H, dT_path, n_sub=2000):
    """Axial stress of a bar held at both ends (free sideways: uniaxial stress) whose uniform temperature follows the
    piecewise-linear path dT_path (temperature changes from T_ref), elastic - linear isotropic hardening (yield
    sy + H ep). The total strain is zero, so  sigma = -E (alpha dT + ep);  the return mapping of this 1-D model is exact
    for piecewise-linear loading (each sub-step is linear). Returns the stress after every point of the path."""
    ep, eq, out = 0.0, 0.0, []
    prev = dT_path[0]
    for dT in dT_path[1:]:
        for s in np.linspace(prev, dT, n_sub + 1)[1:]:
            sig_tr = -E * (alpha * s + ep)
            f = abs(sig_tr) - (sy + H * eq)
            if f > 0:
                d = f / (E + H)
                ep += np.sign(sig_tr) * d
                eq += d
        out.append(-E * (alpha * dT + ep))
        prev = dT
    return out
