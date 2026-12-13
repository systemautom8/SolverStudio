"""scikit-fem: axisymmetric magnetostatics, A_phi(r, z), P2 Lagrange - runs in SolverStudio's own process (Windows,
no WSL). Written for scikit-fem on its own (no code shared with the FEniCSx or GetDP scripts); the same problem on the
same Gmsh mesh (magnetics/mesh.py: mesh.npz, metres; region 1 core, 2 coil, 3 air):

    int nu [ dA/dz dv/dz + (A/r + dA/dr)(v/r + dv/dr) ] 2 pi r dr dz = int J v 2 pi r dr dz,
    A = 0 on the axis and on the outer boundary;  B_z = A/r + dA/dr,  B_r = -dA/dz;  W = int nu |B|^2 / 2 dV.

On the axis A ~ r B_z(0, z) / 2, so B_z(0, z) = 2 lim A / r - read as 2 A(eps, z) / eps a hair off the axis
(eps = 1e-7 of the outer radius; A = a1 r + a2 r^2 inside a P2 element there, so the error is a2 eps).
"""
from __future__ import annotations

import math

import numpy as np

MU0 = 4e-7 * math.pi


def solve(job, mesh_path):
    from skfem import (Basis, BilinearForm, ElementTriP2, Functional, LinearForm, MeshTri, asm, condense,
                       solve as fsolve)
    z = np.load(mesh_path)
    X, T, reg, Rout = z["nodes"], z["tris"], z["region"], float(z["Rout"])
    m = MeshTri(np.ascontiguousarray(X.T, float), np.ascontiguousarray(T.T, np.int64))
    basis = Basis(m, ElementTriP2(), intorder=6)
    r1, r2, h, NI = job["r1"], job["r2"], job["h"], job["NI"]
    J = NI / ((r2 - r1) * h)
    nu_el = np.where(reg == 1, 1.0 / (MU0 * float(job.get("mu_r", 1.0))), 1.0 / MU0)
    nqp = basis.X.shape[1]
    nu = np.repeat(nu_el[:, None], nqp, axis=1)                      # (elements, quadrature points)
    Jq = np.repeat(np.where(reg == 2, J, 0.0)[:, None], nqp, axis=1)

    @BilinearForm
    def a(u, v, w):
        r = w.x[0]
        return w.nu * (u.grad[1] * v.grad[1] + (u / r + u.grad[0]) * (v / r + v.grad[0])) * 2 * np.pi * r

    @LinearForm
    def rhs(v, w):
        return w.J * v * 2 * np.pi * w.x[0]

    K = asm(a, basis, nu=nu)
    f = asm(rhs, basis, J=Jq)
    D = basis.get_dofs().all()                                       # every boundary edge: the axis and the outer arc
    A = fsolve(*condense(K, f, D=D))

    @Functional
    def energy(w):
        r = w.x[0]
        Ah = w.A
        bz = Ah / r + Ah.grad[0]
        br = -Ah.grad[1]
        return 0.5 * w.nu * (br * br + bz * bz) * 2 * np.pi * r

    W = float(energy.assemble(basis, A=basis.interpolate(A), nu=nu))
    eps = 1e-7 * Rout

    def b_axis(zq):
        P = basis.probes(np.array([[eps], [zq]]))
        return 2.0 * float((P @ A)[0]) / eps

    return {"B0": abs(b_axis(0.0)), "Bz": abs(b_axis(float(job["z_probe"]))), "W": W, "dofs": int(len(A))}


if __name__ == "__main__":
    # child-process entry (systems/domains.py _child_json): {"job": ..., "mesh_path": ...} as JSON on stdin, the result
    # as one JSON line on stdout (scikit-fem's assembly would otherwise hold the GUI's interpreter lock for seconds)
    import json
    import sys
    a = json.loads(sys.stdin.read())
    print(json.dumps(solve(a["job"], a["mesh_path"])), flush=True)
