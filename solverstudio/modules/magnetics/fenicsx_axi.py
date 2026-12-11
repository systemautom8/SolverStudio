"""FEniCSx: axisymmetric magnetostatics, A_phi(r, z), P2 Lagrange - runs INSIDE WSL with python3 (PETSc) or with the
Python of the Windows solver pack (SciPy linear algebra: structural/fenicsx_la.py; forms compiled by the pack's GCC).
    python fenicsx_axi.py job.json out.json     (cwd contains mesh.npz, metres)
Weak form (independent of GetDP's 1-form formulation):
    int nu [ dA/dz dv/dz + (1/r) d(rA)/dr (1/r) d(rv)/dr ] 2 pi r dr dz = int J v 2 pi r dr dz,   A = 0 on the axis
    and on the outer boundary.  B_z = (1/r) d(rA)/dr,  B_r = -dA/dz;  energy W = int B.B nu / 2 * 2 pi r dr dz.
"""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "structural"))
if sys.platform == "win32":
    import ss_jit                                         # noqa: E402 - structural/ss_jit.py: forms built by GCC
    ss_jit.install()
import numpy as np  # noqa: E402
from mpi4py import MPI  # noqa: E402
import basix.ufl  # noqa: E402
import ufl  # noqa: E402
from dolfinx import fem, mesh as dmesh, geometry  # noqa: E402
from fenicsx_la import LinearProblem  # noqa: E402 - PETSc's in WSL, SciPy's stand-in on Windows

job = json.load(open(sys.argv[1]))
z = np.load("mesh.npz")
X, T, reg, Rout = z["nodes"], z["tris"], z["region"], float(z["Rout"])
el = basix.ufl.element("Lagrange", "triangle", 1, shape=(2,))
msh = dmesh.create_mesh(MPI.COMM_SELF, T.astype(np.int64), el, X)
# region of each dolfinx cell: match by centroid
from scipy.spatial import cKDTree
cen = X[T].mean(axis=1)
nc = msh.topology.index_map(2).size_local
conn = msh.geometry.dofmap[:nc]
cen_d = msh.geometry.x[conn][:, :, :2].mean(axis=1)
d, idx = cKDTree(cen).query(cen_d)
assert d.max() < 1e-9 * Rout
ct = dmesh.meshtags(msh, 2, np.arange(nc, dtype=np.int32), reg[idx].astype(np.int32))
dx = ufl.Measure("dx", domain=msh, subdomain_data=ct, metadata={"quadrature_degree": 6})
MU0 = 4e-7 * np.pi
r1, r2, h, NI = job["r1"], job["r2"], job["h"], job["NI"]
J = NI / ((r2 - r1) * h)
nu_air = 1.0 / MU0
nu_core = 1.0 / (MU0 * float(job.get("mu_r", 1.0)))
V = fem.functionspace(msh, ("Lagrange", 2))
A, v = ufl.TrialFunction(V), ufl.TestFunction(V)
x = ufl.SpatialCoordinate(msh)
r = x[0]


def Bz(w):
    return w / r + w.dx(0)


def Br(w):
    return -w.dx(1)


def form(nu, tag):
    return nu * (Br(A) * Br(v) + Bz(A) * Bz(v)) * 2 * ufl.pi * r * dx(tag)


a = form(nu_air, 2) + form(nu_air, 3)
if 1 in reg:
    a += form(nu_core, 1)
L = J * v * 2 * ufl.pi * r * dx(2)
msh.topology.create_connectivity(1, 2)
bf = dmesh.exterior_facet_indices(msh.topology)
bc = fem.dirichletbc(0.0, fem.locate_dofs_topological(V, 1, bf), V)      # axis + outer boundary
Ah = LinearProblem(a, L, bcs=[bc], petsc_options={"ksp_type": "preonly", "pc_type": "lu"},
                   petsc_options_prefix="mag_").solve()


def energy(nu, tag):
    return fem.assemble_scalar(fem.form(0.5 * nu * (Br(Ah) ** 2 + Bz(Ah) ** 2) * 2 * ufl.pi * r * dx(tag)))


W = energy(nu_air, 2) + energy(nu_air, 3) + (energy(nu_core, 1) if 1 in reg else 0.0)
# on-axis field: B_z(0, z) = 2 dA/dr at r = 0 (A ~ r B_z / 2 near the axis)
Vg = fem.functionspace(msh, ("DG", 1))
ex = fem.Expression(Ah.dx(0), Vg.element.interpolation_points)
g = fem.Function(Vg)
g.interpolate(ex)
tree = geometry.bb_tree(msh, 2)


def b_axis(zq):
    pt = np.array([[1e-9 * Rout, zq, 0.0]])
    cells = geometry.compute_colliding_cells(msh, geometry.compute_collisions_points(tree, pt), pt).links(0)
    return 2.0 * float(g.eval(pt, cells[:1])[0])


json.dump({"B0": abs(b_axis(0.0)), "Bz": abs(b_axis(job["z_probe"])), "W": float(W)}, open(sys.argv[2], "w"))
print("done", b_axis(0.0), W)
