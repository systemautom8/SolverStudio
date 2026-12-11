"""Linear algebra for the FEniCSx scripts, with or without PETSc. Self-contained (no SolverStudio imports).

In WSL, DOLFINx comes with PETSc and SLEPc (Ubuntu packages) and the scripts use them as before. The conda-forge
DOLFINx for Windows (fenics-dolfinx 0.11, win-64) has no PETSc: there DOLFINx's own assemblers fill its CSR matrices,
SciPy factorises them (SuperLU) and ARPACK (scipy.sparse.linalg.eigsh) solves the eigenproblems. This module gives
both the same small interface - the subset of petsc4py / slepc4py / dolfinx.fem.petsc the scripts call - so the
finite-element side of every script (the forms, the meshes, the boundary conditions) is one and the same code:

    from fenicsx_la import PETSc, SLEPc, assemble_matrix, assemble_vector, LinearProblem, set_bc, apply_lifting, xvec

xvec(f) stands for f.x.petsc_vec. The stand-ins keep PETSc's meaning: assemble_matrix(a, bcs, diag) zeroes the rows
and columns of the held dofs and puts diag on their diagonal; eigenproblems are solved on the free dofs only (a held
dof has diag 1 in the stiffness and 0 in the mass - an infinite eigenvalue that shift-and-invert near the target never
returns in SLEPc either).
"""
from __future__ import annotations

import numpy as np

try:                                                      # WSL: the real PETSc / SLEPc
    from petsc4py import PETSc                            # noqa: F401
    from slepc4py import SLEPc                            # noqa: F401
    from dolfinx.fem.petsc import (assemble_matrix, assemble_vector, LinearProblem, set_bc,  # noqa: F401
                                   apply_lifting)
    BACKEND = "PETSc"

    def xvec(f):
        return f.x.petsc_vec
except ImportError:
    BACKEND = "SciPy"


if BACKEND == "SciPy":
    import scipy.sparse as sps
    import scipy.sparse.linalg as spla

    def _factor(A):
        """Sparse LU of a CSR matrix (SuperLU; minimum degree on A^T + A suits the symmetric FE patterns)."""
        return spla.splu(sps.csc_matrix(A), permc_spec="MMD_AT_PLUS_A")

    class Vec:
        """A vector: .array is the data (a view when it wraps a DOLFINx function's array)."""

        def __init__(self, array):
            self.array = array

        def ghostUpdate(self, *a, **k):          # one process: nothing to exchange
            pass

        def destroy(self):
            pass

        def norm(self):
            return float(np.linalg.norm(self.array))

        def duplicate(self):
            return Vec(np.zeros_like(self.array))

        def scale(self, a):
            self.array *= a

        def copy(self):
            return Vec(self.array.copy())

    def xvec(f):
        return Vec(f.x.array)

    class Mat:
        """A CSR matrix and the dofs its Dirichlet conditions hold."""

        def __init__(self, A, held):
            self.A = sps.csr_matrix(A)
            self.held = np.asarray(held, np.int64)

        def assemble(self):
            pass

        def destroy(self):
            pass

        def getSize(self):
            return self.A.shape

        def getValuesCSR(self):
            return self.A.indptr, self.A.indices, self.A.data

        def createVecs(self):
            n = self.A.shape[0]
            return Vec(np.zeros(n)), Vec(np.zeros(n))

        def createVecRight(self):
            return Vec(np.zeros(self.A.shape[1]))

        def createVecLeft(self):
            return Vec(np.zeros(self.A.shape[0]))

        def mult(self, x, y):
            y.array[:] = self.A @ x.array

    def _held(bcs):
        if not bcs:
            return np.zeros(0, np.int64)
        return np.unique(np.concatenate([np.asarray(bc.dof_indices()[0], np.int64) for bc in bcs]))

    def assemble_matrix(form, bcs=None, diag=1.0):
        from dolfinx import fem
        M = fem.assemble_matrix(form, bcs=list(bcs or []), diag=diag)
        M.scatter_reverse()
        return Mat(M.to_scipy().tocsr(), _held(bcs))

    def assemble_vector(form):
        from dolfinx import fem, la
        b = fem.assemble_vector(form)
        b.scatter_reverse(la.InsertMode.add)
        return Vec(b.array.copy())

    def apply_lifting(b, a, bcs, x0=None, alpha=1.0):
        from dolfinx import fem
        x0a = [x.array if isinstance(x, Vec) else np.asarray(x) for x in x0] if x0 else None
        fem.apply_lifting(b.array, list(a), [list(bb) for bb in bcs], x0=x0a, alpha=alpha)

    def set_bc(b, bcs, x0=None, alpha=1.0):
        x0a = (x0.array if isinstance(x0, Vec) else np.asarray(x0)) if x0 is not None else None
        for bc in bcs:
            bc.set(b.array, x0=x0a, alpha=alpha)

    class LinearProblem:
        """a(u, v) = L(v) with Dirichlet conditions; solve() returns the solution as a DOLFINx function."""

        def __init__(self, a, L, bcs=None, petsc_options_prefix=None, petsc_options=None, u=None):
            from dolfinx import fem
            if u is None:                        # the trial function's space (argument number 1 of the UFL form)
                V = next(x for x in a.arguments() if x.number() == 1).ufl_function_space()
                u = fem.Function(V)
            self.a, self.L = fem.form(a), fem.form(L)
            self.bcs = list(bcs or [])
            self.u = u
            self._lu = None

        def solve(self):
            from dolfinx import fem, la
            if self._lu is None:                 # the matrix does not change between solves (transient loops)
                self._lu = _factor(assemble_matrix(self.a, self.bcs, 1.0).A)
            b = fem.assemble_vector(self.L)
            fem.apply_lifting(b.array, [self.a], [self.bcs])
            b.scatter_reverse(la.InsertMode.add)
            for bc in self.bcs:
                bc.set(b.array)
            self.u.x.array[:] = self._lu.solve(b.array)
            self.u.x.scatter_forward()
            return self.u

    class _PC:
        def __init__(self):
            self.type = "lu"

        def setType(self, t):
            self.type = str(t)

        def setFactorSolverType(self, t):
            pass

    class KSP:
        """preonly + LU (SuperLU), or cg with a Jacobi preconditioner (for symmetric positive definite matrices that
        change at every Newton step - the melting solver - where a factorisation per step is the cost)."""

        def __init__(self):
            self._lu = None
            self._A = None
            self.type = "preonly"
            self._pc = _PC()
            self.rtol = 1e-12

        def create(self, comm=None):
            return self

        def setOperators(self, A, P=None):
            self._A = A.A
            self._lu = None if self.type == "cg" else _factor(A.A)

        def setType(self, t):
            self.type = str(t)

        def setTolerances(self, rtol=None, atol=None, divtol=None, max_it=None):
            if rtol:
                self.rtol = float(rtol)

        def getPC(self):
            return self._pc

        def solve(self, b, x):
            if self.type != "cg":
                x.array[:] = self._lu.solve(b.array)
                return
            d = self._A.diagonal()
            Minv = spla.LinearOperator(self._A.shape, matvec=lambda v: v / d, dtype=float)
            sol, info = spla.cg(self._A, b.array, rtol=self.rtol, atol=0.0, M=Minv, maxiter=20 * self._A.shape[0])
            if info != 0:                       # did not converge: fall back to the direct solve
                sol = _factor(self._A).solve(b.array)
            x.array[:] = sol

        def destroy(self):
            self._lu = None
            self._A = None

    class _Enum:
        def __init__(self, **kw):
            self.__dict__.update(kw)

    class PETSc:                                    # noqa: N801 - stands for the petsc4py module
        ScalarType = np.float64
        InsertMode = _Enum(ADD="add", INSERT="insert", ADD_VALUES="add", INSERT_VALUES="insert")
        ScatterMode = _Enum(REVERSE="reverse", FORWARD="forward")
        KSP = KSP

    class _ST:
        def __init__(self):
            self.shift = None
            self._ksp = KSP()

        def setType(self, t):
            pass

        def setShift(self, s):
            self.shift = float(s)

        def getKSP(self):
            return self._ksp

    class EPS:
        """Generalised eigenproblem A x = lam B x near a target, on the free dofs (ARPACK through SciPy).

        GHEP (B the mass: symmetric positive definite on the free dofs): shift-and-invert eigsh at the target.
        GNHEP is only used for linear buckling (A the stiffness, B = -K_geometric, indefinite): solved as the
        symmetric problem B x = mu A x with A positive definite, mu = 1 / lam, largest mu first = the smallest
        positive load factors."""

        class ProblemType:
            GHEP, GNHEP, HEP, NHEP = "GHEP", "GNHEP", "HEP", "NHEP"

        class Which:
            TARGET_MAGNITUDE, TARGET_REAL, SMALLEST_MAGNITUDE = "TM", "TR", "SM"

        def __init__(self):
            self.A = self.B = None
            self.ptype, self.nev, self.target, self.tol, self.maxit = "GHEP", 6, 0.0, 1e-12, 2000
            self._st = _ST()
            self.vals, self.vecs = np.zeros(0), np.zeros((0, 0))

        def create(self, comm=None):
            return self

        def setOperators(self, A, B=None):
            self.A, self.B = A, B

        def setProblemType(self, t):
            self.ptype = t

        def setDimensions(self, nev, *a):
            self.nev = int(nev)

        def setTarget(self, t):
            self.target = float(t)

        def setWhichEigenpairs(self, w):
            pass

        def getST(self):
            return self._st

        def setTolerances(self, tol=None, max_it=None):
            self.tol = float(tol) if tol else self.tol
            self.maxit = int(max_it) if max_it else self.maxit

        def solve(self):
            n = self.A.A.shape[0]
            held = np.union1d(self.A.held, self.B.held if self.B is not None else [])
            free = np.setdiff1d(np.arange(n), held)
            K = self.A.A[free][:, free].tocsc()
            M = self.B.A[free][:, free].tocsc() if self.B is not None else sps.identity(len(free), format="csc")
            k = max(1, min(self.nev, len(free) - 2))
            sigma = self._st.shift if self._st.shift is not None else self.target
            # ARPACK's tol is the relative accuracy of the Ritz values: 1e-10 gives eigenvalues to ~10 digits (SLEPc's
            # 1e-12 is a residual norm); a tighter value only makes clustered spectra (the gradient null space of the
            # Maxwell cavity) crawl. Pairs that converged are kept when ARPACK stops at its iteration limit.
            tol = max(self.tol, 1e-10)
            ncv = min(len(free) - 1, max(2 * k + 1, 40))
            try:
                if self.ptype == "GNHEP":
                    lu = _factor(K)
                    Kinv = spla.LinearOperator(K.shape, matvec=lu.solve, dtype=float)
                    mu, v = spla.eigsh(M, k=k, M=K, Minv=Kinv, which="LA", tol=tol, ncv=ncv, maxiter=self.maxit * 5)
                else:
                    vals, v = spla.eigsh(K, k=k, M=M, sigma=sigma, which="LM", tol=tol, ncv=ncv,
                                         maxiter=self.maxit * 5)
            except spla.ArpackNoConvergence as ex:
                if self.ptype == "GNHEP":
                    mu, v = ex.eigenvalues, ex.eigenvectors
                else:
                    vals, v = ex.eigenvalues, ex.eigenvectors
            if self.ptype == "GNHEP":
                keep = mu > 0
                vals, v = 1.0 / mu[keep], v[:, keep]
            o = np.argsort(vals)
            self.vals = vals[o]
            full = np.zeros((n, len(o)))
            full[free] = v[:, o]
            self.vecs = full

        def getConverged(self):
            return len(self.vals)

        def getEigenpair(self, i, vr=None, vi=None):
            if vr is not None:
                vr.array[:] = self.vecs[:, i]
            if vi is not None:
                vi.array[:] = 0.0
            return complex(self.vals[i], 0.0)

        def destroy(self):
            pass

    class SLEPc:                                    # noqa: N801 - stands for the slepc4py module
        EPS = EPS
