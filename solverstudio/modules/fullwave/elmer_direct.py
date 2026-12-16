"""Direct solve of the equations Elmer assembled (run_elmer_fw.py, linear = "outside"): python elmer_direct.py <folder>
<name>. NumPy and SciPy only; runs in its own process.

Why: Elmer's iterative solvers stall on the thin-wire mesh of an antenna, and the only direct solver in its Windows
build (UMFPack) ends at 2 GB - its "Big UMFPack" too: the library reports a 4-byte long there (2026-12-15).
Elmer writes its matrix and right-hand side (<name>_sys_a.dat / _b.dat) and a restart file with its unknowns' numbering
(mesh/<name>_x.result); this solves the system with SuperLU, checks the residual against ELMER'S OWN matrix, and
writes the solution into mesh/<name>_in.result, from which Elmer computes the fields. The element formulation, the
boundary terms and the field recovery stay Elmer's: only the elimination is done here.
"""
import os
import sys
import time

import numpy as np

TOL = 1e-8                      # largest relative residual accepted


def main(wd, name):
    import scipy.sparse as sps
    import scipy.sparse.linalg as spla
    t0 = time.time()
    pre = os.path.join(wd, name + "_sys")
    n = int(float(open(pre + "_sizes.dat").read().split()[0]))
    a = np.loadtxt(pre + "_a.dat", ndmin=2)         # (np.fromfile takes nine times as long on text)
    b = np.zeros(n)
    rb = np.loadtxt(pre + "_b.dat", ndmin=2)
    b[rb[:, 0].astype(np.int64) - 1] = rb[:, 1]
    i, j, v = a[:, 0].astype(np.int64) - 1, a[:, 1].astype(np.int64) - 1, a[:, 2]
    del a
    # Elmer stores every complex number z as the real block [[re, -im], [im, re]]: the even columns hold all of it
    if n % 2:
        raise RuntimeError("the exported system is not a complex one (odd size)")
    even = j % 2 == 0
    nn = n // 2
    A = sps.coo_matrix((np.where(i[even] % 2 == 0, v[even], 1j * v[even]), (i[even] // 2, j[even] // 2)),
                       (nn, nn)).tocsr()
    r, c = i[~even], j[~even]
    A2 = sps.coo_matrix((np.where(r % 2 == 1, v[~even], -1j * v[~even]), (r // 2, c // 2)), (nn, nn)).tocsr()
    if abs(A - A2).max() > 1e-9 * abs(A).max():
        raise RuntimeError("the exported system does not have the structure of a complex one")
    del i, j, v, r, c, A2
    A.eliminate_zeros()
    f = b[0::2] + 1j * b[1::2]
    # held unknowns (rows with the diagonal only): known, taken to the right-hand side
    d = A.diagonal()
    held = (np.diff(A.indptr) == 1) & (d != 0)
    x = np.zeros(nn, complex)
    x[held] = f[held] / d[held]
    free = np.nonzero(~held)[0]
    Af = A[free][:, free].tocsc()
    g = (f - A @ x)[free]
    print(f"{nn:,} complex unknowns, {len(free):,} free, {Af.nnz:,} entries, read in {time.time() - t0:.0f} s", flush=True)
    t1 = time.time()
    lu = spla.splu(Af, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01, options=dict(SymmetricMode=True))
    y = lu.solve(g)
    nf = float(np.linalg.norm(f)) or 1.0
    for _ in range(3):                                                  # iterative refinement
        res = g - Af @ y
        if np.linalg.norm(res) < 1e-13 * nf:
            break
        y = y + lu.solve(res)
    x[free] = y
    res = float(np.linalg.norm(A @ x - f)) / nf
    print(f"factored and solved in {time.time() - t1:.0f} s, {lu.nnz:,} entries in the factors, relative residual on "
          f"Elmer's matrix {res:.2e}", flush=True)
    if not res < TOL:
        raise RuntimeError(f"the residual {res:.2e} is above {TOL:g}")
    write(os.path.join(wd, "mesh", name + "_x.result"), os.path.join(wd, "mesh", name + "_in.result"), x)


def write(src, dst, x):
    """Elmer's restart file with the values of 'e re' and 'e im' replaced (its own numbering: the Perm table)."""
    L = open(src).read().split("\n")
    at = {}
    for k, l in enumerate(L):
        if l.strip() in ("e re", "e im") and k + 1 < len(L) and L[k + 1].strip().startswith("Perm:"):
            at[l.strip()] = k
    k = at["e re"]
    m = int(L[k + 1].split()[2])
    if m != len(x):
        raise RuntimeError(f"Elmer's restart file holds {m} unknowns, the system {len(x)}")
    q = np.array([s.split()[1] for s in L[k + 2:k + 2 + m]], np.int64) - 1
    if len(np.unique(q)) != m or q.min() != 0 or q.max() != m - 1:
        raise RuntimeError("the numbering in Elmer's restart file is not one to one")
    L[k + 2 + m:k + 2 + 2 * m] = [f"{s:.16E}" for s in x[q].real]
    k = at["e im"]
    if "previous" not in L[k + 1]:
        raise RuntimeError("unexpected layout of Elmer's restart file")
    L[k + 2:k + 2 + m] = [f"{s:.16E}" for s in x[q].imag]
    with open(dst, "w") as fh:
        fh.write("\n".join(L))


if __name__ == "__main__":
    try:
        main(sys.argv[1], sys.argv[2])
    except MemoryError:
        print("ERROR: not enough memory for the direct solve of Elmer's equations", flush=True)
        sys.exit(1)
    except Exception as e:  # noqa: BLE001
        print(f"ERROR: {e}", flush=True)
        sys.exit(1)
