"""The two optimisers of the design-optimisation study, as general functions: the smallest f(x) for lo <= x <= hi with
every margin g(x) >= 0. Both know nothing about beams, so published test functions run through the same code as the
user's design (tests/bench_optimise_ref.py).

    slsqp(f, g, lo, hi)     gradient method (SciPy SLSQP) from many starting points and from the best points of a scan,
                            the best end point wins
    genetic(f, g, lo, hi)   genetic algorithm (pymoo), its best point refined by COBYLA, which needs no gradients

x[0], x[1] ... are numbers, or arrays with one entry per design: the genetic algorithm asks for a whole generation at
once (one design at a time took 9 s per study). g returns a list of one margin per limit, each measured in its own limit
(0.01 = 1 % to spare, 0 = on the limit). Both optimisers work on the unit box with an objective of order one: SLSQP and
COBYLA take their steps and tolerances in the numbers they are given, and until 2026-12-25 a stress margin in MPa stood
next to a deflection margin in mm.

A point counts as a design only when every margin is above -FEASIBLE, whatever the optimiser reports about itself."""
from __future__ import annotations

import numpy as np

FEASIBLE = 1e-6             # a limit may be passed by a millionth of itself: the rounding of the optimisers' last step


class NoDesign(RuntimeError):
    """No design keeps every limit. plain: domains.run shows the message as it is, without the class name."""
    plain = True


NOTHING = "found no section that keeps every limit. Allow a larger section or relax a limit."


class _Scaled:
    """The problem on the unit box."""

    def __init__(self, f, g, lo, hi, points):
        self.lo, self.hi = np.asarray(lo, float), np.asarray(hi, float)
        self.f_raw, self.g_raw = f, g
        self.size = 1.0
        v = [abs(self.f(u)) for u in points]
        v = [x for x in v if np.isfinite(x) and x > 0]
        self.size = float(np.median(v)) if v else 1.0

    def x(self, u):
        # COBYLA may look a little outside the box, where a width would be negative
        return self.lo + np.clip(np.asarray(u, float), 0.0, 1.0) * (self.hi - self.lo)

    def f(self, u):
        return float(self.f_raw(self.x(u))) / self.size

    def g(self, u):
        return np.atleast_1d(np.asarray(self.g_raw(self.x(u)), float))

    def generation(self, U):
        """f (n,) and the margins (n, limits) of the n points in the rows of U."""
        x = self.x(U).T
        f = np.broadcast_to(np.asarray(self.f_raw(x), float), (len(U),)) / self.size
        g = np.stack([np.broadcast_to(np.asarray(v, float), (len(U),)) for v in self.g_raw(x)], axis=1)
        return f, g

    def good(self, u):
        m = self.g(u)
        return bool(np.all(np.isfinite(m)) and m.min() >= -FEASIBLE and np.isfinite(self.f(u)))

    def best(self, points):
        """The lowest of the points that keep every limit, or None."""
        ok = [np.clip(np.asarray(u, float), 0.0, 1.0) for u in points if u is not None and np.all(np.isfinite(u))]
        ok = [u for u in ok if self.good(u)]
        return min(ok, key=self.f) if ok else None


def _starts(n, d):
    """The corner with every value at its largest, the points halfway back from it, and an even spread (Halton)."""
    from scipy.stats import qmc
    top = np.ones(d)
    half = [np.where(np.arange(d) == i, 0.5, 1.0) for i in range(d)]
    return [top] + half + list(qmc.Halton(d, scramble=False).random(n + 1)[1:])     # (its first point is a corner)


def slsqp(f, g, lo, hi, starts=24):
    """(x, f(x)) of the best design from the gradient method. Raises NoDesign."""
    from scipy.optimize import minimize
    d = len(lo)
    pts = _starts(starts, d)
    s = _Scaled(f, g, lo, hi, pts)
    # where the designs that keep the limits fill a small part of the box, no start may lie near the best one
    # (published problem G08: a valley beside it was returned, 2026-12-28)
    scan = [u for u in _starts(1000, d) if s.good(u)]
    near = sorted(scan, key=s.f)[:5]
    pts += near
    def climb(u0, box):
        return minimize(s.f, u0, method="SLSQP", bounds=box, constraints=[{"type": "ineq", "fun": s.g}],
                        options={"ftol": 1e-13, "maxiter": 300}).x
    whole = [(0.0, 1.0)] * d
    ends = [climb(u0, whole) for u0 in pts]
    # the first step of the method may leap out of a small region of good designs: from the scan it also starts inside
    # a box of 5 % around the point, then goes on from there without the box
    for u0 in near:
        u1 = climb(u0, [(max(0.0, v - 0.05), min(1.0, v + 0.05)) for v in u0])
        if s.good(u1):
            ends += [u1, climb(u1, whole)]
    u = s.best(ends)
    if u is None:
        raise NoDesign(NOTHING)
    return s.x(u), float(f(s.x(u)))


def genetic(f, g, lo, hi, pop=80, generations=300, seed=1):
    """(x, f(x)) of the best design from the genetic algorithm and its refinement. Raises NoDesign."""
    from pymoo.algorithms.soo.nonconvex.ga import GA
    from pymoo.core.problem import Problem
    from pymoo.optimize import minimize as run_ga
    from scipy.optimize import minimize
    d = len(lo)
    s = _Scaled(f, g, lo, hi, _starts(24, d))
    m = len(s.g(np.ones(d)))

    class Unit(Problem):
        def __init__(self):
            super().__init__(n_var=d, n_obj=1, n_ieq_constr=m, xl=np.zeros(d), xu=np.ones(d))

        def _evaluate(self, X, out, *a, **k):
            f_, g_ = s.generation(np.asarray(X, float))
            out["F"] = f_[:, None]
            out["G"] = np.nan_to_num(-g_, nan=1e30, posinf=1e30, neginf=-1e30)      # pymoo: kept when <= 0
    r = run_ga(Unit(), GA(pop_size=pop), ("n_gen", generations), seed=seed, verbose=False)
    if r.X is None:
        raise NoDesign(NOTHING)
    u = np.atleast_1d(np.asarray(r.X, float)).ravel()[:d]
    box = [{"type": "ineq", "fun": lambda v: np.asarray(v, float)},
           {"type": "ineq", "fun": lambda v: 1.0 - np.asarray(v, float)}]
    ends = [u]
    for step in (0.02, 0.002):                                  # a second, shorter pass from the first one's end
        r = minimize(s.f, ends[-1], method="COBYLA", constraints=[{"type": "ineq", "fun": s.g}] + box,
                     options={"rhobeg": step, "tol": 1e-11, "maxiter": 4000})
        ends.append(r.x)
    u = s.best(ends)
    if u is None:
        raise NoDesign(NOTHING)
    return s.x(u), float(f(s.x(u)))
