"""How far apart the solvers' values of one output are - one definition for every study type's verdict.

A value that is not a number is a solver that failed, never an agreement. (Found 2026-12-21: max([1.0, nan]) is 1.0 in
Python and max(0.0, nan) is 0.0, so a NaN counted as "0 % apart" and the study was shown VERIFIED.)"""
import math


def clean(vals):
    """NaN on EVERY solver that gave the output = the output does not exist for this run (a casting that never froze):
    it is not compared. NaN on some of them stays, and spread() makes it a disagreement."""
    have = [x for x in vals if x is not None]
    if have and all(isinstance(x, float) and math.isnan(x) for x in map(float, have)):
        return [None] * len(vals)
    return list(vals)


def spread(v, ref=1.0):
    """(max - min) / ref of the values. inf when one is not finite (all of them the same infinity: 0)."""
    v = [float(x) for x in v]
    if all(math.isfinite(x) for x in v):
        r = float(ref)
        return (max(v) - min(v)) / r if math.isfinite(r) and r else (0.0 if max(v) == min(v) else math.inf)
    return 0.0 if all(math.isinf(x) and x == v[0] for x in v) else math.inf
