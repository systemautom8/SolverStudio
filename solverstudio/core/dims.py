"""Sizes typed for a box, a cylinder or a tube (New Study dialogs): what can be meshed, and what to say otherwise."""
import math

SMALLEST, LARGEST = 1e-3, 1e7           # mm: 1 micrometre to 10 km (both tried on the mesher, 2026-12-23)
NEED = {"box": ("x", "y", "z"), "cylinder": ("r", "h"), "tube": ("ro", "ri", "h")}


def problem(kind, vals):
    """Why these dimensions cannot be used, in plain words; '' when they can."""
    need = NEED[kind]
    if len(vals) < len(need):
        return f"Enter {len(need)} dimensions, each above zero."
    vals = vals[:len(need)]
    if any(not math.isfinite(v) or v <= 0 for v in vals):
        return f"Enter {len(need)} dimensions, each above zero."
    if any(not SMALLEST <= v <= LARGEST for v in vals):
        return "Each dimension must be between 0.001 mm and 10,000,000 mm (10 km)."
    if kind == "tube" and vals[1] >= vals[0]:
        return "The tube's inner radius must be smaller than its outer radius."
    return ""
