"""The collision model of the sub-divertor, with one switch for how D2 collides with D2. Default "real" (chosen by the user, 2026-12-27).
The coupling scripts in docs/research/reference_checks compare with EIRENE and name "eirene" themselves.

  "eirene"  as EIRENE does: BGK with EIRENE's rate. To compare with EIRENE or be coupled to it: a difference is then not due to the physics of the collisions.
  "real"    as real D2 does: ES-BGK with the measured viscosity, hot molecules in groups of their own (collisions/groups.py).
  "none"    no collisions: the view factor model, here with the same result as the other two (which molecules go up through the gates).
"""
from collisions import dvm, groups
from collisions.gas import rate_d2, rate_eirene

COLLISIONS = ("eirene", "real", "none")


def solve(geometry, mesh_size, gates, *, collisions="real", start=None, S=None, T_max=None, **kw):
    """Arguments and result as dvm.solve. "collisions" in the result: the choice made. start: an earlier result, also of another choice; used only if it was the same choice.
    S: number of speeds; for "real" that of group 0 only (S_hot: of the others), default as many as the temperatures ask for. T_max is for "eirene" and "none".
    "real" chooses how many groups: as few as keep their error below accuracy (0.02; groups.solve_within). ratio: fixes the groups instead, without estimate of their error. arriving (gas that comes in molecule by molecule): for every choice; "real" divides it over its groups (groups.divide)."""
    if collisions not in COLLISIONS:
        raise ValueError(f"collisions: {collisions!r}, must be one of {', '.join(COLLISIONS)}")
    if start is not None:
        kw.setdefault("mesh", start["mesh"])
        start = start if start.get("collisions") == collisions else None
    if collisions == "real":
        s = (groups.solve if "ratio" in kw else groups.solve_within)(geometry, mesh_size, gates, rate=rate_d2, prandtl=2 / 3, es=True, start=start, S=S, **kw)
    else:
        s = dvm.solve(geometry, mesh_size, gates, rate=rate_eirene if collisions == "eirene" else 0, accelerate=collisions == "eirene", start=start, S=S, T_max=T_max, **kw)
    return {**s, "collisions": collisions}
