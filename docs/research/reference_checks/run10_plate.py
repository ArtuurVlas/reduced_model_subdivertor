"""The pump of run10 (surface 103): a plate that is seen from the front only, 14 mm in front of the pump wall, with an open gap of about 1 cm at each end. 7 % as many molecules enter the gaps as hit the plate.
Behind it nothing is pumped (all walls there, EIRENE surfaces 55-68, send D2 back) and the plate is not seen from behind: what goes in comes out through the plate, or a gap again.
Geometry jt60sa_subdivertor_run10_gaps.toml: the gaps are openings. Where it comes out: view factors of the pocket (jt60sa_run10_pump_pocket.toml, no collisions: 14 mm against a free path of some 60 mm).
It is set free there again, repeated until it no longer changes. Assumed: it leaves spread as from a wall (cosine), at the temperature of the walls."""
import os
import numpy as np
from collisions import model
from collisions.coupling import match, read_surfaces
from radiosity.constants import K_B, M_D2
from radiosity.geometry import load_geometry
from radiosity.solver import run_model
GAPS = ("gate_gap1", "gate_gap2"); POCKET = range(55, 69); KNOWN = []; W = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + "/../../..")


def pocket(surfaces, size=.004):
    """(ends of the panels on the back of the plate, {gap or surface number: (share per panel, share out of gap 1, gap 2)}) for gas that enters at a gap or is set free on a surface behind the plate."""
    m = run_model(size, 1., {g: [{"n": 1e19, "T": 300., "V": np.zeros(3)}] for g in GAPS}, geometry=load_geometry(W + "/geometries/jt60sa_run10_pump_pocket.toml")); P, F, L = m["panels"], m["F"], m["panels"]["length"]
    wall = P["label"] == "wall"; plate = P["label"] == "pump"; q = match(P, {k: surfaces[k] for k in POCKET}, far=.4); out = {}
    for name in (*GAPS, *POCKET):
        k = P["label"] == name if name in GAPS else wall & (q == name)
        e = np.where(k, L, 0.) / L[k].sum(); hit = np.linalg.solve(np.eye(len(L)) - F.T * wall, F.T @ e)
        out[name] = (hit[plate], *(hit[P["label"] == g].sum() for g in GAPS)); assert abs(sum(x.sum() for x in out[name]) - 1) < 1e-6
    return (P["p0"][plate] + P["p1"][plate]) / 2, out


def solve(geometry, mesh_size, gates, *, released, surfaces, behind=None, tol_gaps=1e-5, T_wall=812., **kw):
    """As collisions.model.solve. released: function of the panels, without what is set free behind the plate: behind = {surface number: 1/(m s)}; surfaces: collisions.coupling.read_surfaces.
    Fractions are of what really comes in (gates, released, behind); "into_gaps": what goes into the two gaps, same unit."""
    place, table = KNOWN[0] if KNOWN and KNOWN[1] is surfaces else pocket(surfaces); KNOWN[:] = [(place, table), surfaces]; into, s = np.zeros(2), None; fixed = behind or {}; v = np.sqrt(2 * K_B * T_wall / M_D2)
    if kw.get("collisions", "real") == "real" and "start" not in kw:         # first guess of the flow through the gaps: without collisions. From nothing, the groups would be chosen twice
        s = solve(geometry, mesh_size, gates, released=released, surfaces=surfaces, behind=behind, tol_gaps=1e-3, T_wall=T_wall, **{**{k: x for k, x in kw.items() if k not in ("ratio", "limits", "accuracy", "S_hot")}, "collisions": "none"})
        into = s["into_gaps"] * s["inflow"]
    for _ in range(15):
        source = [*zip(GAPS, into), *fixed.items()]
        front, *open_ = (sum(r * table[k][i] for k, r in source) if source else 0. for i in range(3))
        def free(P):
            out = np.array(released(P), float); pump = np.flatnonzero(P["label"] == "pump"); mid = (P["p0"][pump] + P["p1"][pump]) / 2
            assert not out[np.isin(P["label"], GAPS)].any()
            out[pump] += np.bincount(np.linalg.norm(place[:, None] - mid, axis=2).argmin(1), front, len(pump)) / P["length"][pump]; return out
        width = dict(zip(GAPS, (np.hypot(1.6, 9.6) / 1e3, np.hypot(11., 3.) / 1e3)))
        gas = {**gates, **{g: {"n": max(x, 1e-9) / width[g] * 2 * np.sqrt(np.pi) / v, "T": T_wall} for g, x in zip(GAPS, open_)}}
        s = model.solve(geometry, mesh_size, gas, released=free, start=s, T_wall=T_wall, **kw)
        came = s["inflow"] - into.sum(); new = np.array([s["fractions"][g] for g in GAPS]) * s["inflow"]; change = abs(new - into).max() / came
        if change < tol_gaps: break
        into = new
    else: raise RuntimeError("the flow through the gaps does not settle")
    f = {k: x * s["inflow"] / came for k, x in s["fractions"].items() if k not in GAPS}
    return {**s, "fractions": f, "gates": {k: x for k, x in s["gates"].items() if k not in GAPS}, "inflow": came, "into_gaps": new / came, "balance": sum(f.values())}
