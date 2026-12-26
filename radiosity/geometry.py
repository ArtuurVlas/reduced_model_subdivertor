"""Boundary geometry: a closed polygon whose edges belong to named segments.

A geometry is a plain dict:
    title          str
    path           Path of the file it was read from, or None
    segments       list of {"name", "role", "points" (k, 2) [m]} in boundary order
    roles          dict segment name -> "wall", "pump" or "gate"
    corners        (K, 2) [m], each corner once, counter-clockwise (gas on the left)
    edge_segment   (K,) segment name of the edge from corner k to corner k + 1 (cyclic)
    probe          (2,) [m] point where run.py prints the moments, or None
    plates         only if there are any: list of {"name", "role", "points" (k, 2) [m], "through" (front, back)}

Geometry file (TOML), see geometries/*.toml: title, unit ("m" or "mm"), optional probe,
and [[segment]] tables with name, role and points. A segment starts at its first point
and runs through its points to the first point of the next segment (the last one back
to the first).
Optional [[plate]] tables: thin plates in the gas, with name, points (first to last, not closed; every point a corner of the
boundary or inside the gas) and through: the share of the gas that goes straight on, one number or [front, back] by the side it hits
(front: left of the line from the first point to the last). The rest meets a wall, or with role = "pump" the pump, in front only.
Only collisions/dvm.py and what is built on it know plates; the view factors refuse them.
"""
import math
import tomllib
from pathlib import Path

import numpy as np

ROLES = ("wall", "pump", "gate")
UNITS = {"m": 1.0, "mm": 1e-3}
FILE_KEYS = ("title", "unit", "probe", "segment", "plate")
SEGMENT_KEYS = ("name", "role", "points")


def _point(v):
    return (isinstance(v, list) and len(v) == 2
            and all(isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) for x in v))


def _assemble(title, path, segments, probe):
    """The geometry dict from segments in boundary order (points already in m)."""
    corners = np.concatenate([s["points"] for s in segments])
    edge_segment = np.array([s["name"] for s in segments for _ in s["points"]])
    return {"title": title, "path": path, "segments": segments,
            "roles": {s["name"]: s["role"] for s in segments},
            "corners": corners, "edge_segment": edge_segment,
            "probe": None if probe is None else np.asarray(probe, dtype=float)}


def load_geometry(path):
    """Read and check a geometry file; raises ValueError naming the file and the problem."""
    path = Path(path)

    def fail(text):
        raise ValueError(f"{path}: {text}")

    with open(path, "rb") as f:
        try:
            raw = tomllib.load(f)
        except tomllib.TOMLDecodeError as e:
            fail(f"not valid TOML: {e}")
    for k in raw:
        if k not in FILE_KEYS:
            fail(f"unknown key '{k}'")
    unit = raw.get("unit")
    if unit not in UNITS:
        fail(f"unit must be 'm' or 'mm', got {unit!r}")
    scale = UNITS[unit]
    if not isinstance(raw.get("segment"), list) or not raw["segment"]:
        fail("needs [[segment]] tables")

    segments = []
    for s in raw["segment"]:
        if not isinstance(s, dict):
            fail(f"a [[segment]] must be a table, got {s!r}")
        name = s.get("name")
        for k in s:
            if k not in SEGMENT_KEYS:
                fail(f"segment {name!r}: unknown key '{k}'")
        for k in SEGMENT_KEYS:
            if k not in s:
                fail(f"segment {name!r}: missing '{k}'")
        if not isinstance(name, str) or not name:
            fail(f"segment name must be text, got {name!r}")
        if any(name == t["name"] for t in segments):
            fail(f"duplicate segment name '{name}'")
        if s["role"] not in ROLES:
            fail(f"segment '{name}': role must be wall, pump or gate, got {s['role']!r}")
        pts = s["points"]
        if not (isinstance(pts, list) and pts and all(_point(p) for p in pts)):
            fail(f"segment '{name}': points must be a list of [x, y] numbers, got {pts!r}")
        if s["role"] == "gate":
            if not name.startswith("gate"):
                fail(f"gate segment '{name}': a gate's name must start with 'gate'")
            if len(pts) != 1:
                fail(f"{name}: a gate must be one straight edge (one point), got {len(pts)} points")
        segments.append({"name": name, "role": s["role"], "points": scale * np.array(pts, dtype=float)})

    probe = raw.get("probe")
    if probe is not None:
        if not _point(probe):
            fail(f"probe must be [x, y], got {probe!r}")
        probe = scale * np.array(probe, dtype=float)
    geometry = _assemble(str(raw.get("title", path.stem)), path, segments, probe)       # assemble the dict of the whole geometry
    if "plate" in raw:
        geometry["plates"] = [_plate(x, scale, [s["name"] for s in segments], fail) for x in raw["plate"]]
        if len({x["name"] for x in geometry["plates"]}) < len(raw["plate"]):
            fail("two plates have the same name")
    check_geometry(geometry, str(path))
    return geometry


def _plate(x, scale, taken, fail):
    name, points, through = x.get("name"), x.get("points"), x.get("through", 0.0)
    through = through if isinstance(through, list) else [through] * 2
    if set(x) - {"name", "role", "points", "through"} or not isinstance(name, str) or not name or name in taken or name.startswith("gate"):
        fail(f"[[plate]] needs a name of its own (not gate...) and points, optional role and through; got {x!r}")
    if x.get("role", "wall") not in ("wall", "pump"):
        fail(f"plate '{name}': role must be wall or pump, got {x['role']!r}")
    if not (isinstance(points, list) and len(points) > 1 and all(_point(p) for p in points)):
        fail(f"plate '{name}': points must be a list of at least two [x, y], got {points!r}")
    if len(through) != 2 or not all(isinstance(t, (int, float)) and 0 <= t <= 1 for t in through):
        fail(f"plate '{name}': through must be one share from 0 to 1, or two, got {x['through']!r}")
    return {"name": name, "role": x.get("role", "wall"), "points": scale * np.array(points, dtype=float), "through": tuple(float(t) for t in through)}


def refuse_plates(geometry, who):
    if geometry.get("plates"):
        raise ValueError(f"{who} cannot handle the plates of this geometry; use collisions.model")


def box_geometry(width=0.5, height=0.5, gate1=(0.0, 0.15), gate2=(0.35, 0.5)):
    """The box: pump at the bottom, gates on the top wall at (x_start, x_end) [m].

    Corners as the box mesher always built them: (0, 0), (W, 0), then the top break
    points right to left. Wall pieces of the top between and beside the gates are all
    called "top".
    """
    top_x = sorted({0.0, width, *gate1, *gate2}, reverse=True)

    def top_name(xa, xb):
        xm = 0.5 * (xa + xb)
        if gate1[0] <= xm <= gate1[1]:
            return "gate1"
        if gate2[0] <= xm <= gate2[1]:
            return "gate2"
        return "top"

    corners = [(0.0, 0.0), (width, 0.0)] + [(x, height) for x in top_x]
    names = ["pump", "right"] + [top_name(a, b) for a, b in zip(top_x[:-1], top_x[1:])] + ["left"]
    role = lambda n: "pump" if n == "pump" else "gate" if n.startswith("gate") else "wall"
    segments = [{"name": n, "role": role(n), "points": np.array([c], dtype=float)}
                for c, n in zip(corners, names)]
    geometry = _assemble("box", None, segments, (width / 2, height / 2))
    check_geometry(geometry, "box")
    return geometry


def segment_names(geometry, *roles):
    """Segment names in boundary order, each once; only the given roles if any."""
    names = dict.fromkeys(s["name"] for s in geometry["segments"]
                          if not roles or s["role"] in roles)
    return list(names)


def _cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def _segments_touch(p, q, r, s):
    """Closed segments pq and rs share at least one point."""
    d1, d2 = _cross(q - p, r - p), _cross(q - p, s - p)
    d3, d4 = _cross(s - r, p - r), _cross(s - r, q - r)
    if ((d1 > 0) != (d2 > 0) and d1 != 0 and d2 != 0) and ((d3 > 0) != (d4 > 0) and d3 != 0 and d4 != 0):
        return True
    on = lambda a, b, c, d: d == 0 and min(a[0], b[0]) <= c[0] <= max(a[0], b[0]) \
        and min(a[1], b[1]) <= c[1] <= max(a[1], b[1])
    return on(p, q, r, d1) or on(p, q, s, d2) or on(r, s, p, d3) or on(r, s, q, d4)


def _inside(point, corners):
    """Even-odd test: point strictly inside the closed polygon (on an edge: False)."""
    a, b = corners, np.roll(corners, -1, axis=0)
    for p, q in zip(a, b):
        if _cross(q - p, point - p) == 0 and np.all(np.minimum(p, q) <= point) \
                and np.all(point <= np.maximum(p, q)):
            return False
    up = (a[:, 1] > point[1]) != (b[:, 1] > point[1])
    with np.errstate(divide="ignore", invalid="ignore"):
        x = a[:, 0] + (point[1] - a[:, 1]) * (b[:, 0] - a[:, 0]) / (b[:, 1] - a[:, 1])
    return bool(np.count_nonzero(up & (x > point[0])) % 2)


def check_geometry(geometry, where):
    """Raise ValueError(f"{where}: <problem>") unless the boundary is a closed, simple,
    counter-clockwise polygon (and the probe, if any, lies inside it)."""
    c = geometry["corners"]
    K = len(c)
    if K < 3:
        raise ValueError(f"{where}: the boundary needs at least 3 edges, got {K}")
    e = np.roll(c, -1, axis=0) - c
    L = np.hypot(e[:, 0], e[:, 1])
    if np.any(L < 1e-12):
        k = int(np.argmin(L))
        raise ValueError(f"{where}: zero-length edge at corner {k} {c[k].tolist()}")
    for k in range(K):
        nxt = (k + 1) % K
        if _cross(e[k], e[nxt]) == 0 and e[k] @ e[nxt] < 0:
            raise ValueError(f"{where}: edges {k} and {nxt} cross (they run back over each other)")
        for m in range(k + 2, K):
            if k == 0 and m == K - 1:              # adjacent through the closing corner
                continue
            if _segments_touch(c[k], c[nxt], c[m], c[(m + 1) % K]):
                raise ValueError(f"{where}: edges {k} and {m} cross or touch")
    area = 0.5 * np.sum(_cross(c, np.roll(c, -1, axis=0)))
    if area <= 0:
        raise ValueError(f"{where}: the boundary must run counter-clockwise "
                         f"(gas on the left); signed area {area:.4g} m^2")
    p = geometry["probe"]
    if p is not None and not _inside(p, c):
        raise ValueError(f"{where}: probe {p.tolist()} [m] is not inside the gas")
    edges = [(c[k], c[(k + 1) % K]) for k in range(K)]
    for plate in geometry.get("plates", []):
        q = plate["points"]
        for x in q:
            if not (np.linalg.norm(c - x, axis=1) < 1e-9).any() and not _inside(x, c):
                raise ValueError(f"{where}: plate '{plate['name']}': point {x.tolist()} [m] is neither a corner of the boundary nor inside the gas")
        for a, b in zip(q[:-1], q[1:]):
            if not _inside((a + b) / 2, c):
                raise ValueError(f"{where}: plate '{plate['name']}' leaves the gas")
            for e0, e1 in edges:                                        # may meet another edge at a common end only
                if min(np.linalg.norm(x - y) for x in (a, b) for y in (e0, e1)) > 1e-9 and _segments_touch(a, b, e0, e1):
                    raise ValueError(f"{where}: plate '{plate['name']}' crosses or touches an edge at {e0.tolist()} - {e1.tolist()}")
        edges += list(zip(q[:-1], q[1:]))
