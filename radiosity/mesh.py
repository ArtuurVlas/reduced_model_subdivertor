"""Boundary panels of the 2D box, meshed with gmsh.

A panel set is a plain dict of numpy arrays (N = number of panels):
    p0, p1   (N, 2)  panel end points [m]
    length   (N,)    panel length [m]
    tangent  (N, 2)  unit vector (p1 - p0) / length [-]
    normal   (N, 2)  left normal (-t_y, t_x) [-]; points into the gas when the
                     boundary runs counter-clockwise
    label    (N,)    "wall", "pump", "gate1" or "gate2"
    segment  (N,)    name of the boundary segment the panel belongs to; for the box
                     "pump", "right", "top", "left", "gate1" or "gate2"
    s0, s1   (N,)    arc length along the boundary at panel start / end [m]
"""
import gmsh
import numpy as np


def panels_from_segments(p0, p1, label, segment=None):
    """Build the panel dict from end points p0, p1 (N, 2) [m], labels (N,) and segment
    names (N,; default: the labels).

    Panels are kept in the given order; s0, s1 accumulate their lengths [m].
    """
    p0 = np.asarray(p0, dtype=float)
    p1 = np.asarray(p1, dtype=float)
    d = p1 - p0
    length = np.hypot(d[:, 0], d[:, 1])
    tangent = d / length[:, None]
    normal = np.column_stack([-tangent[:, 1], tangent[:, 0]])
    s1 = np.cumsum(length)
    return {"p0": p0, "p1": p1, "length": length, "tangent": tangent,
            "normal": normal, "label": np.asarray(label),
            "segment": np.array(label if segment is None else segment), "s0": s1 - length, "s1": s1}


def _arc_position(xy, width, height):
    """Counter-clockwise arc length [m] of boundary points xy (N, 2), from the origin."""
    x, y = xy[:, 0], xy[:, 1]
    tol = 1e-12
    return np.where(y < tol, x,                                   # bottom
           np.where(x > width - tol, width + y,                   # right
           np.where(y > height - tol, width + height + (width - x),   # top
                    2 * width + height + (height - y))))          # left


def build_box_panels(mesh_size=0.01, width=0.5, height=0.5,
                     gate1=(0.0, 0.15), gate2=(0.35, 0.5)):
    """Mesh the box boundary with gmsh and return the panel dict.

    mesh_size: target panel length [m]. width, height: box size [m].
    gate1, gate2: (x_start, x_end) of the gates on the top wall [m].
    The pump covers the full bottom wall; everything else is solid wall.
    Panels are ordered counter-clockwise starting at the origin.
    """
    return _mesh_box(mesh_size, width, height, gate1, gate2, interior=False)[0]


def build_box_mesh(mesh_size=0.01, width=0.5, height=0.5,
                   gate1=(0.0, 0.15), gate2=(0.35, 0.5)):
    """Boundary panels plus a triangle mesh of the interior, from one gmsh model.

    Same arguments as build_box_panels. The interior mesh conforms to the panels: its
    boundary edges are exactly the panels. Returns (panels, nodes, triangles, on_boundary):
    nodes (M, 2) [m], triangles (K, 3) node indices, on_boundary (M,) bool.
    """
    return _mesh_box(mesh_size, width, height, gate1, gate2, interior=True)


def _mesh_box(mesh_size, width, height, gate1, gate2, interior):
    """gmsh model of the box: 1D boundary panels, and optionally the 2D interior."""
    # Top wall break points, right to left (counter-clockwise), duplicates removed
    top_x = sorted({0.0, width, *gate1, *gate2}, reverse=True)

    def top_segment(xa, xb):
        xm = 0.5 * (xa + xb)
        if gate1[0] <= xm <= gate1[1]:
            return "gate1"
        if gate2[0] <= xm <= gate2[1]:
            return "gate2"
        return "top"

    # Boundary as a closed counter-clockwise chain of named straight lines
    corners = [(0.0, 0.0), (width, 0.0)] + [(x, height) for x in top_x]
    segments = ["pump", "right"] + [top_segment(a, b) for a, b in zip(top_x[:-1], top_x[1:])] + ["left"]
    label_of = {s: s if s in ("pump", "gate1", "gate2") else "wall" for s in segments}

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)        # Suppress gmsh output to the terminal
        gmsh.model.add("box")
        pts = [gmsh.model.geo.addPoint(x, y, 0.0, mesh_size) for x, y in corners]
        lines = [gmsh.model.geo.addLine(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts))]
        if interior:
            surface = gmsh.model.geo.addPlaneSurface([gmsh.model.geo.addCurveLoop(lines)])
        gmsh.model.geo.synchronize()
        for name in dict.fromkeys(segments):                 # one physical group per segment
            tags = [ln for ln, seg in zip(lines, segments) if seg == name]
            gmsh.model.addPhysicalGroup(1, tags, name=name)
        gmsh.model.mesh.generate(2 if interior else 1)

        # Read the 2-node line elements of each physical group
        node_tags, coords, _ = gmsh.model.mesh.getNodes()
        xyz = dict(zip(node_tags, coords.reshape(-1, 3)[:, :2]))
        p0, p1, seg = [], [], []
        for dim, tag in gmsh.model.getPhysicalGroups(1):
            name = gmsh.model.getPhysicalName(dim, tag)
            for ent in gmsh.model.getEntitiesForPhysicalGroup(dim, tag):
                types, _, elem_nodes = gmsh.model.mesh.getElements(dim, ent)
                for etype, en in zip(types, elem_nodes):
                    if etype != 1:          # 1 = 2-node line
                        continue
                    for a, b in en.reshape(-1, 2):
                        p0.append(xyz[a])
                        p1.append(xyz[b])
                        seg.append(name)

        # Interior: all nodes and the 3-node triangles of the surface
        if interior:
            index = {t: i for i, t in enumerate(node_tags)}
            nodes = coords.reshape(-1, 3)[:, :2].copy()
            types, _, elem_nodes = gmsh.model.mesh.getElements(2, surface)
            tri = elem_nodes[list(types).index(2)].reshape(-1, 3)   # 2 = 3-node triangle
            triangles = np.vectorize(index.get)(tri)
    finally:
        gmsh.finalize()

    p0, p1, seg = np.array(p0), np.array(p1), np.array(seg)
    lab = np.array([label_of[s] for s in seg])

    # Orient every panel counter-clockwise (left normal points to the box centre)
    mid = 0.5 * (p0 + p1)
    t = p1 - p0
    left = np.column_stack([-t[:, 1], t[:, 0]])
    flip = np.sum(left * (np.array([width / 2, height / 2]) - mid), axis=1) < 0
    p0[flip], p1[flip] = p1[flip].copy(), p0[flip].copy()

    # Order along the boundary, starting at the origin
    order = np.argsort(_arc_position(0.5 * (p0 + p1), width, height))
    panels = panels_from_segments(p0[order], p1[order], lab[order], seg[order])
    if not interior:
        return panels, None, None, None

    tol = 1e-12
    x, y = nodes[:, 0], nodes[:, 1]
    on_boundary = (x < tol) | (x > width - tol) | (y < tol) | (y > height - tol)
    return panels, nodes, triangles, on_boundary
