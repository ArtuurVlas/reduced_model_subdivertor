"""Boundary panels of a polygon geometry (radiosity.geometry), meshed with gmsh.

A panel set is a plain dict of numpy arrays (N = number of panels):
    p0, p1   (N, 2)  panel end points [m]
    length   (N,)    panel length [m]
    tangent  (N, 2)  unit vector (p1 - p0) / length [-]
    normal   (N, 2)  left normal (-t_y, t_x) [-]; points into the gas when the
                     boundary runs counter-clockwise
    label    (N,)    "wall", "pump" or the gate's name ("gate1", "gate2", ...)
    segment  (N,)    name of the boundary segment the panel belongs to (from the
                     geometry; for the box "pump", "right", "top", "left", "gate1", "gate2")
    through  (N,)    only with plates: share of the gas arriving at this side of a plate that goes straight on.
                     Plates come last, first all fronts, then all backs in the same order: every piece is two panels,
                     label "plate front" or "pump", and "plate back"
    s0, s1   (N,)    arc length along the boundary at panel start / end [m]
"""
import gmsh
import numpy as np

from radiosity.geometry import box_geometry, refuse_plates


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


def build_panels(geometry, mesh_size):
    """Mesh the boundary of a geometry (radiosity.geometry) with gmsh; the panel dict.

    mesh_size: target panel length [m]. Panels run counter-clockwise, in the direction
    of their edge, ordered along the boundary from the geometry's first corner.
    """
    refuse_plates(geometry, "the view factor model")
    return _mesh_polygon(geometry, mesh_size, interior=False)[0]


def build_mesh(geometry, mesh_size):
    """Boundary panels plus a triangle mesh of the gas, from one gmsh model.

    mesh_size: target panel length [m], or a function of a corner (x, y) that gives it there (in between it changes gradually).
    The interior mesh conforms to the panels: its boundary edges are exactly the panels.
    Returns (panels, nodes, triangles, on_boundary): nodes (M, 2) [m], triangles (K, 3)
    node indices, on_boundary (M,) bool.
    """
    return _mesh_polygon(geometry, mesh_size, interior=True)


def build_box_panels(mesh_size=0.01, width=0.5, height=0.5,
                     gate1=(0.0, 0.15), gate2=(0.35, 0.5)):
    """Panels of the box (radiosity.geometry.box_geometry).

    mesh_size: target panel length [m]. width, height: box size [m].
    gate1, gate2: (x_start, x_end) of the gates on the top wall [m].
    The pump covers the full bottom wall; everything else is solid wall.
    Panels are ordered counter-clockwise starting at the origin.
    """
    return build_panels(box_geometry(width, height, gate1, gate2), mesh_size)


def build_box_mesh(mesh_size=0.01, width=0.5, height=0.5,
                   gate1=(0.0, 0.15), gate2=(0.35, 0.5)):
    """Panels plus interior triangle mesh of the box; see build_mesh."""
    return build_mesh(box_geometry(width, height, gate1, gate2), mesh_size)


def _mesh_polygon(geometry, mesh_size, interior):
    """gmsh model of the polygon: 1D boundary panels, and optionally the 2D interior."""
    corners, edge_seg = geometry["corners"], geometry["edge_segment"]
    role = geometry["roles"]
    label_of = {s: "pump" if role[s] == "pump" else s if role[s] == "gate" else "wall"
                for s in edge_seg}
    starts, ends, K, plates = corners, np.roll(corners, -1, axis=0), len(corners), geometry.get("plates", [])
    if plates:
        starts = np.concatenate([starts, *(x["points"][:-1] for x in plates)])
        ends = np.concatenate([ends, *(x["points"][1:] for x in plates)])
        edge_seg = np.concatenate([edge_seg, *([x["name"]] * (len(x["points"]) - 1) for x in plates)])
        label_of.update({x["name"]: "pump" if x["role"] == "pump" else "plate front" for x in plates})

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)        # Suppress gmsh output to the terminal
        gmsh.model.add("polygon")
        pts = [gmsh.model.geo.addPoint(x, y, 0.0, mesh_size((x, y)) if callable(mesh_size) else mesh_size) for x, y in corners]       #plot points
        lines = [gmsh.model.geo.addLine(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts))]      #draw lines
        if interior:
            surface = gmsh.model.geo.addPlaneSurface([gmsh.model.geo.addCurveLoop(lines)])      # create surface
        if plates:
            key = lambda p: tuple(np.round(p, 9))
            at = {key(p): t for p, t in zip(corners, pts)}
            for p in np.concatenate([starts[K:], ends[K:]]):
                if key(p) not in at:
                    at[key(p)] = gmsh.model.geo.addPoint(*p, 0.0, mesh_size)
            lines += [gmsh.model.geo.addLine(at[key(p)], at[key(q)]) for p, q in zip(starts[K:], ends[K:])]
        gmsh.model.geo.synchronize()
        if plates:
            gmsh.model.mesh.embed(1, lines[K:], 2, surface)
        for name in dict.fromkeys(edge_seg):                 # one physical group (e.g. inner wall) per segment
            tags = [ln for ln, seg in zip(lines, edge_seg) if seg == name]
            gmsh.model.addPhysicalGroup(1, tags, name=name)
        gmsh.model.mesh.generate(2 if interior else 1)

        # Read the 2-node line elements of each physical group, with the edge they are on
        edge_of = {ln: k for k, ln in enumerate(lines)}
        node_tags, coords, _ = gmsh.model.mesh.getNodes()
        xyz = dict(zip(node_tags, coords.reshape(-1, 3)[:, :2]))
        p0, p1, seg, edge, boundary_tags = [], [], [], [], set()
        for dim, tag in gmsh.model.getPhysicalGroups(1):        # get all node coords and the panel that corresponds to the
            name = gmsh.model.getPhysicalName(dim, tag)
            for ent in gmsh.model.getEntitiesForPhysicalGroup(dim, tag):
                types, _, elem_nodes = gmsh.model.mesh.getElements(dim, ent)
                for etype, en in zip(types, elem_nodes):
                    if etype != 1:          # 1 = 2-node line
                        continue
                    for a, b in en.reshape(-1, 2):
                        p0.append(xyz[a])              # start point
                        p1.append(xyz[b])              # end point
                        seg.append(name)               # segment name
                        edge.append(edge_of[ent])      # edge index 
                        boundary_tags.update((a, b))   # tag these nodes as boundary nodes

        # Interior: all nodes and the 3-node triangles of the surface
        if interior:
            index = {t: i for i, t in enumerate(node_tags)}
            nodes = coords.reshape(-1, 3)[:, :2].copy()     # coords
            types, _, elem_nodes = gmsh.model.mesh.getElements(2, surface)       
            tri = elem_nodes[list(types).index(2)].reshape(-1, 3)               
            triangles = np.vectorize(index.get)(tri)                            # (N, 3) node indices of the triangles
            on_boundary = np.isin(node_tags, list(boundary_tags))               # true if node is on boundary
    finally:
        gmsh.finalize()

    p0, p1, seg, edge = np.array(p0), np.array(p1), np.array(seg), np.array(edge)
    lab = np.array([label_of[s] for s in seg])

    # Make sure every panel runs in the direction of its edge (counter-clockwise)
    start = starts[edge]
    along = ends[edge] - start
    flip = np.sum((p1 - p0) * along, axis=1) < 0
    p0[flip], p1[flip] = p1[flip].copy(), p0[flip].copy()

    # Order panels along the boundary because gmsh returns them in random order
    order = np.lexsort((np.sum((0.5 * (p0 + p1) - start) * along, axis=1), edge))
    p0, p1, lab, seg = p0[order], p1[order], lab[order], seg[order]
    if plates:
        k = edge[order] >= K
        n, front = k.sum(), {x["name"]: x["through"] for x in plates}
        through = np.array([0.0] * (len(k) - n) + [front[s][0] for s in seg[k]] + [front[s][1] for s in seg[k]])
        p0, p1, lab, seg = np.concatenate([p0, p1[k]]), np.concatenate([p1, p0[k]]), np.concatenate([lab, ["plate back"] * n]), np.concatenate([seg, seg[k]])
    panels = panels_from_segments(p0, p1, lab, seg)
    if plates:
        panels["through"] = through
    if not interior:
        return panels, None, None, None
    return panels, nodes, triangles, on_boundary
