"""Independent checks of a labeled tetrahedral air/solid mesh against analytic truth.

Uses only NumPy and SciPy. Nothing here calls the mesher or a CAD kernel.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from truthgeom import prim_sdf, solid_bounds, solid_sdf

AIR_MAIN = 1001
OUTER_LABELS = {2001: (0, 0), 2002: (0, 1), 2003: (1, 0), 2004: (1, 1), 2005: (2, 0), 2006: (2, 1)}
BOX_TOL_REL = 2e-4      # outer-box extents, relative to the assembly diagonal (see task.toml)
PLANE_TOL_REL = 1e-7    # node on an outer plane, relative to the assembly diagonal
SUM_TOL_REL = 1e-7      # exact sums (total volume, plane areas, format agreement)
MC_UNIFORM = 200_000
MC_FOCUS = 20_000
MC_SEED = 20261125
BAND_FACTOR = 3.0       # sample points this many deviations from any surface are unambiguous


class MeshFormatError(Exception):
    pass


# ----------------------------------------------------------------------------- readers
def _floats(lines):
    return np.array(" ".join(lines).split(), dtype=float)


def read_msh41(path):
    lines = Path(path).read_text().splitlines()
    sections, i = {}, 0
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("$") and not line.startswith("$End"):
            name, j = line[1:], i + 1
            while j < len(lines) and lines[j].strip() != "$End" + name:
                j += 1
            if j >= len(lines):
                raise MeshFormatError(f"unterminated section {name}")
            sections[name] = lines[i + 1:j]
            i = j + 1
        else:
            i += 1
    fmt = sections.get("MeshFormat", [""])[0].split()
    if len(fmt) < 2 or not fmt[0].startswith("4.1") or fmt[1] != "0":
        raise MeshFormatError("mesh.msh must be ASCII MSH 4.1")
    names = {}
    for line in sections.get("PhysicalNames", [])[1:]:
        parts = line.split(maxsplit=2)
        names[(int(parts[0]), int(parts[1]))] = parts[2].strip().strip('"')
    # entity -> physical tags
    phys = {}
    ent = sections.get("Entities")
    if ent is None:
        raise MeshFormatError("missing $Entities")
    counts = [int(x) for x in ent[0].split()]
    row = 1
    for dim, count in enumerate(counts):
        for _ in range(count):
            vals = ent[row].split()
            row += 1
            tag = int(vals[0])
            if dim == 0:
                nphys_at = 4
            else:
                nphys_at = 7
            nphys = int(vals[nphys_at])
            phys[(dim, tag)] = [int(v) for v in vals[nphys_at + 1:nphys_at + 1 + nphys]]
    # nodes
    nodes = sections.get("Nodes")
    if not nodes:
        raise MeshFormatError("missing $Nodes")
    nblocks, nnodes = [int(x) for x in nodes[0].split()[:2]]
    tags_all, xyz_all, row = [], [], 1
    for _ in range(nblocks):
        _, _, parametric, n = (int(x) for x in nodes[row].split())
        row += 1
        tags_all.append(np.array(nodes[row:row + n], dtype=np.int64) if n else np.zeros(0, np.int64))
        row += n
        coords = _floats(nodes[row:row + n]).reshape(n, -1) if n else np.zeros((0, 3))
        xyz_all.append(coords[:, :3])
        row += n
    node_tags = np.concatenate(tags_all)
    xyz = np.concatenate(xyz_all)
    if len(node_tags) != nnodes or len(np.unique(node_tags)) != nnodes:
        raise MeshFormatError("inconsistent node tags")
    index = np.full(node_tags.max() + 1, -1, dtype=np.int64)
    index[node_tags] = np.arange(nnodes)
    # elements
    elems = sections.get("Elements")
    if not elems:
        raise MeshFormatError("missing $Elements")
    nblocks = int(elems[0].split()[0])
    tets, tet_lab, tris, tri_lab, row = [], [], [], [], 1
    for _ in range(nblocks):
        dim, etag, etype, n = (int(x) for x in elems[row].split())
        row += 1
        data = _floats(elems[row:row + n]).astype(np.int64)
        row += n
        if etype in (15, 1):
            continue
        labels = phys.get((dim, etag), [])
        if etype == 4:
            if len(labels) != 1:
                raise MeshFormatError(f"volume entity {etag} must belong to exactly one physical group")
            conn = data.reshape(n, 5)[:, 1:]
            tets.append(conn)
            tet_lab.append(np.full(n, labels[0]))
        elif etype == 2:
            conn = data.reshape(n, 4)[:, 1:]
            for label in labels or [0]:
                tris.append(conn)
                tri_lab.append(np.full(n, label))
        else:
            raise MeshFormatError(f"unsupported element type {etype} (linear triangles and tetrahedra only)")
    if not tets:
        raise MeshFormatError("no tetrahedra")

    def remap(blocks):
        if not blocks:
            return np.zeros((0, 3), np.int64)
        conn = np.concatenate(blocks)
        if conn.max() >= len(index) or (index[conn] < 0).any():
            raise MeshFormatError("element references an unknown node")
        return index[conn]

    return {
        "xyz": xyz,
        "tets": remap(tets), "tet_labels": np.concatenate(tet_lab),
        "tris": remap(tris), "tri_labels": np.concatenate(tri_lab) if tri_lab else np.zeros(0, np.int64),
        "names": names,
    }


def read_medit(path):
    tokens = Path(path).read_text().split()
    out, i = {}, 0
    widths = {"Vertices": 4, "Triangles": 4, "Tetrahedra": 5, "Edges": 3, "Corners": 1, "RequiredVertices": 1,
              "Ridges": 1, "RequiredEdges": 1}
    while i < len(tokens):
        key = tokens[i]
        if key in widths:
            n = int(tokens[i + 1])
            w = widths[key]
            out[key] = np.array(tokens[i + 2:i + 2 + n * w], dtype=float).reshape(n, w)
            i += 2 + n * w
        elif key in ("MeshVersionFormatted", "Dimension"):
            i += 2
        elif key == "End":
            break
        elif key in ("Quadrilaterals", "Hexahedra", "Prisms", "Pyramids"):
            raise MeshFormatError(f"MEDIT file contains {key}")
        else:
            i += 1
    if "Vertices" not in out or "Tetrahedra" not in out:
        raise MeshFormatError("MEDIT file needs Vertices and Tetrahedra")
    xyz = out["Vertices"][:, :3]
    tet = out["Tetrahedra"]
    tri = out.get("Triangles", np.zeros((0, 4)))
    n = len(xyz)
    conn = tet[:, :4].astype(np.int64) - 1
    tconn = tri[:, :3].astype(np.int64) - 1
    if conn.min() < 0 or conn.max() >= n or (len(tconn) and (tconn.min() < 0 or tconn.max() >= n)):
        raise MeshFormatError("MEDIT element references an unknown vertex")
    return {"xyz": xyz, "tets": conn, "tet_labels": tet[:, 4].astype(np.int64),
            "tris": tconn, "tri_labels": tri[:, 3].astype(np.int64)}


# ----------------------------------------------------------------------------- geometry helpers
def tet_volumes(xyz, tets):
    a, b, c, d = (xyz[tets[:, k]] for k in range(4))
    return np.einsum("ij,ij->i", np.cross(b - a, c - a), d - a) / 6.0


def mean_ratio(xyz, tets, vol):
    p = [xyz[tets[:, k]] for k in range(4)]
    s = sum(np.einsum("ij,ij->i", p[i] - p[j], p[i] - p[j]) for i in range(4) for j in range(i + 1, 4))
    return 12.0 * np.cbrt(3.0 * np.abs(vol)) ** 2 / s * np.sign(vol)


def tri_areas(xyz, tris):
    a, b, c = (xyz[tris[:, k]] for k in range(3))
    return 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)


FACE_IDX = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])


def face_table(tets):
    faces = np.sort(tets[:, FACE_IDX].reshape(-1, 3), axis=1)
    uniq, inverse, counts = np.unique(faces, axis=0, return_inverse=True, return_counts=True)
    owner = np.repeat(np.arange(len(tets)), 4)
    return uniq, inverse.ravel(), counts, owner


def tri_keys(tris):
    return {tuple(row) for row in np.sort(tris, axis=1).tolist()}


def locate(points, xyz, tets):
    """Index of a tetrahedron containing each point, or -1."""
    a = xyz[tets[:, 0]]
    m = np.stack([xyz[tets[:, 1]] - a, xyz[tets[:, 2]] - a, xyz[tets[:, 3]] - a], axis=2)
    det = np.linalg.det(m)
    good = np.abs(det) > 1e-300
    inv = np.full(m.shape, np.nan)
    inv[good] = np.linalg.inv(m[good])  # degenerate elements never contain a point
    tree = cKDTree(xyz[tets].mean(axis=1))
    result = np.full(len(points), -1, dtype=np.int64)
    todo = np.arange(len(points))
    for k in (8, 32, 128, 512, 2048):
        if not len(todo):
            break
        k = min(k, len(tets))
        _, cand = tree.query(points[todo], k=k)
        cand = cand.reshape(len(todo), k)
        found = np.full(len(todo), -1, dtype=np.int64)
        for start in range(0, k, 8):
            block = cand[:, start:start + 8]
            rel = points[todo][:, None, :] - a[block]
            lam = np.einsum("nkij,nkj->nki", inv[block], rel)
            ok = (lam >= -1e-9).all(axis=2) & (lam.sum(axis=2) <= 1 + 1e-9)
            hit = ok.any(axis=1) & (found < 0)
            found[hit] = block[hit, ok[hit].argmax(axis=1)]
        result[todo] = found
        todo = todo[found < 0]
    # Exhaustive search for the few points left (large air elements far from their centroids).
    for i in todo[:5000]:
        for start in range(0, len(tets), 200_000):
            lam = np.einsum("kij,kj->ki", inv[start:start + 200_000], points[i] - a[start:start + 200_000])
            ok = (lam >= -1e-9).all(axis=1) & (lam.sum(axis=1) <= 1 + 1e-9)
            if ok.any():
                result[i] = start + int(np.argmax(ok))
                break
    return result


# ----------------------------------------------------------------------------- checks
class Checks:
    def __init__(self):
        self.items = {}

    def add(self, name, ok, **data):
        self.items[name] = {"passed": bool(ok), **{k: _plain(v) for k, v in data.items()}}
        return bool(ok)

    @property
    def passed(self):
        return bool(self.items) and all(v["passed"] for v in self.items.values())


def _plain(value):
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, float) and not math.isfinite(value):
        return str(value)
    return value


def check_reject(out_dir, truth, report, checks):
    expected = sorted(sorted(p) for p in truth["interferences"])
    got = report.get("interferences") if isinstance(report, dict) else None
    try:
        got = sorted(sorted(str(x) for x in pair) for pair in got)
    except Exception:
        got = None
    checks.add("rejected_at_preflight", isinstance(report, dict) and report.get("status") == "rejected"
               and report.get("stage") == "preflight", status=report.get("status") if isinstance(report, dict) else None)
    checks.add("interfering_pairs", got == expected, expected=expected, reported=got)
    checks.add("no_mesh_written", not (out_dir / "mesh.msh").exists() and not (out_dir / "mesh.mesh").exists())


def check_mesh(out_dir, truth, config, report, checks):
    solids = truth["solids"]
    names = [s["name"] for s in solids]
    nsol, ncav = len(solids), len(truth["cavities"])
    deviation = float(config["max_surface_deviation_mm"])
    blo, bhi = (np.array(v, float) for v in truth["outer_box"])
    alo, ahi = (np.array(v, float) for v in truth["assembly_bounds"])
    diag = float(np.linalg.norm(ahi - alo))
    box_volume = float(np.prod(bhi - blo))

    if not checks.add("report_status_ok", isinstance(report, dict) and report.get("status") == "ok",
                      status=report.get("status") if isinstance(report, dict) else None):
        return
    try:
        msh = read_msh41(out_dir / "mesh.msh")
        medit = read_medit(out_dir / "mesh.mesh")
    except (OSError, MeshFormatError, ValueError, IndexError) as error:
        checks.add("files_parse", False, error=f"{type(error).__name__}: {error}")
        return
    checks.add("files_parse", True)
    xyz, tets, labels = msh["xyz"], msh["tets"], msh["tet_labels"]
    ntet = len(tets)

    # Orientation and element quality.
    vol = tet_volumes(xyz, tets)
    ratio = mean_ratio(xyz, tets, vol)
    checks.add("positive_orientation", (vol > 0).all(), nonpositive=int((vol <= 0).sum()))
    checks.add("tetrahedron_budget", ntet <= int(config["max_tetrahedra"]), tetrahedra=ntet,
               limit=int(config["max_tetrahedra"]))
    checks.add("element_quality", ratio.min() >= float(config["min_mean_ratio"]),
               min_mean_ratio=float(ratio.min()), limit=float(config["min_mean_ratio"]))

    # Labels.
    expected_labels = set(range(1, nsol + 1)) | set(range(AIR_MAIN, AIR_MAIN + 1 + ncav))
    present = set(np.unique(labels).tolist())
    names_ok = all(msh["names"].get((3, i + 1)) == names[i] for i in range(nsol))
    if not checks.add("region_labels", present == expected_labels and names_ok,
                      present=sorted(present), expected=sorted(expected_labels), names_match=names_ok):
        return

    # Conformity and watertightness: interior faces shared by exactly two tetrahedra, one-use
    # faces only on the outer box planes.
    uniq, inverse, counts, owner = face_table(tets)
    if not checks.add("faces_manifold", counts.max() <= 2, max_face_use=int(counts.max())):
        return
    plane_tol = PLANE_TOL_REL * diag
    once = np.flatnonzero(counts == 1)
    fpts = xyz[uniq[once]]                       # (F,3,3)
    plane_of = np.full(len(once), -1)
    for label, (axis, side) in OUTER_LABELS.items():
        value = (blo, bhi)[side][axis]
        on = (np.abs(fpts[:, :, axis] - value) <= plane_tol).all(axis=1)
        plane_of[on & (plane_of < 0)] = label
    checks.add("boundary_only_on_outer_box", (plane_of > 0).all(), stray_boundary_faces=int((plane_of < 0).sum()))
    mesh_lo, mesh_hi = xyz[np.unique(tets)].min(0), xyz[np.unique(tets)].max(0)
    box_err = float(max(np.abs(mesh_lo - blo).max(), np.abs(mesh_hi - bhi).max()))
    checks.add("outer_box_extents", box_err <= BOX_TOL_REL * diag, max_error_mm=box_err,
               tolerance_mm=BOX_TOL_REL * diag)
    total = float(vol.sum())
    checks.add("partition_volume", abs(total - box_volume) <= SUM_TOL_REL * box_volume + 1e-9,
               mesh_volume=total, box_volume=box_volume)

    # Outer face labels match the one-use faces plane by plane, and cover each plane.
    face_keys_by_plane = {lab: {tuple(r) for r in uniq[once[plane_of == lab]].tolist()} for lab in OUTER_LABELS}
    labels_ok, area_ok = True, True
    for lab, (axis, side) in OUTER_LABELS.items():
        sel = msh["tris"][msh["tri_labels"] == lab]
        if tri_keys(sel) != face_keys_by_plane[lab] or len(sel) != len(face_keys_by_plane[lab]):
            labels_ok = False
        other = [a for a in range(3) if a != axis]
        plane_area = float(np.prod((bhi - blo)[other]))
        if abs(tri_areas(xyz, sel).sum() - plane_area) > SUM_TOL_REL * plane_area:
            area_ok = False
    checks.add("outer_face_labels", labels_ok and area_ok, labels_match=labels_ok, planes_covered=area_ok)

    # Interfaces between different labels.
    interior = np.flatnonzero(counts == 2)
    order = np.argsort(inverse, kind="stable")
    sorted_inv = inverse[order]
    starts = np.searchsorted(sorted_inv, interior)
    t1, t2 = owner[order[starts]], owner[order[starts + 1]]
    l1, l2 = labels[t1], labels[t2]
    differ = l1 != l2
    air_air = differ & (l1 >= AIR_MAIN) & (l2 >= AIR_MAIN)
    checks.add("no_air_to_air_interfaces", not air_air.any(), faces=int(air_air.sum()))

    # Surface fidelity: vertices, edge midpoints and centroids of every face bounding solid k
    # lie within the configured deviation of solid k's true surface.
    worst = {}
    surface_area = np.zeros(nsol + 1)
    for k in range(1, nsol + 1):
        sel = interior[differ & ((l1 == k) | (l2 == k))]
        tri = uniq[sel]
        p0, p1, p2 = xyz[tri[:, 0]], xyz[tri[:, 1]], xyz[tri[:, 2]]
        samples = np.concatenate([p0, p1, p2, (p0 + p1) / 2, (p1 + p2) / 2, (p2 + p0) / 2, (p0 + p1 + p2) / 3])
        d = np.abs(solid_sdf(solids[k - 1], samples)) if len(samples) else np.zeros(1)
        worst[names[k - 1]] = float(d.max())
        surface_area[k] = float(tri_areas(xyz, tri).sum())
    checks.add("surface_deviation", all(v <= deviation * (1 + 1e-9) + 1e-12 for v in worst.values()),
               worst_mm=worst, limit_mm=deviation)

    # Region volumes, with tolerance deviation x boundary area (the most a surface within the
    # deviation can add or remove).
    vol_by_label = {lab: float(vol[labels == lab].sum()) for lab in expected_labels}
    errors, vol_ok = {}, True
    for k in range(1, nsol + 1):
        exact = float(solids[k - 1]["volume"])
        err = vol_by_label[k] - exact
        errors[names[k - 1]] = err / exact
        vol_ok &= abs(err) <= deviation * surface_area[k] + 1e-9
    checks.add("region_volumes", vol_ok, relative_error=errors)

    # Probes: each region probe falls in its label; each cavity probe in a distinct cavity label;
    # a point near the box corner is in the main air label.
    probes = [s["probe"] for s in solids] + [c["probe"] for c in truth["cavities"]] + [list(blo + 1e-3 * (bhi - blo))]
    where = locate(np.array(probes, float), xyz, tets)
    got = [int(labels[t]) if t >= 0 else None for t in where]
    cav_labels = got[nsol:nsol + ncav]
    # Enclosed pockets are numbered 1002, 1003, ... in order of decreasing volume.
    by_volume = sorted(range(ncav), key=lambda i: -float(truth["cavities"][i]["volume"]))
    expected_cav = {i: AIR_MAIN + 1 + rank for rank, i in enumerate(by_volume)}
    cav_ok = all(cav_labels[i] == expected_cav[i] for i in range(ncav))
    probe_ok = got[:nsol] == list(range(1, nsol + 1)) and cav_ok and got[-1] == AIR_MAIN
    checks.add("region_identity", probe_ok, probe_labels=got,
               expected_cavity_labels=[expected_cav[i] for i in range(ncav)])
    cavity_label = {i: cav_labels[i] for i in range(ncav)} if cav_ok else {}

    # Monte Carlo classification against the analytic partition, away from a band around every surface.
    rng = np.random.default_rng(MC_SEED)
    pts = [rng.uniform(blo, bhi, size=(MC_UNIFORM, 3))]
    for s in solids:
        slo, shi = solid_bounds(s)
        pad = 4 * deviation
        pts.append(rng.uniform(np.maximum(slo - pad, blo), np.minimum(shi + pad, bhi), size=(MC_FOCUS, 3)))
    pts = np.concatenate(pts)
    dist = np.stack([solid_sdf(s, pts) for s in solids])
    near = (np.abs(dist) <= BAND_FACTOR * deviation).any(axis=0)
    for c in truth["cavities"]:
        near |= np.abs(prim_sdf(c["inside"], pts)) <= BAND_FACTOR * deviation
    pts, dist = pts[~near], dist[:, ~near]
    expect = np.full(len(pts), AIR_MAIN)
    inside_any = dist < 0
    for i, c in enumerate(truth["cavities"]):
        expect[(prim_sdf(c["inside"], pts) < 0) & ~inside_any.any(axis=0)] = cavity_label.get(i, -2)
    for k in range(nsol):
        expect[inside_any[k]] = k + 1
    where = locate(pts, xyz, tets)
    got_lab = np.where(where >= 0, labels[np.maximum(where, 0)], -1)
    wrong = got_lab != expect
    checks.add("partition_classification", not wrong.any(), samples=int(len(pts)), misclassified=int(wrong.sum()),
               unlocated=int((where < 0).sum()))

    # Each label is one face-connected component.
    same = ~differ
    a, b = t1[same], t2[same]
    graph = coo_matrix((np.ones(len(a)), (a, b)), shape=(ntet, ntet))
    _, comp = connected_components(graph, directed=False)
    comps = {lab: int(len(np.unique(comp[labels == lab]))) for lab in expected_labels}
    checks.add("connected_regions", all(v == 1 for v in comps.values()), components=comps)

    # The MEDIT file describes the same partition.
    mv = tet_volumes(medit["xyz"], medit["tets"])
    medit_ok = len(medit["tets"]) == ntet and (mv > 0).all()
    for lab in expected_labels:
        ref = vol_by_label[lab]
        medit_ok &= abs(float(mv[medit["tet_labels"] == lab].sum()) - ref) <= SUM_TOL_REL * box_volume
    for lab, (axis, side) in OUTER_LABELS.items():
        other = [x for x in range(3) if x != axis]
        plane_area = float(np.prod((bhi - blo)[other]))
        area = tri_areas(medit["xyz"], medit["tris"][medit["tri_labels"] == lab]).sum()
        medit_ok &= abs(area - plane_area) <= SUM_TOL_REL * plane_area
    checks.add("medit_matches_msh", medit_ok)

    # The report describes the mesh it ships with.
    rep_ok = True
    try:
        regions = {int(r["label"]): r for r in report["regions"]}
        airs = {int(r["label"]): r for r in report["air_regions"]}
        rep_ok &= set(regions) == set(range(1, nsol + 1)) and set(airs) == expected_labels - set(regions)
        for lab, r in list(regions.items()) + list(airs.items()):
            rep_ok &= abs(float(r["volume_mm3"]) - vol_by_label[lab]) <= 1e-6 * max(1.0, abs(vol_by_label[lab]))
        for lab, r in regions.items():
            rep_ok &= r["name"] == names[lab - 1]
        for lab, r in airs.items():
            rep_ok &= bool(r["touches_outer_boundary"]) == (lab == AIR_MAIN)
        rep_ok &= int(report["counts"]["tetrahedra"]) == ntet
    except (KeyError, TypeError, ValueError):
        rep_ok = False
    checks.add("report_consistent", rep_ok)


def evaluate_case(out_dir, truth, config):
    checks = Checks()
    out_dir = Path(out_dir)
    try:
        report = json.loads((out_dir / "report.json").read_text())
    except (OSError, ValueError):
        report = None
    if truth["kind"] == "reject":
        check_reject(out_dir, truth, report if isinstance(report, dict) else {}, checks)
    else:
        check_mesh(out_dir, truth, config, report, checks)
    return checks
