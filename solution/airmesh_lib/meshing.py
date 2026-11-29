"""Sizing, surface and volume generation, and mesh-level checks."""
import math
import re

import gmsh
import numpy as np
from scipy.spatial import cKDTree

from .geometry import StageError

GROWTH = 0.45          # size may grow by this fraction of the distance from a finer surface
CHORD_SAFETY = 0.85    # margin on the chord-height size bound
FACE_IDX = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])


def _max_curvature(face):
    """Largest normal curvature on a face, from finite differences of unit normals on a
    parametric grid (robust for analytic and spline surfaces, and at degenerate poles)."""
    if gmsh.model.getType(2, face) == "Plane":
        return 0.0
    (ulo, vlo), (uhi, vhi) = gmsh.model.getParametrizationBounds(2, face)
    n = 25
    u, v = np.meshgrid(np.linspace(ulo, uhi, n), np.linspace(vlo, vhi, n), indexing="ij")
    uv = np.stack([u.ravel(), v.ravel()], 1).ravel().tolist()
    pts = np.asarray(gmsh.model.getValue(2, face, uv)).reshape(n, n, 3)
    nrm = np.asarray(gmsh.model.getNormal(face, uv)).reshape(n, n, 3)
    k = []
    for axis in (0, 1):
        dp = np.linalg.norm(np.diff(pts, axis=axis), axis=-1)
        dn = np.linalg.norm(np.diff(nrm, axis=axis), axis=-1)
        ok = dp > 1e-9 * max(1.0, float(np.abs(pts).max()))
        if ok.any():
            k.append(float((dn[ok] / dp[ok]).max()))
    return max(k) if k else 0.0


class SizePlan:
    """Target size per surface from the chord-height bound and the solid's thickness;
    air sizes grow away from the solids and are capped by the thinnest air layer at the box."""

    def __init__(self, solid_tags, air_components, outer, deviation, box_lo, box_hi, asm_lo, asm_hi):
        occ = gmsh.model.occ
        self.deviation = deviation
        span = box_hi - box_lo
        margins = np.concatenate([asm_lo - box_lo, box_hi - asm_hi])
        self.h_air_max = float(min(0.12 * span.max(), 2.5 * margins.min()))
        self.h_box = self.h_air_max
        self.solid_h, self.face_h, self.solid_faces, self.curvature = {}, {}, set(), {}
        self.solid_volumes = set(solid_tags.values())
        for name, tag in solid_tags.items():
            faces = {abs(f) for _, f in gmsh.model.getBoundary([(3, tag)], oriented=False)}
            volume = occ.getMass(3, tag)
            area = sum(occ.getMass(2, f) for f in faces)
            thickness = 2.0 * volume / area
            h = min(volume ** (1 / 3) / 3.0, 2.0 * thickness, self.h_air_max)
            self.solid_h[tag] = h
            self.solid_faces |= faces
            for f in faces:
                k = self.curvature[f] = _max_curvature(f)
                hf = h if k == 0 else min(h, CHORD_SAFETY * math.sqrt(6.0 * deviation / k))
                self.face_h[f] = min(self.face_h.get(f, math.inf), hf)
        for fs in outer.values():
            for f in fs:
                self.face_h[f] = self.h_box
        self.curve_h = {}
        self._update_curves()
        self.tree, self.node_h = None, None
        self.growth = GROWTH

    def _update_curves(self):
        """Each curve takes the smallest size of the surfaces it touches. Adjacency is used rather
        than face boundaries because periodic seams are not listed as boundary curves."""
        if not hasattr(self, "_face_boxes"):
            self._face_boxes = {f: np.array(gmsh.model.getBoundingBox(2, f)) for f in self.face_h}
        for _, c in gmsh.model.getEntities(1):
            faces = [int(f) for f in gmsh.model.getAdjacencies(1, c)[0]]
            sizes = [self.face_h[f] for f in faces if f in self.face_h]
            # Seams of periodic faces have no recorded adjacency: match them to every face whose
            # bounding box contains the curve.
            cb = np.array(gmsh.model.getBoundingBox(1, c))
            tol = 1e-6 * (1.0 + float(np.abs(cb).max()))
            for f, fb in self._face_boxes.items():
                if (fb[:3] <= cb[:3] + tol).all() and (cb[3:] <= fb[3:] + tol).all():
                    sizes.append(self.face_h[f])
            self.curve_h[c] = min(sizes) if sizes else self.h_air_max

    def refine(self, factors):
        for f, factor in factors.items():
            self.face_h[f] *= factor
        self._update_curves()

    def attach_surface_mesh(self):
        """After surface meshing: grade volume sizes from the solid-surface nodes."""
        pts, sizes = [], []
        for f in self.solid_faces:
            hf = self.face_h[f]
            _, coords, _ = gmsh.model.mesh.getNodes(2, f, includeBoundary=True)
            xyz = np.asarray(coords).reshape(-1, 3)
            pts.append(xyz)
            sizes.append(np.full(len(xyz), hf))
        if pts:
            self.tree = cKDTree(np.concatenate(pts))
            self.node_h = np.concatenate(sizes)

    def __call__(self, dim, tag, x, y, z, lc):
        if dim == 2:
            return min(lc, self.face_h.get(tag, self.h_air_max))
        if dim == 1:
            return min(lc, self.curve_h.get(tag, self.h_air_max))
        if dim == 0:
            return lc
        h = self.solid_h.get(tag, self.h_air_max)
        if self.tree is not None:
            d, i = self.tree.query((x, y, z), k=12)
            h = min(h, float(np.min(self.node_h[i] + self.growth * d)))
        return min(lc, h)


def configure():
    o = gmsh.option.setNumber
    o("Mesh.MeshSizeFromCurvature", 0)
    o("Mesh.MeshSizeExtendFromBoundary", 1)
    o("Mesh.MeshSizeFromPoints", 0)
    o("Mesh.Algorithm", 6)
    o("Mesh.Algorithm3D", 1)
    o("Mesh.ElementOrder", 1)
    o("Mesh.Optimize", 1)
    o("Mesh.OptimizeThreshold", 0.3)
    o("Mesh.AngleToleranceFacetOverlap", 0.1)


def _region_faces(volumes):
    """Faces bounding a set of volumes, dropping faces shared between members."""
    count = {}
    for v in volumes:
        for _, f in gmsh.model.getBoundary([(3, v)], oriented=False):
            count[abs(f)] = count.get(abs(f), 0) + 1
    return [f for f, c in count.items() if c == 1]


def surface_deviation(plan, faces):
    """Estimated largest distance between each face's triangles and the CAD surface.
    Along an edge of length L whose end normals differ by dn, the surface bends by about
    dn / L, so the chord midpoint departs by about L * dn / 8 and a triangle's centroid by up
    to 4/3 of that. Straight rulings (cylinder generators) correctly give zero."""
    tags, coords, _ = gmsh.model.mesh.getNodes()
    tags = np.asarray(tags, int)
    xyz_all = np.asarray(coords).reshape(-1, 3)
    index = np.full(int(tags.max()) + 1, -1)
    index[tags] = np.arange(len(tags))
    worst = {}
    for f in faces:
        if plan.curvature.get(f, 0.0) == 0:
            continue
        types, _, nodes = gmsh.model.mesh.getElements(2, f)
        if not len(types):
            continue
        conn = index[np.asarray(nodes[0], int)]
        used, tri = np.unique(conn, return_inverse=True)
        tri = tri.reshape(-1, 3)
        xyz = xyz_all[used]
        # Normals at every node of the face, from its own parametrization (projection), so nodes
        # classified on curves or points (seams, poles, contact points) are covered too.
        uv = gmsh.model.getParametrization(2, f, xyz.ravel().tolist())
        normals = np.asarray(gmsh.model.getNormal(f, list(uv))).reshape(-1, 3)
        est = np.zeros(len(tri))
        for i, j in ((0, 1), (1, 2), (2, 0)):
            length = np.linalg.norm(xyz[tri[:, i]] - xyz[tri[:, j]], axis=1)
            bend = np.linalg.norm(normals[tri[:, i]] - normals[tri[:, j]], axis=1)
            est = np.maximum(est, length * np.nan_to_num(bend) / 6.0)
        worst[f] = float(est.max())
    return worst


def check_surface(regions):
    """Every region's boundary triangulation is closed and free of degenerate or repeated triangles."""
    tags, coords, _ = gmsh.model.mesh.getNodes()
    index = np.full(int(np.max(tags)) + 1, -1)
    index[np.asarray(tags, int)] = np.arange(len(tags))
    xyz = np.asarray(coords).reshape(-1, 3)
    for name, volumes in regions:
        tris = []
        for f in _region_faces(volumes):
            types, _, nodes = gmsh.model.mesh.getElements(2, f)
            for t, n in zip(types, nodes):
                if t != 2:
                    raise StageError("surface", f"Face {f} has non-triangle elements.", region=name)
                tris.append(index[np.asarray(n, int)].reshape(-1, 3))
        if not tris:
            raise StageError("surface", "Region boundary has no triangles.", region=name)
        tri = np.concatenate(tris)
        a, b, c = xyz[tri[:, 0]], xyz[tri[:, 1]], xyz[tri[:, 2]]
        area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
        if (area <= 1e-14 * max(area.max(), 1e-300)).any():
            raise StageError("surface", "Degenerate surface triangles.", region=name)
        if len(np.unique(np.sort(tri, axis=1), axis=0)) != len(tri):
            raise StageError("surface", "Repeated surface triangles.", region=name)
        edges = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
        _, uses = np.unique(edges, axis=0, return_counts=True)
        # Closed: every edge is used an even number of times. Four uses occur where the
        # region wraps around an edge contact between two solids.
        if (uses % 2).any():
            raise StageError("surface", f"Boundary not closed ({int((uses % 2).sum())} open edges).", region=name)


def volume_mesh(labels):
    """Collect tetrahedra by label and check orientation, conformity and quality."""
    tags, coords, _ = gmsh.model.mesh.getNodes()
    index = np.full(int(np.max(tags)) + 1, -1)
    index[np.asarray(tags, int)] = np.arange(len(tags))
    xyz = np.asarray(coords).reshape(-1, 3)
    tets, lab = [], []
    for volume, label in labels.items():
        types, _, nodes = gmsh.model.mesh.getElements(3, volume)
        for t, n in zip(types, nodes):
            if t != 4:
                raise StageError("volume", "Non-tetrahedral volume elements.")
            conn = index[np.asarray(n, int)].reshape(-1, 4)
            tets.append(conn)
            lab.append(np.full(len(conn), label))
    tet, lab = np.concatenate(tets), np.concatenate(lab)
    p = [xyz[tet[:, k]] for k in range(4)]
    vol = np.einsum("ij,ij->i", np.cross(p[1] - p[0], p[2] - p[0]), p[3] - p[0]) / 6.0
    s = sum(np.einsum("ij,ij->i", p[i] - p[j], p[i] - p[j]) for i in range(4) for j in range(i + 1, 4))
    ratio = 12.0 * np.cbrt(3.0 * np.abs(vol)) ** 2 / s * np.sign(vol)
    faces = np.sort(tet[:, FACE_IDX].reshape(-1, 3), axis=1)
    _, uses = np.unique(faces, axis=0, return_counts=True)
    return {"xyz": xyz, "tets": tet, "labels": lab, "volumes": vol, "ratio": ratio, "max_face_use": int(uses.max())}


# 2D algorithms to try on a surface whose triangulation breaks the volume mesher:
# Frontal-Delaunay first, then MeshAdapt, then Delaunay.
SURFACE_ALGORITHMS = (6, 1, 5)


def generate(plan, region_sets, log, attempts=8, adapt_rounds=5):
    """Surface mesh with fidelity adaptation, surface checks, volume mesh. A surface named in a
    surface or boundary-recovery failure is re-meshed with the next 2D algorithm, and the volume
    mesher is alternated, before the whole mesh is retried."""
    choice, algo3d = {}, [1, 10]
    solid_faces = sorted(plan.solid_faces)
    for attempt in range(attempts):
        try:
            previous = {}
            for round_ in range(adapt_rounds):
                log(f"surface mesh round {round_ + 1}")
                gmsh.model.mesh.clear()
                for face, k in choice.items():
                    gmsh.model.mesh.setAlgorithm(2, face, SURFACE_ALGORITHMS[k])
                gmsh.model.mesh.generate(2)
                log(f"  {sum(len(t) for t in gmsh.model.mesh.getElements(2)[1])} triangles")
                worst = surface_deviation(plan, solid_faces)
                target = 0.8 * plan.deviation
                over = {f: d for f, d in worst.items() if d > target}
                if not over:
                    break
                log(f"surface fidelity round {round_ + 1}: {len(over)} faces above {target:.3g} mm "
                    f"(worst {max(over.values()):.3g})")
                for f, d in sorted(over.items(), key=lambda x: -x[1])[:5]:
                    log(f"  face {f} ({gmsh.model.getType(2, f)}): deviation {d:.4g} mm at size {plan.face_h[f]:.4g}")
                stalled = [f for f, d in over.items() if f in previous and d > 0.7 * previous[f]
                           and choice.get(f, 0) == 0]
                for f in stalled:
                    choice[f] = 1  # MeshAdapt
                    log(f"  face {f}: deviation not falling with size; switching to MeshAdapt")
                plan.refine({f: max(0.5, 0.9 * math.sqrt(target / d)) for f, d in over.items() if f not in stalled})
                previous = dict(worst)
            else:
                raise StageError("surface", "Surface fidelity not reached after adaptation.")
            check_surface(region_sets)
            plan.attach_surface_mesh()
            gmsh.option.setNumber("Mesh.Algorithm3D", algo3d[attempt % 2])
            gmsh.model.mesh.generate(3)
            log(f"volume mesh generated (attempt {attempt + 1}, 3D algorithm {algo3d[attempt % 2]})")
            return
        except Exception as error:
            text = str(error) or gmsh.logger.getLastError()
            hit = re.search(r"surface (\d+)", text)
            if not hit or isinstance(error, StageError):
                raise
            face = int(hit.group(1))
            k = choice.get(face, 0) + 1
            if k >= len(SURFACE_ALGORITHMS):
                raise StageError("surface", f"Surface {face} could not be meshed: {text}")
            choice[face] = k
            log(f"surface {face}: retry with 2D algorithm {SURFACE_ALGORITHMS[k]} ({text[:120]})")
    raise StageError("volume", "Volume meshing did not succeed within the retry budget.")
