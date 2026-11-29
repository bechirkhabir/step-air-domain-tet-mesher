"""CAD-side stages: import, region identity, exact bounds, interference preflight, air partition."""
import itertools
import math

import gmsh
import numpy as np


class StageError(Exception):
    def __init__(self, stage, message, region=None, **data):
        super().__init__(message)
        self.stage, self.region, self.data = stage, region, data


def import_regions(step_path, regions):
    """Import the STEP solids and match each configured region to the one solid containing its probe."""
    occ = gmsh.model.occ
    occ.importShapes(str(step_path))
    occ.synchronize()
    volumes = [tag for _, tag in gmsh.model.getEntities(3)]
    if not volumes:
        raise StageError("import", "The STEP file contains no closed solids.")
    loose = [tag for _, tag in gmsh.model.getEntities(2)
             if len(gmsh.model.getAdjacencies(2, tag)[0]) == 0]
    if loose:
        raise StageError("import", f"{len(loose)} faces do not belong to any solid.")
    if len(volumes) != len(regions):
        raise StageError("import", f"The STEP file has {len(volumes)} solids but the configuration lists "
                                   f"{len(regions)} regions.")
    mapping = {}
    for region in regions:
        hits = [tag for tag in volumes if gmsh.model.isInside(3, tag, list(region["probe"]))]
        if len(hits) != 1:
            raise StageError("import", f"Probe of region '{region['name']}' lies in {len(hits)} solids.",
                             region=region["name"])
        mapping[region["name"]] = hits[0]
    if len(set(mapping.values())) != len(regions):
        raise StageError("import", "Two regions resolve to the same solid.")
    for name, tag in mapping.items():
        if not occ.getMass(3, tag) > 0:
            raise StageError("import", "Solid has no positive volume.", region=name)
    return mapping


def _extend(lo, hi, pts):
    if len(pts):
        np.minimum(lo, pts.min(0), out=lo)
        np.maximum(hi, pts.max(0), out=hi)


def _curve_points(tag, n):
    a, b = gmsh.model.getParametrizationBounds(1, tag)
    t = np.linspace(a[0], b[0], n)
    return t, np.array(gmsh.model.getValue(1, tag, t.tolist())).reshape(-1, 3)


def _face_points(tag, ulo, uhi, vlo, vhi, n):
    u, v = np.meshgrid(np.linspace(ulo, uhi, n), np.linspace(vlo, vhi, n), indexing="ij")
    uv = np.stack([u.ravel(), v.ravel()], 1)
    inside = np.array([gmsh.model.isInside(2, tag, list(p), parametric=True) for p in uv], bool)
    uv = uv[inside]
    if not len(uv):
        return uv, np.zeros((0, 3))
    return uv, np.array(gmsh.model.getValue(2, tag, uv.ravel().tolist())).reshape(-1, 3)


def exact_bounds(volumes):
    """Bounding box of the solids from their curves and surfaces, not from kernel bounding boxes,
    which are padded by tolerances and control polygons. Extremes are refined locally."""
    lo, hi = np.full(3, np.inf), np.full(3, -np.inf)
    faces = sorted({abs(t) for v in volumes for _, t in gmsh.model.getBoundary([(3, v)], oriented=False)})
    curves = sorted({abs(t) for f in faces for _, t in gmsh.model.getBoundary([(2, f)], oriented=False)})
    for c in curves:
        t, pts = _curve_points(c, 721)
        _extend(lo, hi, pts)
        for axis in range(3):
            for sign in (-1, 1):
                k = int(np.argmax(sign * pts[:, axis]))
                a, b = t[max(k - 1, 0)], t[min(k + 1, len(t) - 1)]
                for _ in range(4):
                    tt = np.linspace(a, b, 41)
                    pp = np.array(gmsh.model.getValue(1, c, tt.tolist())).reshape(-1, 3)
                    _extend(lo, hi, pp)
                    j = int(np.argmax(sign * pp[:, axis]))
                    a, b = tt[max(j - 1, 0)], tt[min(j + 1, 40)]
    for f in faces:
        if gmsh.model.getType(2, f) == "Plane":
            continue  # extremes of a planar face lie on its boundary curves
        (ulo, vlo), (uhi, vhi) = (np.array(x) for x in gmsh.model.getParametrizationBounds(2, f))
        uv, pts = _face_points(f, ulo, uhi, vlo, vhi, 65)
        _extend(lo, hi, pts)
        if not len(uv):
            continue
        du, dv = (uhi - ulo) / 64, (vhi - vlo) / 64
        for axis in range(3):
            for sign in (-1, 1):
                cu, cv = uv[int(np.argmax(sign * pts[:, axis]))]
                su, sv = du, dv
                for _ in range(4):
                    sub_uv, sub = _face_points(f, max(ulo, cu - su), min(uhi, cu + su),
                                               max(vlo, cv - sv), min(vhi, cv + sv), 17)
                    if not len(sub):
                        break
                    _extend(lo, hi, sub)
                    cu, cv = sub_uv[int(np.argmax(sign * sub[:, axis]))]
                    su, sv = su / 8, sv / 8
    return lo, hi


def interference_pairs(mapping, diag):
    """Pairs of regions whose common volume exceeds the tolerance. Face, edge and point
    contact produce no common solid and pass."""
    occ = gmsh.model.occ
    names = list(mapping)
    boxes = {n: np.array(gmsh.model.getBoundingBox(3, mapping[n])) for n in names}
    found = []
    for a, b in itertools.combinations(names, 2):
        ba, bb = boxes[a], boxes[b]
        if (np.minimum(ba[3:], bb[3:]) < np.maximum(ba[:3], bb[:3]) - 1e-9 * diag).any():
            continue
        va, vb = occ.getMass(3, mapping[a]), occ.getMass(3, mapping[b])
        common, _ = occ.intersect([(3, mapping[a])], [(3, mapping[b])], removeObject=False, removeTool=False)
        overlap = sum(occ.getMass(d, t) for d, t in common if d == 3)
        occ.remove(common, recursive=True)
        tolerance = max(1e-7 * min(va, vb), 1e-12 * diag ** 3)
        if overlap > tolerance:
            found.append({"pair": sorted([a, b]), "overlap_mm3": overlap})
    occ.synchronize()
    return found


def build_partition(mapping, box_lo, box_hi):
    """Fragment the outer box with every solid. Returns solid tags, air components and outer faces."""
    occ = gmsh.model.occ
    size = box_hi - box_lo
    box = occ.addBox(*box_lo.tolist(), *size.tolist())
    names = list(mapping)
    before = {n: occ.getMass(3, mapping[n]) for n in names}
    box_volume = float(np.prod(size))
    _, children = occ.fragment([(3, box)], [(3, mapping[n]) for n in names])
    occ.synchronize()
    solid_tags = {}
    for name, kids in zip(names, children[1:]):
        vols = [t for d, t in kids if d == 3]
        if len(vols) != 1:
            raise StageError("boolean", f"Solid split into {len(vols)} pieces by the air partition.", region=name)
        solid_tags[name] = vols[0]
        after = occ.getMass(3, vols[0])
        # Imprinting shared faces can move a solid's volume by kernel tolerance on real CAD.
        if abs(after - before[name]) > 1e-5 * before[name]:
            raise StageError("boolean", f"Solid volume changed during the air partition "
                                        f"({before[name]:.9g} -> {after:.9g} mm3).", region=name,
                             before=before[name], after=after)
    taken = set(solid_tags.values())
    air = sorted({t for d, t in children[0] if d == 3} - taken)
    if not air:
        raise StageError("boolean", "Subtracting the solids left no air.")
    air_volume = sum(occ.getMass(3, t) for t in air)
    balance = air_volume + sum(before.values()) - box_volume
    if abs(balance) > 1e-6 * box_volume:
        raise StageError("boolean", "Air and solids do not partition the outer box.", imbalance_mm3=balance)

    # Air pieces joined by shared faces form one component.
    parent = {t: t for t in air}

    def find(t):
        while parent[t] != t:
            parent[t] = parent[parent[t]]
            t = parent[t]
        return t

    faces_of = {t: {abs(f) for _, f in gmsh.model.getBoundary([(3, t)], oriented=False)} for t in air}
    for a, b in itertools.combinations(air, 2):
        if faces_of[a] & faces_of[b]:
            parent[find(a)] = find(b)
    groups = {}
    for t in air:
        groups.setdefault(find(t), []).append(t)

    tol = 1e-6 * float(np.linalg.norm(size))  # OCC pads entity bounding boxes by ~1e-7
    outer = {k: [] for k in range(6)}
    for t in air:
        for f in faces_of[t]:
            if gmsh.model.getType(2, f) != "Plane":
                continue
            b = np.array(gmsh.model.getBoundingBox(2, f))
            for axis in range(3):
                for side, value in ((0, box_lo[axis]), (1, box_hi[axis])):
                    if abs(b[axis] - value) <= tol and abs(b[axis + 3] - value) <= tol:
                        outer[2 * axis + side].append(f)
    outer_faces = {f for fs in outer.values() for f in fs}
    components = []
    for members in groups.values():
        touches = any(faces_of[t] & outer_faces for t in members)
        components.append({"tags": sorted(members), "touches_outer_boundary": touches,
                           "volume": sum(occ.getMass(3, t) for t in members)})
    main = [c for c in components if c["touches_outer_boundary"]]
    if len(main) != 1:
        raise StageError("boolean", f"{len(main)} air components reach the outer box; expected one.")
    cavities = sorted((c for c in components if not c["touches_outer_boundary"]), key=lambda c: -c["volume"])
    return solid_tags, main + cavities, outer, box_volume


def bounds_with_clearance(lo, hi, percent):
    margin = (hi - lo) * percent / 100.0
    if not (margin > 0).all() or not all(math.isfinite(x) for x in margin):
        raise StageError("outer_box", "Clearance must give a positive margin on every axis.")
    return lo - margin, hi + margin
