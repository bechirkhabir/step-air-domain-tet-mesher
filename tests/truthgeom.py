"""Analytic geometry truth for the fixtures, independent of any CAD kernel or mesher.

Each solid is a base primitive minus zero or more primitives. Signed distances use the
usual closed forms for boxes, capped cylinders, spheres and tori, combined with max(a, -b)
for differences. That combination is exact on the surface and never overstates the
distance elsewhere, which is the safe direction for the checks that use it.
"""
import math
import numpy as np


def _unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def _rotation(prim):
    """Rows are the local x, y, z axes of a box in world coordinates."""
    angle = math.radians(prim.get("rotate_z_deg", 0.0))
    c, s = math.cos(angle), math.sin(angle)
    return np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])


# ----------------------------------------------------------------------------- helical tube
# A circle of radius r swept along a helix with flat end caps perpendicular to the helix.
# The helix starts at angle 0 on local axis e1, winds counter-clockwise about the unit axis n
# and rises by `pitch` per turn: C(t) = base + R cos t e1 + R sin t e2 + pitch t / (2 pi) n.
_HELIX_CACHE = {}


def _helix_frame(prim):
    n = _unit(prim["axis"])
    e1 = np.asarray(prim.get("start_dir", [1.0, 0.0, 0.0]), float)
    e1 = _unit(e1 - (e1 @ n) * n)
    e2 = np.cross(n, e1)
    return np.asarray(prim["base"], float), n, e1, e2


def helix_point(prim, t, order=0):
    base, n, e1, e2 = _helix_frame(prim)
    R, k = float(prim["radius"]), float(prim["pitch"]) / (2 * math.pi)
    t = np.asarray(t, float)[..., None]
    if order == 0:
        return base + R * np.cos(t) * e1 + R * np.sin(t) * e2 + k * t * n
    if order == 1:
        return -R * np.sin(t) * e1 + R * np.cos(t) * e2 + k * n
    return -R * np.cos(t) * e1 - R * np.sin(t) * e2 + 0.0 * n


def helix_end(prim):
    return 2 * math.pi * float(prim["turns"])


def _helix_nearest(prim, p):
    """Parameter of the nearest point on the helix extended by half a turn at each end."""
    key = id(prim)
    if key not in _HELIX_CACHE:
        from scipy.spatial import cKDTree
        tend = helix_end(prim)
        ts = np.linspace(-math.pi, tend + math.pi, int(2048 * (prim["turns"] + 1)) + 1)
        _HELIX_CACHE[key] = (prim, ts, cKDTree(helix_point(prim, ts)))
    _, ts, tree = _HELIX_CACHE[key]
    _, idx = tree.query(p)
    t = ts[idx]
    for _ in range(8):  # Newton on (C(t) - p) . C'(t) = 0
        c, d1, d2 = helix_point(prim, t), helix_point(prim, t, 1), helix_point(prim, t, 2)
        rel = c - p
        f = np.einsum("...i,...i->...", rel, d1)
        fp = np.einsum("...i,...i->...", d1, d1) + np.einsum("...i,...i->...", rel, d2)
        t = np.clip(t - f / fp, ts[0], ts[-1])
    return t


def helix_sdf(prim, p):
    p = np.asarray(p, float)
    t = _helix_nearest(prim, p)
    lateral = np.linalg.norm(helix_point(prim, t) - p, axis=-1) - float(prim["tube_radius"])
    tend = helix_end(prim)
    t0, t1 = helix_point(prim, 0.0, 1), helix_point(prim, tend, 1)
    t0, t1 = t0 / np.linalg.norm(t0), t1 / np.linalg.norm(t1)
    before = (helix_point(prim, 0.0) - p) @ t0      # > 0 beyond the start cap
    after = (p - helix_point(prim, tend)) @ t1      # > 0 beyond the end cap
    # Each cap plane applies only to points whose nearest helix point lies within a quarter
    # turn of that end, so it never cuts into other turns of the coil.
    near_start, near_end = t < math.pi / 2, t > tend - math.pi / 2
    return np.where(near_start, np.maximum(lateral, before), np.where(near_end, np.maximum(lateral, after), lateral))


def helix_length(prim):
    return float(prim["turns"]) * math.hypot(2 * math.pi * float(prim["radius"]), float(prim["pitch"]))


def helix_bounds(prim):
    """Envelope of the swept circles: C_i(t) +- r sqrt(1 - T_i(t)^2), maximised numerically."""
    r = float(prim["tube_radius"])
    tend = helix_end(prim)

    def extent(t, axis, sign):
        c, d = helix_point(prim, t), helix_point(prim, t, 1)
        tan = d / np.linalg.norm(d, axis=-1, keepdims=True)
        return sign * c[..., axis] + r * np.sqrt(np.clip(1 - tan[..., axis] ** 2, 0, None))

    lo, hi = np.zeros(3), np.zeros(3)
    ts = np.linspace(0.0, tend, 200001)
    for axis in range(3):
        for sign in (-1.0, 1.0):
            v = extent(ts, axis, sign)
            k = int(np.argmax(v))
            a, b = ts[max(k - 1, 0)], ts[min(k + 1, len(ts) - 1)]
            for _ in range(60):  # golden-section refinement
                m1, m2 = a + (b - a) * 0.382, a + (b - a) * 0.618
                if extent(m1, axis, sign) > extent(m2, axis, sign):
                    b = m2
                else:
                    a = m1
            best = max(float(v.max()), float(extent((a + b) / 2, axis, sign)))
            if sign > 0:
                hi[axis] = best
            else:
                lo[axis] = -best
    return lo, hi


def prim_sdf(prim, p):
    kind = prim["type"]
    p = np.asarray(p, float)
    if kind == "box":
        center = np.asarray(prim["center"], float)
        half = np.asarray(prim["size"], float) / 2
        local = (p - center) @ _rotation(prim).T
        q = np.abs(local) - half
        outside = np.linalg.norm(np.maximum(q, 0.0), axis=-1)
        inside = np.minimum(np.max(q, axis=-1), 0.0)
        return outside + inside
    if kind == "cylinder":
        base = np.asarray(prim["base"], float)
        axis = _unit(prim["axis"])
        height, radius = float(prim["height"]), float(prim["radius"])
        rel = p - base
        t = rel @ axis
        radial = np.linalg.norm(rel - t[..., None] * axis, axis=-1)
        d = np.stack([radial - radius, np.abs(t - height / 2) - height / 2], axis=-1)
        outside = np.linalg.norm(np.maximum(d, 0.0), axis=-1)
        inside = np.minimum(np.max(d, axis=-1), 0.0)
        return outside + inside
    if kind == "sphere":
        return np.linalg.norm(p - np.asarray(prim["center"], float), axis=-1) - float(prim["radius"])
    if kind == "torus":
        center = np.asarray(prim["center"], float)
        axis = _unit(prim["axis"])
        rel = p - center
        t = rel @ axis
        radial = np.linalg.norm(rel - t[..., None] * axis, axis=-1)
        return np.hypot(radial - float(prim["major_radius"]), t) - float(prim["minor_radius"])
    if kind == "helix":
        return helix_sdf(prim, p)
    raise ValueError(f"unknown primitive {kind}")


def solid_sdf(solid, p):
    d = prim_sdf(solid["base"], p)
    for hole in solid.get("minus", []):
        d = np.maximum(d, -prim_sdf(hole, p))
    return d


def prim_volume(prim):
    kind = prim["type"]
    if kind == "box":
        return float(np.prod(prim["size"]))
    if kind == "cylinder":
        return math.pi * prim["radius"] ** 2 * prim["height"]
    if kind == "sphere":
        return 4.0 / 3.0 * math.pi * prim["radius"] ** 3
    if kind == "torus":
        return 2.0 * math.pi ** 2 * prim["major_radius"] * prim["minor_radius"] ** 2
    if kind == "helix":  # tube formula; flat caps perpendicular to the helix
        return math.pi * prim["tube_radius"] ** 2 * helix_length(prim)
    raise ValueError(kind)


def solid_volume(solid):
    """Holes declare the volume they remove from the base ('removes'), which the
    fixture author derives in closed form; it defaults to the full hole volume."""
    volume = prim_volume(solid["base"])
    for hole in solid.get("minus", []):
        volume -= float(hole.get("removes", prim_volume(hole)))
    return volume


def prim_bounds(prim):
    kind = prim["type"]
    if kind == "box":
        center = np.asarray(prim["center"], float)
        half = np.asarray(prim["size"], float) / 2
        corners = np.array([[sx, sy, sz] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]) * half
        world = corners @ _rotation(prim) + center
        return world.min(0), world.max(0)
    if kind == "cylinder":
        base = np.asarray(prim["base"], float)
        axis = _unit(prim["axis"])
        top = base + axis * prim["height"]
        spread = prim["radius"] * np.sqrt(np.clip(1 - axis ** 2, 0, None))
        return np.minimum(base, top) - spread, np.maximum(base, top) + spread
    if kind == "sphere":
        c = np.asarray(prim["center"], float)
        return c - prim["radius"], c + prim["radius"]
    if kind == "torus":
        c = np.asarray(prim["center"], float)
        axis = _unit(prim["axis"])
        spread = prim["major_radius"] * np.sqrt(np.clip(1 - axis ** 2, 0, None)) + prim["minor_radius"]
        return c - spread, c + spread
    if kind == "helix":
        return helix_bounds(prim)
    raise ValueError(kind)


def solid_bounds(solid):
    """Holes in the fixtures never remove an extreme point of the base."""
    return prim_bounds(solid["base"])


def assembly_box(solids, clearance_percent):
    lo = np.min([solid_bounds(s)[0] for s in solids], axis=0)
    hi = np.max([solid_bounds(s)[1] for s in solids], axis=0)
    margin = (hi - lo) * clearance_percent / 100.0
    return lo, hi, lo - margin, hi + margin
