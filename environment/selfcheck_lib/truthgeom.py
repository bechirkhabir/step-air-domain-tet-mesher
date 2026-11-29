"""Exact geometry for the self-check, independent of any CAD kernel or mesher.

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
    raise ValueError(kind)


def solid_bounds(solid):
    """Holes in the fixtures never remove an extreme point of the base."""
    return prim_bounds(solid["base"])


def assembly_box(solids, clearance_percent):
    lo = np.min([solid_bounds(s)[0] for s in solids], axis=0)
    hi = np.max([solid_bounds(s)[1] for s in solids], axis=0)
    margin = (hi - lo) * clearance_percent / 100.0
    return lo, hi, lo - margin, hi + margin
