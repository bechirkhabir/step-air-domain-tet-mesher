"""Build the fixture STEP files from case_specs.py with Gmsh's OpenCASCADE kernel.

Each solid is written as an independent body (touching bodies share no topology), in the
order listed. truth.json carries the analytic description used by the checks; the CAD
kernel's own volumes and bounds are recorded only as a cross-check.

usage: python generate_fixtures.py LIMITS.json OUT_CASES_DIR OUT_EXAMPLE_DIR
"""
import json
import math
import shutil
import sys
from pathlib import Path

import gmsh
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from case_specs import CASES  # noqa: E402
from truthgeom import assembly_box, helix_end, helix_point, solid_volume  # noqa: E402


def add_prim(occ, prim):
    kind = prim["type"]
    if kind == "box":
        c, s = prim["center"], prim["size"]
        tag = occ.addBox(c[0] - s[0] / 2, c[1] - s[1] / 2, c[2] - s[2] / 2, s[0], s[1], s[2])
        if prim.get("rotate_z_deg"):
            occ.rotate([(3, tag)], c[0], c[1], c[2], 0, 0, 1, math.radians(prim["rotate_z_deg"]))
        return tag
    if kind == "cylinder":
        b, a, h = prim["base"], prim["axis"], prim["height"]
        n = math.sqrt(sum(x * x for x in a))
        return occ.addCylinder(b[0], b[1], b[2], a[0] / n * h, a[1] / n * h, a[2] / n * h, prim["radius"])
    if kind == "sphere":
        c = prim["center"]
        return occ.addSphere(c[0], c[1], c[2], prim["radius"])
    if kind == "torus":
        c = prim["center"]
        return occ.addTorus(c[0], c[1], c[2], prim["major_radius"], prim["minor_radius"], zAxis=list(prim["axis"]))
    if kind == "helix":
        return add_helix(occ, prim)
    raise ValueError(kind)


def add_helix(occ, prim):
    """Sweep a disk perpendicular to the helix along an interpolating spline with exact tangents."""
    tend = helix_end(prim)
    n = int(64 * prim["turns"]) + 1
    ts = np.linspace(0.0, tend, n)
    pts, tans = helix_point(prim, ts), helix_point(prim, ts, 1)
    tags = [occ.addPoint(*p) for p in pts.tolist()]
    try:
        curve = occ.addSpline(tags, tangents=tans.ravel().tolist())
    except TypeError:
        curve = occ.addSpline(tags)
    wire = occ.addWire([curve])
    t0 = tans[0] / np.linalg.norm(tans[0])
    x0 = np.cross(t0, [0.0, 0.0, 1.0]) if abs(t0[2]) < 0.9 else np.cross(t0, [1.0, 0.0, 0.0])
    disk = occ.addDisk(*pts[0].tolist(), prim["tube_radius"], prim["tube_radius"], zAxis=t0.tolist(),
                       xAxis=(x0 / np.linalg.norm(x0)).tolist())
    out = occ.addPipe([(2, disk)], wire, "DiscreteTrihedron")
    vols = [t for d, t in out if d == 3]
    assert len(vols) == 1, out
    occ.remove([(2, disk)], recursive=True)
    occ.remove([(1, curve)], recursive=True)
    return vols[0]


def build(name, case, limits, out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    gmsh.clear()
    gmsh.model.add(name)
    occ = gmsh.model.occ
    tags = []
    for spec in case["solids"]:
        tag = add_prim(occ, spec["base"])
        if spec["minus"]:
            holes = [(3, add_prim(occ, hole)) for hole in spec["minus"]]
            result, _ = occ.cut([(3, tag)], holes)
            assert len(result) == 1 and result[0][0] == 3, (name, spec["name"], result)
            tag = result[0][1]
        tags.append(tag)
    occ.synchronize()
    stray = [t for _, t in gmsh.model.getEntities(2) if len(gmsh.model.getAdjacencies(2, t)[0]) == 0]
    assert not stray and len(gmsh.model.getEntities(3)) == len(tags), (name, stray)
    step = out_dir / "assembly.step"
    gmsh.write(str(step))

    lo, hi, blo, bhi = assembly_box(case["solids"], case["clearance"])
    kernel = []
    for spec, tag in zip(case["solids"], tags):
        kernel.append({"name": spec["name"], "occ_volume": occ.getMass(3, tag),
                       "analytic_volume": solid_volume(spec),
                       "occ_bounds": list(gmsh.model.getBoundingBox(3, tag))})
    reject = bool(case["interferences"])
    config = {
        "units": "mm",
        "clearance_percent_per_side": case["clearance"],
        "regions": [{"name": s["name"], "probe": s["probe"]} for s in case["solids"]],
    }
    if not reject or name == "example":
        config.update(limits[name])
    else:
        config.update(limits.get(name, limits["_reject_default"]))
    truth = {
        "case": name,
        "kind": "reject" if reject else "mesh",
        "clearance_percent_per_side": case["clearance"],
        "solids": [{"name": s["name"], "label": i + 1, "base": s["base"], "minus": s["minus"],
                    "probe": s["probe"], "volume": solid_volume(s)} for i, s in enumerate(case["solids"])],
        "assembly_bounds": [list(lo), list(hi)],
        "outer_box": [list(blo), list(bhi)],
        "cavities": [{"name": c["name"], "inside": c["inside"], "volume": c["volume"], "probe": list(c["probe"])}
                     for c in case["cavities"]],
        "interferences": [sorted(pair) for pair in case["interferences"]],
        "kernel_crosscheck": kernel,
    }
    (out_dir / "config.json").write_text(json.dumps(config, indent=2) + "\n")
    (out_dir / "truth.json").write_text(json.dumps(truth, indent=2) + "\n")
    if name == "example":
        expected = {"outer_box": truth["outer_box"], "cavities": len(truth["cavities"]),
                    "interferences": truth["interferences"],
                    "volumes": {s["name"]: s["volume"] for s in truth["solids"]}}
        (out_dir / "expected.json").write_text(json.dumps(expected, indent=2) + "\n")
    worst = max(abs(k["occ_volume"] - k["analytic_volume"]) / k["analytic_volume"] for k in kernel)
    print(f"{name}: {len(tags)} solids, worst analytic/kernel volume difference {worst:.2e}", flush=True)


def main():
    limits = json.loads(Path(sys.argv[1]).read_text())
    cases_dir, example_dir = Path(sys.argv[2]), Path(sys.argv[3])
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    try:
        drop = set(limits.get("_drop", []))
        for name, case in CASES.items():
            if name in drop:
                print(f"{name}: dropped (see limits _drop)", flush=True)
                continue
            out = example_dir if name == "example" else cases_dir / name
            try:
                build(name, case, limits, out)
            except Exception as error:  # report and skip; the pipeline then drops the case
                print(f"{name}: GENERATION FAILED {type(error).__name__}: {error}", flush=True)
                if name == "example":
                    raise
                shutil.rmtree(out, ignore_errors=True)
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    main()
