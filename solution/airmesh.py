#!/usr/bin/env python3
"""Mesh a multi-solid STEP assembly together with its surrounding air box.

usage: python3 /app/airmesh.py --step ASSEMBLY.step --config CONFIG.json --out DIR

Writes DIR/mesh.msh (ASCII MSH 4.1), DIR/mesh.mesh (MEDIT) and DIR/report.json. On an
interference the run stops at preflight and writes only report.json.
"""
import argparse
import json
import math
import os
import sys
import time
import traceback
from pathlib import Path

import gmsh
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from airmesh_lib import geometry, meshing  # noqa: E402
from airmesh_lib.geometry import StageError  # noqa: E402

OUTER_NAMES = ["outer_xmin", "outer_xmax", "outer_ymin", "outer_ymax", "outer_zmin", "outer_zmax"]


def load_config(path):
    config = json.loads(Path(path).read_text())
    if config.get("units", "mm") != "mm":
        raise StageError("config", "Only millimetres are supported.")
    clearance = config["clearance_percent_per_side"]
    if isinstance(clearance, bool) or not isinstance(clearance, (int, float)) or not 0 < clearance <= 1000:
        raise StageError("config", "clearance_percent_per_side must be a positive number.")
    for key in ("max_surface_deviation_mm", "max_tetrahedra", "min_mean_ratio"):
        if not isinstance(config.get(key), (int, float)) or not math.isfinite(config[key]) or config[key] < 0:
            raise StageError("config", f"{key} must be a non-negative number.")
    names = [r.get("name") for r in config["regions"]]
    for region in config["regions"]:
        probe = region.get("probe")
        if not isinstance(probe, list) or len(probe) != 3 or not all(
                isinstance(v, (int, float)) and math.isfinite(v) for v in probe):
            raise StageError("config", "Each region needs a probe of three finite coordinates.",
                             region=region.get("name"))
    if len(set(names)) != len(names) or not names:
        raise StageError("config", "Region names must be unique and non-empty.")
    return config


def run(args, log):
    config = load_config(args.config)
    regions = config["regions"]
    deviation = float(config["max_surface_deviation_mm"])
    gmsh.model.add("assembly")

    mapping = geometry.import_regions(args.step, regions)
    asm_lo, asm_hi = geometry.exact_bounds(list(mapping.values()))
    diag = float(np.linalg.norm(asm_hi - asm_lo))
    log(f"assembly bounds {asm_lo.round(6).tolist()} {asm_hi.round(6).tolist()}")
    box_lo, box_hi = geometry.bounds_with_clearance(asm_lo, asm_hi, float(config["clearance_percent_per_side"]))

    pairs = geometry.interference_pairs(mapping, diag)
    if pairs:
        return {"status": "rejected", "stage": "preflight",
                "message": "Inner solids overlap with positive volume.",
                "interferences": [p["pair"] for p in pairs],
                "overlap_mm3": [p["overlap_mm3"] for p in pairs]}
    log("preflight: no interference")

    solid_tags, air, outer, box_volume = geometry.build_partition(mapping, box_lo, box_hi)
    log(f"partition: {len(air)} air components, {sum(len(c['tags']) for c in air)} air volumes")
    labels = {}
    for k, region in enumerate(regions, start=1):
        tag = solid_tags[region["name"]]
        labels[tag] = k
        gmsh.model.addPhysicalGroup(3, [tag], k, name=region["name"])
    for i, comp in enumerate(air):
        label = 1001 + i
        for t in comp["tags"]:
            labels[t] = label
        gmsh.model.addPhysicalGroup(3, comp["tags"], label, name="air_main" if i == 0 else f"air_cavity_{i}")
    for i, faces in outer.items():
        if not faces:
            raise StageError("boolean", f"No air faces found on {OUTER_NAMES[i]}.")
        gmsh.model.addPhysicalGroup(2, sorted(set(faces)), 2001 + i, name=OUTER_NAMES[i])
    # every surface between two regions (solid-solid, solid-air) as its own surface group, labels 3001 and
    # up, so the boundary of every solid is in both files; each triangle belongs to exactly one group
    region_name = {k: r["name"] for k, r in enumerate(regions, start=1)}
    region_name.update({1001 + i: "air_main" if i == 0 else f"air_cavity_{i}" for i in range(len(air))})
    box_faces = {abs(f) for faces in outer.values() for f in faces}
    regions_of_face = {}
    for vtag, label in labels.items():
        for _, f in gmsh.model.getBoundary([(3, vtag)], combined=False, oriented=False):
            regions_of_face.setdefault(abs(f), set()).add(label)
    faces_of_pair = {}
    for f, labs in regions_of_face.items():
        if f not in box_faces and len(labs) == 2:
            faces_of_pair.setdefault(tuple(sorted(labs)), []).append(f)
    interfaces = []
    for i, (pair, faces) in enumerate(sorted(faces_of_pair.items())):
        name = f"{region_name[pair[0]]}__{region_name[pair[1]]}"
        gmsh.model.addPhysicalGroup(2, sorted(faces), 3001 + i, name=name)
        interfaces.append({"label": 3001 + i, "name": name, "between": list(pair)})

    meshing.configure()
    plan = meshing.SizePlan(solid_tags, air, outer, deviation, box_lo, box_hi, asm_lo, asm_hi)
    gmsh.model.mesh.setSizeCallback(plan)
    log("sizes: air %.4g; solids %s; smallest face size %.4g" % (
        plan.h_air_max, {k: round(v, 4) for k, v in plan.solid_h.items()},
        min(plan.face_h[f] for f in plan.solid_faces)))
    region_sets = [(r["name"], [solid_tags[r["name"]]]) for r in regions]
    region_sets += [(f"air_{1001 + i}", c["tags"]) for i, c in enumerate(air)]
    meshing.generate(plan, region_sets, log)
    result = meshing.volume_mesh(labels)
    budget = int(config["max_tetrahedra"])
    for _ in range(3):
        if len(result["tets"]) <= 0.95 * budget:
            break
        plan.growth *= 1.5
        log(f"{len(result['tets'])} tetrahedra exceed 95 % of the budget; re-meshing the volume with growth {plan.growth:.2f}")
        gmsh.model.mesh.clear([(3, t) for t in labels])
        gmsh.model.mesh.generate(3)
        result = meshing.volume_mesh(labels)
    if result["ratio"].min() < max(float(config["min_mean_ratio"]), 0.1):
        log(f"min mean ratio {result['ratio'].min():.4f}; optimizing")
        gmsh.model.mesh.optimize("Netgen")
        gmsh.model.mesh.optimize("")
        result = meshing.volume_mesh(labels)
    ntet = len(result["tets"])
    if (result["volumes"] <= 0).any():
        raise StageError("volume", "Inverted or flat tetrahedra.")
    if result["max_face_use"] > 2:
        raise StageError("volume", "Non-manifold tetrahedral faces.")
    if result["ratio"].min() < float(config["min_mean_ratio"]):
        raise StageError("volume", f"Minimum mean ratio {result['ratio'].min():.4f} below the limit.")
    if ntet > int(config["max_tetrahedra"]):
        raise StageError("volume", f"{ntet} tetrahedra exceed the limit.")
    total = float(result["volumes"].sum())
    if abs(total - box_volume) > 1e-7 * box_volume:
        raise StageError("volume", "Tetrahedra do not fill the outer box.", mesh_volume=total)

    out = Path(args.out)
    gmsh.option.setNumber("Mesh.SaveAll", 0)
    gmsh.option.setNumber("Mesh.Binary", 0)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.write(str(out / "mesh.msh"))
    gmsh.option.setNumber("Mesh.SaveElementTagType", 2)
    gmsh.write(str(out / "mesh.mesh"))

    vol_by = {lab: float(result["volumes"][result["labels"] == lab].sum()) for lab in set(labels.values())}
    return {
        "status": "ok",
        "units": "mm",
        "assembly_bounds": [asm_lo.tolist(), asm_hi.tolist()],
        "outer_box": {"min": box_lo.tolist(), "max": box_hi.tolist(),
                      "clearance_percent_per_side": config["clearance_percent_per_side"]},
        "regions": [{"label": k, "name": r["name"], "volume_mm3": vol_by[k]} for k, r in enumerate(regions, 1)],
        "air_regions": [{"label": 1001 + i, "name": "air_main" if i == 0 else f"air_cavity_{i}",
                         "volume_mm3": vol_by[1001 + i], "touches_outer_boundary": c["touches_outer_boundary"]}
                        for i, c in enumerate(air)],
        "outer_faces": {name: 2001 + i for i, name in enumerate(OUTER_NAMES)},
        "interfaces": interfaces,
        "counts": {"nodes": int(len(np.unique(result["tets"]))), "tetrahedra": ntet},
        "quality": {"min_mean_ratio": float(result["ratio"].min()), "mean_mean_ratio": float(result["ratio"].mean())},
        "checks": ["regions matched by probe", "no positive-volume interference", "air and solids partition the box",
                   "closed surface triangulation per region", "positive conforming tetrahedra"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()

    def log(message):
        print(f"[{time.monotonic() - start:7.1f}s] {message}", flush=True)

    gmsh.initialize(["airmesh"], readConfigFiles=False)
    gmsh.option.setNumber("General.Terminal", 0)
    # One thread keeps surface meshing deterministic: parallel surface meshing gives slightly
    # different triangulations from run to run, which can change the adaptation path.
    gmsh.option.setNumber("General.NumThreads", 1)
    try:
        report = run(args, log)
    except StageError as error:
        report = {"status": "failed", "stage": error.stage, "region": error.region, "message": str(error),
                  **{k: v for k, v in error.data.items()}}
    except Exception as error:
        traceback.print_exc()
        report = {"status": "failed", "stage": "internal", "region": None, "message": f"{type(error).__name__}: {error}"}
    finally:
        gmsh.finalize()
    if report["status"] != "ok":
        for name in ("mesh.msh", "mesh.mesh"):
            (out / name).unlink(missing_ok=True)
    report["runtime_s"] = round(time.monotonic() - start, 2)
    (out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    log(f"status {report['status']}" + (f" at {report.get('stage')}" if report["status"] != "ok" else ""))
    return 0 if report["status"] in ("ok", "rejected") else 1


if __name__ == "__main__":
    sys.exit(main())
