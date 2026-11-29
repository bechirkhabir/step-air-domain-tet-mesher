# Air-domain tetrahedral mesher for STEP assemblies

`/app/airmesh.py` must turn a multi-solid STEP assembly into a single labeled linear tetrahedral mesh of the solids and the air box around them, ready for an electromagnetic finite-element solver. The starting file only parses its arguments and writes a failed report. Replace it with a working tool; supporting modules may live anywhere under `/app`.

```
python3 /app/airmesh.py --step ASSEMBLY.step --config CONFIG.json --out OUTDIR
```

There is no network. The tool runs as an unprivileged user (uid 61873) with about 4 CPU cores and 8 GB of memory, and must finish each assembly within 14 minutes. The inputs and everything under `/app` are read-only for it; only OUTDIR, `$HOME` and `/tmp` are writable. Only `/app` is kept for acceptance, so everything the tool needs, such as modules or data files, must live under `/app`; anything left in `/tmp`, a home directory or elsewhere does not exist when it runs. The self-check below runs the tool the same way.

## Inputs

The STEP file holds N independent solids in millimetres. Solids that touch do not share topology. The configuration is JSON:

| key | meaning |
|---|---|
| `units` | always `"mm"` |
| `clearance_percent_per_side` | air clearance on each side, as a percentage of the assembly extent along that axis. With 25, the box is 150 % of the extents. |
| `regions` | one entry per solid, `{"name", "probe"}`. `probe` is a point strictly inside that solid. Region k (1-based, in this order) gets label k. |
| `max_surface_deviation_mm` | largest allowed distance between the mesh and the true CAD surfaces |
| `max_tetrahedra` | element budget for the whole mesh |
| `min_mean_ratio` | lowest allowed tetrahedron mean ratio, `12 (3V)^(2/3) / sum of the six squared edge lengths` (1 for a regular tetrahedron) |

## Required result

- **Outer box.** The box is axis-aligned. It is the exact bounding box of the solids' geometry, enlarged on each side by the clearance. It must match the true bounds to within a small fraction of the assembly size, and CAD kernels' bounding boxes are often padded or loose, so do not trust one blindly.
- **Partition.** The tetrahedra fill the box exactly. Every point belongs to exactly one solid region or to air, with no gaps and no overlaps.
- **One conforming, watertight mesh.** Neighbouring regions share nodes and triangles on every common surface: solid to air and solid to solid. Every interior triangle belongs to exactly two tetrahedra. The only triangles with a single tetrahedron lie on the six box faces. All tetrahedra have positive orientation.
- **Labels.**
  - Solids carry labels 1..N.
  - Air connected to the box faces is 1001.
  - Air pockets fully enclosed by solids are labeled 1002, 1003, … in order of decreasing volume.
  - Each label is one face-connected set of tetrahedra.
  - The six box faces carry surface labels 2001 to 2006, for x-min, x-max, y-min, y-max, z-min and z-max. Each label contains exactly that face's boundary triangles.
- **Fidelity.** Every vertex, edge midpoint and centroid of every triangle bounding a solid lies within `max_surface_deviation_mm` of that solid's true surface. Real gaps between solids remain air, and thin walls and rings keep their shape.
- **Quality and size.** The mesh has at most `max_tetrahedra` tetrahedra, and none has a mean ratio below `min_mean_ratio`.
- **Interference.** Contact between solids at a face, edge or point is allowed and must be meshed. If any two solids overlap with positive volume, do not mesh. Report every overlapping pair and write no mesh files.

## Outputs in OUTDIR

- `mesh.msh` is ASCII Gmsh MSH 4.1 with linear tetrahedra only. Each region is a physical volume group: tag k named after region k, and tags 1001 and up for air. The box faces are physical surface groups 2001 to 2006. Other triangles are optional.
- `mesh.mesh` is MEDIT format describing the same tetrahedra. Element references are the same labels, and the box-face triangles use references 2001 to 2006.
- `report.json`:
  - On success, `{"status": "ok", "regions": [{"label", "name", "volume_mm3"}], "air_regions": [{"label", "volume_mm3", "touches_outer_boundary"}], "counts": {"tetrahedra"}}`. Volumes are those of the mesh you wrote. Extra keys are welcome.
  - On interference, `{"status": "rejected", "stage": "preflight", "interferences": [["nameA", "nameB"], ...]}`.
  - On any other failure, `{"status": "failed", "stage": ..., "region": ..., "message": ...}`. Name the stage (for example import, preflight, boolean, surface or volume) and the region when known.

## Acceptance

The tool is run on several independent assemblies. They include single offset parts; solids in face, edge and point contact; nested and multiple enclosed cavities; thin curved walls and thin, tilted rings; features of very different sizes in the same assembly; small and large clearances; and assemblies with interfering solids. Each assembly counts as one unit and is accepted only if every requirement above holds. The geometric requirements are measured against independently constructed exact geometry, and any node numbering or element layout that meets them is accepted. The result is the fraction of assemblies accepted. Modifying an input file makes it zero.

## Self-check

`python3 /app/selfcheck.py` runs the tool on `/app/example` the way it is run for acceptance and then applies every acceptance check to the result, with the same tolerances: the report and both mesh files, labels and region names, orientation, conformity, the outer box, box filling and box-face labels, quality and budget, surface deviation and region volumes against the exact geometry in `example/truth.json`, the label at every probe point, random points classified against the exact geometry, connected regions, the MEDIT file and the report contents. It ends with the number of checks passed. To check another assembly, pass `--step`, `--config` and `--truth`, with a truth file in the format of `example/truth.json`; a truth file of kind `"reject"` lists the expected `interferences` instead. The checking code is in `/app/selfcheck_lib`.
