# STEP air-domain tetrahedral mesher: a CAD-to-FEM benchmark task

A benchmark task for AI coding agents. The agent must write a command-line tool that turns a multi-solid STEP assembly into the single labelled tetrahedral mesh an electromagnetic field solver needs: the parts plus the air around them, with every interface sharing its nodes.

The repository is the complete task bundle: the agent's starting workspace, the full specification, the acceptance cases with their exact answers, the checker, and a reference solution that passes every case.

## The engineering problem

Electromagnetic finite-element solvers need the device and its surrounding air as one conforming mesh. Producing tetrahedra is easy; producing a mesh a solver can use is not. The tool (`/app/airmesh.py`) must:

- place an air box around the **exact** bounding box of curved geometry (not the kernel's padded box) and subtract every solid from it, so solids and air partition the box exactly;
- **reject** assemblies whose solids overlap with positive volume, naming every pair, while still accepting parts that only touch at a face, edge or point;
- keep each solid's identity through the Boolean operations, give air pockets sealed inside parts their own labels (ordered by volume), and label the six box faces;
- follow the true CAD surfaces within 0.005–0.02 mm, including thin tilted rings, nested 0.3 mm shells, a 0.2 mm tube wall and narrow air gaps, in assemblies whose curved features differ in size by up to two orders of magnitude;
- stay inside an element budget that rules out refining everything, with no badly shaped elements;
- write Gmsh MSH 4.1 and MEDIT meshes plus a machine-readable report.

The failure modes come from a real three-part electric actuator: default meshing stalled on 0.014 mm toroidal faces and failed in boundary recovery, and coarse default meshes were 5 % off in volume. All fixtures are synthetic, built from exact primitives, so the true geometry is known in closed form.

## Repository layout

| Path | Contents |
|---|---|
| `instruction.md` | The task statement given to the agent |
| `environment/` | The agent's workspace: `Dockerfile` (Python 3.12, Gmsh 4.15.2, NumPy, SciPy), the full specification `README.md`, a stub `airmesh.py`, a worked example and `selfcheck.py`, which applies every acceptance check to the example |
| `tests/` | Acceptance: 13 assemblies with STEP files and exact truth, `case_specs.py` (closed-form definitions), `generate_fixtures.py`, the checker `meshcheck.py`, and `evaluate.py` / `compute_reward.py` / `test.sh` |
| `solution/` | Reference implementation (`airmesh_lib/`) and `solve.sh`, which installs it |
| `task.toml` | Task metadata, with the difficulty, solution and verification explanations |
| `PROVENANCE.md` | Where the task comes from and how it was built |
| `validation/` | Logs from the Docker validation of this exact bundle |

## Acceptance cases

| Case | What it tests |
|---|---|
| c01_offset_block | A rotated, offset block with a through bore, next to a thin tilted ring |
| c02_face_contact | Two blocks in partial face contact, plus a separate sphere |
| c03_reject_rod | Must refuse: a rod 1 mm into a block, with a sphere touching the rod at one point |
| c04_edge_vertex_contact | Edge and vertex contacts only: must be meshed, not rejected |
| c06_thin_coils | A core with two thin coil rings; the inner ring leaves a 0.3 mm air gap |
| c07_thin_tube | A thin-walled open tube (0.2 mm wall) around a rod |
| c08_point_contacts | Spheres resting on a plate and on each other |
| c09_lidded_cup | A cup closed by a lid, with a block on the floor: the space left is enclosed air |
| c10_fine_ring | A shaft with a floating ring of 0.05 mm minor radius |
| c11_reject_cross | Must refuse: two overlapping pairs, while the bars also rest on a pad along a line |
| c12_flat_board | A flat board with a chip in face contact and a small clearance |
| c13_multi_pocket | A housing with three sealed pockets of different sizes, the largest holding a floating part |
| c15_nested_shells | Two nested 0.3 mm spherical shells: a pocket inside a pocket |

Checks are made against signed distances to the exact primitives, never against a mesher:
- conformity and watertightness;
- labels and region names;
- surface deviation at every vertex, edge midpoint and triangle centroid;
- per-solid volume within deviation × area;
- about 260,000 classified random points;
- pocket ordering;
- element quality and budget;
- the MEDIT file and the report.

An assembly passes only if every check passes. The reward is the fraction of assemblies passed.

## Results (Docker validation of this bundle)

| Run | Result |
|---|---|
| Reference (`solve.sh`), twice | Reward 1.0, 13/13 both times, about 1,250 s per suite; slowest case 218 s of 840 s allowed |
| Untouched stub, twice | Reward 0 |
| Self-check | Reference 21/21 on the example and on c13, 5/5 on the rejection case c03; the stub fails |
| Crash injections | 4/4 still produce all four result files with `valid = 0` |
| Plain Gmsh baseline | Fails every case: surfaces up to 2 mm off, enclosed air not separated, overlaps meshed instead of rejected, crashes on the thin rings |

Bundle SHA-256: `a970bec3e05c3523763a176568dc15b77214eb42ceb66ff729d121915bd9b0b3`.

## Output labels written by the reference

| Label | Group |
|---|---|
| 1, 2, 3, … | volume: the solids in configuration order, named after them |
| 1001 | volume: the outer air (`air_main`) |
| 1002, 1003, … | volume: air pockets sealed inside parts, largest first |
| 2001–2006 | surface: the six box faces (`outer_xmin` … `outer_zmax`) |
| 3001, … | surface: every interface between two regions, named `regionA__regionB` (for example `yoke__pole`, `conductor__air_main`) |

Each triangle belongs to exactly one surface group, so a solid's whole closed boundary is the union of the interfaces it is part of. The labels are the same in `mesh.msh` (physical groups with names) and `mesh.mesh` (MEDIT references). `report.json` lists every interface with the two regions it separates.

## Changes since the first version

- **Interface surface groups (labels 3001 and up).** The first version of the reference wrote only the six box faces as surface groups, which the specification requires; every other triangle was optional. The reference now also writes every solid-solid and solid-air interface, so each solid's boundary is in both mesh files. The acceptance checks are unchanged, and the reference still scores 1.0 on all 13 cases.

## Running it

You need Docker. From the repository root:

```bash
docker build -t airmesh-task environment

# Reference solution through the acceptance suite (writes reward.json)
docker run --rm --cpus 4 --memory 8g --network none \
  -v "$PWD/solution:/solution:ro" -v "$PWD/tests:/tests-src:ro" airmesh-task \
  bash -c "cp -r /tests-src /tests && bash /solution/solve.sh && bash /tests/test.sh; cat /logs/verifier/reward.json"

# The agent's self-check on the worked example, with the reference installed
docker run --rm -v "$PWD/solution:/solution:ro" airmesh-task \
  bash -c "bash /solution/solve.sh && python3 /app/selfcheck.py"
```

## Reference approach

- **Exact bounds and preflight.** The reference reads the STEP file with Gmsh's OpenCASCADE kernel. It finds exact bounds by refining the extremes of every curve and curved face. It rejects overlapping pairs by Boolean intersection before any meshing.
- **Partition.** It fragments the box with all the solids at once, which gives shared interfaces. It checks that every solid is unchanged and that the air and solids add up to the box volume.
- **Labels.** Air pieces are grouped into the outer air and sealed pockets by their shared faces.
- **Surface sizing.** Sizes come from the chord-height bound √(6·deviation / curvature), capped by each solid's thickness. Any face whose triangles exceed 80 % of the deviation is refined again.
- **Volume mesh.** Volume sizes grade away from the surfaces. Surfaces that break the volume mesher are re-meshed with another algorithm.
- **Final checks.** Orientation, conformity, quality, budget and volume are verified before the files are written.

The details are in `task.toml` and `solution/`.
