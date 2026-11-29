"""Fixture definitions. Units are millimetres.

Each case lists its solids in STEP order. A region's probe is a point well inside it and
outside every other solid.
Air components other than the main one are enclosed cavities: points that lie inside the
cavity primitive and outside every solid. 'interferences' lists the region pairs that
overlap with positive volume; a case with any is a rejection case.
"""
import math

SQ2 = math.sqrt(2.0)


def box(center, size, rotate_z_deg=0.0):
    return {"type": "box", "center": list(center), "size": list(size), "rotate_z_deg": rotate_z_deg}


def cyl(base, axis, radius, height):
    return {"type": "cylinder", "base": list(base), "axis": list(axis), "radius": radius, "height": height}


def sph(center, radius):
    return {"type": "sphere", "center": list(center), "radius": radius}


def tor(center, axis, major, minor):
    return {"type": "torus", "center": list(center), "axis": list(axis), "major_radius": major, "minor_radius": minor}



S20, C20 = math.sin(math.radians(20)), math.cos(math.radians(20))


def solid(name, base, probe, minus=(), removes=None):
    holes = []
    for index, hole in enumerate(minus):
        hole = dict(hole)
        if removes is not None and removes[index] is not None:
            hole["removes"] = removes[index]
        holes.append(hole)
    return {"name": name, "base": base, "minus": holes, "probe": list(probe)}


CASES = {}

# Public worked example: an offset yoke block, a pole block resting on part of its top face
# and a separate round conductor.
CASES["example"] = dict(
    clearance=25.0,
    solids=[
        solid("yoke", box((12.0, -4.0, 3.0), (24.0, 16.0, 6.0)), (12.0, -4.0, 3.0)),
        solid("pole", box((6.0, -4.0, 9.0), (8.0, 8.0, 6.0)), (6.0, -4.0, 9.0)),
        solid("conductor", cyl((22.0, -4.0, 8.0), (0, 0, 1), 2.5, 10.0), (22.0, -4.0, 13.0)),
    ],
    cavities=[],
    interferences=[],
)

# 1. One rotated, offset block with an inclined-free through bore.
CASES["c01_offset_block"] = dict(
    clearance=25.0,
    solids=[
        solid("block",
              box((120.0, -40.0, 15.0), (30.0, 18.0, 10.0), rotate_z_deg=30.0),
              (120.0 + 10.0 * math.cos(math.radians(30)), -40.0 + 10.0 * math.sin(math.radians(30)), 15.0),
              minus=[cyl((120.0, -40.0, 9.0), (0, 0, 1), 4.0, 12.0)],
              removes=[math.pi * 16.0 * 10.0]),
        solid("sensor_ring", tor((120.0, -40.0, 25.0), (1, 0, 1), 5.0, 0.08), (120.0, -35.0, 25.0)),
    ],
    cavities=[],
    interferences=[],
)

# 2. Two blocks in partial face contact and a separate sphere.
CASES["c02_face_contact"] = dict(
    clearance=30.0,
    solids=[
        solid("base", box((0.0, 0.0, 5.0), (20.0, 20.0, 10.0)), (0.0, 0.0, 5.0)),
        solid("riser", box((7.0, 7.0, 14.0), (10.0, 10.0, 8.0)), (7.0, 7.0, 14.0)),
        solid("ball", sph((-18.0, 0.0, 6.0), 4.0), (-18.0, 0.0, 6.0)),
        solid("ball_ring", tor((-18.0, 0.0, 16.0), (0, 1, 1), 5.5, 0.1), (-12.5, 0.0, 16.0)),
    ],
    cavities=[],
    interferences=[],
)

# 3. Rejection: a rod passes 1 mm into a block; a sphere touches the rod at one point.
CASES["c03_reject_rod"] = dict(
    clearance=25.0,
    solids=[
        solid("block", box((0.0, 0.0, 5.0), (20.0, 20.0, 10.0)), (0.0, 0.0, 5.0)),
        solid("rod", cyl((0.0, 0.0, 9.0), (0, 0, 1), 3.0, 15.0), (0.0, 0.0, 18.0)),
        solid("bead", sph((0.0, 0.0, 28.0), 4.0), (0.0, 0.0, 28.0)),
    ],
    cavities=[],
    interferences=[["block", "rod"]],
)

# 4. Edge and vertex contact only: must be meshed, not rejected.
CASES["c04_edge_vertex_contact"] = dict(
    clearance=20.0,
    solids=[
        solid("cube_a", box((5.0, 5.0, 5.0), (10.0, 10.0, 10.0)), (5.0, 5.0, 5.0)),
        solid("cube_b", box((15.0, 15.0, 5.0), (10.0, 10.0, 10.0)), (15.0, 15.0, 5.0)),
        solid("cube_c", box((15.0, -5.0, 15.0), (10.0, 10.0, 10.0)), (15.0, -5.0, 15.0)),
        solid("dome", sph((0.0, 26.0, 5.0), 5.0), (0.0, 26.0, 5.0)),
        solid("dome_ring", tor((0.0, 26.0, 16.0), (1, 0, 1), 6.5, 0.06), (0.0, 32.5, 16.0)),
    ],
    cavities=[],
    interferences=[],
)

# 6. Core with two thin coil rings; the inner ring leaves a 0.3 mm air gap.
CASES["c06_thin_coils"] = dict(
    clearance=25.0,
    solids=[
        solid("core", cyl((0.0, 0.0, 0.0), (0, 0, 1), 10.0, 30.0), (0.0, 0.0, 15.0)),
        solid("coil_inner", tor((0.0, 0.0, 12.0), (0, 0, 1), 10.6, 0.3), (10.6, 0.0, 12.0)),
        solid("coil_outer", tor((0.0, 0.0, 18.0), (0, 0, 1), 13.0, 0.4), (0.0, 13.0, 18.0)),
    ],
    cavities=[],
    interferences=[],
)

# 7. Thin-walled open tube (0.2 mm wall) around a rod.
CASES["c07_thin_tube"] = dict(
    clearance=25.0,
    solids=[
        solid("tube", cyl((0.0, 0.0, 0.0), (0, 0, 1), 15.0, 25.0), (14.9, 0.0, 12.5),
              minus=[cyl((0.0, 0.0, -1.0), (0, 0, 1), 14.8, 27.0)], removes=[math.pi * 14.8 ** 2 * 25.0]),
        solid("rod", cyl((0.0, 0.0, 2.0), (0, 0, 1), 5.0, 21.0), (0.0, 0.0, 12.0)),
    ],
    cavities=[],
    interferences=[],
)

# 8. Spheres resting on a plate and on each other (point contacts).
CASES["c08_point_contacts"] = dict(
    clearance=20.0,
    solids=[
        solid("plate", box((0.0, 0.0, -2.0), (40.0, 40.0, 4.0)), (0.0, 0.0, -2.0)),
        solid("ball_1", sph((-8.0, 0.0, 3.0), 3.0), (-8.0, 0.0, 3.0)),
        solid("ball_2", sph((-2.0, 0.0, 3.0), 3.0), (-2.0, 0.0, 3.0)),
        solid("ball_3", sph((9.0, 6.0, 3.0), 3.0), (9.0, 6.0, 3.0)),
        solid("ring", tor((-5.0, -10.0, 4.0), (1, 0, 1), 3.0, 0.06), (-5.0, -7.0, 4.0)),
    ],
    cavities=[],
    interferences=[],
)

# 9. Cup closed by a lid, with a block on the cup floor: the remaining pocket is enclosed air.
CASES["c09_lidded_cup"] = dict(
    clearance=15.0,
    solids=[
        solid("cup", box((0.0, 0.0, 10.0), (30.0, 30.0, 20.0)), (0.0, 0.0, 1.0),
              minus=[box((0.0, 0.0, 12.0), (26.0, 26.0, 20.0))], removes=[26.0 * 26.0 * 18.0]),
        solid("lid", box((0.0, 0.0, 21.0), (30.0, 30.0, 2.0)), (0.0, 0.0, 21.0)),
        solid("insert", box((4.0, -3.0, 4.5), (10.0, 10.0, 5.0)), (4.0, -3.0, 4.5)),
        solid("knob", cyl((0.0, 0.0, 22.0), (0, 0, 1), 6.0, 8.0), (0.0, 0.0, 26.0)),
        solid("knob_ring", tor((0.0, 0.0, 26.0), (S20, 0, C20), 8.0, 0.06), (0.0, 8.0, 26.0)),
    ],
    cavities=[dict(name="cup_pocket", inside=box((0.0, 0.0, 11.0), (26.0, 26.0, 18.0)),
                   volume=26.0 * 26.0 * 18.0 - 10.0 * 10.0 * 5.0, probe=(-8.0, 8.0, 12.0))],
    interferences=[],
)

# 10. Shaft with a very thin floating ring (0.05 mm minor radius).
CASES["c10_fine_ring"] = dict(
    clearance=50.0,
    solids=[
        solid("shaft", cyl((0.0, 0.0, 0.0), (0, 0, 1), 6.0, 40.0), (0.0, 0.0, 20.0)),
        solid("ring", tor((0.0, 0.0, 25.0), (0, 0, 1), 8.0, 0.05), (8.0, 0.0, 25.0)),
    ],
    cavities=[],
    interferences=[],
)

# 11. Rejection with two overlapping pairs; the bars also rest on the pad along a line.
CASES["c11_reject_cross"] = dict(
    clearance=25.0,
    solids=[
        solid("bar_x", cyl((-15.0, 0.0, 0.0), (1, 0, 0), 3.0, 30.0), (-10.0, 0.0, 0.0)),
        solid("bar_y", cyl((0.0, -15.0, 0.0), (0, 1, 0), 3.0, 30.0), (0.0, -10.0, 0.0)),
        solid("pad", box((0.0, 0.0, -5.0), (12.0, 12.0, 4.0)), (0.0, 0.0, -5.0)),
        solid("stud", cyl((10.0, 0.0, -3.0), (0, 0, 1), 1.5, 8.0), (10.0, 0.0, 4.5)),
    ],
    cavities=[],
    interferences=[["bar_x", "bar_y"], ["bar_x", "stud"]],
)

# 12. Flat board with a chip in face contact; small clearance.
CASES["c12_flat_board"] = dict(
    clearance=10.0,
    solids=[
        solid("board", box((50.0, 30.0, 0.5), (100.0, 60.0, 1.0)), (50.0, 30.0, 0.5)),
        solid("chip", box((30.0, 20.0, 1.5), (10.0, 10.0, 1.0)), (30.0, 20.0, 1.5)),
        solid("pin", cyl((70.0, 40.0, 1.0), (0, 0, 1), 0.5, 3.0), (70.0, 40.0, 2.5)),
        solid("can", cyl((15.0, 45.0, 1.0), (0, 0, 1), 4.0, 6.0), (15.0, 45.0, 4.0)),
        solid("can_ring", tor((15.0, 45.0, 4.0), (S20, 0, C20), 5.5, 0.05), (15.0, 50.5, 4.0)),
    ],
    cavities=[],
    interferences=[],
)

# 13. Housing with three sealed internal pockets of different sizes; the largest holds a
# floating part. Pocket labels must follow decreasing pocket volume.
CASES["c13_multi_pocket"] = dict(
    clearance=20.0,
    solids=[
        solid("housing", box((0.0, 0.0, 10.0), (44.0, 30.0, 20.0)), (0.0, 12.0, 10.0),
              minus=[sph((-10.0, 0.0, 10.0), 6.5),
                     box((9.0, 0.0, 10.0), (8.0, 8.0, 8.0)),
                     cyl((17.0, 8.0, 7.0), (0, 0, 1), 1.5, 6.0)]),
        solid("float", sph((-11.0, 0.0, 10.0), 3.0), (-11.0, 0.0, 10.0)),
        solid("lid_ring", tor((0.0, 0.0, 24.0), (0, 1, 1), 4.0, 0.1), (4.0, 0.0, 24.0)),
    ],
    cavities=[
        dict(name="pocket_round", inside=sph((-10.0, 0.0, 10.0), 6.5),
             volume=4.0 / 3.0 * math.pi * (6.5 ** 3 - 3.0 ** 3), probe=(-15.0, 0.0, 10.0)),
        dict(name="pocket_square", inside=box((9.0, 0.0, 10.0), (8.0, 8.0, 8.0)),
             volume=512.0, probe=(9.0, 0.0, 10.0)),
        dict(name="pocket_slot", inside=cyl((17.0, 8.0, 7.0), (0, 0, 1), 1.5, 6.0),
             volume=math.pi * 1.5 ** 2 * 6.0, probe=(17.0, 8.0, 10.0)),
    ],
    interferences=[],
)

# 15. Two nested thin spherical shells (0.3 mm walls). The gap between them and the space inside
# the inner shell are separate sealed pockets; the inner one holds a ball.
# Cavities are listed from the outside in: an inner pocket lies inside the outer pocket's sphere.
CASES["c15_nested_shells"] = dict(
    clearance=20.0,
    solids=[
        solid("outer_shell", sph((0.0, 0.0, 0.0), 12.0), (0.0, 0.0, 11.85), minus=[sph((0.0, 0.0, 0.0), 11.7)]),
        solid("inner_shell", sph((0.0, 0.0, 0.0), 8.0), (0.0, 0.0, 7.85), minus=[sph((0.0, 0.0, 0.0), 7.7)]),
        solid("kernel", sph((0.5, 0.0, 0.0), 3.0), (0.5, 0.0, 0.0)),
    ],
    cavities=[
        dict(name="shell_gap", inside=sph((0.0, 0.0, 0.0), 11.7),
             volume=4.0 / 3.0 * math.pi * (11.7 ** 3 - 8.0 ** 3), probe=(0.0, 0.0, 10.0)),
        dict(name="inner_pocket", inside=sph((0.0, 0.0, 0.0), 7.7),
             volume=4.0 / 3.0 * math.pi * (7.7 ** 3 - 3.0 ** 3),
             probe=(-4.0, 0.0, 0.0)),
    ],
    interferences=[],
)
