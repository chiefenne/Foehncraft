"""The hero picture of the loaded container (hydrogen_container_3d.toml): a
steel container cut open along its near wall, the cargo, the relief plate on
its four coil springs, and the burning gas and the pressure wave of the run.
Runs in Blender (4.5 LTS), without a window:

    blender -b --factory-startup --python tools/render/container_hero/scene.py -- \
        --frames FRAMES --coil COIL --jobs JOBS.json

FRAMES is the folder of fields.py, COIL the output of `structure.coilcurve`
(its spring_shapes.json). JOBS.json is a list of pictures, each
{"out": "x.png", "time": s, "camera": [[x, y, z], [x, y, z], lens_mm],
 "wall": 0..1, "size": [w, h], "samples": n}; the scene is built once and
the pictures are rendered one after the other.

The container, the cargo, the plate, the springs and their frames are drawn
from the sizes of the case; they are props. The flame and the pressure wave
are the fields of the run and nothing else: a volume whose light is the
density and the temperature of the gas (volume.py), coloured by its
temperature, and a pale shell where the pressure jumps.

Axes of the picture: X along the container (x of the case), Y across (-z),
Z up (y of the case).
"""

import json
import math
import os
import random
import sys
import time

import bmesh
import bpy
import numpy as np
from mathutils import Vector

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import volume  # noqa: E402

HALF = 1.2
STACKS = volume.STACKS
VENT = volume.VENT
PLATE = volume.PLATE
SPRINGS = [(3.0 + a, b) for a in (-0.42, 0.42) for b in (-0.42, 0.42)]
FREE, INSTALLED = 0.42, 0.20
WIRE = 0.008
FRAME = PLATE[4] + FREE - INSTALLED + 2.0 * WIRE   # the underside of the beams
GROUND = -0.17

PAINT = (0.045, 0.16, 0.26)          # the paint of the container
PAINT_DOOR = (0.05, 0.17, 0.27)
SECTION = (0.62, 0.11, 0.05)         # the faces of the cut


# ---------------------------------------------------------------- materials

def material(name):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    for n in list(nt.nodes):
        nt.nodes.remove(n)
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    return m, nt, out


def principled(name, colour, metallic=0.0, roughness=0.5, coat=0.0, bump=None):
    """A plain material; `bump` = (scale, strength, stretch) adds a noise to
    the roughness and the surface."""
    m, nt, out = material(name)
    b = nt.nodes.new("ShaderNodeBsdfPrincipled")
    b.inputs["Base Color"].default_value = (*colour, 1.0)
    b.inputs["Metallic"].default_value = metallic
    b.inputs["Roughness"].default_value = roughness
    if coat:
        b.inputs["Coat Weight"].default_value = coat
    nt.links.new(b.outputs["BSDF"], out.inputs["Surface"])
    if bump:
        scale, strength, stretch = bump
        tc = nt.nodes.new("ShaderNodeTexCoord")
        mp = nt.nodes.new("ShaderNodeMapping")
        mp.inputs["Scale"].default_value = stretch
        noise = nt.nodes.new("ShaderNodeTexNoise")
        noise.inputs["Scale"].default_value = scale
        noise.inputs["Detail"].default_value = 6.0
        nt.links.new(tc.outputs["Object"], mp.inputs["Vector"])
        nt.links.new(mp.outputs["Vector"], noise.inputs["Vector"])
        bp = nt.nodes.new("ShaderNodeBump")
        bp.inputs["Strength"].default_value = strength
        bp.inputs["Distance"].default_value = 0.004
        nt.links.new(noise.outputs["Fac"], bp.inputs["Height"])
        nt.links.new(bp.outputs["Normal"], b.inputs["Normal"])
        ramp = nt.nodes.new("ShaderNodeMapRange")
        ramp.inputs["To Min"].default_value = max(roughness - 0.12, 0.02)
        ramp.inputs["To Max"].default_value = min(roughness + 0.15, 1.0)
        nt.links.new(noise.outputs["Fac"], ramp.inputs["Value"])
        nt.links.new(ramp.outputs["Result"], b.inputs["Roughness"])
    return m


def painted_steel(name, colour, wall=None):
    """Painted sheet steel with streaks of dirt and rust that run down; with
    `wall` the material can be faded out (the wall that is cut away)."""
    m, nt, out = material(name)
    b = nt.nodes.new("ShaderNodeBsdfPrincipled")
    b.inputs["Metallic"].default_value = 0.0
    b.inputs["Coat Weight"].default_value = 0.15
    tc = nt.nodes.new("ShaderNodeTexCoord")
    # streaks: a noise stretched along Z
    mp = nt.nodes.new("ShaderNodeMapping")
    mp.inputs["Scale"].default_value = (9.0, 9.0, 0.35)
    streak = nt.nodes.new("ShaderNodeTexNoise")
    streak.inputs["Scale"].default_value = 2.2
    streak.inputs["Detail"].default_value = 8.0
    streak.inputs["Roughness"].default_value = 0.62
    nt.links.new(tc.outputs["Object"], mp.inputs["Vector"])
    nt.links.new(mp.outputs["Vector"], streak.inputs["Vector"])
    patch = nt.nodes.new("ShaderNodeTexNoise")
    patch.inputs["Scale"].default_value = 1.3
    patch.inputs["Detail"].default_value = 5.0
    nt.links.new(tc.outputs["Object"], patch.inputs["Vector"])
    dirt = nt.nodes.new("ShaderNodeMapRange")
    dirt.inputs["From Min"].default_value = 0.52
    dirt.inputs["From Max"].default_value = 0.78
    nt.links.new(streak.outputs["Fac"], dirt.inputs["Value"])
    rust = nt.nodes.new("ShaderNodeMapRange")
    rust.inputs["From Min"].default_value = 0.66
    rust.inputs["From Max"].default_value = 0.74
    nt.links.new(patch.outputs["Fac"], rust.inputs["Value"])
    mix1 = nt.nodes.new("ShaderNodeMixRGB")
    mix1.inputs["Color1"].default_value = (*colour, 1.0)
    mix1.inputs["Color2"].default_value = (colour[0] * 0.45, colour[1] * 0.5, colour[2] * 0.5, 1.0)
    nt.links.new(dirt.outputs["Result"], mix1.inputs["Fac"])
    both = nt.nodes.new("ShaderNodeMath")
    both.operation = "MULTIPLY"
    nt.links.new(rust.outputs["Result"], both.inputs[0])
    nt.links.new(dirt.outputs["Result"], both.inputs[1])
    mix2 = nt.nodes.new("ShaderNodeMixRGB")
    mix2.inputs["Color2"].default_value = (0.21, 0.075, 0.03, 1.0)
    nt.links.new(mix1.outputs["Color"], mix2.inputs["Color1"])
    nt.links.new(both.outputs["Value"], mix2.inputs["Fac"])
    nt.links.new(mix2.outputs["Color"], b.inputs["Base Color"])
    rough = nt.nodes.new("ShaderNodeMapRange")
    rough.inputs["To Min"].default_value = 0.34
    rough.inputs["To Max"].default_value = 0.62
    nt.links.new(streak.outputs["Fac"], rough.inputs["Value"])
    nt.links.new(rough.outputs["Result"], b.inputs["Roughness"])
    fine = nt.nodes.new("ShaderNodeTexNoise")
    fine.inputs["Scale"].default_value = 60.0
    nt.links.new(tc.outputs["Object"], fine.inputs["Vector"])
    bp = nt.nodes.new("ShaderNodeBump")
    bp.inputs["Strength"].default_value = 0.08
    bp.inputs["Distance"].default_value = 0.002
    nt.links.new(fine.outputs["Fac"], bp.inputs["Height"])
    nt.links.new(bp.outputs["Normal"], b.inputs["Normal"])
    if wall is None:
        nt.links.new(b.outputs["BSDF"], out.inputs["Surface"])
    else:
        clear = nt.nodes.new("ShaderNodeBsdfTransparent")
        mix = nt.nodes.new("ShaderNodeMixShader")
        mix.name = "fade"
        mix.inputs["Fac"].default_value = wall
        nt.links.new(clear.outputs["BSDF"], mix.inputs[1])
        nt.links.new(b.outputs["BSDF"], mix.inputs[2])
        nt.links.new(mix.outputs["Shader"], out.inputs["Surface"])
    return m


def brushed_steel(name, colour=(0.56, 0.57, 0.58), roughness=0.32, stretch=(1.0, 60.0, 60.0)):
    m, nt, out = material(name)
    b = nt.nodes.new("ShaderNodeBsdfPrincipled")
    b.inputs["Base Color"].default_value = (*colour, 1.0)
    b.inputs["Metallic"].default_value = 1.0
    tc = nt.nodes.new("ShaderNodeTexCoord")
    mp = nt.nodes.new("ShaderNodeMapping")
    mp.inputs["Scale"].default_value = stretch
    noise = nt.nodes.new("ShaderNodeTexNoise")
    noise.inputs["Scale"].default_value = 8.0
    noise.inputs["Detail"].default_value = 8.0
    nt.links.new(tc.outputs["Object"], mp.inputs["Vector"])
    nt.links.new(mp.outputs["Vector"], noise.inputs["Vector"])
    r = nt.nodes.new("ShaderNodeMapRange")
    r.inputs["To Min"].default_value = roughness - 0.1
    r.inputs["To Max"].default_value = roughness + 0.14
    nt.links.new(noise.outputs["Fac"], r.inputs["Value"])
    nt.links.new(r.outputs["Result"], b.inputs["Roughness"])
    bp = nt.nodes.new("ShaderNodeBump")
    bp.inputs["Strength"].default_value = 0.05
    bp.inputs["Distance"].default_value = 0.001
    nt.links.new(noise.outputs["Fac"], bp.inputs["Height"])
    nt.links.new(bp.outputs["Normal"], b.inputs["Normal"])
    nt.links.new(b.outputs["BSDF"], out.inputs["Surface"])
    return m


def wood(name, light=(0.52, 0.35, 0.19), dark=(0.30, 0.18, 0.09), board=0.12, axis="X"):
    """Boards along an axis: a grain of stretched noise and a dark joint
    every `board` m across."""
    m, nt, out = material(name)
    b = nt.nodes.new("ShaderNodeBsdfPrincipled")
    b.inputs["Roughness"].default_value = 0.62
    tc = nt.nodes.new("ShaderNodeTexCoord")
    mp = nt.nodes.new("ShaderNodeMapping")
    along = {"X": (0.6, 14.0, 14.0), "Y": (14.0, 0.6, 14.0), "Z": (14.0, 14.0, 0.6)}[axis]
    mp.inputs["Scale"].default_value = along
    grain = nt.nodes.new("ShaderNodeTexNoise")
    grain.inputs["Scale"].default_value = 3.0
    grain.inputs["Detail"].default_value = 9.0
    grain.inputs["Distortion"].default_value = 1.2
    nt.links.new(tc.outputs["Object"], mp.inputs["Vector"])
    nt.links.new(mp.outputs["Vector"], grain.inputs["Vector"])
    ramp = nt.nodes.new("ShaderNodeMixRGB")
    ramp.inputs["Color1"].default_value = (*dark, 1.0)
    ramp.inputs["Color2"].default_value = (*light, 1.0)
    nt.links.new(grain.outputs["Fac"], ramp.inputs["Fac"])
    # the joints between the boards
    sep = nt.nodes.new("ShaderNodeSeparateXYZ")
    nt.links.new(tc.outputs["Object"], sep.inputs["Vector"])
    across = {"X": "Y", "Y": "X", "Z": "X"}[axis]
    saw = nt.nodes.new("ShaderNodeMath")
    saw.operation = "PINGPONG"
    saw.inputs[1].default_value = board / 2.0
    nt.links.new(sep.outputs[across], saw.inputs[0])
    joint = nt.nodes.new("ShaderNodeMapRange")
    joint.inputs["From Min"].default_value = 0.0
    joint.inputs["From Max"].default_value = 0.004
    nt.links.new(saw.outputs["Value"], joint.inputs["Value"])
    shade = nt.nodes.new("ShaderNodeMixRGB")
    shade.blend_type = "MULTIPLY"
    shade.inputs["Fac"].default_value = 1.0
    nt.links.new(ramp.outputs["Color"], shade.inputs["Color1"])
    grey = nt.nodes.new("ShaderNodeMapRange")
    grey.inputs["To Min"].default_value = 0.25
    grey.inputs["To Max"].default_value = 1.0
    nt.links.new(joint.outputs["Result"], grey.inputs["Value"])
    nt.links.new(grey.outputs["Result"], shade.inputs["Color2"])
    nt.links.new(shade.outputs["Color"], b.inputs["Base Color"])
    bp = nt.nodes.new("ShaderNodeBump")
    bp.inputs["Strength"].default_value = 0.25
    bp.inputs["Distance"].default_value = 0.002
    nt.links.new(grain.outputs["Fac"], bp.inputs["Height"])
    nt.links.new(bp.outputs["Normal"], b.inputs["Normal"])
    nt.links.new(b.outputs["BSDF"], out.inputs["Surface"])
    return m


def cardboard(name, colour):
    return principled(name, colour, roughness=0.82, bump=(35.0, 0.12, (1.0, 1.0, 6.0)))


def concrete(name):
    m, nt, out = material(name)
    b = nt.nodes.new("ShaderNodeBsdfPrincipled")
    tc = nt.nodes.new("ShaderNodeTexCoord")
    big = nt.nodes.new("ShaderNodeTexNoise")
    big.inputs["Scale"].default_value = 0.35
    big.inputs["Detail"].default_value = 10.0
    big.inputs["Roughness"].default_value = 0.65
    nt.links.new(tc.outputs["Object"], big.inputs["Vector"])
    col = nt.nodes.new("ShaderNodeMixRGB")
    col.inputs["Color1"].default_value = (0.030, 0.032, 0.036, 1.0)
    col.inputs["Color2"].default_value = (0.075, 0.078, 0.084, 1.0)
    nt.links.new(big.outputs["Fac"], col.inputs["Fac"])
    nt.links.new(col.outputs["Color"], b.inputs["Base Color"])
    r = nt.nodes.new("ShaderNodeMapRange")
    r.inputs["To Min"].default_value = 0.28
    r.inputs["To Max"].default_value = 0.6
    nt.links.new(big.outputs["Fac"], r.inputs["Value"])
    nt.links.new(r.outputs["Result"], b.inputs["Roughness"])
    small = nt.nodes.new("ShaderNodeTexNoise")
    small.inputs["Scale"].default_value = 28.0
    small.inputs["Detail"].default_value = 6.0
    nt.links.new(tc.outputs["Object"], small.inputs["Vector"])
    bp = nt.nodes.new("ShaderNodeBump")
    bp.inputs["Strength"].default_value = 0.18
    bp.inputs["Distance"].default_value = 0.003
    nt.links.new(small.outputs["Fac"], bp.inputs["Height"])
    nt.links.new(bp.outputs["Normal"], b.inputs["Normal"])
    nt.links.new(b.outputs["BSDF"], out.inputs["Surface"])
    return m


def gas(name):
    """The volume: it sends the light of the colour grid `light` (volume.py)
    and holds nothing back."""
    m, nt, out = material(name)
    a = nt.nodes.new("ShaderNodeAttribute")
    a.attribute_name = "light"
    fire = nt.nodes.new("ShaderNodeEmission")
    fire.inputs["Strength"].default_value = 1.0
    nt.links.new(a.outputs["Color"], fire.inputs["Color"])
    nt.links.new(fire.outputs["Emission"], out.inputs["Volume"])
    return m


# ----------------------------------------------------------------- geometry

COLLECTION = None


def add(name, mesh, mat=None, smooth=False):
    ob = bpy.data.objects.new(name, mesh)
    COLLECTION.objects.link(ob)
    if mat is not None:
        ob.data.materials.append(mat)
    if smooth:
        for p in ob.data.polygons:
            p.use_smooth = True
    return ob


def box(name, lo, hi, mat, bevel=0.0):
    """A box from corner `lo` to corner `hi`, with its origin at its centre."""
    lo, hi = Vector(lo), Vector(hi)
    size, centre = hi - lo, 0.5 * (lo + hi)
    bm = bmesh.new()
    bmesh.ops.create_cube(bm, size=1.0)
    for v in bm.verts:
        v.co = Vector((v.co.x * size.x, v.co.y * size.y, v.co.z * size.z))
    if bevel > 0.0:
        bmesh.ops.bevel(bm, geom=bm.edges[:], offset=bevel, segments=2, affect="EDGES", profile=0.7)
    me = bpy.data.meshes.new(name)
    bm.to_mesh(me)
    bm.free()
    ob = add(name, me, mat)
    ob.location = centre
    return ob


def cylinder(name, a, b, radius, mat, sides=24):
    a, b = Vector(a), Vector(b)
    bm = bmesh.new()
    bmesh.ops.create_cone(bm, cap_ends=True, segments=sides, radius1=radius, radius2=radius, depth=(b - a).length)
    me = bpy.data.meshes.new(name)
    bm.to_mesh(me)
    bm.free()
    ob = add(name, me, mat, smooth=False)
    ob.location = 0.5 * (a + b)
    ob.rotation_mode = "QUATERNION"
    ob.rotation_quaternion = (b - a).to_track_quat("Z", "Y")
    for p in ob.data.polygons:
        p.use_smooth = len(p.vertices) == 4
    return ob


def corrugated(name, origin, u, v, n, length, height, mat, pitch=0.278, depth=0.036, thickness=0.002):
    """A sheet with trapezoidal corrugations: the profile runs along `u`,
    the sheet is `height` along `v`, the corrugations stand out along `n`."""
    origin, u, v, n = Vector(origin), Vector(u), Vector(v), Vector(n)
    profile = []
    flat, slope = 0.26 * pitch, 0.24 * pitch
    s = 0.0
    while s < length:
        for ds, w in ((0.0, 0.0), (flat, 0.0), (flat + slope, depth), (2 * flat + slope, depth)):
            if s + ds <= length:
                profile.append((s + ds, w))
        s += pitch
    profile.append((length, 0.0))
    bm = bmesh.new()
    rows = []
    for s, w in profile:
        p = origin + s * u + w * n
        rows.append((bm.verts.new(p), bm.verts.new(p + height * v)))
    for (a0, a1), (b0, b1) in zip(rows[:-1], rows[1:]):
        bm.faces.new((a0, b0, b1, a1))
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces[:])
    me = bpy.data.meshes.new(name)
    bm.to_mesh(me)
    bm.free()
    ob = add(name, me, mat)
    mod = ob.modifiers.new("sheet", "SOLIDIFY")
    mod.thickness = thickness
    mod.offset = 0.0
    return ob


def casting(name, lo, hi, mat):
    """A corner casting: a block with long holes in its faces."""
    ob = box(name, lo, hi, mat, bevel=0.008)
    lo, hi = Vector(lo), Vector(hi)
    c = 0.5 * (lo + hi)
    for axis in range(3):
        a, b = c.copy(), c.copy()
        a[axis], b[axis] = lo[axis] - 0.02, hi[axis] + 0.02
        cut = cylinder(name + "_hole", a, b, 0.034, None, sides=20)
        cut.scale = (1.0, 1.7, 1.0) if axis != 2 else (1.7, 1.0, 1.0)
        cut.hide_render = True
        cut.hide_viewport = True
        cut.display_type = "WIRE"
        mod = ob.modifiers.new("hole", "BOOLEAN")
        mod.operation = "DIFFERENCE"
        mod.object = cut
    return ob


def container(mats, wall):
    """The container with its inner faces on the walls of the case: 6 m x
    2.4 m x 2.4 m inside, the roof 0.1 m thick with the vent. The near wall
    (Y = -1.2) is cut away; `wall` > 0 draws it, faded."""
    steel, door, frame, section, floor_wood, liner = (mats[k] for k in ("paint", "door", "frame", "section", "floor", "liner"))
    out = {}
    # the floor: boards on cross members between the bottom rails
    box("floor", (0.0, -HALF, -0.028), (6.0, HALF, 0.0), floor_wood)
    for i in range(21):
        x = 0.06 + i * 0.294
        box("cross_member", (x - 0.025, -HALF, -0.15), (x + 0.025, HALF, -0.028), frame)
    for s in (-1, 1):
        y0, y1 = sorted((s * HALF, s * (HALF + 0.045)))
        box("bottom_rail", (-0.14, y0, -0.16), (6.14, y1, 0.0), frame, bevel=0.004)
    # the far wall, the front wall, the doors
    corrugated("wall_far", (0.0, HALF, 0.0), (1, 0, 0), (0, 0, 1), (0, 1, 0), 6.0, 2.4, steel)
    corrugated("wall_front", (0.0, HALF - 0.14, 0.0), (0, -1, 0), (0, 0, 1), (-1, 0, 0), 2.4 - 0.28, 2.4, steel)
    box("wall_front_side", (-0.002, HALF - 0.14, 0.0), (0.0, HALF, 2.4), steel)
    box("wall_front_side", (-0.002, -HALF, 0.0), (0.0, -HALF + 0.14, 2.4), steel)
    for s in (-1, 1):
        y0, y1 = sorted((s * 0.004, s * (HALF - 0.03)))
        leaf = box("door", (6.0, y0, 0.02), (6.045, y1, 2.38), door, bevel=0.004)
        for k in range(5):
            z = 0.25 + k * 0.47
            box("door_rib", (6.045, y0 + 0.03, z), (6.062, y1 - 0.03, z + 0.24), door, bevel=0.006)
        for frac in (0.3, 0.72):
            y = s * (0.004 + frac * (HALF - 0.034))
            cylinder("lock_rod", (6.085, y, -0.1), (6.085, y, 2.5), 0.017, frame, sides=16)
            for z in (0.12, 0.9, 1.6, 2.3):
                box("rod_guide", (6.06, y - 0.045, z - 0.03), (6.10, y + 0.045, z + 0.03), frame, bevel=0.004)
            box("rod_handle", (6.095, y - 0.02, 1.0), (6.11, y + s * 0.42, 1.05), frame, bevel=0.004)
        for z in (0.2, 0.75, 1.3, 1.85, 2.3):
            box("hinge", (6.02, s * (HALF - 0.035) - 0.03, z - 0.05), (6.075, s * (HALF - 0.035) + 0.03, z + 0.05), frame, bevel=0.006)
        del leaf
    # the frame: corner posts, top rails, headers, sills and the castings
    for x0, x1 in ((-0.14, 0.0), (6.0, 6.14)):
        for s in (-1, 1):
            y0, y1 = sorted((s * (HALF - 0.11), s * (HALF + 0.045)))
            if x0 > 3.0:
                y0, y1 = sorted((s * (HALF - 0.03), s * (HALF + 0.045)))
            box("corner_post", (x0, y0, 0.0), (x1, y1, 2.5), frame, bevel=0.006)
            for z0, z1 in ((-0.16, -0.042), (2.5, 2.618)):
                ya, yb = sorted((s * (HALF + 0.05), s * (HALF + 0.05 - 0.162)))
                xa, xb = (x0 - 0.004, x0 + 0.178) if x0 < 3.0 else (x1 - 0.178, x1 + 0.004)
                casting("casting", (xa, ya, z0), (xb, yb, z1), frame)
        box("header", (x0, -HALF, 2.4), (x1, HALF, 2.5), frame, bevel=0.004)
        box("sill", (x0, -HALF, -0.16), (x1, HALF, 0.0), frame, bevel=0.004)
    box("top_rail_far", (0.0, HALF, 2.44), (6.0, HALF + 0.045, 2.5), frame, bevel=0.004)
    # the roof: 0.1 m thick as in the case, open at the vent; its cut face
    # along the near wall shows the section colour
    x0, x1, half = VENT
    flat0, flat1, low = 1.9, 4.1, 2.484      # a flat panel round the vent, corrugated sheet beside it
    for name, lo, hi in (("roof", (0.0, -HALF, 2.4), (flat0, HALF, low)), ("roof", (flat1, -HALF, 2.4), (6.0, HALF, low)),
                         ("roof", (flat0, -HALF, 2.4), (x0, HALF, 2.5)), ("roof", (x1, -HALF, 2.4), (flat1, HALF, 2.5)),
                         ("roof", (x0, half, 2.4), (x1, HALF, 2.5)), ("roof", (x0, -HALF, 2.4), (x1, -half, 2.5))):
        ob = box(name, lo, hi, steel)
        ob.data.materials.append(liner)
        ob.data.materials.append(section)
        for p in ob.data.polygons:
            nz, ny = p.normal.z, p.normal.y
            p.material_index = 1 if nz < -0.5 else (2 if ny < -0.5 and lo[1] <= -HALF + 1e-6 else 0)
    for xa, xb in ((0.0, flat0), (flat1, 6.0)):
        corrugated("roof_sheet", (xa, -HALF, low), (1, 0, 0), (0, 1, 0), (0, 0, 1), xb - xa, 2.0 * HALF, steel,
                   pitch=0.19, depth=2.5 - low)
    # the seat of the plate: a strip of rubber round the vent
    rubber = mats["rubber"]
    a, b = 2.4, 3.6
    for lo, hi in (((a, -0.56, 2.5), (a + 0.035, 0.56, 2.52)), ((b - 0.035, -0.56, 2.5), (b, 0.56, 2.52)),
                   ((a, -0.56, 2.5), (b, -0.56 + 0.035, 2.52)), ((a, 0.56 - 0.035, 2.5), (b, 0.56, 2.52))):
        box("seat", lo, hi, rubber, bevel=0.004)
    # the cut faces of the floor and the end walls along the near wall
    box("cut_floor", (0.0, -HALF - 0.0455, -0.16), (6.0, -HALF - 0.045, 0.0), section)
    # the near wall, drawn only while it fades
    near = corrugated("wall_near", (0.0, -HALF, 0.0), (1, 0, 0), (0, 0, 1), (0, -1, 0), 6.0, 2.4, mats["paint_near"])
    rail = box("top_rail_near", (0.0, -HALF - 0.045, 2.44), (6.0, -HALF, 2.5), mats["paint_near"], bevel=0.004)
    out["near"] = (near, rail)
    return out


def cargo(mats, seed=7):
    """The four stacks of the case: crates of boards where the stack leaves
    an aisle, cartons where it fills the width. Their outer faces are the
    walls the flow sees."""
    rnd = random.Random(seed)
    for n, (x0, x1, h, gap) in enumerate(STACKS):
        spans = [(-HALF, HALF)] if gap == 0.0 else [(-HALF, -gap), (gap, HALF)]
        for y0, y1 in spans:
            if gap > 0.0:
                # a crate: boards, with battens round every face; no two
                # battens share a face, so none shades the other
                b, w = 0.018, 0.09
                top = h - b

                def batten(lo, hi):
                    box("batten", lo, hi, mats["batten"], bevel=0.003)

                box("crate", (x0 + b, y0 + b, 0.0), (x1 - b, y1 - b, top), mats["crate"])
                for xa, xb in ((x0, x0 + b), (x1 - b, x1)):          # the faces across the container
                    for ya, yb in ((y0, y0 + w), (y1 - w, y1)):
                        batten((xa, ya, 0.0), (xb, yb, top))
                    for za, zb in ((0.0, w), (top - w, top), (0.5 * h - 0.5 * w, 0.5 * h + 0.5 * w)):
                        batten((xa, y0 + w, za), (xb, y1 - w, zb))
                for ya, yb in ((y0, y0 + b), (y1 - b, y1)):          # the faces along the container
                    for xa, xb in ((x0 + b, x0 + w), (x1 - w, x1 - b)):
                        batten((xa, ya, 0.0), (xb, yb, top))
                    for za, zb in ((0.0, w), (top - w, top)):
                        batten((x0 + w, ya, za), (x1 - w, yb, zb))
                for xa, xb in ((x0, x0 + w), (x1 - w, x1)):          # the lid
                    batten((xa, y0, top), (xb, y1, h))
                for ya, yb in ((y0, y0 + w), (y1 - w, y1)):
                    batten((x0 + w, ya, top), (x1 - w, yb, h))
            else:
                # cartons: rows of boxes with a strip of tape and a label
                rows = max(1, round(h / 0.38))
                dz = h / rows
                for r in range(rows):
                    count = rnd.choice((4, 5, 6))
                    dy = (y1 - y0) / count
                    for c in range(count):
                        ya, za = y0 + c * dy, r * dz
                        mat = mats["carton"][rnd.randrange(len(mats["carton"]))]
                        g = 0.0015
                        box("carton", (x0 + g, ya + g, za + g), (x1 - g, ya + dy - g, za + dz - g), mat, bevel=0.004)
                        box("tape", (x0 - 0.0004, ya + 0.5 * dy - 0.025, za + g), (x1 + 0.0004, ya + 0.5 * dy + 0.025, za + dz - g + 0.0006), mats["tape"])
                        if rnd.random() < 0.7:
                            ly = ya + rnd.uniform(0.06, max(0.07, dy - 0.22))
                            lz = za + rnd.uniform(0.06, max(0.07, dz - 0.16))
                            for xl in (x0 - 0.0006, x1 + 0.0002):
                                box("label", (xl, ly, lz), (xl + 0.0004, ly + 0.14, lz + 0.09), mats["label"])
                # two straps round the stack
                for frac in (0.25, 0.75):
                    y = y0 + frac * (y1 - y0)
                    box("strap", (x0 - 0.002, y - 0.008, 0.0), (x1 + 0.002, y + 0.008, h + 0.002), mats["strap"])


def plate_and_springs(mats, shapes):
    """The plate, the frames over it and the four springs. Returns what
    moves with the lift."""
    a, b, half, z0, z1 = PLATE
    moving = []
    plate = box("plate", (a, -half, z0), (b, half, z1), mats["plate"], bevel=0.004)
    moving.append((plate, plate.location.z))
    for cx, cy in SPRINGS:
        cup = cylinder("spring_cup", (cx, cy, z1), (cx, cy, z1 + 0.012), 0.075, mats["steel_dark"], sides=32)
        moving.append((cup, cup.location.z))
        cylinder("spring_seat", (cx, cy, FRAME - 0.012), (cx, cy, FRAME), 0.175, mats["steel_dark"], sides=40)
    for y in (-0.42, 0.42):
        box("beam", (2.08, y - 0.09, FRAME), (3.92, y + 0.09, FRAME + 0.06), mats["frame_steel"], bevel=0.006)
        for x in (2.08, 3.84):
            box("post", (x, y - 0.04, 2.5), (x + 0.08, y + 0.04, FRAME), mats["frame_steel"], bevel=0.005)
            box("foot", (x - 0.05, y - 0.09, 2.5), (x + 0.13, y + 0.09, 2.512), mats["frame_steel"], bevel=0.003)
            for dx in (-0.03, 0.11):
                for dy in (-0.065, 0.065):
                    cylinder("bolt", (x + dx, y + dy, 2.512), (x + dx, y + dy, 2.524), 0.011, mats["steel_dark"], sides=6)
            # a gusset between post and beam
            gx = x + 0.08 if x < 3.0 else x - 0.12
            box("gusset", (gx, y - 0.005, FRAME - 0.12), (gx + 0.12, y + 0.005, FRAME), mats["frame_steel"])
    springs = []
    for cx, cy in SPRINGS:
        cu = bpy.data.curves.new("spring", "CURVE")
        cu.dimensions = "3D"
        cu.bevel_depth = WIRE
        cu.bevel_resolution = 5
        cu.use_fill_caps = True
        sp = cu.splines.new("POLY")
        sp.points.add(len(shapes["shapes"][0]) - 1)
        ob = bpy.data.objects.new("spring", cu)
        COLLECTION.objects.link(ob)
        ob.data.materials.append(mats["spring"])
        springs.append((ob, cx, cy))
    return moving, springs


def set_lift(moving, springs, shapes, lift):
    for ob, z in moving:
        ob.location.z = z + lift
    d = np.asarray(shapes["deflections"])
    x = min(INSTALLED + lift, d[-1])
    k = int(np.clip(np.searchsorted(d, x), 1, len(d) - 1))
    w = (x - d[k - 1]) / (d[k] - d[k - 1])
    p = (1.0 - w) * np.asarray(shapes["shapes"][k - 1]) + w * np.asarray(shapes["shapes"][k])
    for ob, cx, cy in springs:
        for point, q in zip(ob.data.splines[0].points, p):
            point.co = (cx + q[0], cy - q[1], FRAME - WIRE - q[2], 1.0)


def surroundings(mats, look):
    """The yard, the sky and the lamps."""
    bm = bmesh.new()
    bmesh.ops.create_grid(bm, x_segments=1, y_segments=1, size=60.0)
    me = bpy.data.meshes.new("ground")
    bm.to_mesh(me)
    bm.free()
    ground = add("ground", me, mats["ground"])
    ground.location = (3.0, 0.0, GROUND)
    world = bpy.data.worlds.new("sky")
    bpy.context.scene.world = world
    world.use_nodes = True
    nt = world.node_tree
    bg = nt.nodes["Background"]
    tc = nt.nodes.new("ShaderNodeTexCoord")
    sep = nt.nodes.new("ShaderNodeSeparateXYZ")
    nt.links.new(tc.outputs["Generated"], sep.inputs["Vector"])
    ramp = nt.nodes.new("ShaderNodeValToRGB")
    ramp.color_ramp.elements[0].position = 0.48
    ramp.color_ramp.elements[0].color = (0.010, 0.013, 0.019, 1.0)
    ramp.color_ramp.elements[1].position = 0.9
    ramp.color_ramp.elements[1].color = (0.030, 0.045, 0.075, 1.0)
    nt.links.new(sep.outputs["Z"], ramp.inputs["Fac"])
    nt.links.new(ramp.outputs["Color"], bg.inputs["Color"])
    bg.inputs["Strength"].default_value = look["sky"]

    def lamp(name, location, target, size, power, colour):
        data = bpy.data.lights.new(name, "AREA")
        data.shape = "RECTANGLE"
        data.size, data.size_y = size
        data.energy = power
        data.color = colour
        ob = bpy.data.objects.new(name, data)
        COLLECTION.objects.link(ob)
        ob.location = location
        ob.rotation_mode = "QUATERNION"
        ob.rotation_quaternion = (Vector(target) - Vector(location)).to_track_quat("-Z", "Y")
        return ob

    k = look["lamps"]
    lamp("key", (-1.5, -8.0, 7.0), (3.0, 0.0, 1.0), (6.0, 4.0), 2600.0 * k, (0.80, 0.88, 1.0))
    lamp("fill", (9.5, -7.0, 2.5), (3.0, 0.0, 1.2), (5.0, 3.0), 700.0 * k, (0.72, 0.82, 1.0))
    lamp("rim", (5.0, 7.5, 6.0), (3.0, 0.0, 2.0), (7.0, 2.0), 2200.0 * k, (0.62, 0.78, 1.0))


# -------------------------------------------------------------------- frames

class Frames:
    """The reduced frames of the run by time."""

    def __init__(self, folder):
        self.folder = folder
        with open(os.path.join(folder, "frames.json")) as f:
            self.list = sorted(json.load(f)["frames"], key=lambda e: e["time"])
        self.times = np.array([e["time"] for e in self.list])
        self.cache = {}

    def load(self, k):
        if k not in self.cache:
            if len(self.cache) > 3:
                self.cache.clear()
            self.cache[k] = dict(np.load(os.path.join(self.folder, self.list[k]["file"])))
        return self.cache[k]

    def at(self, t):
        """(frame, lift, blend) at a time: the nearest snapshot, or two
        snapshots mixed when the time lies well between them."""
        t = float(np.clip(t, self.times[0], self.times[-1]))
        k = int(np.clip(np.searchsorted(self.times, t), 1, len(self.times) - 1))
        t0, t1 = self.times[k - 1], self.times[k]
        w = (t - t0) / (t1 - t0)
        l0, l1 = self.list[k - 1].get("lift", 0.0), self.list[k].get("lift", 0.0)
        lift = (1.0 - w) * l0 + w * l1
        if w < 0.02:
            return self.load(k - 1), lift, None
        if w > 0.98:
            return self.load(k), lift, None
        return self.load(k - 1), lift, (self.load(k), w)


def write_vdb(rgb, path):
    try:
        import openvdb as vdb
    except ImportError:
        import pyopenvdb as vdb
    g = vdb.Vec3SGrid((0.0, 0.0, 0.0))
    g.copyFromArray(rgb, tolerance=(1e-4, 1e-4, 1e-4))
    g.transform = vdb.createLinearTransform(voxelSize=volume.H)
    g.name = "light"
    vdb.write(path, grids=[g])


LOOK = {
    **volume.LOOK,
    "sky": 0.6, "lamps": 0.3, "exposure": 0.0, "bloom": 1.0,
    "step_rate": 2.0, "light": 1.0, "mirrored": 1.0, "gas": 1.0, "interpolation": "LINEAR",
    "bounces": 6, "noise": 0.02,
}


def use_gpu(scene):
    """Render on the NVIDIA GPUs that are visible (CUDA_VISIBLE_DEVICES
    picks them), with OptiX and else CUDA; an error when there is none."""
    prefs = bpy.context.preferences.addons["cycles"].preferences
    for kind in ("OPTIX", "CUDA"):
        try:
            prefs.compute_device_type = kind
        except TypeError:           # a build of Blender without it
            continue
        prefs.refresh_devices()
        chosen = [d for d in prefs.devices if d.type == kind]
        if chosen:
            for d in prefs.devices:
                d.use = d.type == kind
            scene.cycles.device = "GPU"
            scene.cycles.denoising_use_gpu = True
            print(f"DEVICE {kind} " + ", ".join(d.name for d in chosen), flush=True)
            return
    raise RuntimeError("no NVIDIA GPU for Cycles")


def build(args):
    global COLLECTION
    scene = bpy.context.scene
    for ob in list(bpy.data.objects):
        bpy.data.objects.remove(ob, do_unlink=True)
    COLLECTION = scene.collection
    look = dict(LOOK)
    look.update(args.get("look", {}))
    kraft = [(0.50, 0.36, 0.21), (0.46, 0.33, 0.19), (0.54, 0.40, 0.25), (0.42, 0.30, 0.18)]
    mats = {
        "paint": painted_steel("paint", PAINT),
        "paint_near": painted_steel("paint_near", PAINT, wall=1.0),
        "door": painted_steel("door", PAINT_DOOR),
        "frame": painted_steel("frame", (0.035, 0.12, 0.20)),
        "liner": principled("liner", (0.40, 0.42, 0.44), metallic=0.6, roughness=0.5, bump=(40.0, 0.05, (1.0, 1.0, 1.0))),
        "section": principled("section", SECTION, roughness=0.55),
        "floor": wood("floor", board=0.2, axis="X"),
        "crate": wood("crate", light=(0.60, 0.45, 0.27), dark=(0.40, 0.27, 0.14), board=0.11, axis="Y"),
        "batten": wood("batten", light=(0.55, 0.40, 0.23), dark=(0.36, 0.24, 0.12), board=10.0, axis="Z"),
        "carton": [cardboard(f"carton{i}", c) for i, c in enumerate(kraft)],
        "tape": principled("tape", (0.62, 0.50, 0.32), roughness=0.25),
        "label": principled("label", (0.85, 0.85, 0.82), roughness=0.6),
        "strap": principled("strap", (0.02, 0.02, 0.02), roughness=0.4),
        "plate": brushed_steel("plate"),
        "frame_steel": principled("frame_steel", (0.78, 0.50, 0.04), roughness=0.42, coat=0.2, bump=(50.0, 0.05, (1.0, 1.0, 1.0))),
        "steel_dark": brushed_steel("steel_dark", (0.20, 0.20, 0.21), roughness=0.4, stretch=(8.0, 8.0, 8.0)),
        "spring": brushed_steel("spring", (0.42, 0.43, 0.45), roughness=0.26, stretch=(20.0, 20.0, 20.0)),
        "rubber": principled("rubber", (0.012, 0.012, 0.012), roughness=0.7),
        "ground": concrete("ground"),
    }
    with open(os.path.join(args["coil"], "spring_shapes.json")) as f:
        shapes = json.load(f)
    parts = container(mats, 0.0)
    cargo(mats)
    moving, springs = plate_and_springs(mats, shapes)
    surroundings(mats, look)

    vol = bpy.data.volumes.new("gas")
    gas_ob = bpy.data.objects.new("gas", vol)
    COLLECTION.objects.link(gas_ob)
    gas_ob.location = volume.ORIGIN
    gas_ob.data.materials.append(gas("gas"))
    # the camera and mirrors see the volume itself; point lights with its
    # summed light stand for it on the dull surfaces (far less noise and time)
    if look["light"] > 0.0:
        gas_ob.visible_diffuse = False
    gas_ob.visible_shadow = False
    gas_ob.visible_transmission = False
    gas_ob.visible_glossy = look["mirrored"] > 0.0
    gas_ob.hide_render = look["gas"] <= 0.0
    gas_ob.data.materials[0].cycles.volume_interpolation = look["interpolation"]

    cam = bpy.data.objects.new("camera", bpy.data.cameras.new("camera"))
    COLLECTION.objects.link(cam)
    scene.camera = cam
    cam.data.sensor_width = 36.0
    cam.data.clip_start, cam.data.clip_end = 0.1, 300.0

    scene.render.engine = "CYCLES"
    scene.cycles.device = "CPU"
    if args.get("device") == "gpu":
        use_gpu(scene)
    scene.cycles.use_denoising = True
    try:
        scene.cycles.denoiser = "OPENIMAGEDENOISE"
    except TypeError:
        pass
    scene.cycles.max_bounces = int(look["bounces"])
    scene.cycles.diffuse_bounces = min(3, int(look["bounces"]))
    scene.cycles.glossy_bounces = min(4, int(look["bounces"]))
    scene.cycles.volume_bounces = 0
    scene.cycles.transparent_max_bounces = 8
    scene.cycles.volume_step_rate = look["step_rate"]
    scene.cycles.volume_max_steps = 512
    scene.cycles.use_adaptive_sampling = True
    scene.cycles.adaptive_threshold = look["noise"]
    scene.cycles.sample_clamp_indirect = 20.0
    scene.render.threads_mode = "FIXED" if args.get("threads") else "AUTO"
    if args.get("threads"):
        scene.render.threads = int(args["threads"])
    scene.view_settings.view_transform = "AgX"
    try:
        scene.view_settings.look = "AgX - Medium High Contrast"
    except TypeError:
        pass
    scene.view_settings.exposure = look["exposure"]
    scene.render.image_settings.file_format = "PNG"
    scene.render.image_settings.color_mode = "RGB"
    scene.render.film_transparent = False
    if look["bloom"] > 0.0:
        bloom(scene, look["bloom"])
    return {"parts": parts, "moving": moving, "springs": springs, "shapes": shapes, "gas": gas_ob, "camera": cam,
            "look": look, "lights": []}


def bloom(scene, amount):
    """A glow round the brightest gas, in the compositor."""
    try:
        scene.use_nodes = True
        nt = scene.node_tree
        for n in list(nt.nodes):
            nt.nodes.remove(n)
        layers = nt.nodes.new("CompositorNodeRLayers")
        glare = nt.nodes.new("CompositorNodeGlare")
        out = nt.nodes.new("CompositorNodeComposite")
        try:
            glare.glare_type = "BLOOM"
        except TypeError:
            glare.glare_type = "FOG_GLOW"
        for key, value in (("Threshold", 2.0), ("Strength", 0.12 * amount), ("Size", 0.45), ("Smoothness", 0.5)):
            if key in glare.inputs:
                glare.inputs[key].default_value = value
        if hasattr(glare, "threshold") and "Threshold" not in glare.inputs:
            glare.threshold = 1.5
            glare.mix = -0.6
            glare.size = 8
        nt.links.new(layers.outputs["Image"], glare.inputs["Image"])
        nt.links.new(glare.outputs["Image"], out.inputs["Image"])
    except Exception as problem:  # the picture is still right without the glow
        print("no bloom:", problem)


def picture(state, frames, job, scratch):
    scene = bpy.context.scene
    look = state["look"]
    frame, lift, blend = frames.at(job["time"])
    start = time.time()
    path = os.path.join(scratch, f"gas_{os.getpid()}_{job.get('index', 0):05d}.vdb")
    write_vdb(volume.light(volume.grids(frame, lift, blend), look), path)
    old = state["gas"].data.filepath
    state["gas"].data.filepath = path
    set_lift(state["moving"], state["springs"], state["shapes"], lift)
    # the point lights that stand for the light of the gas on the walls
    for ob in state["lights"]:
        bpy.data.objects.remove(ob, do_unlink=True)
    state["lights"] = []
    if look["light"] > 0.0:
        rows = volume.lights(frame, weights=(look["glow"], look["front"]), box=0.6)
        most = max((r[3] for r in rows), default=0.0)
        for x, y, z, e, t in rows:
            if e < 0.004 * most:
                continue
            data = bpy.data.lights.new("gas_light", "POINT")
            # a volume of strength S sends 4 pi S W per m3 in the units of a lamp
            data.energy = look["light"] * 4.0 * math.pi * e
            data.shadow_soft_size = 0.2
            data.color = tuple(float(c) for c in volume.black_body(volume.colour_of(t, look)))
            ob = bpy.data.objects.new("gas_light", data)
            ob.location = (x, y, z)
            ob.visible_camera = False
            COLLECTION.objects.link(ob)
            state["lights"].append(ob)
    wall = float(job.get("wall", 0.0))
    for ob in state["parts"]["near"]:
        ob.hide_render = wall <= 0.0
        ob.data.materials[0].node_tree.nodes["fade"].inputs["Fac"].default_value = wall
    cam = state["camera"]
    position, target, lens = job["camera"]
    cam.location = position
    cam.rotation_mode = "QUATERNION"
    cam.rotation_quaternion = (Vector(target) - Vector(position)).to_track_quat("-Z", "Y")
    cam.data.lens = lens
    cam.data.shift_x, cam.data.shift_y = job.get("shift", (0.0, 0.0))
    w, h = job.get("size", (1920, 1080))
    scene.render.resolution_x, scene.render.resolution_y = w, h
    scene.render.resolution_percentage = 100
    scene.cycles.samples = int(job.get("samples", 128))
    scene.view_settings.exposure = look["exposure"] + float(job.get("exposure", 0.0))
    scene.render.filepath = job["out"]
    bpy.ops.render.render(write_still=True)
    if old and os.path.isfile(old) and old != path:
        os.remove(old)
    print(f"PICTURE {job['out']}  t = {job['time'] * 1e3:.3f} ms  lift {lift * 1e3:.1f} mm  {time.time() - start:.0f} s", flush=True)


def main():
    argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
    args = {}
    for key, value in zip(argv[::2], argv[1::2]):
        args[key.lstrip("-")] = value
    with open(args["jobs"]) as f:
        jobs = json.load(f)
    if isinstance(jobs, dict):
        args["look"] = jobs.get("look", {})
        jobs = jobs["pictures"]
    scratch = args.get("scratch") or os.path.join(os.path.dirname(os.path.abspath(args["jobs"])), "vdb")
    os.makedirs(scratch, exist_ok=True)
    state = build(args)
    frames = Frames(args["frames"])
    for n, job in enumerate(jobs):
        if os.path.isfile(job["out"]) and not args.get("again"):
            continue
        job.setdefault("index", n)
        picture(state, frames, job, scratch)
    if args.get("save"):
        bpy.ops.wm.save_as_mainfile(filepath=os.path.abspath(args["save"]))


if __name__ == "__main__":
    main()
