"""Blender scene and rig for the SDF cat.

    blender --background --python render_cat.py -- --obj cat.obj --pose angry
    blender --background --python render_cat.py -- --obj cat.obj --save-blend cat.blend

The second form writes a .blend holding the rigged cat, the studio lighting and
all six behaviours as NLA clips laid end to end, so opening it and pressing
play walks through the lot.

The armature is generated from cat.JOINTS, the same table the sculpt is built
from, so bones line up with the geometry by construction rather than by hand
placement. The mesh is bound with automatic weights; poses are then just bone
rotations, listed in POSES.
"""

import math
import os
import sys

import bpy
from mathutils import Vector

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import studio                                              # noqa: E402
import cat as catmod                                       # noqa: E402
from cat import (BIB_SHELLS, EYE_L, EYE_R, EYE_RADIUS,     # noqa: E402
                 EYE_SHELLS, JOINTS, MUZZLE_SHELLS, NOSE_SHELLS, SOCK_SHELLS)

TARGET = (0.0, -0.15, 0.72)
FOCUS = (-0.110, -0.780, 1.000)         # the far eye
RIG_SIZE = 0.62                         # the cat is smaller than the rabbit

GREY = (0.098, 0.101, 0.110, 1.0)
WHITE = (0.660, 0.650, 0.638, 1.0)

# The pelvis bone. Joints listing 'root' as their parent hang off this, since
# 'root' is only an anchor point and has no bone of its own.
ROOT_BONE = 'spine1'


# ---------------------------------------------------------------------------
# mesh and shading
# ---------------------------------------------------------------------------

def import_cat(path):
    bpy.ops.wm.obj_import(filepath=path, forward_axis='Y', up_axis='Z',
                          validate_meshes=True)
    obj = bpy.context.selected_objects[0]
    obj.name = 'Cat'
    for poly in obj.data.polygons:
        poly.use_smooth = True
    return obj


def combine_masks(nt, masks):
    """Union of several masks: the largest wins at every point."""
    out = masks[0]
    for mask in masks[1:]:
        node = nt.nodes.new('ShaderNodeMath')
        node.operation = 'MAXIMUM'
        nt.links.new(out, node.inputs[0])
        nt.links.new(mask, node.inputs[1])
        out = node.outputs['Value']
    return out


def shade_cat(obj):
    fur = studio.add_fur_bump(studio.principled(
        'CatFur', base_color=GREY, roughness=0.76, specular_ior_level=0.26,
        sheen_weight=0.42, sheen_tint=(1.0, 0.95, 0.90, 1.0),
        sheen_roughness=0.32, subsurface_weight=0.12,
        subsurface_radius=(0.12, 0.06, 0.04)), scale=300.0, strength=0.13)

    nt = fur.node_tree
    coord = studio.object_coord(nt)
    bsdf = nt.nodes['Principled BSDF']

    # The tuxedo. Every white patch is an analytic blob evaluated here rather
    # than tagged onto faces, so the grey/white line is soft and per-pixel -
    # and a wobble keeps it from looking stencilled on.
    white = combine_masks(nt, [
        studio.shell_mask(nt, coord, BIB_SHELLS, 0.80, 1.10, wobble=0.20,
                          wobble_scale=11.0),
        studio.shell_mask(nt, coord, MUZZLE_SHELLS, 0.78, 1.12, wobble=0.16,
                          wobble_scale=16.0),
        studio.shell_mask(nt, coord, SOCK_SHELLS, 0.82, 1.06, wobble=0.14,
                          wobble_scale=18.0),
    ])
    nt.links.new(studio.mix_color(nt, white, GREY, WHITE),
                 bsdf.inputs['Base Color'])

    nose = studio.add_bsdf(nt, 'nose', base_color=(0.330, 0.150, 0.170, 1.0),
                           roughness=0.18, specular_ior_level=0.72,
                           coat_weight=0.6, coat_roughness=0.12,
                           subsurface_weight=0.30,
                           subsurface_radius=(0.18, 0.06, 0.05))
    mix = nt.nodes.new('ShaderNodeMixShader')
    nt.links.new(studio.shell_mask(nt, coord, NOSE_SHELLS, 1.02, 1.16),
                 mix.inputs['Fac'])
    nt.links.new(bsdf.outputs['BSDF'], mix.inputs[1])
    nt.links.new(nose.outputs['BSDF'], mix.inputs[2])
    nt.links.new(mix.outputs['Shader'],
                 nt.nodes['Material Output'].inputs['Surface'])

    inner_ear = studio.principled(
        'CatInnerEar', base_color=(0.500, 0.235, 0.230, 1.0), roughness=0.55,
        specular_ior_level=0.40, subsurface_weight=0.70,
        subsurface_radius=(0.55, 0.16, 0.11), subsurface_scale=0.16)

    by_name = {'Fur': fur, 'InnerEar': inner_ear}
    for slot in obj.material_slots:
        key = slot.material.name.split('.')[0] if slot.material else 'Fur'
        slot.material = by_name.get(key, fur)


def add_eyeballs():
    """Eyes as their own objects: they can be parented to the head bone and
    aimed, which a mask painted on the skull could never do."""
    mat = studio.principled('CatEye', base_color=(0.72, 0.66, 0.30, 1.0),
                            roughness=0.06, specular_ior_level=0.9,
                            coat_weight=1.0, coat_roughness=0.03)
    nt = mat.node_tree
    coord = studio.object_coord(nt)
    bsdf = nt.nodes['Principled BSDF']

    # Iris and pupil are shells stretched far along Y, the eye's viewing axis,
    # which makes them cylinders around it rather than caps on the front. A
    # cap only reads as an iris head-on; from any other angle the eye turns
    # into a pale ball of sclera, which is what a cat's eye never looks like.
    r = EYE_RADIUS
    iris = studio.shell_mask(nt, coord, [((0.0, 0.0, 0.0), (0.97 * r, 6 * r,
                                                            0.97 * r))],
                             0.92, 1.02)
    pupil = studio.shell_mask(nt, coord, [((0.0, 0.0, 0.0), (0.21 * r, 6 * r,
                                                             0.74 * r))],
                              0.88, 1.02)
    green = studio.mix_color(nt, iris, (0.045, 0.043, 0.048, 1.0),
                             (0.40, 0.54, 0.17, 1.0))
    mixed = nt.nodes.new('ShaderNodeMix')
    mixed.data_type = 'RGBA'
    a, b = [i for i in mixed.inputs if i.name in ('A', 'B') and i.type == 'RGBA']
    b.default_value = (0.006, 0.006, 0.008, 1.0)
    nt.links.new(green, a)
    nt.links.new(pupil, next(i for i in mixed.inputs
                             if i.name == 'Factor' and i.type == 'VALUE'))
    nt.links.new(next(o for o in mixed.outputs if o.type == 'RGBA'),
                 bsdf.inputs['Base Color'])

    eyes = []
    for name, center in (('EyeL', EYE_L), ('EyeR', EYE_R)):
        bpy.ops.mesh.primitive_uv_sphere_add(radius=EYE_RADIUS, segments=48,
                                             ring_count=32, location=center)
        eye = bpy.context.active_object
        eye.name = name
        bpy.ops.object.shade_smooth()
        eye.data.materials.append(mat)
        eyes.append(eye)
    return eyes


# Offsets from the head joint: (root, mid-point droop, tip), mirrored across X.
WHISKERS = [
    ((0.092, -0.215, -0.010), (0.215, -0.290, 0.010), (0.345, -0.330, -0.005)),
    ((0.094, -0.225, -0.032), (0.225, -0.285, -0.050), (0.355, -0.315, -0.085)),
    ((0.090, -0.230, -0.055), (0.212, -0.280, -0.100), (0.330, -0.305, -0.155)),
    ((0.082, -0.115, 0.135), (0.155, -0.135, 0.198), (0.228, -0.145, 0.245)),
]


def add_whiskers():
    mat = studio.principled('CatWhisker', base_color=(0.88, 0.86, 0.83, 1.0),
                            roughness=0.28, specular_ior_level=0.6,
                            transmission_weight=0.35)
    objs = []
    for i, offsets in enumerate(WHISKERS):
        root, mid, tip = (catmod.near('head', *o) for o in offsets)
        for sx in (1.0, -1.0):
            curve = bpy.data.curves.new(f'cwhisker{i}{sx:+.0f}', 'CURVE')
            curve.dimensions = '3D'
            curve.bevel_depth = 0.0022
            curve.bevel_resolution = 2
            spline = curve.splines.new('NURBS')
            spline.points.add(2)
            for j, (x, y, z) in enumerate((root, mid, tip)):
                spline.points[j].co = (sx * x, y, z, 1.0)
            spline.use_endpoint_u = True
            spline.order_u = 3
            curve.materials.append(mat)
            obj = bpy.data.objects.new(f'CWhisker{i}{sx:+.0f}', curve)
            bpy.context.collection.objects.link(obj)
            objs.append(obj)
    return objs


PROPS = {}


def lathe(name, profile, segments=48, origin=(0.0, 0.0, 0.0)):
    """Revolve a (radius, height) profile about Z into a mesh."""
    verts, faces = [], []
    for i in range(segments):
        a = 2.0 * math.pi * i / segments
        ca, sa = math.cos(a), math.sin(a)
        for r, z in profile:
            verts.append((origin[0] + r * ca, origin[1] + r * sa, origin[2] + z))
    rings = len(profile)
    for i in range(segments):
        j = (i + 1) % segments
        for k in range(rings - 1):
            faces.append((i * rings + k, i * rings + k + 1,
                          j * rings + k + 1, j * rings + k))
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata(verts, [], faces)
    mesh.update()
    obj = bpy.data.objects.new(name, mesh)
    bpy.context.collection.objects.link(obj)
    for poly in obj.data.polygons:
        poly.use_smooth = True
    return obj


def add_props():
    """A bowl for the eating and drinking poses. Only one is ever visible."""
    bowl_profile = [(0.000, 0.012), (0.075, 0.008), (0.098, 0.030),
                    (0.112, 0.070), (0.118, 0.086), (0.108, 0.084),
                    (0.088, 0.036), (0.070, 0.020), (0.000, 0.024)]
    ceramic = studio.principled('Bowl', base_color=(0.055, 0.115, 0.145, 1.0),
                                roughness=0.14, specular_ior_level=0.7,
                                coat_weight=0.8, coat_roughness=0.06)

    for name, at_y, fill in (('food', 0.0, None), ('water', 0.0, True)):
        bowl = lathe(f'Bowl_{name}', bowl_profile, origin=(0.0, at_y, 0.0))
        bowl.data.materials.append(ceramic)
        parts = [bowl]

        if fill:
            water = lathe(f'Water_{name}', [(0.0, 0.058), (0.092, 0.058)],
                          origin=(0.0, at_y, 0.0))
            water.data.materials.append(studio.principled(
                'Water', base_color=(0.75, 0.86, 0.90, 1.0), roughness=0.02,
                transmission_weight=1.0, ior=1.333))
            parts.append(water)
        else:
            kibble = studio.principled('Kibble', base_color=(0.115, 0.070, 0.040, 1.0),
                                       roughness=0.62, specular_ior_level=0.3)
            for i in range(26):
                a = 2.399 * i                    # golden-angle scatter
                r = 0.072 * math.sqrt(i / 26.0)
                bpy.ops.mesh.primitive_ico_sphere_add(
                    subdivisions=2, radius=0.0135,
                    location=(r * math.cos(a), at_y + r * math.sin(a),
                              0.052 + 0.004 * ((i * 7) % 5)))
                bit = bpy.context.active_object
                bit.name = f'Kibble{i}'
                bit.scale = (1.0, 1.0, 0.72)
                bpy.ops.object.shade_smooth()
                bit.data.materials.append(kibble)
                parts.append(bit)

        # Group each set under an empty so a pose can show or hide it at once.
        group = bpy.data.objects.new(f'Prop_{name}', None)
        bpy.context.collection.objects.link(group)
        for part in parts:
            part.parent = group
        PROPS[name] = group


# ---------------------------------------------------------------------------
# rig
# ---------------------------------------------------------------------------

def build_armature():
    """One bone per joint, running from its parent's position to its own."""
    arm = bpy.data.armatures.new('CatRig')
    rig = bpy.data.objects.new('CatRig', arm)
    bpy.context.collection.objects.link(rig)
    bpy.context.view_layer.objects.active = rig
    bpy.ops.object.mode_set(mode='EDIT')

    for name, (pos, parent) in JOINTS.items():
        if parent is None:
            continue                     # 'root' is an anchor, not a bone
        bone = arm.edit_bones.new(name)
        bone.head = JOINTS[parent][0]
        bone.tail = pos

    for name, (_, parent) in JOINTS.items():
        if parent is None or name not in arm.edit_bones:
            continue
        if parent in arm.edit_bones:
            # The parent bone's tail is exactly this bone's head.
            arm.edit_bones[name].parent = arm.edit_bones[parent]
            arm.edit_bones[name].use_connect = True
        elif name != ROOT_BONE:
            arm.edit_bones[name].parent = arm.edit_bones[ROOT_BONE]

    bpy.ops.object.mode_set(mode='OBJECT')
    return rig


def lock_region_to_bone(mesh, bone, centers, radius):
    """Drive every vertex near `centers` solely by `bone`.

    Automatic weighting blends the eye sockets across the head, neck and
    muzzle bones, but the eyeballs are rigidly parented to the head alone. The
    socket then deforms out from under the eyeball and it pops through the
    skull. A skull does not flex anyway, so pinning the socket to one bone is
    both the fix and the anatomically honest thing to do.
    """
    group = mesh.vertex_groups.get(bone) or mesh.vertex_groups.new(name=bone)
    others = [g for g in mesh.vertex_groups if g.name != bone]
    centers = [Vector(c) for c in centers]
    inside = [v.index for v in mesh.data.vertices
              if any((v.co - c).length <= radius for c in centers)]
    group.add(inside, 1.0, 'REPLACE')
    for other in others:
        other.remove(inside)
    return len(inside)


def bind(mesh, rig, extras):
    """Automatic weights for the body; rigid bone parenting for the parts that
    should not deform, like eyeballs and whiskers."""
    bpy.ops.object.select_all(action='DESELECT')
    mesh.select_set(True)
    rig.select_set(True)
    bpy.context.view_layer.objects.active = rig
    bpy.ops.object.parent_set(type='ARMATURE_AUTO')
    pinned = lock_region_to_bone(mesh, 'head', (EYE_L, EYE_R),
                                 EYE_RADIUS + 0.055)
    print(f'  pinned {pinned:,} socket verts to the head bone')

    for obj in extras:
        # Bone parenting is measured from the bone's *tail*, so rather than
        # working out that offset by hand, remember where the object was and
        # put it back afterwards.
        placed = obj.matrix_world.copy()
        obj.parent = rig
        obj.parent_type = 'BONE'
        obj.parent_bone = 'head'
        bpy.context.view_layer.update()
        obj.matrix_world = placed


def apply_pose(rig, pose):
    for bone in rig.pose.bones:
        bone.rotation_mode = 'XYZ'
        bone.rotation_euler = (0.0, 0.0, 0.0)
        bone.location = (0.0, 0.0, 0.0)
    for name, angles in pose.get('bones', {}).items():
        if name not in rig.pose.bones:
            raise KeyError(f'pose references unknown bone {name!r}')
        rig.pose.bones[name].rotation_euler = [math.radians(a) for a in angles]
    rig.location = pose.get('offset', (0.0, 0.0, 0.0))
    rig.rotation_euler = [math.radians(a) for a in pose.get('rotate', (0, 0, 0))]

    bpy.context.view_layer.update()

    hidden = set(pose.get('hide', ()))
    for name in ('EyeL', 'EyeR'):
        obj = bpy.data.objects.get(name)
        if obj:
            obj.hide_render = name in hidden

    # Read where the muzzle came to rest and slide the bowl under it, so the
    # prop follows the pose instead of the pose having to hit the prop.
    wanted = pose.get('prop')
    muzzle = rig.matrix_world @ rig.pose.bones['muzzle'].tail
    for name, group in PROPS.items():
        for part in group.children:
            part.hide_render = name != wanted
        if name == wanted:
            group.location = (muzzle.x, muzzle.y + 0.045, 0.0)
    bpy.context.view_layer.update()


# Poses are plain bone rotations in degrees, XYZ euler, in each bone's local
# space. `offset` moves the whole rig, `hide` drops objects that would give a
# pose away - the eyeballs, when the cat has its eyes shut.
# Poses are plain bone rotations in degrees, XYZ euler, in each bone's local
# space. `offset` moves the whole rig, `hide` drops objects that would give a
# pose away - the eyeballs, when the cat has its eyes shut.
#
# Axis conventions, measured off the rig rather than assumed:
#   spine2 / chest / neck / head : +X pitches that end downward
#   shoulder                     : +X swings the foreleg back
#   hip                          : +X swings the hind leg forward
#   tail                         : +X lifts, +Z sweeps it sideways
# Rotations compound down a chain, so a 60 degree head drop is spread across
# several bones rather than asked of one. spine1 is the root bone and turning
# it moves the entire cat, so poses leave it alone.
POSES = {
    'neutral': {},

    # Mid-stride. A cat walks diagonally: the left foreleg reaches at the same
    # time as the right hind, so the pairs are set against each other.
    'walk': {
        'bones': {
            'shoulder.L': (-24, 0, 0), 'elbow.L': (16, 0, 0), 'wrist.L': (-8, 0, 0),
            'shoulder.R': (22, 0, 0), 'elbow.R': (-12, 0, 0), 'wrist.R': (14, 0, 0),
            'hip.L': (-20, 0, 0), 'knee.L': (18, 0, 0), 'hock.L': (-12, 0, 0),
            'hip.R': (24, 0, 0), 'knee.R': (-16, 0, 0), 'hock.R': (10, 0, 0),
            'neck': (-4, 0, 0), 'head': (2, 0, 8),
            'tail1': (14, 0, 0), 'tail2': (6, 0, 6), 'tail3': (-6, 0, 8),
            'tail4': (-10, 0, 6), 'tail5': (-6, 0, 0),
        },
    },

    # Curled on the floor. The spine bends sideways rather than downward, which
    # is what makes a sleeping cat read as a comma instead of a dropped one.
    'sleep': {
        'bones': {
            'shoulder.L': (12, 0, 0), 'elbow.L': (26, 0, 0), 'wrist.L': (-10, 0, 0),
            'shoulder.R': (20, 0, 0), 'elbow.R': (34, 0, 0), 'wrist.R': (-6, 0, 0),
            'hip.L': (20, 0, 0), 'knee.L': (-32, 0, 0), 'hock.L': (18, 0, 0),
            'hip.R': (28, 0, 0), 'knee.R': (-38, 0, 0), 'hock.R': (22, 0, 0),
            'spine2': (0, 0, -8), 'chest': (0, 0, -12),
            'neck': (14, 0, -10), 'head': (8, 0, -6),
            'ear1.L': (16, 0, 0), 'ear1.R': (16, 0, 0),
            'tail1': (-10, 0, 24), 'tail2': (0, 0, 26), 'tail3': (0, 0, 24),
            'tail4': (0, 0, 20), 'tail5': (0, 0, 14),
        },
        # Rolled onto its side. A sleeping cat is a comma lying down; folding
        # a standing pose down onto its feet just buries the head in the floor.
        # R_y(90) maps local (0,0,z) to (z,0,0), hence the -X in the offset.
        'rotate': (0.0, 90.0, 0.0),
        'offset': (-0.760, 0.0, 0.255),
        'hide': ('EyeL', 'EyeR'),        # eyes shut: only the sockets show
    },

    # Head down to the bowl. A cat cannot reach the floor by craning alone -
    # the neck is shorter than the drop - so the forelegs fold and the whole
    # front end comes down with it.
    'eat': {
        'bones': {
            'chest': (10, 0, 0), 'neck': (20, 0, 0), 'head': (12, 0, 0),
            'muzzle': (4, 0, 0),
            'shoulder.L': (26, 0, 0), 'elbow.L': (34, 0, 0), 'wrist.L': (22, 0, 0),
            'shoulder.R': (26, 0, 0), 'elbow.R': (34, 0, 0), 'wrist.R': (22, 0, 0),
            'hip.L': (6, 0, 0), 'hip.R': (6, 0, 0),
            'tail1': (-12, 0, 0), 'tail2': (-6, 0, 0), 'tail3': (8, 0, 0),
            'tail4': (14, 0, 0), 'tail5': (10, 0, 0),
        },
        'offset': (0.0, 0.0, -0.215),
        'prop': 'food',
    },

    # Lower still, and the muzzle reaches further out over the water.
    'drink': {
        'bones': {
            'chest': (12, 0, 0), 'neck': (24, 0, 0), 'head': (14, 0, 0),
            'muzzle': (5, 0, 0),
            'shoulder.L': (30, 0, 0), 'elbow.L': (38, 0, 0), 'wrist.L': (26, 0, 0),
            'shoulder.R': (30, 0, 0), 'elbow.R': (38, 0, 0), 'wrist.R': (26, 0, 0),
            'hip.L': (8, 0, 0), 'hip.R': (8, 0, 0),
            'tail1': (-16, 0, 0), 'tail2': (-8, 0, 0), 'tail3': (10, 0, 0),
            'tail4': (18, 0, 0), 'tail5': (14, 0, 0),
        },
        'offset': (0.0, 0.0, -0.250),
        'prop': 'water',
    },

    # The Halloween arch. spine2 lifts to raise the back and chest drops to put
    # the shoulders down again, which humps the spine between them instead of
    # just tipping the whole cat backwards.
    'scared': {
        'bones': {
            'spine2': (-24, 0, 0), 'chest': (30, 0, 0),
            'neck': (16, 0, 0), 'head': (-12, 0, 0),
            'ear1.L': (-34, 0, 22), 'ear1.R': (-34, 0, -22),
            'shoulder.L': (8, 0, 0), 'elbow.L': (-10, 0, 0),
            'shoulder.R': (8, 0, 0), 'elbow.R': (-10, 0, 0),
            'hip.L': (-12, 0, 0), 'knee.L': (10, 0, 0),
            'hip.R': (-12, 0, 0), 'knee.R': (10, 0, 0),
            'tail1': (44, 0, 0), 'tail2': (16, 0, 0), 'tail3': (4, 0, 0),
            'tail4': (-6, 0, 0), 'tail5': (-8, 0, 0),
        },
    },

    # Crouched low over the forepaws, head thrust forward and level, ears flat,
    # tail dropped and lashing to one side.
    'angry': {
        'bones': {
            'spine2': (6, 0, 0), 'chest': (12, 0, 0),
            'neck': (10, 0, 0), 'head': (-34, 0, 0), 'muzzle': (-10, 0, 0),
            'ear1.L': (-42, 0, 26), 'ear1.R': (-42, 0, -26),
            'shoulder.L': (20, 0, 0), 'elbow.L': (26, 0, 0), 'wrist.L': (14, 0, 0),
            'shoulder.R': (20, 0, 0), 'elbow.R': (26, 0, 0), 'wrist.R': (14, 0, 0),
            'hip.L': (-24, 0, 0), 'knee.L': (34, 0, 0), 'hock.L': (-24, 0, 0),
            'hip.R': (-24, 0, 0), 'knee.R': (34, 0, 0), 'hock.R': (-24, 0, 0),
            'tail1': (-34, 0, 0), 'tail2': (-12, 0, -18), 'tail3': (0, 0, -28),
            'tail4': (0, 0, -26), 'tail5': (0, 0, -16),
        },
        'offset': (0.0, 0.0, -0.120),
    },
}


def mirror_pose(pose):
    """Swap every .L bone with its .R twin - the other half of a gait cycle."""
    bones = {}
    for name, rot in pose.get('bones', {}).items():
        if name.endswith('.L'):
            name = name[:-2] + '.R'
        elif name.endswith('.R'):
            name = name[:-2] + '.L'
        bones[name] = rot
    return dict(pose, bones=bones)


def vary(pose, bones=None, **kw):
    """A copy of `pose` with some bones overridden."""
    out = dict(pose, **kw)
    if bones:
        out['bones'] = dict(pose.get('bones', {}), **bones)
    return out


def animations():
    """(frame, pose) keys per clip. Frames are relative to the clip start."""
    walk = POSES['walk']
    # Mid-swing: the reaching legs fold up and the body lifts a little.
    passing = vary(walk, bones={
        'shoulder.L': (-4, 0, 0), 'elbow.L': (28, 0, 0), 'wrist.L': (-16, 0, 0),
        'shoulder.R': (2, 0, 0), 'elbow.R': (2, 0, 0), 'wrist.R': (2, 0, 0),
        'hip.L': (2, 0, 0), 'knee.L': (2, 0, 0), 'hock.L': (-2, 0, 0),
        'hip.R': (6, 0, 0), 'knee.R': (-26, 0, 0), 'hock.R': (18, 0, 0),
    }, offset=(0.0, 0.0, 0.022))

    sleep = POSES['sleep']
    # Breathing: the ribcage turns over by a couple of degrees and back.
    breathe = vary(sleep, bones={'spine2': (0, 0, -11), 'chest': (0, 0, -15)})

    eat, drink = POSES['eat'], POSES['drink']
    eat_up = vary(eat, bones={'neck': (10, 0, 0), 'head': (4, 0, 0)},
                  offset=(0.0, 0.0, -0.170))
    lap_down = vary(drink, bones={'neck': (28, 0, 0), 'muzzle': (9, 0, 0)})

    scared = POSES['scared']
    angry = POSES['angry']

    def lash(pose, z):
        return vary(pose, bones={'tail2': (-12, 0, z), 'tail3': (0, 0, z * 1.4),
                                 'tail4': (0, 0, z * 1.3), 'tail5': (0, 0, z * 0.8)})

    return {
        # A 24-frame loop: contact, passing, the mirrored contact, and back.
        'walk': [(1, walk), (7, passing), (13, mirror_pose(walk)),
                 (19, mirror_pose(passing)), (25, walk)],
        'sleep': [(1, sleep), (45, breathe), (90, sleep)],
        'eat': [(1, eat_up), (12, eat), (26, eat), (38, eat_up),
                (50, eat), (64, eat), (76, eat_up)],
        'drink': [(1, drink), (10, lap_down), (19, drink), (28, lap_down),
                  (37, drink), (46, lap_down), (55, drink)],
        'scared': [(1, scared), (20, vary(scared, bones={'tail2': (14, 0, 10)})),
                   (40, scared)],
        'angry': [(1, lash(angry, -26)), (22, lash(angry, 18)),
                  (44, lash(angry, -26))],
    }


def key_visibility(obj, frame, hidden):
    obj.hide_render = obj.hide_viewport = hidden
    for path in ('hide_render', 'hide_viewport'):
        obj.keyframe_insert(path, frame=frame)
        curve = obj.animation_data.action.fcurves.find(path)
        if curve:
            for point in curve.keyframe_points:
                point.interpolation = 'CONSTANT'


def build_animations(rig, gap=12):
    """Turn every clip into an Action, laid out end to end on the NLA so the
    timeline plays through all six behaviours in order."""
    rig.animation_data_create()
    clips = animations()
    layout, start = {}, 1

    for name, keys in clips.items():
        action = bpy.data.actions.new(f'cat_{name}')
        rig.animation_data.action = action
        for frame, pose in keys:
            apply_pose(rig, pose)
            for bone in rig.pose.bones:
                bone.keyframe_insert('rotation_euler', frame=frame)
            rig.keyframe_insert('location', frame=frame)
            rig.keyframe_insert('rotation_euler', frame=frame)

        length = max(f for f, _ in keys)
        track = rig.animation_data.nla_tracks.new()
        track.name = name
        strip = track.strips.new(name, start, action)
        # Without this a finished strip would hold its last frame forever and
        # sit on top of every clip that follows it.
        strip.extrapolation = 'NOTHING'
        layout[name] = (start, start + length - 1)
        start += length + gap

    rig.animation_data.action = None

    # Props and eyes are separate objects, so their visibility is keyed on
    # their own actions across the same timeline.
    end = start
    for name, group in PROPS.items():
        for part in group.children:
            key_visibility(part, 1, True)
            for clip, (first, last) in layout.items():
                wanted = POSES[clip].get('prop') == name
                key_visibility(part, first, not wanted)
                key_visibility(part, last + 1, True)
    for eye_name in ('EyeL', 'EyeR'):
        eye = bpy.data.objects[eye_name]
        key_visibility(eye, 1, False)
        for clip, (first, last) in layout.items():
            key_visibility(eye, first, eye_name in POSES[clip].get('hide', ()))
            key_visibility(eye, last + 1, False)

    # The bowls follow the muzzle, so their placement is keyed too.
    for clip, (first, _) in layout.items():
        prop = POSES[clip].get('prop')
        if prop:
            apply_pose(rig, POSES[clip])
            PROPS[prop].keyframe_insert('location', frame=first)

    for name, (first, last) in layout.items():
        print(f'    {name:<7} frames {first:>4}-{last:<4}')
    return layout, end


def main():
    opts = studio.cli_options(sys.argv)
    prefix = opts.get('--out', 'cat')
    res_x, res_y = int(opts.get('--res-x', 900)), int(opts.get('--res-y', 760))
    wanted = opts.get('--poses', opts.get('--pose', 'neutral'))
    names = list(POSES) if wanted == 'all' else wanted.split(',')
    for name in names:
        if name not in POSES:
            raise KeyError(f'unknown pose {name!r}; have {sorted(POSES)}')

    studio.clear_scene()
    mesh = import_cat(opts.get('--obj', 'cat.obj'))
    print(f'  imported: dims={tuple(round(d, 3) for d in mesh.dimensions)} '
          f'verts={len(mesh.data.vertices):,}')
    shade_cat(mesh)
    extras = add_eyeballs() + add_whiskers()
    add_props()

    rig = build_armature()
    print(f'  rig: {len(rig.data.bones)} bones')
    bind(mesh, rig, extras)

    studio.add_cyclorama(size=RIG_SIZE)
    studio.studio_lights(TARGET, size=RIG_SIZE)
    studio.add_world()
    target = ([float(v) for v in opts['--target'].split(',')]
              if '--target' in opts else TARGET)
    studio.orbit_camera(target, FOCUS, azimuth=float(opts.get('--azimuth', -38.0)),
                        elevation=float(opts.get('--elevation', 8.0)),
                        distance=float(opts.get('--distance', 4.3)),
                        lens=70.0, fstop=3.2)
    scene = studio.configure_render(int(opts.get('--samples', 200)), res_x, res_y)

    if '--save-blend' in opts:
        print('  building animation clips:')
        _, end = build_animations(rig)
        scene.frame_start, scene.frame_end = 1, end
        scene.frame_set(1)
        path = os.path.abspath(opts['--save-blend'])
        bpy.ops.wm.save_as_mainfile(filepath=path)
        print(f'  saved {path}')
        if '--poses' not in opts and '--pose' not in opts:
            return

    # One scene build, many poses: binding the mesh is the slow part and it
    # only has to happen once.
    for name in names:
        apply_pose(rig, POSES[name])
        scene.render.filepath = (prefix if len(names) == 1
                                 else f'{prefix}_{name}.png')
        print(f'  rendering {name!r} -> {scene.render.filepath}')
        bpy.ops.render.render(write_still=True)
    print('  done')


if __name__ == '__main__':
    main()
