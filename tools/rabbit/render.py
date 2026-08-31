"""Blender scene for the SDF rabbit: studio lighting, materials, whiskers.

    blender --background --python render.py -- --obj rabbit.obj --out shot.png

Runs headless. Workbench needs a GL context and so is unavailable in that
mode - preview with low-sample Cycles instead.
"""

import math
import os
import sys

import bpy
from mathutils import Vector

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rabbit import (BELLY_ELLIPSOIDS, EYE_SHELLS,   # noqa: E402
                    NOSE_SHELLS)          # shares the sculpt's own numbers

TARGET = Vector((0.0, -0.05, 1.21))          # what the camera looks at
EYE_POINT = Vector((-0.215, -0.44, 1.30))    # what it focuses on
FUR_COLOR = (0.165, 0.112, 0.078, 1.0)
BELLY_COLOR = (0.640, 0.575, 0.485, 1.0)


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def clear_scene():
    bpy.ops.wm.read_factory_settings(use_empty=True)


def set_sockets(node, name, **kw):
    for key, value in kw.items():
        socket = key.replace('_', ' ').title().replace('Ior', 'IOR')
        if socket not in node.inputs:
            raise KeyError(f'{name}: no socket {socket!r}')
        node.inputs[socket].default_value = value


def principled(name, **kw):
    """A new material whose surface is a single Principled BSDF."""
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    set_sockets(mat.node_tree.nodes['Principled BSDF'], name, **kw)
    return mat


def add_bsdf(nt, name, **kw):
    """An extra Principled BSDF inside an existing tree, to be mixed in."""
    node = nt.nodes.new('ShaderNodeBsdfPrincipled')
    set_sockets(node, name, **kw)
    return node


def add_fur_bump(mat, scale=240.0, strength=0.15, detail=8.0):
    """Fine noise bump so the fur catches the key light instead of reading
    like polished plastic."""
    nt = mat.node_tree
    bsdf = nt.nodes['Principled BSDF']
    noise = nt.nodes.new('ShaderNodeTexNoise')
    noise.inputs['Scale'].default_value = scale
    noise.inputs['Detail'].default_value = detail
    noise.inputs['Roughness'].default_value = 0.7
    bump = nt.nodes.new('ShaderNodeBump')
    bump.inputs['Strength'].default_value = strength
    bump.inputs['Distance'].default_value = 0.004
    nt.links.new(noise.outputs['Fac'], bump.inputs['Height'])
    nt.links.new(bump.outputs['Normal'], bsdf.inputs['Normal'])
    return mat


def mix_color(nt, factor, color_a, color_b):
    """Mix two colours by a float factor. ShaderNodeMix carries same-named
    sockets for every data type, so pick them by type rather than by name."""
    node = nt.nodes.new('ShaderNodeMix')
    node.data_type = 'RGBA'
    a, b = [i for i in node.inputs if i.name in ('A', 'B') and i.type == 'RGBA']
    a.default_value, b.default_value = color_a, color_b
    fac = next(i for i in node.inputs if i.name == 'Factor' and i.type == 'VALUE')
    nt.links.new(factor, fac)
    return next(o for o in node.outputs if o.type == 'RGBA')


def object_coord(nt):
    """Object-space position. The OBJ imports unrotated with its origin at the
    world origin, so this is exactly the sculpt's own coordinate system."""
    return nt.nodes.new('ShaderNodeTexCoord').outputs['Object']


def normalized_distance(nt, coord, center, radii):
    """|p - center| / radii, which is exactly 1.0 on the shell."""
    sub = nt.nodes.new('ShaderNodeVectorMath')
    sub.operation = 'SUBTRACT'
    sub.inputs[1].default_value = center
    nt.links.new(coord, sub.inputs[0])
    div = nt.nodes.new('ShaderNodeVectorMath')
    div.operation = 'DIVIDE'
    div.inputs[1].default_value = radii
    nt.links.new(sub.outputs['Vector'], div.inputs[0])
    length = nt.nodes.new('ShaderNodeVectorMath')
    length.operation = 'LENGTH'
    nt.links.new(div.outputs['Vector'], length.inputs[0])
    return length.outputs['Value']


def shell_mask(nt, coord, shells, inner, outer, wobble=0.0):
    """1 inside the union of `shells`, 0 outside, smoothstepped between.

    Evaluating a region here rather than tagging mesh faces with it means the
    boundary is resolved per pixel, so it stays clean where a part blends
    softly into the fur instead of zig-zagging along triangle edges.
    """
    field = normalized_distance(nt, coord, *shells[0])
    for center, radii in shells[1:]:
        merge = nt.nodes.new('ShaderNodeMath')
        merge.operation = 'MINIMUM'
        nt.links.new(field, merge.inputs[0])
        nt.links.new(normalized_distance(nt, coord, center, radii), merge.inputs[1])
        field = merge.outputs['Value']

    if wobble:
        # Break up the outline so a marking does not read as a perfect ellipse.
        noise = nt.nodes.new('ShaderNodeTexNoise')
        noise.inputs['Scale'].default_value = 7.0
        noise.inputs['Detail'].default_value = 5.0
        centred = nt.nodes.new('ShaderNodeMath')
        centred.operation = 'SUBTRACT'
        centred.inputs[1].default_value = 0.5
        nt.links.new(noise.outputs['Fac'], centred.inputs[0])
        scaled = nt.nodes.new('ShaderNodeMath')
        scaled.operation = 'MULTIPLY'
        scaled.inputs[1].default_value = wobble
        nt.links.new(centred.outputs['Value'], scaled.inputs[0])
        offset = nt.nodes.new('ShaderNodeMath')
        offset.operation = 'ADD'
        nt.links.new(field, offset.inputs[0])
        nt.links.new(scaled.outputs['Value'], offset.inputs[1])
        field = offset.outputs['Value']

    ramp = nt.nodes.new('ShaderNodeMapRange')
    ramp.interpolation_type = 'SMOOTHSTEP'
    ramp.clamp = True
    ramp.inputs['From Min'].default_value = inner
    ramp.inputs['From Max'].default_value = outer
    ramp.inputs['To Min'].default_value = 1.0     # inside the shell
    ramp.inputs['To Max'].default_value = 0.0     # out in the fur
    nt.links.new(field, ramp.inputs['Value'])
    return ramp.outputs['Result']


def area_light(name, location, energy, color, size, target=TARGET, spread=None):
    data = bpy.data.lights.new(name, 'AREA')
    data.energy = energy
    data.color = color
    data.size = size
    data.shape = 'SQUARE'
    if spread is not None:
        data.spread = math.radians(spread)
    obj = bpy.data.objects.new(name, data)
    bpy.context.collection.objects.link(obj)
    obj.location = location
    direction = target - Vector(location)
    obj.rotation_euler = direction.to_track_quat('-Z', 'Y').to_euler()
    obj.visible_camera = False          # studio lights, never in shot
    return obj


# ---------------------------------------------------------------------------
# scene pieces
# ---------------------------------------------------------------------------

def import_rabbit(path):
    # The OBJ is authored Z-up already, so disable the importer's axis fixup.
    bpy.ops.wm.obj_import(filepath=path, forward_axis='Y', up_axis='Z',
                          validate_meshes=True)
    obj = bpy.context.selected_objects[0]
    obj.name = 'Rabbit'
    for poly in obj.data.polygons:
        poly.use_smooth = True
    return obj


def shade_rabbit(obj):
    fur = add_fur_bump(principled(
        'FurShade', base_color=FUR_COLOR, roughness=0.78,
        specular_ior_level=0.24, sheen_weight=0.38,
        sheen_tint=(1.0, 0.86, 0.74, 1.0), sheen_roughness=0.35,
        subsurface_weight=0.14, subsurface_radius=(0.14, 0.06, 0.035)))

    # The chest marking, the eyes and the nose are all painted on in shader
    # space instead of being their own mesh regions. Each is a plain analytic
    # shape, so its mask is exact and antialiased, and the eyes in particular
    # stop showing the speckled rim that a per-face tag leaves behind.
    nt = fur.node_tree
    coord = object_coord(nt)
    bsdf = nt.nodes['Principled BSDF']
    nt.links.new(
        mix_color(nt, shell_mask(nt, coord, BELLY_ELLIPSOIDS, 0.86, 1.08,
                                 wobble=0.22), FUR_COLOR, BELLY_COLOR),
        bsdf.inputs['Base Color'])

    eye = add_bsdf(nt, 'eye', base_color=(0.020, 0.014, 0.012, 1.0),
                   roughness=0.075, specular_ior_level=0.85,
                   coat_weight=0.9, coat_roughness=0.04)
    nose = add_bsdf(nt, 'nose', base_color=(0.400, 0.180, 0.180, 1.0),
                    roughness=0.16, specular_ior_level=0.75,
                    coat_weight=0.65, coat_roughness=0.10,
                    subsurface_weight=0.30, subsurface_radius=(0.20, 0.06, 0.05))

    # These bands sit just *outside* their shell. A belly marking is a volume
    # the surface passes through, so its mask crosses 1.0; an eye or a nose is
    # itself the surface, sitting at almost exactly 1.0, so a band centred
    # there would catch the part mid-fade and dissolve it into the fur.
    surface = bsdf.outputs['BSDF']
    for node, shells, inner, outer in ((nose, NOSE_SHELLS, 1.06, 1.30),
                                       (eye, EYE_SHELLS, 1.04, 1.16)):
        mix = nt.nodes.new('ShaderNodeMixShader')
        nt.links.new(shell_mask(nt, coord, shells, inner, outer), mix.inputs['Fac'])
        nt.links.new(surface, mix.inputs[1])
        nt.links.new(node.outputs['BSDF'], mix.inputs[2])
        surface = mix.outputs['Shader']
    nt.links.new(surface, nt.nodes['Material Output'].inputs['Surface'])

    tail = add_fur_bump(principled(
        'TailShade', base_color=(0.780, 0.740, 0.690, 1.0), roughness=0.82,
        specular_ior_level=0.22, sheen_weight=0.62,
        sheen_tint=(1.0, 0.95, 0.90, 1.0), sheen_roughness=0.25),
        scale=140.0, strength=0.20)

    # Thin, blood-rich skin - the back light shines straight through it.
    inner = principled(
        'InnerEarShade', base_color=(0.530, 0.205, 0.190, 1.0), roughness=0.52,
        specular_ior_level=0.42, subsurface_weight=0.72,
        subsurface_radius=(0.60, 0.16, 0.11), subsurface_scale=0.23)

    ear_outer = add_fur_bump(principled(
        'EarOuterShade', base_color=(0.235, 0.170, 0.140, 1.0), roughness=0.74,
        specular_ior_level=0.26, sheen_weight=0.40,
        sheen_tint=(1.0, 0.84, 0.72, 1.0), sheen_roughness=0.35,
        subsurface_weight=0.60, subsurface_radius=(0.70, 0.19, 0.12),
        subsurface_scale=0.21), scale=260.0, strength=0.11)

    by_name = {'Fur': fur, 'Tail': tail, 'InnerEar': inner,
               'EarOuter': ear_outer}
    for slot in obj.material_slots:
        key = slot.material.name.split('.')[0] if slot.material else 'Fur'
        slot.material = by_name.get(key, fur)
        if key not in by_name:
            print(f'  WARNING: unmapped material slot {key!r}')
    print('  material slots:', [s.material.name for s in obj.material_slots])


def add_cyclorama():
    """Seamless floor curving up into a back wall - a studio infinity cove."""
    profile = []
    y = -6.0
    while y < 1.0:                       # flat floor
        profile.append((y, 0.0))
        y += 0.5
    for i in range(1, 25):               # quarter-circle sweep upward
        a = (math.pi / 2) * i / 24.0
        profile.append((1.0 + 1.8 * math.sin(a), 1.8 * (1.0 - math.cos(a))))
    for z in (2.2, 3.0, 4.5, 6.5):       # straight wall above the curve
        profile.append((2.8, z))

    xs = (-9.0, 9.0)
    verts = [(x, y, z) for x in xs for (y, z) in profile]
    n = len(profile)
    faces = [(i, i + 1, n + i + 1, n + i) for i in range(n - 1)]

    mesh = bpy.data.meshes.new('Cyclorama')
    mesh.from_pydata(verts, [], faces)
    mesh.update()
    obj = bpy.data.objects.new('Cyclorama', mesh)
    bpy.context.collection.objects.link(obj)
    for poly in obj.data.polygons:
        poly.use_smooth = True

    mat = principled('CycShade', base_color=(0.042, 0.048, 0.064, 1.0),
                     roughness=0.46, specular_ior_level=0.35)
    obj.data.materials.append(mat)
    return obj


WHISKERS = [
    # (root, mid-point droop, tip), mirrored across X
    ((0.175, -0.545, 1.150), (0.370, -0.700, 1.195), (0.560, -0.790, 1.135)),
    ((0.180, -0.560, 1.115), (0.380, -0.700, 1.090), (0.580, -0.775, 0.985)),
    ((0.170, -0.555, 1.075), (0.355, -0.685, 1.000), (0.535, -0.755, 0.865)),
    ((0.150, -0.560, 1.040), (0.310, -0.680, 0.930), (0.455, -0.745, 0.785)),
    # brow whiskers, a short sweep up and back
    ((0.230, -0.470, 1.420), (0.340, -0.510, 1.560), (0.455, -0.515, 1.640)),
]


def add_whiskers():
    mat = principled('WhiskerShade', base_color=(0.86, 0.83, 0.79, 1.0),
                     roughness=0.30, specular_ior_level=0.6,
                     transmission_weight=0.35)
    objs = []
    for i, (root, mid, tip) in enumerate(WHISKERS):
        for sx in (1.0, -1.0):
            curve = bpy.data.curves.new(f'whisker{i}{sx:+.0f}', 'CURVE')
            curve.dimensions = '3D'
            curve.bevel_depth = 0.0034
            curve.bevel_resolution = 2
            spline = curve.splines.new('NURBS')
            pts = [root, mid, tip]
            spline.points.add(len(pts) - 1)
            for j, (x, y, z) in enumerate(pts):
                spline.points[j].co = (sx * x, y, z, 1.0)
            spline.use_endpoint_u = True
            spline.order_u = 3
            curve.materials.append(mat)
            obj = bpy.data.objects.new(f'Whisker{i}{sx:+.0f}', curve)
            bpy.context.collection.objects.link(obj)
            objs.append(obj)
    return objs


LIGHT_SCALE = 0.11   # tuned against the AgX view transform

# Energies below are quoted at full 180-degree spread and then scaled down by
# the beam-concentration factor 1/(1-cos(spread/2)) where a spread is set.

# +X is screen-right for this camera, +Y is behind the rabbit.
def add_lights():
    # Key: warm softbox, high and camera-left. A narrow spread keeps it on the
    # rabbit instead of flooding the floor.
    area_light('Key', (-5.0, -4.6, 5.0), 4200.0 * LIGHT_SCALE * 0.55,
               (1.0, 0.93, 0.83), 5.0, spread=75.0)
    # Fill: cool, broad and weak, just lifting the shadow side.
    area_light('Fill', (5.4, -4.2, 2.9), 900.0 * LIGHT_SCALE * 0.22,
               (0.66, 0.79, 1.0), 6.5, spread=95.0)
    # Backlight: almost directly opposite the camera and at ear height, so it
    # shines straight through the thin ear skin and lights it up from behind.
    area_light('EarLight', (2.1, 4.2, 2.3), 5200.0 * LIGHT_SCALE * 0.44,
               (1.0, 0.76, 0.64), 1.8, target=Vector((-0.05, 0.0, 1.95)),
               spread=52.0)
    # Hair light: behind, high and camera-right, drawing a hot edge along the
    # skull and back.
    area_light('Hair', (3.0, 2.5, 2.7), 4200.0 * LIGHT_SCALE * 2.20,
               (1.0, 0.86, 0.74), 1.6, target=Vector((0.10, 0.15, 1.40)),
               spread=58.0)
    # Backdrop glow: a soft pool on the wall so a dark animal separates from a
    # dark background.
    area_light('BackGlow', (-1.6, 1.1, 1.9), 900.0 * LIGHT_SCALE * 0.70,
               (0.60, 0.71, 1.0), 2.6, target=Vector((0.4, 3.2, 1.5)),
               spread=90.0)


def add_world():
    world = bpy.data.worlds.new('World')
    bpy.context.scene.world = world
    world.use_nodes = True
    nt = world.node_tree
    bg = nt.nodes['Background']
    bg.inputs['Color'].default_value = (0.035, 0.042, 0.060, 1.0)
    bg.inputs['Strength'].default_value = 1.0


def add_camera():
    data = bpy.data.cameras.new('Camera')
    data.lens = 85.0
    cam = bpy.data.objects.new('Camera', data)
    bpy.context.collection.objects.link(cam)

    az, elev, dist = math.radians(-26.0), math.radians(7.0), 8.3
    direction = Vector((math.sin(az) * math.cos(elev),
                        -math.cos(az) * math.cos(elev),
                        math.sin(elev)))
    cam.location = TARGET + direction * dist
    cam.rotation_euler = (TARGET - cam.location).to_track_quat('-Z', 'Y').to_euler()

    data.dof.use_dof = True
    data.dof.focus_distance = (EYE_POINT - cam.location).length
    data.dof.aperture_fstop = 2.4
    bpy.context.scene.camera = cam
    return cam


def configure_render(engine, samples, res_x, res_y, out):
    scene = bpy.context.scene
    scene.render.resolution_x = res_x
    scene.render.resolution_y = res_y
    scene.render.resolution_percentage = 100
    scene.render.filepath = out
    scene.render.image_settings.file_format = 'PNG'

    if engine == 'workbench':
        scene.render.engine = 'BLENDER_WORKBENCH'
        return

    scene.render.engine = 'CYCLES'
    scene.cycles.device = 'CPU'
    scene.cycles.samples = samples
    scene.cycles.use_adaptive_sampling = True
    scene.cycles.adaptive_threshold = 0.01
    scene.cycles.use_denoising = True
    scene.cycles.denoiser = 'OPENIMAGEDENOISE'
    scene.cycles.max_bounces = 8
    scene.cycles.diffuse_bounces = 4
    scene.cycles.transmission_bounces = 6
    scene.cycles.caustics_reflective = False
    scene.cycles.caustics_refractive = False
    scene.view_settings.view_transform = 'AgX'
    scene.view_settings.look = 'AgX - Medium High Contrast'


def main():
    argv = sys.argv[sys.argv.index('--') + 1:] if '--' in sys.argv else []
    opts = dict(zip(argv[::2], argv[1::2]))
    obj_path = opts.get('--obj', 'rabbit.obj')
    out = opts.get('--out', 'rabbit_render.png')
    engine = opts.get('--engine', 'cycles')
    samples = int(opts.get('--samples', 220))
    res_x = int(opts.get('--res-x', 1280))
    res_y = int(opts.get('--res-y', 1500))

    clear_scene()
    rabbit = import_rabbit(obj_path)
    print(f'  imported {rabbit.name}: dims={tuple(round(d, 3) for d in rabbit.dimensions)} '
          f'verts={len(rabbit.data.vertices):,}')
    shade_rabbit(rabbit)
    add_cyclorama()
    add_whiskers()
    add_lights()
    add_world()
    add_camera()
    configure_render(engine, samples, res_x, res_y, out)

    print(f'  rendering {res_x}x{res_y} on {engine} -> {out}')
    bpy.ops.render.render(write_still=True)
    print('  done')


if __name__ == '__main__':
    main()
