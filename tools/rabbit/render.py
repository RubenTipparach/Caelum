"""Blender scene for the SDF rabbit: studio lighting, materials, whiskers.

    blender --background --python render.py -- --obj rabbit.obj --out shot.png

Runs headless. `--engine workbench` gives a two-second composition preview;
the default Cycles path is the real render.
"""

import math
import sys

import bpy
from mathutils import Vector

TARGET = Vector((0.0, -0.05, 1.21))     # what the camera looks at
EYE_POINT = Vector((-0.215, -0.44, 1.30))


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def clear_scene():
    bpy.ops.wm.read_factory_settings(use_empty=True)


def principled(name, **kw):
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes['Principled BSDF']
    for key, value in kw.items():
        socket = key.replace('_', ' ').title().replace('Ior', 'IOR')
        if socket in bsdf.inputs:
            bsdf.inputs[socket].default_value = value
        else:
            raise KeyError(f'{name}: no socket {socket!r}')
    return mat


def add_fur_bump(mat, scale=180.0, strength=0.34, detail=8.0):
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
        'FurShade', base_color=(0.208, 0.148, 0.106, 1.0), roughness=0.78,
        specular_ior_level=0.24, sheen_weight=0.38,
        sheen_tint=(1.0, 0.86, 0.74, 1.0), sheen_roughness=0.35,
        subsurface_weight=0.14, subsurface_radius=(0.14, 0.06, 0.035)))

    belly = add_fur_bump(principled(
        'BellyShade', base_color=(0.625, 0.552, 0.462, 1.0), roughness=0.80,
        specular_ior_level=0.24, sheen_weight=0.50,
        sheen_tint=(1.0, 0.93, 0.86, 1.0), sheen_roughness=0.30,
        subsurface_weight=0.20, subsurface_radius=(0.20, 0.10, 0.06)))

    tail = add_fur_bump(principled(
        'TailShade', base_color=(0.780, 0.740, 0.690, 1.0), roughness=0.82,
        specular_ior_level=0.22, sheen_weight=0.62,
        sheen_tint=(1.0, 0.95, 0.90, 1.0), sheen_roughness=0.25),
        scale=90.0, strength=0.35)

    # Thin, blood-rich skin - the back light shines straight through it.
    inner = principled(
        'InnerEarShade', base_color=(0.620, 0.235, 0.215, 1.0), roughness=0.52,
        specular_ior_level=0.42, subsurface_weight=0.85,
        subsurface_radius=(0.60, 0.16, 0.11), subsurface_scale=0.23)

    ear_outer = add_fur_bump(principled(
        'EarOuterShade', base_color=(0.235, 0.170, 0.140, 1.0), roughness=0.74,
        specular_ior_level=0.26, sheen_weight=0.40,
        sheen_tint=(1.0, 0.84, 0.72, 1.0), sheen_roughness=0.35,
        subsurface_weight=0.60, subsurface_radius=(0.70, 0.19, 0.12),
        subsurface_scale=0.21), scale=200.0, strength=0.22)

    eye = principled(
        'EyeShade', base_color=(0.020, 0.014, 0.012, 1.0), roughness=0.075,
        specular_ior_level=0.85, coat_weight=0.9, coat_roughness=0.04)

    nose = principled(
        'NoseShade', base_color=(0.400, 0.180, 0.180, 1.0), roughness=0.16,
        specular_ior_level=0.75, coat_weight=0.65, coat_roughness=0.10,
        subsurface_weight=0.30, subsurface_radius=(0.20, 0.06, 0.05))

    by_name = {'Fur': fur, 'Belly': belly, 'Tail': tail, 'InnerEar': inner,
               'EarOuter': ear_outer, 'Eye': eye, 'Nose': nose}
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
    area_light('EarLight', (2.1, 4.2, 2.3), 5200.0 * LIGHT_SCALE * 0.62,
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
