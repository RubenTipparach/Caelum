"""Shared Blender scene building: shaders, shader-space masks, studio lighting.

Imported by the per-animal render scripts. Nothing here knows about any
particular animal.
"""

import math

import bpy
from mathutils import Vector


# ---------------------------------------------------------------------------
# shaders
# ---------------------------------------------------------------------------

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
    """Fine noise bump so fur catches the key light instead of reading like
    polished plastic."""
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


# ---------------------------------------------------------------------------
# shader-space region masks
# ---------------------------------------------------------------------------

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


def shell_mask(nt, coord, shells, inner, outer, wobble=0.0, wobble_scale=7.0):
    """1 inside the union of `shells`, 0 outside, smoothstepped between.

    Evaluating a region here rather than tagging mesh faces with it means the
    boundary is resolved per pixel, so it stays clean where a part blends
    softly into the fur instead of zig-zagging along triangle edges.

    Mind where the band sits. A marking like a pale belly is a volume the
    surface passes through, so its mask crosses 1.0. A part that *is* the
    surface, like an eye, sits at almost exactly 1.0, so its band must be
    placed just outside the shell or it catches the part mid-fade.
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
        noise.inputs['Scale'].default_value = wobble_scale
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


# ---------------------------------------------------------------------------
# scene
# ---------------------------------------------------------------------------

def clear_scene():
    bpy.ops.wm.read_factory_settings(use_empty=True)


def area_light(name, location, energy, color, size, target, spread=None):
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
    obj.rotation_euler = (Vector(target) - Vector(location)).to_track_quat(
        '-Z', 'Y').to_euler()
    obj.visible_camera = False          # studio lights, never in shot
    return obj


LIGHT_SCALE = 0.11   # tuned against the AgX view transform

# Offsets from the subject's aim point, and where each light looks relative to
# it. Energies are quoted at full 180-degree spread, then scaled down by the
# beam-concentration factor 1/(1-cos(spread/2)) wherever a spread is set -
# narrowing a spread concentrates the beam, so the two must change together.
STUDIO_RIG = [
    # Key: warm softbox, high and camera-left, doing all the modelling. The
    # narrow spread keeps it on the animal instead of flooding the floor.
    ('Key',      (-5.00, -4.55, 3.79), (0.00, 0.00, 0.00),
     4200.0 * 0.55, (1.00, 0.93, 0.83), 5.0, 75.0),
    # Fill: cool, broad and weak, just lifting the shadow side.
    ('Fill',     (5.40, -4.15, 1.69), (0.00, 0.00, 0.00),
     900.0 * 0.22, (0.66, 0.79, 1.00), 6.5, 95.0),
    # Backlight, nearly opposite the camera: shines straight through thin ears
    # so they light up from behind.
    ('EarLight', (2.10, 4.25, 1.09), (-0.05, 0.05, 0.74),
     5200.0 * 0.44, (1.00, 0.76, 0.64), 1.8, 52.0),
    # Hair light: behind and high, drawing a hot edge along the skull and back.
    ('Hair',     (3.00, 2.55, 1.49), (0.10, 0.20, 0.19),
     4200.0 * 2.20, (1.00, 0.86, 0.74), 1.6, 58.0),
    # Backdrop glow, so a dark animal separates from a dark background.
    ('BackGlow', (-1.60, 1.15, 0.69), (0.40, 3.25, 0.29),
     900.0 * 0.70, (0.60, 0.71, 1.00), 2.6, 90.0),
]


def studio_lights(target, size=1.0):
    """Five-light studio rig placed relative to `target`.

    `size` scales the whole rig with the subject; energies scale with its
    square so the illuminance at the subject stays put.
    """
    target = Vector(target)
    for name, offset, aim, energy, color, light_size, spread in STUDIO_RIG:
        area_light(name, target + Vector(offset) * size,
                   energy * LIGHT_SCALE * size * size, color,
                   light_size * size, target + Vector(aim) * size, spread)


def add_world(color=(0.035, 0.042, 0.060, 1.0), strength=1.0):
    world = bpy.data.worlds.new('World')
    bpy.context.scene.world = world
    world.use_nodes = True
    bg = world.node_tree.nodes['Background']
    bg.inputs['Color'].default_value = color
    bg.inputs['Strength'].default_value = strength
    return world


def add_cyclorama(size=1.0):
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

    verts = [(x * size, y * size, z * size)
             for x in (-9.0, 9.0) for (y, z) in profile]
    n = len(profile)
    faces = [(i, i + 1, n + i + 1, n + i) for i in range(n - 1)]

    mesh = bpy.data.meshes.new('Cyclorama')
    mesh.from_pydata(verts, [], faces)
    mesh.update()
    obj = bpy.data.objects.new('Cyclorama', mesh)
    bpy.context.collection.objects.link(obj)
    for poly in obj.data.polygons:
        poly.use_smooth = True
    obj.data.materials.append(principled(
        'CycShade', base_color=(0.042, 0.048, 0.064, 1.0),
        roughness=0.46, specular_ior_level=0.35))
    return obj


def orbit_camera(target, focus, azimuth, elevation, distance,
                 lens=85.0, fstop=2.4):
    """Camera placed on an orbit around `target`, focused on `focus`.

    Azimuth is measured from straight in front of the animal, which faces -Y.
    """
    data = bpy.data.cameras.new('Camera')
    data.lens = lens
    cam = bpy.data.objects.new('Camera', data)
    bpy.context.collection.objects.link(cam)

    az, elev = math.radians(azimuth), math.radians(elevation)
    direction = Vector((math.sin(az) * math.cos(elev),
                        -math.cos(az) * math.cos(elev),
                        math.sin(elev)))
    cam.location = Vector(target) + direction * distance
    cam.rotation_euler = (Vector(target) - cam.location).to_track_quat(
        '-Z', 'Y').to_euler()

    data.dof.use_dof = True
    data.dof.focus_distance = (Vector(focus) - cam.location).length
    data.dof.aperture_fstop = fstop
    bpy.context.scene.camera = cam
    return cam


def configure_render(samples=220, res_x=1280, res_y=1500, out='render.png'):
    scene = bpy.context.scene
    scene.render.resolution_x = res_x
    scene.render.resolution_y = res_y
    scene.render.resolution_percentage = 100
    scene.render.filepath = out
    scene.render.image_settings.file_format = 'PNG'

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
    return scene


def cli_options(argv):
    """Parse the `--key value` pairs Blender passes after a bare `--`."""
    args = argv[argv.index('--') + 1:] if '--' in argv else []
    return dict(zip(args[::2], args[1::2]))
