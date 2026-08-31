"""Blender scene for the SDF rabbit: materials, studio lighting, whiskers.

    blender --background --python render_rabbit.py -- --obj rabbit.obj --out shot.png

Runs headless. Workbench needs a GL context and so is unavailable in that
mode - preview with low-sample Cycles instead.
"""

import os
import sys

import bpy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import studio                                          # noqa: E402
from rabbit import (BELLY_ELLIPSOIDS, EYE_SHELLS,      # noqa: E402
                    NOSE_SHELLS)      # the sculpt's own numbers, not copies

TARGET = (0.0, -0.05, 1.21)          # what the camera looks at
EYE_POINT = (-0.215, -0.44, 1.30)    # what it focuses on
FUR_COLOR = (0.165, 0.112, 0.078, 1.0)
BELLY_COLOR = (0.640, 0.575, 0.485, 1.0)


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
    fur = studio.add_fur_bump(studio.principled(
        'FurShade', base_color=FUR_COLOR, roughness=0.78,
        specular_ior_level=0.24, sheen_weight=0.38,
        sheen_tint=(1.0, 0.86, 0.74, 1.0), sheen_roughness=0.35,
        subsurface_weight=0.14, subsurface_radius=(0.14, 0.06, 0.035)))

    # The chest marking, the eyes and the nose are all painted on in shader
    # space instead of being their own mesh regions. Each is a plain analytic
    # shape, so its mask is exact and antialiased, and the eyes in particular
    # stop showing the speckled rim that a per-face tag leaves behind.
    nt = fur.node_tree
    coord = studio.object_coord(nt)
    bsdf = nt.nodes['Principled BSDF']
    nt.links.new(
        studio.mix_color(nt, studio.shell_mask(nt, coord, BELLY_ELLIPSOIDS,
                                               0.86, 1.08, wobble=0.22),
                         FUR_COLOR, BELLY_COLOR),
        bsdf.inputs['Base Color'])

    eye = studio.add_bsdf(nt, 'eye', base_color=(0.020, 0.014, 0.012, 1.0),
                          roughness=0.075, specular_ior_level=0.85,
                          coat_weight=0.9, coat_roughness=0.04)
    nose = studio.add_bsdf(nt, 'nose', base_color=(0.400, 0.180, 0.180, 1.0),
                           roughness=0.16, specular_ior_level=0.75,
                           coat_weight=0.65, coat_roughness=0.10,
                           subsurface_weight=0.30,
                           subsurface_radius=(0.20, 0.06, 0.05))

    # These bands sit just *outside* their shell - see studio.shell_mask.
    surface = bsdf.outputs['BSDF']
    for node, shells, inner, outer in ((nose, NOSE_SHELLS, 1.06, 1.30),
                                       (eye, EYE_SHELLS, 1.04, 1.16)):
        mix = nt.nodes.new('ShaderNodeMixShader')
        nt.links.new(studio.shell_mask(nt, coord, shells, inner, outer),
                     mix.inputs['Fac'])
        nt.links.new(surface, mix.inputs[1])
        nt.links.new(node.outputs['BSDF'], mix.inputs[2])
        surface = mix.outputs['Shader']
    nt.links.new(surface, nt.nodes['Material Output'].inputs['Surface'])

    tail = studio.add_fur_bump(studio.principled(
        'TailShade', base_color=(0.780, 0.740, 0.690, 1.0), roughness=0.82,
        specular_ior_level=0.22, sheen_weight=0.62,
        sheen_tint=(1.0, 0.95, 0.90, 1.0), sheen_roughness=0.25),
        scale=140.0, strength=0.20)

    # Thin, blood-rich skin - the back light shines straight through it.
    inner_ear = studio.principled(
        'InnerEarShade', base_color=(0.530, 0.205, 0.190, 1.0), roughness=0.52,
        specular_ior_level=0.42, subsurface_weight=0.72,
        subsurface_radius=(0.60, 0.16, 0.11), subsurface_scale=0.23)

    ear_outer = studio.add_fur_bump(studio.principled(
        'EarOuterShade', base_color=(0.235, 0.170, 0.140, 1.0), roughness=0.74,
        specular_ior_level=0.26, sheen_weight=0.40,
        sheen_tint=(1.0, 0.84, 0.72, 1.0), sheen_roughness=0.35,
        subsurface_weight=0.60, subsurface_radius=(0.70, 0.19, 0.12),
        subsurface_scale=0.21), scale=260.0, strength=0.11)

    by_name = {'Fur': fur, 'Tail': tail, 'InnerEar': inner_ear,
               'EarOuter': ear_outer}
    for slot in obj.material_slots:
        key = slot.material.name.split('.')[0] if slot.material else 'Fur'
        slot.material = by_name.get(key, fur)
        if key not in by_name:
            print(f'  WARNING: unmapped material slot {key!r}')
    print('  material slots:', [s.material.name for s in obj.material_slots])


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
    mat = studio.principled('WhiskerShade', base_color=(0.86, 0.83, 0.79, 1.0),
                            roughness=0.30, specular_ior_level=0.6,
                            transmission_weight=0.35)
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
            bpy.context.collection.objects.link(
                bpy.data.objects.new(f'Whisker{i}{sx:+.0f}', curve))


def main():
    opts = studio.cli_options(sys.argv)
    out = opts.get('--out', 'rabbit_render.png')
    res_x, res_y = int(opts.get('--res-x', 1280)), int(opts.get('--res-y', 1500))

    studio.clear_scene()
    rabbit = import_rabbit(opts.get('--obj', 'rabbit.obj'))
    print(f'  imported {rabbit.name}: '
          f'dims={tuple(round(d, 3) for d in rabbit.dimensions)} '
          f'verts={len(rabbit.data.vertices):,}')
    shade_rabbit(rabbit)
    add_whiskers()
    studio.add_cyclorama()
    studio.studio_lights(TARGET)
    studio.add_world()
    studio.orbit_camera(TARGET, EYE_POINT, azimuth=-26.0, elevation=7.0,
                        distance=8.3, lens=85.0, fstop=2.4)
    studio.configure_render(int(opts.get('--samples', 220)), res_x, res_y, out)

    print(f'  rendering {res_x}x{res_y} -> {out}')
    bpy.ops.render.render(write_still=True)
    print('  done')


if __name__ == '__main__':
    main()
