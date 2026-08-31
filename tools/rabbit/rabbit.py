"""A rabbit sculpted from smooth-blended SDF primitives, MagicaCSG style.

Everything is one continuous distance field: spheres and tapered cones fused
with a soft minimum, ear cavities carved back out with a soft subtraction.
Surfacing it with marching cubes yields a single watertight mesh whose parts
are tagged with materials for the Blender render.

    python3 rabbit.py --voxel 0.008 --out rabbit.obj

The model is built Z-up and faces -Y, matching Blender's axes directly.
"""

import argparse
import time

import numpy as np

import sdf
from sdf import (capsule, ellipsoid, polyline, round_box, round_cone,
                 smooth_subtract, smooth_union, sphere, squash)

FLOAT = np.float32

# ---------------------------------------------------------------------------
# the shape
# ---------------------------------------------------------------------------

# Ear centre-lines. The two ears deliberately disagree: the right one leans
# back and out, which keeps the silhouette from reading as a symmetric decal.
EAR_L = [(0.13, -0.06, 1.36), (0.19, -0.10, 1.72), (0.26, -0.09, 2.06), (0.31, 0.00, 2.34)]
EAR_R = [(-0.13, -0.05, 1.36), (-0.20, -0.05, 1.71), (-0.29, 0.02, 2.03), (-0.36, 0.13, 2.28)]
EAR_RADII = [0.155, 0.145, 0.125, 0.075]

# Ears are paddles, not tubes: squash the field in Y before evaluating.
EAR_SQUASH = (1.0, 0.52, 1.0)
EAR_PIVOT = (0.0, -0.02, 1.8)

EYE_L = (0.215, -0.44, 1.30)
EYE_R = (-0.215, -0.44, 1.30)
EYE_R_RAD = 0.088
NOSE = (0.0, -0.618, 1.148)
NOSE_RADII = (0.062, 0.052, 0.044)


def _ear(p, line, scale=1.0, shift=0.0, k=0.045):
    """Ear as a flattened chain of round cones following `line`."""
    q = squash(p, EAR_PIVOT, EAR_SQUASH)
    pts = [(x, y + shift, z) for (x, y, z) in line]
    return polyline(q, pts, [r * scale for r in EAR_RADII], k) * min(EAR_SQUASH)


def body(p):
    """Torso, haunches, head and limbs fused into one soft mass."""
    rump = sphere(p, (0.0, 0.16, 0.50), 0.50)
    chest = sphere(p, (0.0, -0.10, 0.72), 0.40)
    d = smooth_union(rump, chest, 0.34)

    # Thighs bulging out at the hips.
    for sx in (1.0, -1.0):
        thigh = ellipsoid(p, (sx * 0.40, 0.10, 0.36), (0.20, 0.30, 0.26))
        d = smooth_union(d, thigh, 0.16)
        foot = round_box(p, (sx * 0.35, -0.10, 0.085), (0.055, 0.20, 0.020), 0.070)
        d = smooth_union(d, foot, 0.10)

    # Head, brow and muzzle.
    head = sphere(p, (0.0, -0.24, 1.22), 0.34)
    d = smooth_union(d, head, 0.20)
    d = smooth_union(d, ellipsoid(p, (0.0, -0.30, 1.36), (0.30, 0.24, 0.17)), 0.14)
    d = smooth_union(d, ellipsoid(p, (0.0, -0.46, 1.10), (0.20, 0.20, 0.16)), 0.13)
    for sx in (1.0, -1.0):
        d = smooth_union(d, sphere(p, (sx * 0.20, -0.36, 1.10), 0.17), 0.11)

    # Front paws tucked under the chest.
    for sx in (1.0, -1.0):
        paw = round_cone(p, (sx * 0.17, -0.30, 0.24), (sx * 0.175, -0.50, 0.095), 0.105, 0.085)
        d = smooth_union(d, paw, 0.12)

    # Cotton tail.
    d = smooth_union(d, sphere(p, (0.0, 0.60, 0.60), 0.175), 0.07)

    # Ears, then their cavities carved back out.
    d = smooth_union(d, _ear(p, EAR_L), 0.10)
    d = smooth_union(d, _ear(p, EAR_R), 0.10)
    d = smooth_subtract(d, inner_ear(p), 0.055)

    # Nose and eyes sit slightly proud of the face.
    d = smooth_union(d, ellipsoid(p, NOSE, NOSE_RADII), 0.035)
    d = smooth_union(d, sphere(p, EYE_L, EYE_R_RAD), 0.022)
    d = smooth_union(d, sphere(p, EYE_R, EYE_R_RAD), 0.022)

    # Philtrum groove under the nose.
    d = smooth_subtract(d, capsule(p, (0.0, -0.60, 1.12), (0.0, -0.56, 1.045), 0.026), 0.03)
    return d


def inner_ear(p):
    """The concave front face of each ear, used both to carve and to shade."""
    a = _ear(p, EAR_L, scale=0.60, shift=-0.055, k=0.04)
    b = _ear(p, EAR_R, scale=0.60, shift=-0.055, k=0.04)
    return np.minimum(a, b)


def ear_outer(p):
    """The back of each ear above the skull. Its own material so it can be
    made translucent enough to glow when lit from behind."""
    ear = np.minimum(_ear(p, EAR_L), _ear(p, EAR_R))
    above_skull = 1.52 - p[..., 2]
    return np.maximum(ear - 0.035, above_skull)


def eyes(p):
    return np.minimum(sphere(p, EYE_L, EYE_R_RAD), sphere(p, EYE_R, EYE_R_RAD))


def nose(p):
    return ellipsoid(p, NOSE, NOSE_RADII)


def tail(p):
    return sphere(p, (0.0, 0.60, 0.60), 0.175)


# Analytic parts that render.py rebuilds as shader-space masks. Their edges
# then resolve per pixel; tagging them onto triangles instead leaves a ragged,
# speckled seam wherever the part blends softly into the fur around it.
EYE_SHELLS = [(EYE_L, (EYE_R_RAD,) * 3), (EYE_R, (EYE_R_RAD,) * 3)]
NOSE_SHELLS = [(NOSE, NOSE_RADII)]

# The pale chest marking. Not part of the shape and not a mesh region either:
# render.py rebuilds these same ellipsoids in shader space, so the marking gets
# a soft per-pixel edge instead of one that follows triangle boundaries.
BELLY_ELLIPSOIDS = [
    ((0.0, -0.30, 0.60), (0.34, 0.34, 0.52)),   # chest and stomach
    ((0.0, -0.46, 1.02), (0.22, 0.22, 0.16)),   # under the chin
]


# Material regions, highest priority first: a vertex joins the first region
# whose field puts it within `threshold`. The test is one-sided on purpose -
# an |d| < tol band leaves a no-man's-land just outside each part that falls
# through to fur, which speckles the boundary instead of drawing a clean edge.
MATERIALS = [
    ('InnerEar', inner_ear,  0.016),
    ('EarOuter', ear_outer,  0.000),
    ('Tail',     tail,       0.022),
    ('Fur',      None,       0.000),
]


def classify(pts):
    """Assign one material index per vertex."""
    ids = np.full(len(pts), len(MATERIALS) - 1, np.int32)
    unassigned = np.ones(len(pts), bool)
    for i, (_, fn, threshold) in enumerate(MATERIALS):
        if fn is None:
            continue
        hit = (fn(pts) < threshold) & unassigned
        ids[hit] = i
        unassigned &= ~hit
    return ids


# ---------------------------------------------------------------------------
# meshing and export
# ---------------------------------------------------------------------------

BOUNDS_LO = (-0.80, -0.90, -0.02)
BOUNDS_HI = (0.80, 0.90, 2.52)


def build(voxel):
    from skimage.measure import marching_cubes

    t0 = time.time()
    field, lo, h = sdf.sample_grid(body, BOUNDS_LO, BOUNDS_HI, voxel)
    print(f'  field {field.shape} sampled in {time.time() - t0:.1f}s')

    t0 = time.time()
    verts, faces, _, _ = marching_cubes(field, level=0.0, spacing=(h, h, h))
    verts = (verts + lo).astype(FLOAT)
    print(f'  {len(verts):,} verts / {len(faces):,} tris in {time.time() - t0:.1f}s')

    normals = sdf.gradient_normals(body, verts, eps=voxel * 0.5)

    # Marching-cubes winding is not guaranteed to face outward; settle it
    # against the field gradient, which always does.
    tri = verts[faces]
    geo = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    ref = normals[faces].sum(axis=1)
    flip = np.einsum('ij,ij->i', geo, ref) < 0.0
    faces[flip] = faces[flip][:, ::-1]
    print(f'  flipped {int(flip.sum()):,} faces to face outward')

    mat = classify(verts)
    # A face takes the material its three corners most agree on; if all three
    # disagree, the highest-priority (lowest-index) one wins.
    a, b, c = mat[faces].T
    face_mat = np.where(a == b, a, np.where(a == c, a, np.where(
        b == c, b, np.minimum(np.minimum(a, b), c)))).astype(np.int32)
    return verts, faces, normals, face_mat


def write_obj(path, verts, faces, normals, face_mat):
    mtl_path = path.rsplit('.', 1)[0] + '.mtl'
    with open(mtl_path, 'w') as fh:
        for name, *_ in MATERIALS:
            fh.write(f'newmtl {name}\nKd 0.8 0.8 0.8\n\n')

    order = np.argsort(face_mat, kind='stable')
    with open(path, 'w') as fh:
        fh.write(f'# rabbit - {len(verts)} verts, {len(faces)} tris\n')
        fh.write(f'mtllib {mtl_path.rsplit("/", 1)[-1]}\no Rabbit\n')
        np.savetxt(fh, verts, fmt='v %.5f %.5f %.5f')
        np.savetxt(fh, normals, fmt='vn %.4f %.4f %.4f')
        current = -1
        for start, stop in _runs(face_mat[order]):
            m = face_mat[order[start]]
            if m != current:
                fh.write(f'usemtl {MATERIALS[m][0]}\n')
                current = m
            block = faces[order[start:stop]] + 1
            np.savetxt(fh, np.repeat(block, 2, axis=1),
                       fmt='f %d//%d %d//%d %d//%d')
    return mtl_path


def _runs(sorted_vals):
    edges = np.flatnonzero(np.diff(sorted_vals)) + 1
    bounds = np.concatenate(([0], edges, [len(sorted_vals)]))
    return list(zip(bounds[:-1], bounds[1:]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--voxel', type=float, default=0.008)
    ap.add_argument('--out', default='rabbit.obj')
    args = ap.parse_args()

    print(f'sculpting rabbit at voxel={args.voxel}')
    verts, faces, normals, face_mat = build(args.voxel)
    for i, (name, *_) in enumerate(MATERIALS):
        n = int((face_mat == i).sum())
        if n:
            print(f'  {name:<9} {n:>8,} faces')
    write_obj(args.out, verts, faces, normals, face_mat)
    print(f'wrote {args.out}')


if __name__ == '__main__':
    main()
