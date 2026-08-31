"""A grey tuxedo cat, sculpted from an SDF but built around a skeleton.

The rabbit was a free-form blob. This one is designed to be rigged, so it is
laid out joint-first: JOINTS below is the single source of truth, and both the
sculpt and the Blender armature are generated from it. A bone runs from its
parent's position to its own, so naming a joint names a bone.

Two things make the result rig cleanly:

- The cat stands in a neutral quadruped stance with the limbs held clear of
  the body, so Blender's automatic weighting has an unambiguous nearest bone
  for every vertex.
- Limbs join the torso with a *small* blend radius. Fusing them with the wide
  radius used inside the body would smear one continuous mass across the
  shoulder and hip, and weights would bleed between the leg and the torso.

    python3 cat.py --voxel 0.006 --out cat.obj
"""

import argparse
import time

import numpy as np

import sdf
from sdf import (capsule, ellipsoid, polyline, round_box, round_cone,
                 smooth_subtract, smooth_union, sphere, squash)

FLOAT = np.float32


def _mirror(joints):
    """Give every `.L` joint an `.R` twin with X negated."""
    out = {}
    for name, (pos, parent) in joints.items():
        out[name] = (pos, parent)
        if name.endswith('.L'):
            twin = parent
            if parent and parent.endswith('.L'):
                twin = parent[:-2] + '.R'
            out[name[:-2] + '.R'] = ((-pos[0], pos[1], pos[2]), twin)
    return out


# name -> (position, parent). Ordered parents-first so the rig can walk it.
JOINTS = _mirror({
    'root':       ((0.000,  0.330, 0.720), None),
    'spine1':     ((0.000,  0.120, 0.760), 'root'),
    'spine2':     ((0.000, -0.110, 0.770), 'spine1'),
    'chest':      ((0.000, -0.330, 0.745), 'spine2'),
    'neck':       ((0.000, -0.490, 0.810), 'chest'),
    'head':       ((0.000, -0.620, 0.940), 'neck'),
    'muzzle':     ((0.000, -0.850, 0.895), 'head'),

    'tail1':      ((0.000,  0.480, 0.800), 'root'),
    'tail2':      ((0.000,  0.660, 0.930), 'tail1'),
    'tail3':      ((0.000,  0.780, 1.090), 'tail2'),
    'tail4':      ((0.000,  0.840, 1.255), 'tail3'),
    'tail5':      ((0.000,  0.820, 1.400), 'tail4'),

    'ear1.L':     ((0.115, -0.600, 1.115), 'head'),
    'ear2.L':     ((0.178, -0.572, 1.335), 'ear1.L'),

    'shoulder.L': ((0.145, -0.310, 0.650), 'chest'),
    'elbow.L':    ((0.150, -0.290, 0.420), 'shoulder.L'),
    'wrist.L':    ((0.150, -0.275, 0.180), 'elbow.L'),
    'fpaw.L':     ((0.150, -0.340, 0.046), 'wrist.L'),

    'hip.L':      ((0.175,  0.310, 0.650), 'root'),
    'knee.L':     ((0.180,  0.220, 0.430), 'hip.L'),
    'hock.L':     ((0.180,  0.375, 0.235), 'knee.L'),
    'hpaw.L':     ((0.180,  0.290, 0.046), 'hock.L'),
})

# Bones the rig drives but that carry no geometry of their own get no entry
# here; everything else is fleshed out by body() below.
EAR_SQUASH = (1.0, 0.42, 1.0)          # ears are paddles, not tubes
EAR_PIVOT = (0.0, -0.59, 1.20)


def at(name):
    return np.asarray(JOINTS[name][0], FLOAT)


def near(name, dx, dy, dz):
    """A point placed relative to a joint.

    Every facial feature is written this way rather than in absolute
    coordinates, so moving the head joint moves the whole face with it and
    proportions stay safe to retune.
    """
    x, y, z = JOINTS[name][0]
    return (x + dx, y + dy, z + dz)


HEAD_RADIUS = 0.230
EYE_L = near('head', 0.115, -0.172, 0.055)
EYE_R = near('head', -0.115, -0.172, 0.055)
EYE_RADIUS = 0.070                      # large, in the Pixar manner
SOCKET_RADIUS = 0.072
NOSE = near('head', 0.0, -0.272, -0.032)
NOSE_RADII = (0.036, 0.030, 0.024)


def limb(p, names, radii, k=0.035):
    """A chain of tapered cones down a run of joints."""
    return polyline(p, [JOINTS[n][0] for n in names], radii, k)


def _ear(p, side, scale=1.0, shift=0.0):
    q = squash(p, EAR_PIVOT, EAR_SQUASH)
    base, tip = at(f'ear1.{side}'), at(f'ear2.{side}')
    base = base + np.array([0.0, shift, 0.0], FLOAT)
    tip = tip + np.array([0.0, shift, 0.0], FLOAT)
    return round_cone(q, base, tip, 0.116 * scale, 0.022 * scale) * min(EAR_SQUASH)


def inner_ear(p):
    return np.minimum(_ear(p, 'L', 0.62, -0.030), _ear(p, 'R', 0.62, -0.030))


def body(p):
    """The whole cat as one field, read front to back."""
    # Torso: a single soft mass down the spine, barrel-chested and tucked at
    # the waist the way a cat is.
    d = limb(p, ['root', 'spine1', 'spine2', 'chest'],
             [0.198, 0.206, 0.202, 0.194], k=0.12)
    d = smooth_union(d, ellipsoid(p, (0.0, -0.25, 0.755), (0.210, 0.205, 0.190)), 0.12)
    d = smooth_union(d, limb(p, ['chest', 'neck'], [0.150, 0.120], k=0.10), 0.10)

    # Head: big cranium, short muzzle, round cheeks - the proportions that
    # read as friendly rather than feral.
    d = smooth_union(d, sphere(p, at('head'), HEAD_RADIUS), 0.10)
    d = smooth_union(d, ellipsoid(p, near('head', 0.0, -0.045, 0.070),
                                  (0.205, 0.180, 0.140)), 0.09)
    d = smooth_union(d, ellipsoid(p, near('head', 0.0, -0.205, -0.048),
                                  (0.100, 0.092, 0.078)), 0.075)
    for sx in (1.0, -1.0):
        d = smooth_union(d, sphere(p, near('head', sx * 0.118, -0.155, -0.060),
                                   0.095), 0.070)
    d = smooth_union(d, sphere(p, near('head', 0.0, -0.215, -0.102), 0.060), 0.060)

    # Ears, then their cavities carved back out.
    for side in ('L', 'R'):
        d = smooth_union(d, _ear(p, side), 0.045)
    d = smooth_subtract(d, inner_ear(p), 0.035)

    # Legs. The small blend radius is deliberate - see the module docstring.
    for side in ('L', 'R'):
        sx = 1.0 if side == 'L' else -1.0
        haunch = ellipsoid(p, (sx * 0.178, 0.290, 0.625), (0.138, 0.185, 0.180))
        d = smooth_union(d, haunch, 0.09)
        d = smooth_union(d, limb(p, [f'hip.{side}', f'knee.{side}',
                                     f'hock.{side}', f'hpaw.{side}'],
                                 [0.115, 0.088, 0.060, 0.058]), 0.055)
        d = smooth_union(d, limb(p, [f'shoulder.{side}', f'elbow.{side}',
                                     f'wrist.{side}', f'fpaw.{side}'],
                                 [0.088, 0.072, 0.055, 0.055]), 0.055)
        # Paws: blunt and slightly splayed forward, resting flat on the floor.
        for joint, reach in ((f'fpaw.{side}', -0.055), (f'hpaw.{side}', -0.050)):
            x, y, z = JOINTS[joint][0]
            d = smooth_union(d, round_box(p, (x, y + reach, 0.046),
                                          (0.028, 0.042, 0.010), 0.040), 0.045)

    # Tail: long, tapering, carried up in a relaxed curve.
    d = smooth_union(d, limb(p, ['root', 'tail1', 'tail2', 'tail3', 'tail4',
                                 'tail5'],
                             [0.090, 0.078, 0.068, 0.058, 0.046, 0.030],
                             k=0.05), 0.07)

    # Nose, and the muzzle crease under it.
    d = smooth_union(d, ellipsoid(p, NOSE, NOSE_RADII), 0.022)

    # Shallow eye sockets. The eyeballs themselves are separate objects so
    # they can be parented to the head bone and aimed.
    for eye in (EYE_L, EYE_R):
        d = smooth_subtract(d, sphere(p, eye, SOCKET_RADIUS), 0.018)

    # Brow ridges, which is most of what gives the face an expression.
    for sx in (1.0, -1.0):
        d = smooth_union(d, ellipsoid(p, near('head', sx * 0.110, -0.150, 0.125),
                                      (0.072, 0.058, 0.036)), 0.055)
    return d


def eyes(p):
    return np.minimum(sphere(p, EYE_L, EYE_RADIUS), sphere(p, EYE_R, EYE_RADIUS))


# Analytic parts that render_cat.py rebuilds as shader-space masks, so their
# edges resolve per pixel instead of zig-zagging along triangle boundaries.
EYE_SHELLS = [(EYE_L, (EYE_RADIUS,) * 3), (EYE_R, (EYE_RADIUS,) * 3)]
NOSE_SHELLS = [(NOSE, NOSE_RADII)]

# The tuxedo. Grey everywhere except these: a white bib up the throat, a white
# belly, white muzzle and chin, and four white socks.
BIB_SHELLS = [
    ((0.000, -0.430, 0.680), (0.150, 0.175, 0.185)),   # chest bib
    ((0.000, -0.575, 0.815), (0.092, 0.105, 0.105)),   # up the throat
    ((0.000, -0.060, 0.620), (0.150, 0.320, 0.125)),   # belly
]
MUZZLE_SHELLS = [
    (near('head', 0.0, -0.245, -0.058), (0.120, 0.090, 0.086)),
]
SOCK_SHELLS = [
    ((0.150, -0.300, 0.075), (0.105, 0.115, 0.130)),   # front socks
    ((-0.150, -0.300, 0.075), (0.105, 0.115, 0.130)),
    ((0.180, 0.300, 0.070), (0.110, 0.125, 0.125)),    # hind socks
    ((-0.180, 0.300, 0.070), (0.110, 0.125, 0.125)),
]

MATERIALS = [
    ('InnerEar', inner_ear, 0.014),
    ('Fur',      None,      0.000),
]


def classify(pts):
    """Assign one material index per vertex, highest priority first."""
    ids = np.full(len(pts), len(MATERIALS) - 1, np.int32)
    unassigned = np.ones(len(pts), bool)
    for i, (_, fn, threshold) in enumerate(MATERIALS):
        if fn is None:
            continue
        hit = (fn(pts) < threshold) & unassigned
        ids[hit] = i
        unassigned &= ~hit
    return ids


BOUNDS_LO = (-0.46, -1.02, -0.02)
BOUNDS_HI = (0.46, 0.98, 1.48)


def build(voxel):
    from skimage.measure import marching_cubes

    t0 = time.time()
    field, lo, h = sdf.sample_grid(body, BOUNDS_LO, BOUNDS_HI, voxel)
    print(f'  field {field.shape} sampled in {time.time() - t0:.1f}s')

    verts, faces, _, _ = marching_cubes(field, level=0.0, spacing=(h, h, h))
    verts = (verts + lo).astype(FLOAT)
    print(f'  {len(verts):,} verts / {len(faces):,} tris')

    normals = sdf.gradient_normals(body, verts, eps=voxel * 0.5)
    tri = verts[faces]
    geo = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    flip = np.einsum('ij,ij->i', geo, normals[faces].sum(axis=1)) < 0.0
    faces[flip] = faces[flip][:, ::-1]

    mat = classify(verts)
    a, b, c = mat[faces].T
    face_mat = np.where(a == b, a, np.where(a == c, a, np.where(
        b == c, b, np.minimum(np.minimum(a, b), c)))).astype(np.int32)
    return verts, faces, normals, face_mat


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--voxel', type=float, default=0.006)
    ap.add_argument('--out', default='cat.obj')
    args = ap.parse_args()

    print(f'sculpting cat at voxel={args.voxel}')
    verts, faces, normals, face_mat = build(args.voxel)
    for i, (name, *_) in enumerate(MATERIALS):
        n = int((face_mat == i).sum())
        if n:
            print(f'  {name:<9} {n:>8,} faces')

    sdf.write_obj(args.out, verts, faces, normals, face_mat,
                  [name for name, *_ in MATERIALS])
    print(f'wrote {args.out}')


if __name__ == '__main__':
    main()
