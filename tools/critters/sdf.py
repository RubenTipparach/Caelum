"""Minimal signed-distance-field toolkit in the spirit of MagicaCSG.

Every primitive takes an (N, 3) array of sample points and returns an (N,)
array of signed distances: negative inside, positive outside. Shapes are
combined with the smooth boolean operators that give CSG sculpting tools
their soft, blobby joins.
"""

import numpy as np

FLOAT = np.float32


# --------------------------------------------------------------------------
# primitives
# --------------------------------------------------------------------------

def sphere(p, center, radius):
    return np.linalg.norm(p - np.asarray(center, FLOAT), axis=-1) - radius


def ellipsoid(p, center, radii):
    """Inigo Quilez's ellipsoid bound - not an exact SDF but well behaved."""
    q = p - np.asarray(center, FLOAT)
    r = np.asarray(radii, FLOAT)
    k0 = np.linalg.norm(q / r, axis=-1)
    k1 = np.linalg.norm(q / (r * r), axis=-1)
    return np.where(k1 > 1e-9, k0 * (k0 - 1.0) / np.maximum(k1, 1e-9), -r.min())


def capsule(p, a, b, radius):
    a = np.asarray(a, FLOAT)
    b = np.asarray(b, FLOAT)
    pa = p - a
    ba = b - a
    h = np.clip((pa @ ba) / (ba @ ba), 0.0, 1.0)
    return np.linalg.norm(pa - ba * h[..., None], axis=-1) - radius


def round_cone(p, a, b, r1, r2):
    """Capsule with a different radius at each end - the workhorse for
    tapered ears, limbs and paws."""
    a = np.asarray(a, FLOAT)
    b = np.asarray(b, FLOAT)
    ba = b - a
    l2 = float(ba @ ba)
    rr = float(r1 - r2)
    a2 = l2 - rr * rr
    il2 = 1.0 / l2

    pa = p - a
    y = pa @ ba
    z = y - l2
    x_ = pa * l2 - ba * y[..., None]
    x2 = np.einsum('...i,...i->...', x_, x_)
    y2 = y * y * l2
    z2 = z * z * l2

    k = np.sign(rr) * rr * rr * x2
    cap_b = np.sign(z) * a2 * z2 > k
    cap_a = np.sign(y) * a2 * y2 < k

    d_side = (np.sqrt(np.maximum(x2 * a2 * il2, 0.0)) + y * rr) * il2 - r1
    d_a = np.sqrt(np.maximum(x2 + y2, 0.0)) * il2 - r1
    d_b = np.sqrt(np.maximum(x2 + z2, 0.0)) * il2 - r2
    return np.where(cap_b, d_b, np.where(cap_a, d_a, d_side))


def round_box(p, center, half, radius):
    q = np.abs(p - np.asarray(center, FLOAT)) - np.asarray(half, FLOAT)
    outside = np.linalg.norm(np.maximum(q, 0.0), axis=-1)
    inside = np.minimum(q.max(axis=-1), 0.0)
    return outside + inside - radius


def polyline(p, points, radii, k=0.05):
    """Smooth chain of round cones - lets a limb or ear follow a curve."""
    d = None
    for i in range(len(points) - 1):
        seg = round_cone(p, points[i], points[i + 1], radii[i], radii[i + 1])
        d = seg if d is None else smooth_union(d, seg, k)
    return d


# --------------------------------------------------------------------------
# space warps
# --------------------------------------------------------------------------

def squash(p, center, scale):
    """Return points warped into a scaled local space.

    Evaluate a primitive on the warped points and multiply the result by
    min(scale) to keep the field a conservative distance bound.
    """
    return (p - np.asarray(center, FLOAT)) / np.asarray(scale, FLOAT) + np.asarray(center, FLOAT)


# --------------------------------------------------------------------------
# smooth booleans
# --------------------------------------------------------------------------

def smooth_union(d1, d2, k):
    if k <= 0.0:
        return np.minimum(d1, d2)
    h = np.maximum(k - np.abs(d1 - d2), 0.0) / k
    return np.minimum(d1, d2) - h * h * k * 0.25


def smooth_subtract(base, cutter, k):
    """base minus cutter, with a rounded fillet along the seam."""
    if k <= 0.0:
        return np.maximum(base, -cutter)
    h = np.clip(0.5 - 0.5 * (base + cutter) / k, 0.0, 1.0)
    return (base * (1.0 - h) + (-cutter) * h) + k * h * (1.0 - h)


def smooth_intersect(d1, d2, k):
    if k <= 0.0:
        return np.maximum(d1, d2)
    h = np.clip(0.5 - 0.5 * (d2 - d1) / k, 0.0, 1.0)
    return (d2 * (1.0 - h) + d1 * h) + k * h * (1.0 - h)


def union(*ds):
    out = ds[0]
    for d in ds[1:]:
        out = np.minimum(out, d)
    return out


# --------------------------------------------------------------------------
# sampling helpers
# --------------------------------------------------------------------------

def sample_grid(fn, lo, hi, voxel):
    """Evaluate `fn` over an axis-aligned grid, one Z plane at a time so the
    field never has to exist as one huge point list."""
    lo = np.asarray(lo, FLOAT)
    hi = np.asarray(hi, FLOAT)
    dims = np.maximum(np.ceil((hi - lo) / voxel).astype(int) + 1, 2)

    xs = lo[0] + np.arange(dims[0], dtype=FLOAT) * voxel
    ys = lo[1] + np.arange(dims[1], dtype=FLOAT) * voxel
    zs = lo[2] + np.arange(dims[2], dtype=FLOAT) * voxel

    field = np.empty(tuple(dims), FLOAT)
    gx, gy = np.meshgrid(xs, ys, indexing='ij')
    plane = np.empty((dims[0], dims[1], 3), FLOAT)
    plane[..., 0] = gx
    plane[..., 1] = gy

    for i, z in enumerate(zs):
        plane[..., 2] = z
        field[:, :, i] = fn(plane.reshape(-1, 3)).reshape(dims[0], dims[1])
    return field, lo, voxel


def gradient_normals(fn, pts, eps=1e-3):
    """Exact surface normals straight from the field gradient."""
    n = np.empty_like(pts)
    for axis in range(3):
        off = np.zeros(3, FLOAT)
        off[axis] = eps
        n[:, axis] = fn(pts + off) - fn(pts - off)
    length = np.linalg.norm(n, axis=-1, keepdims=True)
    return n / np.maximum(length, 1e-12)


# ---------------------------------------------------------------------------
# export
# ---------------------------------------------------------------------------

def write_obj(path, verts, faces, normals, face_mat, names):
    """Write an OBJ whose faces are grouped under `usemtl` by material,
    so Blender imports them as separate material slots."""
    mtl_path = path.rsplit('.', 1)[0] + '.mtl'
    with open(mtl_path, 'w') as fh:
        for name in names:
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
                fh.write(f'usemtl {names[m]}\n')
                current = m
            block = faces[order[start:stop]] + 1
            np.savetxt(fh, np.repeat(block, 2, axis=1),
                       fmt='f %d//%d %d//%d %d//%d')
    return mtl_path


def _runs(sorted_vals):
    edges = np.flatnonzero(np.diff(sorted_vals)) + 1
    bounds = np.concatenate(([0], edges, [len(sorted_vals)]))
    return list(zip(bounds[:-1], bounds[1:]))
