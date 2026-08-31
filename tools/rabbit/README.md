# SDF Rabbit

A rabbit modelled the way [MagicaCSG](https://ephtracy.github.io/index.html?page=magicacsg)
works: no polygons are placed by hand. The whole animal is one signed distance
field built from spheres, ellipsoids and tapered cones fused with a *smooth
minimum*, with the ear cavities carved back out by a smooth subtraction. The
field is surfaced with marching cubes and rendered in Blender.

![render](render.png)

## Files

| file | what it does |
| --- | --- |
| `sdf.py` | SDF primitives, smooth booleans, grid sampling, gradient normals |
| `rabbit.py` | the rabbit itself; meshes it and writes a tagged OBJ |
| `render.py` | Blender scene: materials, studio lighting, whiskers, camera |

## Running it

```sh
python3 rabbit.py --voxel 0.006 --out rabbit.obj
blender --background --python render.py -- --obj rabbit.obj --out render.png
```

`rabbit.py` needs `numpy` and `scikit-image`. `render.py` runs inside Blender's
own Python, so it needs nothing extra. Both work headless.

Useful flags while iterating: `--voxel 0.016` meshes in about five seconds, and
`--samples 32 --res-x 460 --res-y 550` renders a preview in about fifteen.
Blender's Workbench engine needs a GL context and so is unavailable headless —
use low-sample Cycles for previews instead.

## How the model is put together

`body()` in `rabbit.py` is the whole sculpt, read top to bottom:

- **Torso** — a rump sphere and a chest sphere smooth-unioned with a wide
  radius (`k=0.34`), which is what gives the sitting posture its single
  continuous mass rather than two visible lumps.
- **Ears** — each ear is a `polyline` of round cones following four control
  points, so it curves instead of sticking out straight. The whole ear field is
  evaluated in a space squashed to 52% in Y, turning the tubes into paddles.
  The two ears use deliberately different control points: the right one leans
  back and out, which stops the silhouette reading as a mirrored decal.
- **Inner ears** — the same polyline at 60% radius, nudged forward, then
  `smooth_subtract`ed to carve the concave front face of each ear.
- **Face** — muzzle, brow and cheek spheres blended into the head; eyes and
  nose unioned with a small radius so they sit proud of the fur; a thin capsule
  subtracted under the nose for the philtrum groove.

### Materials

There is one mesh, so parts are tagged rather than modelled separately.
`MATERIALS` lists regions in priority order and `classify()` assigns each
vertex to the first region that claims it:

- a **surface** region claims vertices lying on its own surface (`|d| < tol`) —
  eyes, nose, and the carved inner ear;
- a **volume** region claims any vertex inside it (`d < 0`) — the outer ear, and
  the belly, which is not part of the shape at all and exists only to repaint
  the chest fur lighter.

Small features are listed first so they out-rank the fur they sit in. Each face
then takes the material its three corners most agree on, and faces are written
to the OBJ grouped under `usemtl` so Blender imports them as separate slots.

Marching cubes does not guarantee outward-facing winding, so `build()` settles
each face against the analytic field gradient, which always points outward.
Normals come from that same gradient rather than from the mesh, which is why
the surface shades smoothly without any subdivision.

### Lighting

Four-light studio setup on a procedural infinity cove, plus a soft pool thrown
on the backdrop so a dark animal separates from a dark background. Two notes
that cost the most tuning time:

- **Ear glow.** The ears only light up from behind if the *outer* surface is
  translucent too, which is what the `EarOuter` region is for — tagging just
  the inner face leaves the backlight dying in opaque fur. The subsurface
  radius has to be comparable to the ear's thickness (`subsurface_scale` around
  0.2) or the light never makes it through.
- **Light energies.** Narrowing an area light's `spread` concentrates its beam,
  by roughly `1/(1-cos(spread/2))` — about 7x for the key. Energies in
  `add_lights()` are quoted at full 180° spread and scaled down by that factor,
  so changing a spread means changing the energy with it.

Whiskers are Blender curves rather than part of the field: at any practical
voxel size they would be a couple of voxels across and break up.
