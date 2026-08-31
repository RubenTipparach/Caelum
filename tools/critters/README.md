# SDF Critters

Two animals modelled the way [MagicaCSG](https://ephtracy.github.io/index.html?page=magicacsg)
works: no polygons are placed by hand. Each animal is one signed distance field
built from spheres, ellipsoids and tapered cones fused with a *smooth minimum*,
with cavities carved back out by smooth subtraction. The field is surfaced with
marching cubes and rendered in Blender.

| file | what it does |
| --- | --- |
| `sdf.py` | SDF primitives, smooth booleans, grid sampling, gradient normals, OBJ export |
| `studio.py` | shared Blender scene: shaders, shader-space masks, studio lighting, camera |
| `rabbit.py` / `render_rabbit.py` | the rabbit sculpt and its render |
| `cat.py` / `render_cat.py` | the cat sculpt, its rig, poses and animations |

`*.py` sculpts need `numpy` and `scikit-image`; the render scripts run inside
Blender's own Python and need nothing extra. Everything works headless.

## Running it

```sh
python3 rabbit.py --voxel 0.006 --out rabbit.obj
blender --background --python render_rabbit.py -- --obj rabbit.obj --out rabbit.png

python3 cat.py --voxel 0.008 --out cat.obj
blender --background --python render_cat.py -- --obj cat.obj --out cat --poses all
blender --background --python render_cat.py -- --obj cat.obj --save-blend cat.blend
```

Iterating: `--voxel 0.016` meshes in seconds and `--samples 24 --res-x 440
--res-y 380` previews in about ten. Blender's Workbench engine needs a GL
context and is unavailable headless, so preview with low-sample Cycles.

## The rabbit

Free-form: a rump and chest sphere blended into one mass, ears built as
`polyline` chains of round cones evaluated in a Y-squashed space so they come
out as paddles rather than tubes, and inner ears carved by smooth subtraction.

## The cat — built to be rigged

`JOINTS` in `cat.py` is the single source of truth. A bone runs from its
parent's position to its own, so the same table generates the sculpt *and* the
Blender armature and they line up by construction. Two things make it rig
cleanly:

- the cat stands in a neutral quadruped stance with the limbs clear of the
  body, so automatic weighting has an unambiguous nearest bone per vertex;
- limbs join the torso with a **small** blend radius. Fusing them with the wide
  radius used inside the body smears one mass across the shoulder and weights
  bleed between leg and torso.

Facial features are placed with `near('head', ...)` rather than in absolute
coordinates, so moving the head joint moves the whole face and proportions stay
safe to retune.

### Poses and animations

`POSES` holds bone rotations in degrees. The axis conventions were measured off
the rig rather than assumed — see the comment above `POSES` — and rotations
compound down a chain, so a 60 degree head drop is spread over several bones.
`spine1` is the root bone and turning it moves the whole cat, so poses leave it
alone.

`--save-blend` writes a .blend with the rigged cat, the studio lighting and all
six behaviours as NLA clips laid end to end, so pressing play walks through the
lot. Clip actions are named `cat_walk`, `cat_sleep` and so on. Prop and eye
visibility is keyed on those objects' own actions across the same timeline, and
the bowls are keyed to wherever the muzzle actually ends up rather than being
hand-placed.

## Things worth knowing

**Regions resolve in shader space, not on triangles.** The rabbit's belly, both
animals' eyes and noses and the cat's tuxedo markings are analytic shapes, so
`studio.shell_mask` rebuilds them as object-space masks in the shader. A
boundary tagged onto mesh faces can only follow triangle edges, which at full
resolution reads as a ragged, speckled seam. Only genuine geometric creases —
the carved inner ears, the tail — stay as mesh regions. Mind where a mask band
sits: a belly marking is a volume the surface passes through so its band
crosses 1.0, but an eye *is* the surface and sits at almost exactly 1.0, so its
band must be placed just outside the shell or the part dissolves into the fur.

**Eye sockets are pinned to one bone.** Automatic weighting blends the sockets
across head, neck and muzzle while the eyeballs are rigidly parented to the head
alone, so the socket deforms out from under the eyeball and it pops through the
skull. `lock_region_to_bone` pins the socket to the head bone — a skull does not
flex anyway.

**The iris is a cylinder, not a cap.** Stretched along the eye's viewing axis,
so the eye reads green from any angle. A cap only works head-on; from anywhere
else the eye turns into a pale ball of sclera. There are no eyelids, so the
sclera is dark rather than white.

**Narrowing a light's `spread` concentrates its beam**, by roughly
`1/(1-cos(spread/2))` — about 7x for the key. Energies in `studio.STUDIO_RIG`
are quoted at full 180 degree spread and scaled down by that factor, so
changing a spread means changing the energy with it.

**Ears only glow backlit if their outer surface is translucent too.** Tagging
just the inner face leaves the backlight dying in opaque fur, and the
subsurface radius has to be comparable to the ear's thickness.

**Marching cubes does not guarantee outward winding.** Faces are settled against
the analytic field gradient, which always points outward; normals come from that
same gradient, which is why the surfaces shade smoothly without subdivision.

Whiskers are Blender curves rather than part of the field: at any practical
voxel size they would be a couple of voxels across and break up.
