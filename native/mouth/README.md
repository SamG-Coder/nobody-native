# Mouth

The C++ generator works in the original head frame in millimetres. The draw
meshes use metres. The two calls `addMouth` and `adaptLips` are separate so
the rest positions used for fitting stay available.

## Geometry

* [arch.cpp](arch.cpp) and [teeth.cpp](teeth.cpp) reproduce the seeded
  parameters, occlusal profile, individual crowns, wear and collision search
  in [dis.ts](../../src/agiz/dis.ts). Each tooth has its own local axes,
  geometry and contact solution.
* [soft.cpp](soft.cpp) rasterizes both sides of those crowns in arch
  coordinates. It uses the resulting depth fields to construct the gums,
  palate, uvula, throat, mouth floor and retromolar folds.
* [tongue.cpp](tongue.cpp) implements [dil.ts](../../src/agiz/dil.ts).
  The last ring contracts to a point after triangulation, as in the source.
  The upper, lower and tongue vertex arrays preserve all 16 source channels
  until conversion to the engine's vertex format.
* [age.cpp](age.cpp) fits the 58-year-old rest mouth to the chosen head,
  applies the age model, and computes tooth visibility from 32 sections
  through the inner lip curves. For a posed 58-year-old, pass the solver's
  row-major 3×4 jaw transform to `addMouth`. The same jaw weights move the
  lower teeth, tongue and soft tissues. `removeMouthRidge` strips the proxy
  from an open-mouth draw mesh using the rule in
  [sirt.ts](../../src/agiz/sirt.ts). Leave the physical cage intact.
* [lips.cpp](lips.cpp) welds chart copies, measures geodesic distances to
  the lip margin and implements lip closure, both contour corrections and
  the upper-incisor limit. It computes the requested age directly. The
  browser can also interpolate a cached set of previously visited ages.

## Colour and light

[material.cpp](material.cpp) evaluates the original tooth, gum, tongue and
mucosal material functions at each vertex. It uses the full-detail footprint
and a fixed key-light direction to generate diffuse reflectance, normal,
roughness and F0. EnglandRPG then lights the surfaces in the scene.

[lip_data.cpp](lip_data.cpp) reconstructs the colour and gain uniforms.
[lip_paint.cpp](lip_paint.cpp) rasterizes the lip triangles into the mapped
skin atlas, supplies texture-space derivatives and applies the multiplicative
overlay in linear light. The open-jaw pass follows the original
`sirt.ts` membrane mask and blends wet mucosal colour and roughness onto the
existing inner cheek triangles. At rest this pass is disabled, preserving
the original roughness byte. The separate normal map is preserved.
The Vulkan kernel uses a front view in the lip frame for view-dependent terms.
The C++ reference functions are retained for comparison. The sine-based
noise in the reference can produce different fine marks across processors.

Rendering a static pose fixes the footprint, light-dependent pigment terms
and the lip overlay when the asset is generated. The original browser
re-evaluates them per screen fragment. Engine lighting, specular reflections,
animation, salivation and the interactive licking pass are outside these
material comparisons.

## Tests

Build the test targets and run

```powershell
ctest --test-dir build-native -R mouth -V
```

[parity.mjs](../../tests/mouth/parity.mjs) runs the TypeScript reference at
ages 8, 24, 58 and 90. It compares every generated raw vertex attribute,
both index streams, six tongue poses, seven age buffers and the lip uniforms
at each half-year. Index comparisons are exact. Float comparisons report
the maximum absolute difference and count of differing values.

[placement.cpp](../../tests/mouth/placement.cpp) checks integrated native
exports at each reference age and in a 15-degree jaw pose, validates the
material and geometry ranges and tests lip overlay and wet membrane coverage.

The [optional Vulkan comparison](../../tests/mouth/materials/README.md)
compares the C++ material equations against the original WGSL functions.
