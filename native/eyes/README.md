# Eyes

Start from a fresh `Kafa` at the desired age. Keep the unposed coordinates
available for comparing the head with TypeScript and for seeding hair.

```cpp
auto face = nobody::kafaKur(age);
nobody::eyes::pose::poseLids(face, age);
// Use face.konum for the visible head and hair attachment.
nobody::addEyes(scene, face, age);
```

The two outer eyelid contours required by the wet lining are generated
by the pose calculation. Apply it once. The hair worker uses a different
initial gaze. Compute that pose on a separate copy of the age-58 head with
`poseLids(copy, 58, true)`.

For an age-58 expression, start from the tissue solver's output. Keep the
original resting head to calculate the muscle displacement and use
`poseLids(live, original, pose.squint, pose.closed, pose.raised)`.
This overload applies the lid closure correction and retracts the globe
as each eye closes. The optical axis stays tied to the resting socket.
The source exposes AU5 as a normalized request. The native pose maps it
to the travel fractions in `src/fizik/au.ts`, scaling with eye opening.

## Geometry and shading

All optical calculations use local millimetres. Positions enter the scene in
metres after applying the gaze matrix and the corresponding eye centre. The
material order is left substrate and shell, right substrate and shell, then
the lining meshes.

The source draws an analytic corneal surface and marches a refracted ray
through a height field in a fragment shader. The native scene expresses those
surfaces as triangles for Vulkan ray queries. The anterior surface follows
the source conic and its smooth union with the sclera. The iris mesh inverts
the shader's polar coordinates, uses the generated height and normal gradients,
and retains the recessed pupil. The cap and substrate meet on a shared rim.
Use an air-to-aqueous interface with index 1.336. There is no second interface
between the front and the iris.

The procedural iris and vessel maps include the original mip chains.
The mesh stores sampled reflectance per vertex. This limits the finest visible
detail to the tessellation. The soft limbus uses an optical-axis projection,
and the transparent lining uses clipped contours and precomposed diffuse
reflectance. EnglandRPG traces its own camera rays and direct light through
the cornea. Its lighting, shadows and reflections differ from the WebGPU
studio. Each export uses a fixed gaze and pose. The browser's cursor tracking
and autonomous blink controller are outside this path.

## Verification

With testing enabled, build the test targets and run
`ctest --test-dir build -C Release -R 'iris_parity|sclera_parity|optics_parity|eye_mesh|lids_parity|eyes_pose_parity' --output-on-failure`.
The oracle tests use Node 24 to evaluate the original TypeScript. They check
iris and vessel mip levels, age and surface parameters, Snell refraction,
lid grids and facial positions. The mesh test separately checks topology,
rim closure, corneal winding, vertex location, colour and unit normals.
