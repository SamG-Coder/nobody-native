# Nobody hair

The C++ entry point is `nobody::addHair`. Pass the live head with its final lid pose. A separate age-58 head supplies the original follicle positions. Skin generation uses `hair::kokler` and `hair::kokHaritasi` with a pristine age-58 head. These paths share an immutable planting, cached for one head.

## How the streams fit together

| Native implementation | Original source | Purpose |
| --- | --- | --- |
| `plant.cpp` | `sayfa/kil_is.ts`, `kil/hazir.ts` | Use an unmodified head for scalp roots and the initial gaze for facial roots. |
| `fields.cpp`, `yon.cpp` | `kil/kok.ts`, `kil/yon.ts` | Interpolate the measured direction, length, density and pigment fields. |
| `seeding.cpp`, `candidates.cpp`, `kok.cpp`, `surface.cpp` | `kil/kok.ts` | Plant seeded candidates, reject neighbours and store each strand in its triangle's local frame. |
| `extras.cpp`, `brow.cpp`, `lashes.cpp`, `clump.cpp` | `kil/kok.ts`, `kil/kas.ts`, `goz/kirpik_olcu.ts`, `kil/tutam.ts` | Add regional strands, measured brows, lashes and strand clusters. |
| `strands.cpp`, `beard.cpp` | `kil/kok.ts`, `kil/sakal58.ts`, `kil/yakin.ts` | Preserve source ordering, random seeds and alternate close-up beard shapes. |
| `age/`, `age_shader/` | `kil/yas.ts`, `kil/kil.ts` | Generate extra young strands in C++ and run the original age compute kernel as SPIR-V in Vulkan. |
| `scalp.cpp`, `age_mask.cpp` | `kil/deri.ts`, `kil/yas.ts` | Root tint, optical depth and age-dependent masks. |
| `curve.cpp`, `lash_curve.cpp`, `colour.cpp` | `kil/kil.wgsl` | Evaluate curves and radii, orient lashes, generate vellus hairs and integrate fibre reflectance. |

The primary seed is 581967. Barycentric root weights, triangle indices, pigment, diameter and bend follow the original packed formats. Each original half-float store rounds to binary16. The near-detail table is kept in its own vector and reassembled in the source layout for tests.

At age 58 the program skips the age shader. The two batches contain 150,029 and 47,133 retained rows. They include zero-width eyebrow padding and rows intentionally suppressed by the hairline model. At other ages the source also supplies 181,857 supplemental rows. The age pass can turn rows on and off, adjust pigmentation, or change their shape without changing the base root order.

The age pass can reduce a strand's curvature to almost zero. The source divides both `sin(k*s)` and `1-cos(k*s)` by curvature `k`. A small absolute difference in trigonometric functions can move a knot by more than a hair's width. For age-adjusted strands below 1 inverse metre, C++ batches the angles and evaluates sine and cosine on the Vulkan device before placing the rings.

## Geometry and rendering

The original renderer draws strands in screen space. EnglandRPG receives geometry in metres. Every visible knot becomes a three-vertex ring. Its circumradius accounts for the engine's 0.827 conversion factor and its indices follow the engine's swept-sphere recognition order. The UV channels carry fibre pigment parameters for compatible shaders and the vertex colour carries integrated linear reflectance.

The exported mesh uses the 350 mm portrait framing for the original distance-dependent hair shapes. `hair::makeTubes` also accepts a different visible frame height in millimetres. The static export keeps the vellus field before screen-space culling. If a garment removes skin from a mapped head, the exported fibres are restricted to the remaining triangles. The retained triangle list must preserve source order. This check happens after generation, so trimming the shoulders leaves every facial strand in place.

The static mesh does not reevaluate distance, wind, wetness or the layered WebGPU coverage buffer when the game camera moves. EnglandRPG supplies lighting, visibility and shadows.

## Verification

Run from the repository root with Node 24, CMake, a C++20 compiler, Cargo and the Vulkan SDK. The build compiles the original age shader using a pinned Naga release. The TypeScript reference is only executed during shader preparation and tests.

```powershell
cmake -S . -B build -DBUILD_TESTING=ON -DNOBODY_HAIR_GPU_TEST=ON
cmake --build build --config Release --target nobody_hair_parity nobody_hair_curve_test nobody_hair_pipeline nobody_hair_age_parity nobody_hair_age_shader_test nobody_hair_gpu
ctest --test-dir build -C Release -R "^hair_" --output-on-failure -V
```

The reference fixture computes fresh TypeScript buffers from the original head and camera. The packing tests compare every stored value. The pipeline test separately checks native head generation and planting, then exercises the age-dependent mesh and pigmentation.

The optional GPU tests compare reconstructed ring centres and radii with source WGSL expressions at 350, 128 and 80 mm. The acceptance limits are 1 micrometre for the centre and 0.05 micrometres for radius. The probe keeps the planting head fixed and varies the strand age and camera framing. The pipeline test also checks finite geometry on the actual age-specific heads.

The original age-58 root maps and the two age masks are byte-exact. The optional map probe compares the C++ age-dependent blend with `kokYas` and `tauYas` on Vulkan. The CPU uses floating-point bilinear interpolation and the GPU uses a filtering sampler. The resulting RGBA8 values can differ by one step out of 255. These tests measure geometry, packing and map agreement. They do not establish pixel equality between EnglandRPG and the web renderer.
