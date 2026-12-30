# Head skin atlas

`fillAtlas` implements the full-resolution CPU stage of [deriVeri](../../../src/doku/deri.ts) for the original ADAM head. Call it with the age-58 rest mesh before moving the lids or jaw. The source prepares this data once, then applies other ages in later passes.

| C++ | Source | Function |
|---|---|---|
| `basta.cpp`, `vadi.cpp` | `doku/basta.ts` | Rasterize the head in the 400 mm UV square. Trace concave folds and interpolate the surface metric, region weights, landmarks, beard, mucosa and lip boundaries. |
| `bolge.cpp` | `doku/bolge.ts`, `ten.ts`, `parlak.ts`, `yasboya.ts` | Region controls, age factors, pigment maps, shine and wrinkle onset. |
| `ogrencikur.cpp` | `doku/ogrencikur.ts` | Decode the spline grids, height strokes, pigment spots, ear samples and neck directions. |
| `kirisik*.cpp`, `atlas_spots.cpp` | `doku/kirisik.ts` | Generate the seeded wrinkle, vessel, scar and spot records. |
| `deri.cpp` | `doku/deri.ts` | Fit the measured grids, combine surface and regional controls and prepare the Vulkan inputs. |

The build scripts `curves.mjs` and `ogrenci-tables.mjs` extract literal measurements only. The C++ generator decodes and evaluates the measurements on the generated geometry. The optional flat patch, light mode and other-person branches of the browser tooling are outside this path.

The 512 × 512 planes in `P` and `B` use four half-precision components per texel and have eight and five layers respectively. `Y` contains the eight quantized parameter tiles for the renderer. All three outputs are layer-major, with X varying fastest. The 96 × 96 grid in `ogr.izgara` has four RGBA float layers. `tablo` maps each 32 × 32 cell tile to a one-based slot, with zero meaning no detailed cell data.

## Verification

From the repository root, use a build configured with `BUILD_TESTING=ON` and a Node version with TypeScript stripping and Float16Array support.

```powershell
cmake --build build --config Release --target skin_atlas_dump
ctest --test-dir build -C Release -R '^skin_atlas_parity$' --output-on-failure
```

The test runs the original TypeScript and native C++ head generators independently and compares 22 fields. Every packed plane, index, UV and float32 sample must match exactly. The curve coordinates allow 2 × 10⁻¹² absolute error at double precision for host math library differences, with an additional bitwise comparison after the float32 conversion used for GPU upload. The test stops at the CPU data passed to Vulkan.
