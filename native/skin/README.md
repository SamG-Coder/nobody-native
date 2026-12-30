# Nobody skin in Vulkan

`makeSkin` generates surface properties for the selected head. It starts with the undeformed 58-year-old mesh because the source registers all ages to that surface. Each run decodes the original measurements and plants the hair roots. It needs no photographs, saved maps, browser or JavaScript runtime.

1. [The C++ atlas](atlas/README.md) rasterizes the UV chart, computes the local metric, traces the folds and prepares the pigment and relief fields. [Extra surface details](extra/) include the eye grids, ear marks and crease network.
2. [The Vulkan passes](passes.cpp) place pores and build the Gabriel graph, then draw four overlapping wrinkle tiles, skin relief, eye details, colour and mipmaps. [Age layers](ages/) implement the additional maps and measurements for ages 8, 24 and 90.
3. [The spectral model](spectrum.cpp) integrates 31 wavelengths and produces the original 64 × 64 × 4 binary16 lookup for melanin, blood and oxygenation. [The material shader](extract.wgsl) calls the original `deri` function at a texel footprint of 1/4096 UV and reads this lookup and the hair pigmentation map.
4. [The exporter](extract.cpp) computes the 4096² planes in bands of 128 rows. The first plane contains sRGB diffuse reflectance and perceptual roughness. The second contains a tangent normal in RGB and two four-bit values in alpha, film in the upper nibble and oil in the lower nibble. The mesh stores F0 per vertex. A zero normal in a gap between UV islands is padded with the flat tangent normal.

The browser shaders compute viewing-angle and distance effects as the camera moves. Export fixes the UV footprint and rest strain, takes the geometric mean of the two GGX roughness axes and samples F0 at the mesh UVs. The game supplies its own lights, visibility and transport. These checks cover material generation before any separate lip pass, expression changes, game shading or tone mapping.

## What was checked

The reference is Nobody revision `285b40c`. Tests ran on Windows with MSVC x64, strict floating point, Node 24 and an NVIDIA GeForce RTX 5080. The recorded Dawn backend was D3D12, driver 32.0.16.1664. Vulkan validation with synchronization checks reported no errors in the full age-58 material run.

* **Independent CPU generators.** The C++ head and atlas and the original TypeScript head and atlas agreed exactly on 26,585,231 of 26,585,755 scalar values. The other 524 internal double-precision curve coordinates differed by at most 1.14 × 10⁻¹³ mm. All coordinates matched after the same float32 conversion used for upload. All 65,536 spectral lookup channels matched at both float32 and binary16 precision.
* **Commands.** The pass recorder compared 294 records, including 132 compute dispatches and 145 draws. It supplied a common pore count for this scheduling test. The two actual GPU runs below counted pores independently.
* **Shaders.** The source parity test compared the C++ build's shader inputs against the original full-length TypeScript builders, using `pisirMetni(true, {}, false)` and `deriKod(0)`. Naga translates the WGSL to SPIR-V at build time. Each entry point is checked by `spirv-val`. The browser startup code also has a shorter spelling of the bake shaders.

### WebGPU and Vulkan material comparison

For this test both programs consumed the same original age-58 worker buffers and the same 197,162 roots. Both used the worker's unmodified hair pigmentation map, before the live application's forelock adjustment. The WebGPU run used the original TypeScript GPU scheduler and shaders with Dawn. The C++ run used its Vulkan scheduler and SPIR-V. Both used the same [static extraction WGSL](extract.wgsl). This isolates GPU differences from the independent CPU comparison above.

The following measurements cover **15,674,804 texel centres inside head UV triangles** out of 16,777,216 texels. Errors are absolute differences in encoded channel values, out of 255 for RGB, roughness and normal components or 15 for oil and film.

| Channel | Identical | 99th percentile | 99.9th percentile | Maximum |
|---|---:|---:|---:|---:|
| Red | 97.9129% | 1 | 1 | 3 |
| Green | 97.4307% | 1 | 1 | 5 |
| Blue | 97.4047% | 1 | 1 | 4 |
| Roughness | 97.1941% | 1 | 2 | 15 |
| Normal X | 96.8373% | 3 | 10 | 100 |
| Normal Y | 96.3870% | 4 | 12 | 72 |
| Normal Z | 98.2549% | 1 | 6 | 36 |
| Oil | 99.2429% | 0 | 1 | 2 |
| Film | 99.9956% | 0 | 0 | 1 |

Across 165,855 vertices the mean absolute F0 error was 0.00003813 and the maximum was 0.01122. The comparison tool also reports the complete atlas. Including unused UV gaps increased the largest colour difference to 106 levels and the largest normal difference to 128 levels.

**The GPU results differ slightly between runs.** Both backends counted 436,793 pores in the comparison above. WebGPU counted 592,372 nodes and Vulkan 592,371. Another WebGPU run on the same input counted 592,373 nodes and 436,797 pores. In [the original scattering shader](../../src/doku/uret.wgsl), candidate cells four apart in one dispatch can read each other at the outer edge of the search. This permits different insertion orders. Compiler arithmetic and filtering also differ across APIs. The table records one run.

### Independent workers, same Vulkan backend

In a second test the original TypeScript and native C++ workers independently generated the full head, skin and hair inputs, including the forelock pigmentation adjustment. Both sets of inputs went through the same Vulkan pipeline. The comparison found 37 differing values among the 47,024,412 covered RGB channel values, 18 differing roughness values and 2,962 differing normal components. The maximum normal component difference was 100 levels. Oil, film and all 165,855 F0 values matched. This pair of runs counted 436,793 and 436,795 pores respectively.

The separate `skin_age_material` probe checked the Vulkan age passes at 8, 15.25, 24, 45 and 90. One series held the age-58 worker inputs and root pigmentation constant. A second series used the C++ head generator and the age-dependent root pigment maps. All 83,886,080 stored normals in each series faced outward with unit length within 8-bit quantization. This probe checks map validity and variation. The WebGPU comparison above covers age 58 only.

## Reproduce the checks

From the repository root with Node 24, Cargo, CMake, the Vulkan SDK and MSVC installed, build the test suite and run the skin tests.

```powershell
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build --config Release
ctest --test-dir build -C Release -R '^skin_' --output-on-failure
```

For the full GPU comparison use the [Dawn and Vulkan commands](../../tests/skin/passes/README.md). The optional Node WebGPU package is used only by that test. With a Visual Studio multi-configuration build the following additional check regenerates the age-58 head, hair and skin twice, first from the TypeScript workers and then entirely in C++. Both runs use Vulkan, including the same age-58 forelock adjustment. A single-configuration build places the executable one directory higher.

```powershell
$env:VK_INSTANCE_LAYERS = 'VK_LAYER_KHRONOS_validation'
$env:VK_LAYER_VALIDATE_SYNC = '1'
node tests/skin/material-parity.mjs build/tests/skin/Release/skin_material_probe.exe build/skin-check
```

The extra argument keeps the raw reference inputs and both pairs of RGBA planes available for inspection. Omit it to use a temporary directory.

The first age check below reuses the worker inputs. The second generates every input in C++.

```powershell
cmake --build build --config Release --target skin_age_material
./build/tests/skin/ages/Release/skin_age_material.exe build/skin-check/inputs
./build/tests/skin/ages/Release/skin_age_material.exe --native
```
