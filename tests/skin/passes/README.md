# Checking skin generation

The `skin_pass_parity` CTest target runs the original TypeScript worker in
Node 24, including the original head and both hair jobs. It compares every
draw and compute dispatch recorded during the age 58 bake with the C++ pass
scheduler, along with the uniform and upload checksums. The recorder supplies
the same known pore counter to both schedulers to isolate command planning.
The application never reads these test files.

## Comparing the actual GPU outputs

This optional test needs a WebGPU adapter and a Vulkan device. The WebGPU
side runs the original shader sources through Dawn and shares the static
material export shader with Vulkan. The native probe consumes the same worker
buffers to isolate GPU differences. Both produce 4096 × 4096 material maps.

From the repository root on Windows, after configuring the CMake build with
tests enabled, run the following commands.

```powershell
cmake --build build --config Release --target skin_material_probe
npm install --prefix build/skin-node --ignore-scripts --no-audit --no-fund --no-save webgpu@0.6.2
node --experimental-transform-types tests/skin/passes/oracle.mjs --out build/skin-webgpu --webgpu build/skin-node/node_modules/webgpu/index.js
./build/tests/skin/Release/skin_material_probe.exe build/skin-webgpu build/skin-vulkan
node tests/skin/passes/compare.mjs build/skin-webgpu build/skin-vulkan
```

The executable location depends on the CMake generator. The WebGPU oracle
uses the original full-size maps, deferring background preparation of the
other age layers. The unsigned upload view preserves the half-float bytes
when using the Node binding. The command recorder runs after GPU extraction.

The comparison reports absolute channel errors across all texels and again
for texel centres inside a UV triangle. RGB and roughness use 8-bit units,
as do the three tangent normal components. Oil and film use 4-bit units.
F0 is a unitless linear reflectance sampled at the original vertices. These
figures compare static material generation. Lighting and the engine's final
image are outside this test.

## Age 58 measurements

On an RTX 5080 with driver 32.0.16.1664, Node 24.19 and Dawn 0.6.2 using
D3D12, the host command check matched 294 records including 132 dispatches and
145 draws. The real GPU comparison used identical TypeScript worker inputs
and the same export shader on both backends. The WebGPU run counted 592,372
nodes and the Vulkan run counted 592,371. Both counted 436,793 visible pores.

The following errors apply to 15,674,804 covered texels of the 4096² maps.

| Channel | Exact | Mean absolute error | 99.9th percentile | Maximum |
| --- | ---: | ---: | ---: | ---: |
| Red | 97.91% | 0.0210 | 1 | 3 |
| Green | 97.43% | 0.0258 | 1 | 5 |
| Blue | 97.40% | 0.0261 | 1 | 4 |
| Roughness | 97.19% | 0.0313 | 2 | 15 |
| Normal X | 96.84% | 0.0891 | 10 | 100 |
| Normal Y | 96.39% | 0.1106 | 12 | 72 |
| Normal Z | 98.25% | 0.0378 | 6 | 36 |
| Oil | 99.24% | 0.0076 | 1 | 2 |
| Film | 99.996% | 0.000044 | 0 | 1 |

Including unused texels raises the largest RGB channel error to 106 and
the largest normal channel error to 128. Across 165,855 vertices the mean
absolute F0 error was 0.0000381 and the maximum was 0.01122.

A second WebGPU run with the same recorded uploads and commands counted
592,374 nodes. It also differed from the first by up to 66 normal channel
units at individual covered texels. GPU output varies between runs and
the cross-backend differences extend beyond that variation.
