# Mouth material comparison

This optional test compares the C++ oral surfaces with the original WGSL
functions running on Vulkan. It has its own CMake build and stays outside the
main CTest suite. Run both commands from the repository root with a C++20
compiler, Node 24, Cargo, CMake 3.25 or newer, and the Vulkan SDK available.

```powershell
cmake -S tests/mouth/materials -B build/mouth-materials
cmake --build build/mouth-materials --config Release --target verify
```

All generated files go under the build directory. CMake copies the existing
skin shader tool's Cargo manifest and lock into that directory so both shader
compilers use the same Naga release. The first run may need to fetch its
locked dependencies.

## What the comparison covers

[reference.mjs](reference.mjs) runs the original TypeScript generator, writes
the untransformed mouth and tongue vertices and evaluates the uniforms for
ages 8, 24, 41, 58 and 90. It reads the four surface functions and their
noise helpers directly from [agiz.wgsl](../../../src/agiz/agiz.wgsl),
[yas.wgsl](../../../src/agiz/yas.wgsl) and
[temel.wgsl](../../../src/cizici/temel.wgsl). A compute entry point supplies
the same local coordinates, resting jaw, zero smile, full detail and
left-hand studio key used by [material.cpp](../../../native/mouth/material.cpp).

[compiler.rs](compiler.rs) translates the two compute modules to SPIR-V.
After validation with `spirv-val`, [compare.cpp](compare.cpp) runs the
modules through the project's Vulkan compute queue and compares the results
against the C++ functions. The oral check fails on a nonfinite value or
absolute error above `1e-4` in any colour, normal, roughness or F0 channel.
It compares samples before rasterization. Camera motion, shader interpolation
between vertices and scene lighting are outside this check.

## Lip detail diagnostic

The second report measures the differences between the C++ detail helpers
and the original [dudakboya.wgsl](../../../src/agiz/dudakboya.wgsl)
functions across the same ages, both lips and four texel footprints. The
sine-based hash amplifies small differences in floating-point range reduction
and fused arithmetic. The test reports those differences separately and
fails on nonfinite values. The rendered lip overlay runs on Vulkan, using
the GPU's implementation of the hash.

## Measured results

On a GeForce RTX 5080 using MSVC 19.51 and Vulkan SDK 1.4.357, all 268,720
oral samples passed. The largest absolute channel errors were 0.00000826 in
linear RGB, 0.00000942 in roughness, 0.00000119 in F0 and 0.0000284 in the
normal components.

The 524,280 lip samples showed mean absolute differences of 0.0255 for
`ince`, 0.0193–0.0265 for `yuzey`, 0.0760 for `cizgi` and 0.0868 for
`catlak`. These numbers measure the separate CPU helper functions. The
production lip overlay uses the original WGSL through Vulkan.
