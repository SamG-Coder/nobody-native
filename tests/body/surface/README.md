# Shirt surface parity

This test needs Node 24, CMake, C++20, Rust with Cargo and a Vulkan 1.1 device supporting six storage buffers per compute stage. Cargo uses the pinned Naga and Ash versions in the test lockfile. The first run needs those crates in the local cache or access to the Cargo registry.

From the repository root, in a build with testing enabled, run

```powershell
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build --config Release --target nobody_body_surface
ctest --test-dir build -C Release -R body_surface_parity -V
```

The Node script runs the original TypeScript template and garment solver, then prepares the buffers used by the original `src/giysi/yuzey.wgsl`. The Rust test runner compiles that compute entry point to SPIR-V and runs it on Vulkan. The C++ check uses the same TypeScript control grid and body field so that the test isolates the fine shirt surface from upstream errors. The field and solver have their own comparisons.

The test compares every triangle index and all 82,818 positions at each key age. The camera is straight ahead, the cloth is dry and at rest, and the head transform is identity. Floating-point shader math can differ across devices, so Euclidean position error is bounded at 5 µm maximum and 0.25 µm RMS. The flat pattern coordinates must match within 0.00001 mm. The scene validator checks normal lengths and material ranges. The test does not compare pixels, lighting, animation or view-dependent material filtering.
