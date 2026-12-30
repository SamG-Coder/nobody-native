# Skin Vulkan smoke test

This standalone target exercises the native GPU helper with small independent
shaders. It checks buffer writes across dispatches and batch boundaries, a 3D
lookup, texture uploads, layer copies, mip views, scissoring, blend states and
readback. It does not evaluate the skin model or its visual fidelity.

From the repository root with MSVC, CMake and Vulkan SDK installed, run

```powershell
cmake -S tests/skin/gpu -B build-gpu-tests -A x64
cmake --build build-gpu-tests --config Release
ctest --test-dir build-gpu-tests -C Release --output-on-failure
```

To also check for synchronization hazards, run the following in a fresh
PowerShell session with the Khronos validation layer installed.

```powershell
$env:VK_INSTANCE_LAYERS = 'VK_LAYER_KHRONOS_validation'
$env:VK_LAYER_VALIDATE_SYNC = '1'
ctest --test-dir build-gpu-tests -C Release --verbose
```
