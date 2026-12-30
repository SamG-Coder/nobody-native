# Nobody Vulkan studio

This viewer renders the meshes from the C++ generator. The same `.nobody` file and adjacent `.skin` file also feed EnglandRPG. The studio has its own Vulkan pipeline for lighting close-ups and inspecting the full character. It uses no browser, image reference or offline scene conversion.

## Build and run on Windows

Use the [native build instructions](../NATIVE.md) and a Vulkan 1.2 or newer graphics driver with hardware ray queries. The executable requires `VK_KHR_acceleration_structure`, `VK_KHR_deferred_host_operations` and `VK_KHR_ray_query`. The Vulkan SDK compiles the shaders to SPIR-V during the build. The executable embeds the shaders.

From the repository root, after generating `out\Resident.nobody` and `out\Resident.skin`, run the following in PowerShell.

```powershell
.\tools\build-native.cmd --target nobody_viewer
.\build-native\viewer\nobody_viewer.exe .\out\Resident.nobody
```

Drag to orbit, right-drag or middle-drag to pan and scroll to zoom. Arrow keys orbit. **+** and **−** change the zoom. **Home** or **0** restores the starting camera. **1**, **2**, **3** and **4** select portrait, front, profile and full body. **S** saves a PNG and **Esc** closes the window. Progressive sampling begins again after each camera movement. Windows displays the resolved Vulkan frame using a bitmap readback.

For a fixed camera and PNG output without opening a window, run one of these commands. The output directory must already exist.

```powershell
$studio = '.\build-native\viewer\nobody_viewer.exe'
& $studio .\out\Resident.nobody --view portrait --width 1080 --height 1350 --samples 256 --output .\out\Portrait.png
& $studio .\out\Resident.nobody --view profile --yaw 70 --width 1200 --height 1200 --samples 128 --output .\out\Profile.png
# Optional independent body study. Use Nobody.ps1 -Mode Capture for the EnglandRPG outfit.
.\build-native\nobody.exe --studio-body
& $studio .\out\Studio.nobody --view body --width 1024 --height 1800 --samples 128 --output .\out\Body.png
```

The camera uses metres. The coordinate origin sits midway between the ear canals. Positive Y points up and positive Z points out of the face. The initial camera follows [kamera.ts](../src/sayfa/kamera.ts) with a 16° yaw, 3° pitch and a 1.5 m distance. `--target X Y Z`, `--frame-height M`, `--distance M`, `--focus M`, `--aperture M`, `--yaw D`, `--pitch D` and `--exposure F` override the view. Use `--aperture 0` for a pinhole comparison. Only the added full-body view expands the softboxes and extends the backdrop to the ground, where it receives cast shadows.

## Rendering and parity

The viewer consumes the supplied vertex order, UV charts, triangle topology, strand rings and optical surfaces. It builds a separate acceleration structure for opaque surfaces, the eye caps and hair. Each sample traces the pixel and aperture, samples all three softboxes and estimates one diffuse bounce. [light.glsl](shaders/light.glsl) carries over the original camera-relative light placement, spectral intensity calibration, strip flag, skin reflection lobes and hair scattering. [ear.hpp](ear.hpp) computes transmission and ear thickness from the native head labels and the loaded positions. [caustic.hpp](caustic.hpp) computes the 64 × 64 × 16 refracted irradiance and entry-point table. [caustic.glsl](shaders/caustic.glsl) uses it to trace from each eye to its lights.

The rendering methods differ from WebGPU in several places. In particular the studio uses hardware ray queries and triangle strands. The original uses a shadow atlas and a compute hair rasterizer. [post.comp](shaders/post.comp) runs seven diffusion profiles in visible screen space with the original reference blood fraction 0.02, followed by five levels of bloom, camera response, sharpening and dither. The source uses texture-space diffusion and a varying blood fraction. The iris response is calibrated to the 58-year-old. The viewer shows the exported pose. It does not simulate the browser's live controls, water, air, sound or age slider. These distinctions affect pixels even where the source buffers compare exactly.

## Tests

From an x64 Visual Studio Developer PowerShell with Ninja and Node 24 on the path, enable the Vulkan test when configuring the main build.

```powershell
cmake -S . -B build-native -G Ninja -DCMAKE_BUILD_TYPE=Release -DNOBODY_VIEWER_GPU_TEST=ON
cmake --build build-native --target nobody_viewer nobody_studio_check nobody_ear_dump nobody_caustic_dump
ctest --test-dir build-native -R viewer_ --output-on-failure
```

The ear and caustic tests generate independent TypeScript results for comparison with the C++ arrays. The GPU test renders the native head with a calibration texture. It checks the camera, colour channels and silhouette, resizes the targets and compares a split sample sequence with an uninterrupted one. `viewer_help` tests command-line startup without requiring a GPU.
