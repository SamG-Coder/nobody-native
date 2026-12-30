# Nobody in EnglandRPG

The [C++20 generator](native/main.cpp) reconstructs the face from Nobody's original measurements. The [EnglandRPG integration](integration/EnglandRPG.patch) fits that head to the game's first loaded resident. It keeps the resident's body, clothing patterns, materials, animation, foot contacts and cloth simulation. The original WebGPU project stays in this repository as the numerical reference.

## Run locally

With the prepared files and binaries present, double-click [Nobody.cmd](Nobody.cmd) to see the resident in the Village. To choose a different view, open PowerShell 7 in the nobody-native directory and run one of these commands.

~~~powershell
.\Nobody.ps1
.\Nobody.ps1 -Mode ThirdPerson
.\Nobody.ps1 -Mode Capture
.\Nobody.ps1 -Mode Capture -Views portrait,body,stride -Frames 120 -Destination out/Review
.\Nobody.ps1 -Mode Walk -Destination out/Walk
.\Nobody.ps1 -Mode Studio
~~~

The default opens the Village facing the resident. ThirdPerson uses the game's player controller. Capture replays the game's Vulkan renderer without opening a window. Walk uses the same renderer and FFmpeg to record a silent 1920 × 1080 movie at 60 fps. It also leaves the raw frame stream in the destination for inspection. Allow 2.5 GB for the tested walk. Studio isolates the generated head in the [C++ Vulkan viewer](viewer/README.md).

The Village and Capture modes use the built game at `integration/EnglandRPG/target/release/englandrpg.exe`. They look for the prepared `out/holding/village.json` and its neighbouring `village.plants.json` inside that checkout, then in the sibling EnglandRPG checkout. Use `-Village` for another location. For the fitted character the search order is `-Resident`, the `NOBODY_RESIDENT` environment variable, a single absolute filename in `out/resident-path.txt`, then `people/second/resident.json` under the Village output directory. The launcher uses the DLSS runtime in that output directory's `dlss` unless `ENGLANDRPG_DLSS_DIR` is set.

### What the game loads

The tested pairing is the default 58-year-old Nobody head and EnglandRPG's `second` walking resident, body `english-146931`. His layers are short linen braies, a linen shirt, a blue wool cote, a leather girdle with an iron buckle, grey wool hose and waxed boots. The character export contains no clothes. The engine's original patterns and solver supply their shape and motion.

The loader aligns the ears in metres, converts Y-up to Z-up and removes the two overlapping head and shoulder surfaces. It joins the neck contours with seven intermediate rings, continues the native texture down the throat and preserves the UV boundary at the nape. It matches the colour of the shoulders to the neck and drops fibres rooted below the cut. The eyes, mouth and upper groom follow the head, and the lower neck and its fibres deform with the resident's skeleton. The 780-edge upper contour and the 4,398 connecting triangles were checked on this fitting at rest. The minimum gap from those triangles to the linen was 6.85 mm and to the wool was 11.2 mm. Changes to the body, pose or age need their own clearance checks. The game does not transfer the resident's original face controls, wounds or speech animation to Nobody.

The game still runs its existing Rust Vulkan renderer. Nobody's native C++ exporter supplies the character data. The change is opt-in via `--resident FILE --nobody FILE`. The usual game and resident remain available without this option.

## Build on Windows x64

Use Visual Studio C++ build tools with the Windows SDK and Ninja, CMake 3.25 or newer, Node 24 or newer, Cargo, Git and the Vulkan SDK with `glslc`, `glslangValidator` and `spirv-val`. The studio needs hardware ray queries. The tested game configuration uses an RTX 5080, NVIDIA DLSS and the game's prepared local assets.

~~~powershell
.\tools\build-native.cmd
.\build-native\nobody.exe --age 58 --output out/Resident.nobody
.\build-native\nobody.exe --inspect out/Resident.nobody
.\build-native\viewer\nobody_viewer.exe out/Resident.nobody --view portrait --width 940 --height 1120 --samples 256 --output out/Resident.png
~~~

The build extracts the original measurement tables, compiles the source shader functions to validated SPIR-V with Naga and embeds the results. Node and Cargo are build and test tools. The C++ executables run without the browser, JavaScript, shader source files or a running game. The native generator uses Vulkan to produce the skin, lip and age material data.

For age studies, `--age` uses the browser's display-age mapping and `--model-age` supplies its internal coordinate directly. Both accept 8 through 90. To export an expression at the original physical age of 58, pass the [action units](native/tissue/README.md) and solve time. Always choose a different output name for a study.

~~~powershell
.\build-native\nobody.exe --age 24 --output out/Younger.nobody
.\build-native\nobody.exe --age 58 --au 12=0.31 --au 6=0.08 --au 4=0.2 --seconds 0.35 --output out/Smile.nobody
.\Nobody.ps1 -Mode Studio -Character out/Smile.nobody
~~~

The optional [standalone body study](native/body/README.md) uses `--studio-body` and writes `out/Studio.nobody`. It exercises the original shirt algorithm separately. The game loader rejects this export to prevent a second body or costume from being layered on top of the resident.

### Prepare the engine

The setup script checks out [EnglandRPG commit 04c55994](https://github.com/SamG-Coder/EnglandRPG/commit/04c55994b4d56a8b4fc119bf2fb289603dd66779) from the [nobody-native branch](https://github.com/SamG-Coder/EnglandRPG/tree/nobody-native) in a separate directory. If you already prepared a checkout at [the base revision](https://github.com/SamG-Coder/EnglandRPG/tree/442add1f8b59ced84ba6c320650320e135a626d3), the script can apply the equivalent local patch there. Adjust the paths below for the installed SDK and prepared game data.

~~~powershell
.\tools\prepare-england.ps1
$env:DLSS_SDK = 'D:\SDKs\DLSS'
.\tools\prepare-england.ps1 -Build
$site = 'D:\EnglandRPG\out\holding\village.json'
$fit = 'D:\EnglandRPG\out\people\second\resident.json'
.\Nobody.ps1 -Mode Capture -Resident $fit -Village $site -Destination out/FirstRun
~~~

Use EnglandRPG's [build and asset instructions](https://github.com/SamG-Coder/EnglandRPG/blob/442add1f8b59ced84ba6c320650320e135a626d3/docs/running.md) and [resident preparation notes](https://github.com/SamG-Coder/EnglandRPG/blob/442add1f8b59ced84ba6c320650320e135a626d3/tools/people/README.md). The prepared Village, DLSS runtime and HumanGenProc resident pack stay local. The exact resident used for the captures depends on a local version of the exterior exporter. A public source checkout alone cannot regenerate that pack. Keep `tools/people/MODEL-CREDIT.txt` and the upstream model notices with any local copies.

After editing the isolated engine source, `node tools/england-patch.mjs` refreshes the patch and verifies that applying it to the pinned revision reproduces the intended tree. It uses a temporary index. The original EnglandRPG checkout, its assets and its Git index are left alone.

## Verification

The numerical tests execute both the native code and the original TypeScript. Enable the additional viewer and strand GPU checks from an x64 Visual Studio developer shell.

~~~powershell
cmake -S . -B build-native -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DNOBODY_HAIR_GPU_TEST=ON -DNOBODY_VIEWER_GPU_TEST=ON
cmake --build build-native --parallel 6
ctest --test-dir build-native --output-on-failure --parallel 3 --output-junit results.xml
~~~

On the tested Windows machine all 69 tests passed. The checks below cover different stages of the pipeline.

| Stage | Result and scope |
|---|---|
| [Head](native/head/README.md) | 38,150,743 values agreed bit for bit at internal ages 8, 16, 24, 41, 58, 74 and 90. These include original indices, coordinates, UVs, masks and landmarks before animation and fitting. |
| [Eyes](native/eyes/README.md) and [mouth](native/mouth/README.md) | The tests exercise iris and sclera textures, wet surfaces, lid placement, teeth, oral geometry, lip fit and materials. The oldest sclera's extrapolated negative channels are clamped at mesh export. |
| [Tissue](native/tissue/README.md) | The tests compare the original CPU solver, tissue topology, muscles, contacts and action units. The exported expression is one solved pose. |
| [Hair](native/hair/README.md) | Age-58 packing and root maps match the reference. GPU comparisons across ages and three camera framings check centres within 1 micrometre and radii within 0.05 micrometres. Mesh export uses a 350 mm frame height. |
| [Skin](native/skin/README.md) | The CPU atlas matches at upload precision. On common age-58 inputs the 99.9th percentile difference between Vulkan and WebGPU colour was 1 level per channel out of 255 inside the UV charts. Normal differences are larger around pores. |
| [Studio](viewer/README.md) | GPU tests check the view, colour, silhouette, resolution changes and sample accumulation. Studio and game lighting, scattering and hair visibility differ from WebGPU. |

Two full age-58 exports produced byte-identical mesh files. GPU pore placement varied between runs. In those two skin files 567 RGB channel bytes and 3,541 normal channel bytes differed across the two 4096² maps. The [skin comparison](native/skin/README.md) also records differences between repeated WebGPU runs. Pixel equality across the three renderers is not established.

To exercise the fitted character tests, set the paths before changing directories. Use the same resident as the capture.

~~~powershell
$env:ENGLANDRPG_NOBODY = (Resolve-Path out/Resident.nobody).Path
$env:ENGLANDRPG_RESIDENT = (Resolve-Path (Get-Content out/resident-path.txt -Raw).Trim()).Path
Push-Location integration/EnglandRPG
try { cargo test --locked --release scene::nobody -- --include-ignored --nocapture }
finally { Pop-Location }
~~~

Each capture directory contains the unedited final PNGs or `walk.mp4`, plus `route.json`, `frames/report.json` and `capture.json`. The manifest records the executable, mesh, material and resident hashes, retained parts, frame numbers or video length, reconstruction resolution and output hashes. Use `-Validate` to enable the engine's Vulkan validation layer for a replay.

Run `.\tools\verify-capture.ps1 out/Review` to compare each PNG with its original frame, or `.\tools\verify-capture.ps1 out/Walk` to decode and count the walk frames with FFprobe. Both commands check the loaded parts and the motion time at every frame. Add `-CheckSources` to verify all input hashes before rebuilding or regenerating the mesh.

## File contract and scope

Keep `Resident.nobody` and `Resident.skin` together. [The writer and reader](native/interchange.cpp) validate geometry budgets, index ranges, normal lengths, material values and lengths. The little-endian `NOBODY01` stream has a 32-bit mesh count, then material, vertex count and index count per mesh, each a 32-bit unsigned integer. Each vertex has 13 floats for position, normal, UV, linear RGB, roughness and F0. Triangle indices are 32-bit and mesh-local. `NBSKIN01` stores width and height followed by two RGBA8 planes containing sRGB reflectance and roughness, then tangent normals and packed film and oil.

The default export contains 14 meshes with 6,985,996 vertices and 9,902,681 triangles before the game fits the neck and converts hair. The original age-58 face surface accounts for 165,855 vertices and 329,984 triangles. The browser's live face pulling, blinking, changing gaze, weather, hair dryer, water, sound and interactive age slider remain in the original web application. The native build covers character generation, pose export, viewing and the game integration.
