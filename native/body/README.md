# Body and clothing

The portrait in Nobody ends at an open shirt pattern over a head, neck and shoulders. The field under the shirt describes the chest and part of the upper arms for fitting. Everything below this uses new measurements. Lengths in the pattern and body code are in millimetres. The exported geometry is in metres, with positive Y up and positive Z forward.

## Reference path

The C++ functions retain the original names to make comparisons with [src/giysi](../../src/giysi) straightforward.

* `beden.cpp` selects the connected shoulder surface and builds a 384 × 192 radial distance and normal field. It includes the child variant and the update for moving skin.
* `kalip.cpp` and `oturt.cpp` implement the flat pattern, five stages of constrained draping, friction and harmonic collar adjustment. `dik(k58)` uses the original T-shirt, including the source's seed and stretch. `visible.cpp` uses that exact fit to trim the displayed neck and shoulder triangles. All head vertices remain in their original order.
* `yuzey.cpp` evaluates the fine surface with the cubic basis and collision correction from the shader. Its default portrait mode evaluates the dry knit and yarn material. The reference tests run the original compute shader on Vulkan and compare positions and connectivity before the shirt is extended.

## Optional standalone study

Only `--studio-body` includes these experimental meshes. The default village export keeps the head intact. EnglandRPG fits that head to its existing resident and uses the resident's own garments and cloth simulation.

`assembly.cpp` disables the initial crumpling and wear stretch on the standalone pattern. The export skips portrait shading perturbations. `shirt.cpp` separates the open pattern into a trunk and two sleeves, sews shared underarm vertices and relaxes the joins. The exported normals come from the geometry. Shirt and trouser seams, collar and turned hems remain part of the cut.

The study shirt is a single mesh of 143,568 vertices with the following zero-based row-major layout.

| First vertex | Rows | Columns | Piece |
| ---: | ---: | ---: | --- |
| 0 | 122 | 642 | Original collar and yoke, with duplicated columns 0 and 641, 384 and 385 |
| 78,324 | 7 | 642 | Inner lining embedded in the collar |
| 82,818 | 2 | 39 | Shared underarm edges |
| 82,896 | 104 | 448 | Trunk including hem |
| 129,488 | 40 | 176 | Left sleeve including cuff |
| 136,528 | 40 | 176 | Right sleeve including cuff |

`arms.cpp` builds a continuous cage for each arm, palm and five fingers. The arm pigments use the skin module's spectral model. `legs.cpp` places the trouser cage over an anatomical collision field. Both reuse the head's Catmull–Clark subdivision code. `boots.cpp` models leather uppers, soles, laces, eyelets and seams. The anatomical surfaces hidden by the clothing serve as collision fields. The assembled character is clothed and does not include a separate undressed body mesh. The new pieces follow the original age scale and translation. Their proportions and relaxed stance are design choices.

## Checks

From a build with testing enabled, run

```powershell
cmake --build build --config Release --target nobody_body_field nobody_body_cloth nobody_body_surface nobody_body_assembly
ctest --test-dir build -C Release -R '^body_' --output-on-failure
```

The [surface check](../../tests/body/surface/README.md) needs a Vulkan device, Node and Cargo. The [assembly check](../../tests/body/assembly/check.cpp) uses the C++ head and all six new meshes at ages 8, 24, 58 and 90. It tests finite normals, nondegenerate triangles and strict triangle crossings between body meshes and within the arms, trousers and shirt. The crossing tests exclude the original head, embedded collar lining, internal boot construction, tangencies and coplanar contact. They check the rest pose before the engine simulates cloth.
