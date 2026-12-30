# Head geometry

`nobody::kafaKur(age)` in [kafa.cpp](kafa.cpp) is the C++ entry point for
[kafaKur](../../src/kafes/kafa.ts) with the original three subdivision levels.
Pass the model's internal age in years. The browser slider's optional
display-age adjustment happens before this call in the original application.

* [cage.cpp](cage.cpp) builds the control mesh and subdivides the geometry
  and UV charts separately. The order in which vertices and edges are visited
  determines the indices used by the measurement tables.
* [sdf](sdf) reconstructs the base field from the original compressed knots
  and residuals. [projection.cpp](projection.cpp) projects the subdivided
  surfaces onto the signed distance field at each level.
* [hedef.cpp](hedef.cpp) and [kod.cpp](kod.cpp) decode the measured
  displacement layers for the 58-year-old. [yas.cpp](yas.cpp),
  [year8.cpp](year8.cpp) and [duzle.cpp](duzle.cpp) derive the other three
  shapes and the age interpolation weights.
* [attributes.cpp](attributes.cpp) and [landmarks.cpp](landmarks.cpp)
  evaluate anatomical regions, masks, tissue thickness, jaw attachment,
  named points and ordered paths on the symmetric template.

The shared [Kafa](../common.hpp) contract uses metres, with positive Y up
and positive Z forward. `S` retains the original symmetric template in
millimetres with one entry per geometric vertex. Draw vertices can repeat
at UV seams. For a draw vertex `v`, `asil[v]` is its representative draw
vertex, so it indexes `konum`. Physics and ray proxy indices refer to their
respective `kose` arrays which map back to draw vertices.

## Checking the port

After configuring the native build with testing enabled, run from the
repository root on Windows.

```powershell
cmake --build build --config Release --target nobody_head_dump
ctest --test-dir build -C Release -R "^head_parity$" --output-on-failure
```

The [test](../../tests/head/parity.mjs) runs the original TypeScript as a
reference. It compares every public geometry buffer, mask, landmark, curve,
eye and age field, including the double-precision template, bit for bit.
It skips browser worker timing counters. To check specific ages directly,
pass them as arguments after the executable path.

```powershell
node --experimental-strip-types tests/head/parity.mjs build/Release/nobody_head_dump.exe 24 41.5 58 90
```

The test includes all three age displacement fields when age 58 is selected.
These checks cover the generated geometry before facial animation, clothing
and rendering.
