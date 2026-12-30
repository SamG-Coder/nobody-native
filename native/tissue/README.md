# Facial tissue

The optional expression export solves the age-58 head in metres. The control
values in `--au` are the single-number form of `Denetim.au`. The source
distributes them between the two sides with a small asymmetry and delay.
For example, the weights of `gulumse` in [au.ts](../../src/fizik/au.ts)
produce a small smile.

```powershell
.\build-native\nobody.exe --age 58 --au 12=0.31 --au 6=0.08 --au 4=0.2 --seconds 0.35 --output out/Smile.nobody
```

Each weight is in [0,1]. The original action numbers are 1, 2, 4, 5, 6, 7,
9, 10, 12, 14, 15, 16, 17, 18, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30,
32, 33, 34, 38, 43, 45, 46 and 80. The duration selects the nearest 1/480 s
step with a minimum of one step. The result is one posed mesh. A neutral
export skips simulation. The program does not simulate grabbing, blowing,
temperature or water interactions.

## Implementation

* `ag*.cpp` generates and orders the physical skin, inner layers, seams,
  bone attachments and 51,855 tetrahedra. `alt.cpp` projects the measured
  anchors into template space and composes the second and third levels of
  Catmull-Clark subdivision into a sparse displacement matrix.
* `kas.cpp` places the 23 muscle paths and their attachments. `contact.cpp`
  builds the contact tables for eyes, teeth and opposing lips. `denetim.cpp`
  filters action units at the solver rate and applies forces and constraints.
* `equilibrium.cpp` computes the participating equilibrium fields in parallel.
  It uses the source's 400-sweep schedule and half-precision storage.
  `basvuru.cpp` implements the double-precision CPU reference solver.
* `surface.cpp` transports the displacements and deformation gradients to
  all draw vertices. `cikis.cpp`, `smile.cpp` and `kivrim.cpp` apply
  expression-dependent adjustments and crease maps. The caller receives
  the jaw transform and the separate eyelid requests for the teeth and eyes.

## Verification

```powershell
ctest --test-dir build-native -R '^tissue_' --output-on-failure
.\build-native\tests\tissue\tissue_parity.exe --smile
```

The [tests](../../tests/tissue) use the original TypeScript in Node 24 as
the oracle. The integrated test compares the tissue mesh, muscle fibres,
subdivision matrix, contacts and full output positions after eight steps
of the CPU reference. Separate tests cover the 32 action units, fold maps,
a two-tetrahedron fixture and bilateral smile and jaw equilibrium fields.
The latter compare against the original CPU solver run on the shader's
schedule. They do not establish binary parity with browser GPU arithmetic,
the final corrective shader displacements or rendered pixels. The separate
smile check exercises the full export solve, including equilibrium fields
and expression folds, verifies that the mouth corners move up and outward
and reports movement in millimetres.

The two local math headers retain the Sun Microsystems permission notice
for the fdlibm coefficients used to match V8's rounding.
