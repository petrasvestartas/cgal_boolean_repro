# CGAL 6.1.1 mesh-boolean repro

<img width="962" height="563" alt="example_booleans_with_face_source" src="https://github.com/user-attachments/assets/26a8beb9-f307-434b-8d2b-e0391996d517" />


Standalone C++ reproducer for a hang/crash in
`CGAL::Polygon_mesh_processing::corefine_and_compute_difference` with the
inexact-constructions kernel, after a chain of prior boolean operations.

## Symptom

Running `repro.exe` prints:

```
A: V=2909 F=5826 is_valid=true is_closed=true self_intersects=true
B: V=98   F=192  is_valid=true is_closed=true self_intersects=false
calling corefine_and_compute_difference...
<hang or segfault — never returns>
```

Note: **`A` is self-intersecting.** It became self-intersecting as a
side-effect of the two prior boolean differences described below (each one
is, on its own, valid input). The third corefinement call doesn't error out
— it hangs (or eventually segfaults) without printing anything.

## How the inputs were produced

The hardcoded coordinates in `mesh_data.h` are the snapshot just before the
crashing call. The CSG sequence that produced them is:

```
A0 = cube(side=2)                                   # 12 triangles, axis-aligned, centred
S  = sphere(r=1.3, centred at origin, u=v=64)
A1 = corefine_and_compute_intersection(A0, S)       # rounded cube
A2 = corefine_and_compute_difference(A1, cyl_x)     # cyl_*: r=0.6, L=4, u=48
A3 = corefine_and_compute_difference(A2, cyl_y)
A  = A3                       # 2909 V, 5826 F  -> mesh_data.h::Mesh A
B  = cyl_z                    #  98 V,  192 F   -> mesh_data.h::Mesh B

CRASH: corefine_and_compute_difference(A, B, out)  # hang/segfault
```

The three cylinders are axis-aligned (one each along X, Y, Z) and all pass
through the origin, so they overlap each other and are subtracted
sequentially. After the first two cuts, `A`'s self-intersection check returns
`true` — likely from approximate constructions in EPICK creating near-
coincident geometry on the cut boundary.

## Reproducing with smaller geometry

Reducing the cylinder radius to 0.4 (instead of 0.6) makes the entire chain
succeed, suggesting the failure is a robustness issue rather than malformed
input.

## Likely diagnosis

`Exact_predicates_inexact_constructions_kernel` (EPICK) makes constructions
inexact: every new vertex created at a boolean intersection is an
approximate double. After two sequential cuts, `A` contains near-coincident
vertices/edges that violate input preconditions of corefinement, but they
are not detected by `corefine_and_compute_difference` itself — that function
neither rejects the mesh nor cleans it up.

A reasonable defence in user code would be to insert
`PMP::experimental::autorefine_and_remove_self_intersections(A)` between
booleans, or switch to `Exact_predicates_exact_constructions_kernel`.

## Build

The CMake project resolves CGAL/Boost/Eigen in three ways, in priority
order:

1. **Reuse a prebuilt external/ tree** (recommended for quick repros):
   ```
   cmake -S . -B build -DPREBUILT_EXTERNAL_DIR=/path/to/cgal_boolean_repro/external
   ```
2. **System-installed CGAL/Boost/Eigen**:
   ```
   cmake -S . -B build -DUSE_SYSTEM_CGAL=ON
   ```
3. **Download into ./external/** (default):
   ```
   cmake -S . -B build
   ```

Then:

```
cmake --build build --config Release
```

## Run

```
./build/Release/repro.exe        # Windows
./build/repro                     # Linux/macOS
```

`input_A.off` and `input_B.off` are written before the corefinement call so
the inputs can be inspected independently.

## Side-by-side EPICK vs EPECK probes

Two additional self-contained probes build the same five primitive meshes
analytically (no Python, no hardcoded snapshot, no preceding boolean state)
and run the full chain `cube ∩ sphere − cyl_x − cyl_y − cyl_z` from scratch.
Cylinder radius is `0.8`, length `4`, so all three cylinders pass through
the cube and meet exactly at the origin.

- `probe_epick_chain.cpp` — uses `Exact_predicates_inexact_constructions_kernel`.
- `probe_epeck_chain.cpp` — uses `Exact_predicates_exact_constructions_kernel`.

Observed on Windows 11 / MSVC 19.43 / CGAL 6.1.1:

```
$ ./build/Release/probe_epick_chain.exe
cube: V=8 F=12 self_intersects=false
sphere: V=4034 F=8064 self_intersects=false
cyl_x: V=98 F=192 self_intersects=false
step1 (cube ∩ sphere): ok V=1830
step2 (− cyl_x): ok V=2052
step3 (− cyl_y): ok V=2879
<segmentation fault, exit 139 — step4 never prints>

$ ./build/Release/probe_epeck_chain.exe
cube: V=8 F=12 self_intersects=false
sphere: V=4034 F=8064 self_intersects=false
cyl_x: V=98 F=192 self_intersects=false
step1 (cube ∩ sphere): ok V=1830
step2 (− cyl_x): ok V=2052
step3 (− cyl_y): ok V=2879
step4 (− cyl_z): ok V=3821
EPECK total: 0.41s
```

Same input topology, same operation order — only the kernel differs. The
EPICK chain crashes on the third cylinder difference because the prior two
cuts produced near-coincident geometry along the shared origin axes that
trips corefinement preconditions; EPECK's lazy-exact constructions sidestep
the issue and finish the chain in well under a second.

## Environment used

- CGAL: 6.1.1 (header-only)
- Kernel: `Exact_predicates_inexact_constructions_kernel`
- Compiler: MSVC 19.43 (Visual Studio 2022 17.13)
- Boost: 1.82
- Eigen: 3.4.0
- C++ standard: C++20
- OS: Windows 11

---

# Issue report (CGAL template)

## Issue Details

`CGAL::Polygon_mesh_processing::corefine_and_compute_difference` crashes
with a segmentation fault when used with
`Exact_predicates_inexact_constructions_kernel` (EPICK) on a chain of three
sequential cylinder subtractions, where the three axis-aligned cylinders
meet exactly at the origin.

Concretely: starting from a "rounded cube" (cube ∩ sphere), subtracting
three cylinders of radius 0.8 along the world X, Y, Z axes (length 4,
centred at the origin) succeeds for the first two subtractions but
segfaults inside the third corefinement call. No precondition error is
raised — the function never returns.

Replacing the kernel with `Exact_predicates_exact_constructions_kernel`
(EPECK) and changing nothing else makes the entire chain succeed in
well under a second. This strongly suggests the crash is caused by
inexact constructions accumulating near-coincident geometry on the cut
boundary that subsequent corefinement steps cannot handle, rather than
by malformed input.

Reducing the cylinder radius to ~0.4 also makes the EPICK chain succeed,
which is consistent with a robustness threshold rather than a logical
defect in the input.

Observed output (Windows 11 / MSVC 19.43 / CGAL 6.1.1):

```
$ ./build/Release/probe_epick_chain.exe
cube: V=8 F=12 self_intersects=false
sphere: V=4034 F=8064 self_intersects=false
cyl_x: V=98 F=192 self_intersects=false
step1 (cube ∩ sphere): ok V=1830
step2 (− cyl_x): ok V=2052
step3 (− cyl_y): ok V=2879
<segmentation fault, exit 139 — step4 never prints>

$ ./build/Release/probe_epeck_chain.exe
... (identical lines for steps 1–3) ...
step4 (− cyl_z): ok V=3821
EPECK total: 0.41s
```

## Source Code

Two self-contained reproducers are included in this repository:

- [`probe_epick_chain.cpp`](probe_epick_chain.cpp) — uses EPICK, crashes.
- [`probe_epeck_chain.cpp`](probe_epeck_chain.cpp) — uses EPECK, succeeds.

Both files build their five input meshes analytically inside `main()`
(no external file I/O, no hardcoded vertex tables) and run the same
operation chain. They differ only in the `using Kernel = ...;` line.

Build (CMake project provided in the same folder):

```
cmake -S . -B build
cmake --build build --config Release --target probe_epick_chain probe_epeck_chain
./build/Release/probe_epick_chain.exe
./build/Release/probe_epeck_chain.exe
```

The CMake project will download CGAL 6.1.1, Boost 1.82, and Eigen 3.4.0
into `./external/` on first configure (or use a system install with
`-DUSE_SYSTEM_CGAL=ON`).

## Environment

* Operating system (Windows/Mac/Linux, 32/64 bits): Windows 11, 64-bit
* Compiler: MSVC 19.43 (Visual Studio 2022 17.13)
* Release or debug mode: Release
* Specific flags used (if any): `/Zm1200 /bigobj`, C++20
* CGAL version: 6.1.1 (header-only)
* Boost version: 1.82.0
* Other libraries versions if used (Eigen, TBB, etc.): Eigen 3.4.0
