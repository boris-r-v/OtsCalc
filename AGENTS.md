# AGENTS.md

## Project

Single-module Kotlin/JVM 17 CLI/library for calculating voltages and currents in a railway traction return network (ОТС). No framework, server, or UI; every scenario is a top-level `main` in `src/main/kotlin`.

Domain abbreviations used throughout the code and docs:
- ФОТ — return-current feeder (source)
- ЭПС — electric rolling stock (load)
- МПС — inter-track connector/bond
- ОП — return wire; ЗАЗ — grounding device

Comments, KDoc, and user-facing messages are Russian; keep them Russian.

## Build and run

- JDK 17+ is required (Gradle 9.9.3, Kotlin 2.2.20, target 17). On this Windows setup `java` may resolve to 1.8; set `JAVA_HOME` to a 17+ JDK first.
- Use the wrapper. PowerShell: `.\gradlew.bat ...`; cmd: `gradlew ...`; POSIX: `./gradlew ...`.
- `.\gradlew.bat compileKotlin --offline` — compile.
- `.\gradlew.bat test --offline` — run the JUnit 5 suite from `src/test/kotlin`; `--tests "ots.calc.*"` selects a package.
- `.\gradlew.bat runMain -PmainClass=<MainClass> --offline` — run any `main`; default is `MainKt`. `runMain` sets `workingDir` to the repo root and UTF-8 stdio.
- Reference runs:
  - `ExampleReturnWireKt` — 25 kV double-track with return wire; main validation case.
  - `T6TestKt` — 2-track COMSOL comparison case.
  - `CoupledSolverCheckKt` — diagnostic only: prints new vs legacy at zero mutual resistance. The legacy solver is incorrect and is not a correctness oracle.
  - `ComsolCheckKt` — comparison against COMSOL 5.6, with/without return wire; reads `docs/comsol/*.csv`.
  - `SixTrackComsolCheckKt` — 6-track 25 kV COMSOL comparison; reads `docs/comsol/six_tr*.csv`.
  - `GettersSettersCheckKt` — getters/setters, `setIPoiskNoCall`, `setClU`, `eps`, history, and solver switching.
  - `HistoryProcessingCheckKt` — AC movement across the whole ФОТ zone with inverse-distance EPS/ФОТ current split, `MoveImitator`, streaming `ArrayProcessor`, `TrackStat`, and `Data`; writes `build/ac_movement/*.csv` for the auxiliary Python animation.
  - `BenchmarkCoupledVsLegacyKt` — old/new solver timing.
  - `ots.heating.ExampleDtHeatModelingKt` — heating example; writes `file11.csv` to the repo root (gitignored).
- `src/test/kotlin` contains 15 JUnit 5 classes (169 fast tests) for `ArrayProcessor`, `ots.complex`, `ots.calc`, `ots.statistic`, and `ots.heating`; `build.gradle.kts` wires `useJUnitPlatform()`. `ots.calc.NumericalMethodsTest` covers grid convergence, analytic matched-line, two-coupled-line common-mode and asymmetric-source comparisons (including mutual > self via a 4×4 boundary-value reference), stability, the singular `z_m = z` case, and the adequacy ranges from the 25-year report. The `*CheckKt` mains remain as verification/integration checks (COMSOL, movement, getters/setters), not as a replacement for `test`. Test strategy, coverage map, numerical ranges, history/`histOk` semantics, `ArrayProcessor` streaming, topology guards, and mutation-smoke results are in `docs/testing.md`.
- First wrapper invocation downloads Gradle 9.9.3 and dependencies; `--offline` only works after the distribution and dependencies are cached. If it fails with PKIX/cert errors during download, fix the JDK trust/network rather than the project.

## Architecture

- `src/main/kotlin/ots/calc` is the core; root `*.kt` files are examples and checks.
- `Compute` is the orchestrator. Its constructor validates data and computes the MPS influence matrix `K` by solving the network once per MPS; this is expensive. Reuse one `Compute` for many instantaneous schemes.
- `calcOts(recordHistory = true)` solves one scheme and returns a success Boolean. With `recordHistory = true` it appends exactly one step to `Track.histU`/`histI` on every call and marks `Track.histOk`; on failure the previous `U`/`I` are copied to keep the time grid aligned. The production streaming path uses `calcOts(recordHistory = false)` and feeds `Track.U`/`Track.I` into `ArrayProcessor` immediately, so memory does not grow with the number of schemes. `TrackStat`/`Data` skip failed steps in the legacy history. Before each scheme `calcOts()` revalidates currents and coordinates, so a `dataError` found in the constructor is not lost. Failures are reported through `errorsAndMessages` (internal), not always exceptions.
- `Mesh` is a shared 1D finite-difference grid. `Track` is one conductor (rails or return wire) attached to exactly one `Mesh`; all tracks on one `Mesh` form the coupled line group. `Mps` is a galvanic bond between two nodes: it may connect two different tracks (possibly on different meshes) or one track at two different nodes. `RelativeResist`/`MeshRelativeResist` supply per-unit mutual impedances.
- Solver: `CoupledMeshSolver` assembles the block-tridiagonal system via `Z^-1`, caches unique `Z`/`Y` matrices in `MatrixCache`, and is the only working solver (`useCoupledSolver = true` by default). The legacy iterative `krlU` solver is incorrect and is retained behind `calc.setCoupledSolverEnabled(false)` for diagnostics only; never use it as an oracle. Math, validation numbers, and performance data are in `docs/coupled_solver.md`; `CONTEXT.md` is a previous-session handoff.
- `ots.complex` is the custom complex library. `Track.kt` defines `typealias Real = Complex`; construct values with `1.R`, `2.5.I`, `complex(re, im)`, optionally `I`.
- `ots.statistic` consumes `Track.histU/histI` in the legacy path; the production history path is the streaming `ArrayProcessor` (`runMain -PmainClass=ArrayProcessingTasksKt` still runs its self-check). `ArrayProcessor.processArray(..., ok = false)` skips a failed step, counts it, and records its 1-based number in `getFailedSteps()`. `ots.heating` is independent. `MoveImitator` moves trains (`move()` without calculation, `tic()` calculates then moves), and `AcFotSplitter` recalculates `Track.fot` currents for the AC inverse-distance split.
- `tools/comsol/RunOneAc.java` is a COMSOL-only export helper, compiled with `comsolcompile` rather than Gradle; `docs/comsol_validation.md` documents the COMSOL comparison and generated reference CSVs in `docs/comsol/`.
- `tools/python/animate_ots.py` is an auxiliary (non-Gradle) animation of the AC movement snapshots: current on top, voltage below. See `tools/python/README.md`.

## Gotchas

- `MainTest.kt` (default package) declares its own `Mesh`, `Track`, and `Calc`, shadowing the `ots.calc` names. In root-package files use explicit `import ots.calc.Mesh` / `import ots.calc.Track` (or an alias); `import ots.calc.*` alone is not enough.
- IntelliJ 2023.1.2 shows `unresolved reference: maxOf/sumOf/minOf` if the IDE module resolves `lib/kotlin-stdlib-1.3.70.jar` (those APIs are Kotlin 1.4+). `.idea/libraries/lib.xml` must use a modern stdlib (currently `kotlin-stdlib-jdk8:1.9.22` from the local Maven repo), not the 1.3.70 jars; after editing it, use File > Reload All from Disk or restart the IDE.
- `.java` files under `src/main/kotlin` are legacy and are not compiled by the current Gradle layout. `OTS_DC_HeterogRail_call_kt.kt` is an old DC-only port, not the AC path; work in the Kotlin core.
- If a mesh has any `MeshRelativeResist` entry, `RelativeResist.get` throws for every track pair not present in it. Define all unordered pairs for tracks on that mesh (see `T6Test.makeMrrPair`), or define none.
- `MeshRelativeResist` belongs to exactly one mesh (it takes the mesh from the first key). For multiple meshes, create a separate `MeshRelativeResist` and call `RelativeResist.set` once per mesh; combining keys from two meshes silently drops the mutual impedances of the later mesh.
- Set `r`, `rp`, `Rtch`, `zaz`, and the grid before constructing `Track`; set mutual resistances before constructing `Compute`. The solver caches discretized matrices and will not see later mutations. `clU`, `vectorB`, `eps`, and `PV.value` (including `Track.fot` currents) may change between `calcOts()` calls.
- `AcFotSplitter.update()` replaces all ФОТ currents on each mesh by the inverse-distance split of the EPS currents. Call it after moving trains and immediately before `calcOts()`; it expects at least one ФОТ per mesh to have a meaningful split. It groups all ФОТ of a mesh, so two tracks with ФОТ at the same coordinate are ordered by the track list; do not rely on track-specific splitting without changing the class.
- `TrackStat.posAvrU` is the average of positive real parts of `U` over positive samples (not over all samples, and not moduli); `avrU`, `skoU`, and `max/minU` use moduli. `TrackStat` excludes steps with `histOk = false` and throws when `rmsWindow >= number of successful steps`.
- `Compute` validates topology before building the MPS influence matrix: no duplicate tracks/meshes, every track's mesh is in `meshes`, every mesh's `tracks` list is a subset of the passed `tracks`, and every MPS references passed tracks. A mesh must not be shared by two `Compute` instances.
- An `Mps` is a galvanic bond, not necessarily between two different tracks: it may connect one track at two different nodes (at least neighbouring nodes; not the same node) and may connect tracks from different meshes. `Mps` rejects only the same node of the same track, non-finite coordinates, and non-finite resistance.
- `calcOts(recordHistory = true)` accumulates history every call, so long simulations grow memory (`histU`/`histI`). Use `calcOts(recordHistory = false)` plus `ArrayProcessor` for production runs; with `false`, `Track.U`/`Track.I` remain available immediately after the call.
- `Материалы/` and `file*.csv` are gitignored; a clean clone has no external fixtures. Comparisons against COMSOL/Excel are manual.
- `README.md` is a stub; trust `build.gradle.kts`, `docs/coupled_solver.md`, and code over prose. Do not bump the Kotlin plugin casually: `build.gradle.kts` pins 2.2.20 for the Kotlin Language Server.

## Verification order for solver changes

1. `.\gradlew.bat compileKotlin --offline`
2. `.\gradlew.bat test --offline`
3. `.\gradlew.bat runMain -PmainClass=ExampleReturnWireKt --offline`
4. `.\gradlew.bat runMain -PmainClass=T6TestKt --offline`
5. `.\gradlew.bat runMain -PmainClass=ComsolCheckKt --offline`
6. `.\gradlew.bat runMain -PmainClass=SixTrackComsolCheckKt --offline`
7. `.\gradlew.bat runMain -PmainClass=GettersSettersCheckKt --offline`
8. `.\gradlew.bat runMain -PmainClass=HistoryProcessingCheckKt --offline`

`CoupledSolverCheckKt` is diagnostic only and is not part of the acceptance
order; the legacy solver is known to be incorrect.
