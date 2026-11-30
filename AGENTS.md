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
- `.\gradlew.bat runMain -PmainClass=<MainClass> --offline` — run any `main`; default is `MainKt`. `runMain` sets `workingDir` to the repo root and UTF-8 stdio.
- Reference runs:
  - `ExampleReturnWireKt` — 25 kV double-track with return wire; main validation case.
  - `T6TestKt` — 2-track COMSOL comparison case.
  - `CoupledSolverCheckKt` — fastest solver regression (new vs legacy at zero mutual resistance, expects ~1e-12).
  - `ComsolCheckKt` — comparison against COMSOL 5.6, with/without return wire; reads `docs/comsol/*.csv`.
  - `SixTrackComsolCheckKt` — 6-track 25 kV COMSOL comparison; reads `docs/comsol/six_tr*.csv`.
  - `GettersSettersCheckKt` — getters/setters, `setIPoiskNoCall`, `setClU`, `eps`, history, and solver switching.
  - `HistoryProcessingCheckKt` — AC movement across the whole ФОТ zone with inverse-distance EPS/ФОТ current split, `MoveImitator`, `TrackStat`, and `Data`; writes `build/ac_movement/*.csv` for the auxiliary Python animation.
  - `BenchmarkCoupledVsLegacyKt` — old/new solver timing.
  - `ots.heating.ExampleDtHeatModelingKt` — heating example; writes `file11.csv` to the repo root (gitignored).
- There is no `src/test` and no test framework. `gradlew test` has nothing meaningful; use the `*CheckKt` and example mains above.
- First wrapper invocation downloads Gradle 9.9.3 and dependencies; `--offline` only works after the distribution and dependencies are cached. If it fails with PKIX/cert errors during download, fix the JDK trust/network rather than the project.

## Architecture

- `src/main/kotlin/ots/calc` is the core; root `*.kt` files are examples and checks.
- `Compute` is the orchestrator. Its constructor validates data and computes the MPS influence matrix `K` by solving the network once per MPS; this is expensive. Reuse one `Compute` for many instantaneous schemes.
- `calcOts()` solves one scheme, returns a success Boolean, and appends `U`/`I` to `Track.histU`/`histI`. Failures are reported through `errorsAndMessages` (internal), not always exceptions.
- `Mesh` is a shared 1D finite-difference grid. `Track` is one conductor (rails or return wire) attached to exactly one `Mesh`; all tracks on one `Mesh` form the coupled line group. `Mps` connects two tracks (possibly on different meshes). `RelativeResist`/`MeshRelativeResist` supply per-unit mutual impedances.
- Solver: `CoupledMeshSolver` assembles the block-tridiagonal system via `Z^-1`, caches unique `Z`/`Y` matrices in `MatrixCache`, and is enabled by default. The legacy iterative `krlU` solver is retained behind `calc.setCoupledSolverEnabled(false)` for comparison only. Math, validation numbers, and performance data are in `docs/coupled_solver.md`; `CONTEXT.md` is a previous-session handoff.
- `ots.complex` is the custom complex library. `Track.kt` defines `typealias Real = Complex`; construct values with `1.R`, `2.5.I`, `complex(re, im)`, optionally `I`.
- `ots.statistic` consumes `Track.histU/histI`; `ots.heating` is independent; `ArrayProcessingTasks.kt` is a standalone array/RMS experiment. `MoveImitator` moves trains (`move()` without calculation, `tic()` calculates then moves), and `AcFotSplitter` recalculates `Track.fot` currents for the AC inverse-distance split.
- `tools/comsol/RunOneAc.java` is a COMSOL-only export helper, compiled with `comsolcompile` rather than Gradle; `docs/comsol_validation.md` documents the COMSOL comparison and generated reference CSVs in `docs/comsol/`.
- `tools/python/animate_ots.py` is an auxiliary (non-Gradle) animation of the AC movement snapshots: current on top, voltage below. See `tools/python/README.md`.

## Gotchas

- `MainTest.kt` (default package) declares its own `Mesh`, `Track`, and `Calc`, shadowing the `ots.calc` names. In root-package files use explicit `import ots.calc.Mesh` / `import ots.calc.Track` (or an alias); `import ots.calc.*` alone is not enough.
- `.java` files under `src/main/kotlin` are legacy and are not compiled by the current Gradle layout. `OTS_DC_HeterogRail_call_kt.kt` is an old DC-only port, not the AC path; work in the Kotlin core.
- If a mesh has any `MeshRelativeResist` entry, `RelativeResist.get` throws for every track pair not present in it. Define all unordered pairs for tracks on that mesh (see `T6Test.makeMrrPair`), or define none.
- `MeshRelativeResist` belongs to exactly one mesh (it takes the mesh from the first key). For multiple meshes, create a separate `MeshRelativeResist` and call `RelativeResist.set` once per mesh; combining keys from two meshes silently drops the mutual impedances of the later mesh.
- Set `r`, `rp`, `Rtch`, `zaz`, and the grid before constructing `Track`; set mutual resistances before constructing `Compute`. The solver caches discretized matrices and will not see later mutations. `clU`, `vectorB`, `eps`, and `PV.value` (including `Track.fot` currents) may change between `calcOts()` calls.
- `AcFotSplitter.update()` replaces all ФОТ currents on each mesh by the inverse-distance split of the EPS currents. Call it after moving trains and immediately before `calcOts()`; it expects at least one ФОТ per mesh to have a meaningful split.
- `calcOts()` accumulates history every call, so long simulations grow memory (`histU`/`histI`).
- `Материалы/` and `file*.csv` are gitignored; a clean clone has no external fixtures. Comparisons against COMSOL/Excel are manual.
- `README.md` is a stub; trust `build.gradle.kts`, `docs/coupled_solver.md`, and code over prose. Do not bump the Kotlin plugin casually: `build.gradle.kts` pins 2.2.20 for the Kotlin Language Server.

## Verification order for solver changes

1. `.\gradlew.bat compileKotlin --offline`
2. `.\gradlew.bat runMain -PmainClass=CoupledSolverCheckKt --offline`
3. `.\gradlew.bat runMain -PmainClass=ExampleReturnWireKt --offline`
4. `.\gradlew.bat runMain -PmainClass=T6TestKt --offline`
5. `.\gradlew.bat runMain -PmainClass=ComsolCheckKt --offline`
6. `.\gradlew.bat runMain -PmainClass=SixTrackComsolCheckKt --offline`
7. `.\gradlew.bat runMain -PmainClass=GettersSettersCheckKt --offline`
8. `.\gradlew.bat runMain -PmainClass=HistoryProcessingCheckKt --offline`
