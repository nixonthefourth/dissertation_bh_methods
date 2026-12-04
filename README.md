# N-Body Simulation: C++ Framework

This repository holds the C++ implementation of the dissertation project *Comparative Reliability Performance of N-Body Simulation under Hamiltonian Framework Applying Barnes-Hut Trees*. It is the target of the transfer announced in the notebook prototype: every feature is first validated in Python and then ported here.

The framework now covers the complete path from an experiment description to a finished figure. An experiment is written as a JSON file; the C++ program reads and checks it, builds the initial conditions, integrates the system, records every frame in a log table, writes that table to a CSV file and finally starts a Python script that draws the plots selected in the JSON file. The C++ side performs every numerical operation, and Python is used only to draw.

This document explains how the framework is organised and how it is used. It deliberately contains no source code: the behaviour of each module is described in prose and in tables, and the headers in `include/` carry the complete Doxygen documentation of every function. The only literal text below consists of JSON experiment files and terminal commands, since these are what a user writes and types. Equation numbers, such as Eq. (19), refer to the numbering of the notebook.

---

## Contents

1. [Status of the port](#1-status-of-the-port)
2. [Folder layout and the role of every file](#2-folder-layout-and-the-role-of-every-file)
3. [Building](#3-building)
4. [Running experiments](#4-running-experiments)
5. [The experiment pipeline](#5-the-experiment-pipeline)
6. [JSON experiment format](#6-json-experiment-format)
7. [Output files](#7-output-files)
8. [The Python plotter](#8-the-python-plotter)
9. [Structure of Arrays in this framework](#9-structure-of-arrays-in-this-framework)
10. [Vectors: `Vec3`](#10-vectors-vec3)
11. [Bulk operations and the system of bodies: `soa` and `Object`](#11-bulk-operations-and-the-system-of-bodies-soa-and-object)
12. [Shared helpers: `minimal`](#12-shared-helpers-minimal)
13. [Initial conditions: `procgen`](#13-initial-conditions-procgen)
14. [Conserved quantities: `verify`](#14-conserved-quantities-verify)
15. [Force evaluation: direct summation](#15-force-evaluation-direct-summation)
16. [Force evaluation: the Barnes-Hut octree](#16-force-evaluation-the-barnes-hut-octree)
17. [Time integrators and the registry](#17-time-integrators-and-the-registry)
18. [The logger: `data_analysis`](#18-the-logger-data_analysis)
19. [The JSON module: `json`](#19-the-json-module-json)
20. [The pipeline modules: `pipeline`](#20-the-pipeline-modules-pipeline)
21. [Correspondence with the notebook](#21-correspondence-with-the-notebook)
22. [Known limitations](#22-known-limitations)

---

## 1. Status of the port

| Component | Notebook | C++ / Python | State |
|---|---|---|---|
| Vector and SoA helpers | `Body`, NumPy arrays | `Vec3`, `soa`, `Object` | ported |
| Shared helpers | helper cell | `minimal` | ported |
| Initial conditions | `init_plummer`, `init_random_sphere`, `virialise` | `procgen` | ported |
| Conserved quantities | conservation cell | `verify` | ported |
| Direct summation | `acc` | `physics::acc` | ported |
| Barnes-Hut octree | `acc_bh` and the `_bh` functions | `physics::Nodes`, `physics::acc_bh` | ported |
| Integrators | six `run_*` functions | `integrators` | ported |
| Integrator registry and hot-swap driver | `integrator_registry`, `simulate_hot_swap` | `integrators::registry`, `pipeline::simulate` | ported |
| Logger | `init_log`, `log_state`, … | `data_analysis` | ported |
| JSON loader | `load_experiment`, `check_block`, `build_bodies`, `build_force` | `json`, `pipeline::load_experiment`, `pipeline::build_*` | ported |
| Runtime | `run_experiment`, `run_experiments` | `pipeline::run_experiment`, the `main` program | ported |
| Plotter | `plot_log`, `choose_bodies_plot`, `plot_defaults` | `scripts/plot_log.py` | ported (Python by design) |
| Saving results | not implemented (in-memory log only) | CSV table, segments file, meta file | new |

### 1.1 Additions in this revision

- **`io/json`**: a self-contained JSON reader and writer (no external library), used for the experiment files and for the meta file handed to Python (Section 19).
- **`integrators/registry`**: the notebook's `integrator_registry`, a table of the six integrators under their keys `L2`, `FR4`, `VV4`, `FE1`, `RK2`, `RK4` (Section 17.6).
- **`pipeline/experiment`**: the JSON loader with the notebook's strict schema checking, extended by an `output` block and by plotter settings (Sections 6 and 20).
- **`pipeline/runtime`**: initial conditions and force routine from the experiment, the frame loop including hot-swap schedules, the printed summary, and the writing of the CSV and meta files (Sections 5 and 20).
- **`pipeline/plotter`**: locating the Python interpreter and the plotter script, and starting the plotter on a finished run (Section 8).
- **`main.cpp`**: a command-line program that runs one experiment, several experiments, or a whole folder of experiments (Section 4).
- **`scripts/plot_log.py`**: the notebook's plotter as a stand-alone script, driven entirely by the experiment's `plots` block (Section 8).
- **`experiments/`**: the four JSON experiments of the notebook, adapted to the new `output` block, plus a minimal example.
- The logger (`analysis/logger`), already present in the previous revision, is now documented (Section 18).

---

## 2. Folder layout and the role of every file

```
main/
├── CMakeLists.txt
├── main.cpp                    command-line entry point
├── README.md                   this document
├── experiments/                JSON experiment files
│   ├── binary_quick.json
│   ├── figure_eight.json
│   ├── figure_eight_euler.json
│   ├── hot_swap_random.json
│   └── plummer_barnes_hut.json
├── scripts/
│   └── plot_log.py             Python plotter
├── results/                    created by the program: CSV, meta and figure files
├── include/
│   ├── helpers/        Vec3.h++  soa.h++  object.h++  minimal.h++  verificators.h++
│   ├── procgen/        plummer.h++  virialise.h++
│   ├── physics/        accelerations.h++  barnes_hut.h++
│   ├── integrators/    force.h++  leapfrog.h++  verlet4.h++  forest_ruth.h++  euler.h++  runge_kutta.h++  registry.h++
│   ├── analysis/       logger.h++
│   ├── io/             json.h++
│   └── pipeline/       experiment.h++  runtime.h++  plotter.h++
└── src/
    ├── helpers/        minimal.cpp  verificators.cpp
    ├── procgen/        plummer.cpp  virialise.cpp
    ├── physics/        accelerations.cpp  barnes_hut.cpp
    ├── integrators/    leapfrog.cpp  verlet4.cpp  forest_ruth.cpp  euler.cpp  runge_kutta.cpp  registry.cpp
    ├── analysis/       logger.cpp
    ├── io/             json.cpp
    └── pipeline/       experiment.cpp  runtime.cpp  plotter.cpp
```

Headers use the extension `.h++` and are included relative to `include/` (for example `physics/barnes_hut.h++`). `Vec3.h++`, `soa.h++`, `object.h++` and `force.h++` are header-only; every other module has a source file in `src/` with the same path.

### 2.1 C++ modules

| Header | Namespace | Contents |
|---|---|---|
| `helpers/Vec3.h++` | global | `Vec3`, the three-component vector, with `dot`, `cross`, `norm_sq`, `norm` |
| `helpers/soa.h++` | `soa` | views of SoA vector data, an owning buffer, and bulk operations over all bodies |
| `helpers/object.h++` | global | `Object`, the whole system of bodies in SoA form |
| `helpers/minimal.h++` | `minimal` | shared random generator, copying of systems, centre-of-mass frame, orbital set-up |
| `helpers/verificators.h++` | `verify` | energy, momentum and angular momentum, and their relative errors |
| `procgen/plummer.h++` | `procgen` | Plummer sphere sampler and uniform random sphere |
| `procgen/virialise.h++` | `procgen` | rescaling of the velocities to a given virial ratio |
| `physics/accelerations.h++` | `physics` | direct summation |
| `physics/barnes_hut.h++` | `physics` | Barnes-Hut octree and its diagnostics |
| `integrators/force.h++` | `integrators` | `Force`, the call form of a force routine |
| `integrators/leapfrog.h++` | `integrators` | Leapfrog, 2nd order (L2) |
| `integrators/verlet4.h++` | `integrators` | Velocity Verlet and its Yoshida composition, 4th order (VV4) |
| `integrators/forest_ruth.h++` | `integrators` | Forest-Ruth, 4th order (FR4) |
| `integrators/euler.h++` | `integrators` | Forward Euler, 1st order (FE1) |
| `integrators/runge_kutta.h++` | `integrators` | Runge-Kutta, 2nd and 4th order (RK2, RK4) |
| `integrators/registry.h++` | `integrators` | the six integrators under their keys, with order and symplecticity |
| `analysis/logger.h++` | `data_analysis` | the log table of a run, its accessors, summary and CSV export |
| `io/json.h++` | `json` | JSON values, parser and writer |
| `pipeline/experiment.h++` | `pipeline` | the checked description of an experiment and its loader |
| `pipeline/runtime.h++` | `pipeline` | building, simulating, saving and plotting an experiment |
| `pipeline/plotter.h++` | `pipeline` | project root, path resolution, Python interpreter and plotter call |

### 2.2 Other files

| File | Purpose |
|---|---|
| `main.cpp` | Parses the command line, expands folders into experiment files, runs each experiment through the pipeline and reports failures without stopping the remaining runs (Section 4). |
| `CMakeLists.txt` | Builds the program `main`. It also records the project root (`NBODY_ROOT_DIR`) and the default Python interpreter (`NBODY_PYTHON`) as compile-time definitions (Section 3). |
| `scripts/plot_log.py` | Reads a run's CSV and meta files and draws the selected panels (Section 8). It can also be run by hand. |
| `experiments/*.json` | Experiment descriptions (Section 6.10 lists them). |
| `results/` | Default destination of all output. It is created on the first run and can be deleted at any time. |

---

## 3. Building

### 3.1 Requirements

- A C++23 compiler with `<format>` (a recent AppleClang from Xcode, GCC 13 or newer, or Clang 17 or newer; the logger already relies on `<format>`) and CMake 4.4 or newer (see `CMakeLists.txt`). No third-party C++ library is needed; JSON is handled by the framework's own `io/json` module.
- For the figures: Python 3.9 or newer with NumPy and Matplotlib 3.5 or newer. The simulation, the CSV file and the meta file are produced without Python; only the last step, the drawing, needs it.

### 3.2 With CMake

From the folder that contains `CMakeLists.txt`:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

The build type matters whenever run times are measured: a Debug build is considerably slower than an optimised (Release) one. The runtime printed by the program measures only the time spent inside the integrators.

### 3.3 In CLion

CLion builds the same target from `CMakeLists.txt`. To run an experiment from the IDE, open *Run › Edit Configurations* and enter the experiment as the program argument, for example `experiments/figure_eight.json`. No working directory needs to be set: CLion starts the program in its build folder, and the program looks up relative experiment paths in the project root when they are not found in the working directory (Section 4.3).

### 3.4 Choosing the Python interpreter

The program starts the plotter with the interpreter named by the first available of the following:

1. the command-line option `--python`;
2. the key `output.python` of the experiment file;
3. the environment variable `NBODY_PYTHON`;
4. the CMake cache variable `NBODY_PYTHON`, which defaults to `python3`.

This matters on macOS in particular. An application started from the Dock, such as CLion, does not inherit the shell's `PATH`, so `python3` may resolve to the system interpreter in `/usr/bin`, which usually lacks Matplotlib. The most robust remedy is to configure the full path once, by adding `-DNBODY_PYTHON=/full/path/to/python3` to CLion's CMake options (*Settings › Build, Execution, Deployment › CMake*). The path of the interpreter that the notebook uses can be found by running `which python3` in the environment that runs the notebook.

### 3.5 Without CMake

A program can also be compiled directly by adding `include/` to the include path and compiling all source files in `src/`, together with `main.cpp`, using `-std=c++23` (`-std=c++2b` for older GCC releases). Without CMake, the definition `NBODY_ROOT_DIR` is absent, and the current working directory takes the place of the project root (Section 4.3). It can be supplied by hand with `-DNBODY_ROOT_DIR='"/path/to/main"'`.

---

## 4. Running experiments

### 4.1 Typical commands

| Command | Effect |
|---|---|
| `./build/main experiments/figure_eight.json` | Runs one experiment; output goes where the file's `output` block says, otherwise to `results/figure_eight/` |
| `./build/main experiments/figure_eight.json runs/f8.csv` | The same, with the CSV table written to `runs/f8.csv` (relative to the working directory); the figures go next to it |
| `./build/main experiments/figure_eight.json runs/f8.csv --plots figures/` | As above, with the figures in `figures/` |
| `./build/main experiments` | Runs every `.json` file in the folder, in alphabetical order |
| `./build/main experiments/a.json experiments/b.json` | Runs several experiments in turn |
| `./build/main experiments --no-plot` | Simulates and saves everything but does not start Python |
| `./build/main experiments --check` | Only loads and checks the files; nothing is simulated |
| `./build/main --list` | Lists the integrator keys with their order, symplecticity and cost |

### 4.2 Arguments and options

| Argument / option | Meaning |
|---|---|
| `<file>.json` | An experiment file. |
| `<folder>` | Every `.json` file directly inside the folder, sorted by name. |
| `<file>.csv` | Destination of the CSV table. Allowed only with a single experiment; overrides `output.csv`. |
| `--csv <file>` | The same as giving `<file>.csv`. |
| `--plots <dir>` | Folder for the figures; overrides `output.plot_dir`. Allowed only with a single experiment. |
| `--no-plot` | Writes the CSV and meta files but does not start the plotter (overrides `plots.enabled`). |
| `--show`, `--no-show` | Opens (or does not open) an interactive Matplotlib window after the figures are saved; overrides `plots.show`. The program waits until the window is closed. |
| `--python <exe>` | Python interpreter for the plotter; overrides `output.python`. |
| `--check` | Loads and validates every file, prints `ok` for each, and stops. |
| `--list` | Prints the integrator registry. |
| `-h`, `--help` | Prints the usage summary. |

**Exit status.** The program returns 0 if every experiment completed, 1 if at least one experiment failed (an invalid file, a missing file, or an error during the run), 2 for an invalid command line, and 3 if every experiment completed but at least one plotter call failed. A failing experiment does not stop the others; with several experiments a final line reports how many completed.

### 4.3 Where paths are resolved

Two rules keep the program's behaviour independent of the folder it is started from.

- **Paths given on the command line** (the CSV destination and `--plots`) are relative to the current working directory, as for any command-line program. An **experiment path** given on the command line is first looked up in the working directory and, if it is not found there, in the project root. Hence `experiments/figure_eight.json` works both from a terminal in `main/` and from CLion's build folder.
- **Paths written inside an experiment file** (`output.csv`, `output.plot_dir`, `output.plotter`) are relative to the **project root**, the folder that contains `CMakeLists.txt`. CMake records this folder at configure time, so `"results/x/x.csv"` always lands in `main/results/x/`. Absolute paths are used unchanged in both cases.

### 4.4 What a run prints

For every experiment the program prints, in this order:

1. a header with the name, the source file and the description;
2. the parameters needed to reproduce the run: `N`, `G`, the softening, the force routine, the integrator schedule, `t_total` in simulation units and in the chosen unit, `n_steps`, `dt`, `n_frames` and `steps_per_frame`;
3. the runtime spent inside the integrators;
4. the conservation summary of the logger: `H_0`, `|P_0|`, `|L_0|`, the maximum relative errors of the energy, the linear momentum and the angular momentum, and the final relative energy error;
5. the closure error of every body, if `report.closure` is set;
6. the paths of the files written;
7. the exact plotter command, followed by the paths of the figures saved by Python.

The printed plotter command can be copied and run by hand, for example after Matplotlib has been installed, to produce the figures again without repeating the simulation.

---

## 5. The experiment pipeline

```
experiments/my_experiment.json
        │
        ▼
pipeline::load_experiment ── parses the file, checks every block, fills in defaults,
        │                    derives dt and the frame layout
        ▼
pipeline::build_bodies, build_force ── initial conditions (re-seeded) and force routine
        │
        ▼
data_analysis::init_log ── preallocated log table, initial state as row 0
        │
        ▼
for every integrator of the schedule:
    data_analysis::log_segment ── marks the segment
    for every frame of the segment:
        registry run function (steps_per_frame steps)
        data_analysis::log_state ── one new row
        │
        ▼
summary and closure report ── printed
        │
        ▼
pipeline::save_results ── <stem>.csv, <stem>_segments.csv, <stem>_meta.json
        │
        ▼
pipeline::plot_results ── python3 scripts/plot_log.py <stem>_meta.json
        │
        ▼
figures: <stem>.png (and one file per panel if requested)
```

**Frames and steps.** The run is divided into `n_frames` equal blocks of `steps_per_frame` timesteps, and one row is logged at the end of every block, so the log holds `n_frames + 1` rows including the initial state. The simulated time of a row is computed from the frame counter, as frame × `steps_per_frame` × `dt`, rather than accumulated, so no rounding error builds up in the time column.

**Hot-swap schedules.** With a list of integrators, the frames are divided into equal segments, one per entry in the given order. Every segment advances the same system in place. Since every integrator leaves the displacements and velocities at the same instant (Section 17.2), the state handed from one integrator to the next is an ordinary phase-space point and the swap introduces no error. The start of every segment is recorded in the log and shaded on the conservation plots.

**Separation of concerns.** The C++ side owns the simulation and the data: it checks the experiment, runs it, and writes the results together with a complete description of the run. The Python side owns only the drawing. The two communicate through files, not through a library binding, so either side can be used alone: the CSV table can be analysed in any tool, and the plotter can be run again on old results.

---

## 6. JSON experiment format

### 6.1 Overview

An experiment file is a JSON object with the following top-level blocks. Only `name`, `integrator`, `time` and `bodies` are required.

```json
{
  "name": "Three-body figure-eight",
  "description": "Validation of VV4 on a periodic orbit with a known exact answer.",
  "seed": 256,
  "G": 1.0,
  "softening": 0.0,
  "integrator": "VV4",
  "force": {"method": "direct"},
  "time": {"duration": 3, "unit": 6.32591398, "unit_name": "orbital periods", "n_steps": 30000, "n_frames": 1500},
  "bodies": {"type": "explicit", "list": ["..."]},
  "plots": {"orbit_3d": true, "orbit_2d": ["xy"], "h_rel": true, "p_rel": true, "l_rel": true},
  "report": {"closure": true},
  "output": {"csv": "results/figure_eight/figure_eight.csv"}
}
```

### 6.2 General rules

- **Standard JSON only.** The parser accepts RFC 8259 JSON: strings in double quotes, no trailing commas, no comments, and no `NaN` or `Infinity`. A syntax error is reported as `file:line:column` with a description, for example a comment or a trailing comma.
- **Comments.** Since JSON has no comment syntax, every key that begins with an underscore (for example `"_comment"`) is ignored by the loader in every block, and such keys can be used freely to annotate a file.
- **Strict keys.** Any other key that the loader does not recognise is rejected with an error that lists the allowed keys. A typing error such as `"orbit3d"` therefore stops the run instead of silently falling back on the default value.
- **No duplicate keys.** A key that appears twice in the same object is an error, since the later value would otherwise silently override the earlier one.
- **Whole numbers.** Counts (`n_steps`, `n_frames`, `N`, `seed`, `max_bodies`, `dpi`, body numbers) must be written without a decimal point: `3000` is accepted, while `3000.0` and `3e3` are rejected. This matches the notebook, which rejects a float for an integer parameter.
- **Types are checked.** A boolean is not accepted where a number is expected, and the reverse; vectors must have exactly three numeric components.
- **Everything is checked before anything is simulated.** A file that loads without error will run.

### 6.3 Top-level keys

| Key | Required | Default | Meaning |
|---|---|---|---|
| `name` | yes | – | Name of the experiment (printed and used in the plot title) |
| `description` | no | `""` | Free-text description, printed under the name |
| `seed` | no | `256` | Seed of the random generator (non-negative integer); matters only for randomised initial conditions |
| `G` | no | `1.0` | Constant of gravitational attraction (> 0) |
| `softening` | no | `0.0` | Plummer softening length `e` (≥ 0), used for the forces, for `H` and for virialisation |
| `integrator` | yes | – | One integrator key (`"VV4"`), or a list of keys for a hot-swap schedule (`["L2", "RK2", "VV4"]`); a key may appear more than once |
| `force` | no | `{"method": "direct"}` | Force routine (6.4) |
| `time` | yes | – | Time discretisation (6.5) |
| `bodies` | yes | – | Initial conditions (6.6) |
| `plots` | no | all defaults | Plot selection and figure settings (6.7) |
| `report` | no | `{}` | Extra printed checks (6.8) |
| `output` | no | all defaults | Destinations of the results and the plotter set-up (6.9) |

The integrator keys are `L2`, `FR4`, `VV4`, `FE1`, `RK2` and `RK4` (Section 17.1); keys are case-sensitive.

### 6.4 `force`

| `method` | Further keys | Meaning |
|---|---|---|
| `"direct"` (default) | – | Direct summation, `physics::acc` |
| `"barnes_hut"` | `theta` (default `0.5`, ≥ 0) | Barnes-Hut octree, `physics::acc_bh`, with opening angle `theta` |

`theta = 0` opens every cell and reproduces direct summation up to rounding; `0.5` to `1.0` is the usual range.

### 6.5 `time`

| Key | Required | Default | Meaning |
|---|---|---|---|
| `duration` | yes | – | Length of the run in units of `unit` (> 0) |
| `unit` | no | `1.0` | The time unit in simulation units, e.g. the orbital period `6.32591398` or the Hénon crossing time `2.8284271247461903` |
| `unit_name` | no | `"simulation time units"` | Name of the unit, used in the printout, the title and the time axes |
| `n_steps` | yes | – | Total number of timesteps (positive integer) |
| `n_frames` | yes | – | Number of logged frames after the initial state (positive integer) |

The loader derives `t_total = duration × unit`, `dt = t_total / n_steps`, `steps_per_frame = n_steps / n_frames` and `frames_per_segment = n_frames / (number of integrators)`. Both divisions must be exact, and the file is rejected otherwise. This guarantees that the run ends exactly at `t_total` and that every integrator of a schedule covers the same simulated time with the same `dt`. The accuracy of a run is therefore controlled by `n_steps` alone, and the resolution of the record (and the size of the CSV file) by `n_frames` alone.

### 6.6 `bodies`

The key `type` selects one of three kinds of initial conditions; the remaining keys depend on it.

**`"explicit"`: a list of bodies**

| Key | Required | Default | Meaning |
|---|---|---|---|
| `list` | yes | – | At least two bodies, each an object `{"m": mass, "r": [x, y, z], "v": [vx, vy, vz]}` with `m > 0` |
| `centre_of_mass_frame` | no | `false` | Shift displacements and velocities to the centre-of-mass frame, so that `P_0 = 0` and the system does not drift |

**`"plummer"`: a Plummer sphere** (`procgen::init_plummer`, Experiment 2)

| Key | Required | Default | Meaning |
|---|---|---|---|
| `N` | yes | – | Number of bodies (integer ≥ 2) |
| `M` | no | `1.0` | Total mass (> 0) |
| `a` | no | `null` | Plummer scale length (> 0); `null` uses `3πGM²/16`, which gives `E = −1/4` (Hénon units) |
| `r_cut` | no | `10.0` | Radius cut-off in units of `a` |
| `virialise` | no | `true` | Rescale the velocities to exact virial equilibrium `2T + V = 0`, using `softening` |

**`"random_sphere"`: a uniform random sphere with unequal masses** (`procgen::init_random_sphere`, Experiment 3)

| Key | Required | Default | Meaning |
|---|---|---|---|
| `N` | yes | – | Number of bodies (integer ≥ 2) |
| `M` | no | `1.0` | Total mass (> 0) |
| `R` | no | `1.2` | Radius of the sphere (`R = 6/5` gives `E ≈ −1/4` in equilibrium) |
| `mass_spread` | no | `0.5` | Raw masses uniform in `[1 − spread, 1 + spread]` before normalisation to `M`; must lie in `[0, 1)` |
| `q_virial` | no | `0.5` | Virial ratio `T/|V|`; `0.5` is equilibrium, smaller values make the system collapse |

The shared random generator is re-seeded with `seed` immediately before the bodies are built, so a randomised experiment produces the same bodies on every run, whatever ran before it in the same program. Because the C++ generator (`std::mt19937_64`) differs from Python's `random`, the same seed gives statistically equivalent but not identical bodies in the notebook and here.

### 6.7 `plots`

The first group of keys selects what is drawn (the notebook's `plot_defaults`); the second controls the files.

| Key | Default | Meaning |
|---|---|---|
| `enabled` | `true` | `false` skips the plotter entirely (the CSV and meta files are still written) |
| `orbit_3d` | `true` | Orbits in 3D |
| `orbit_2d` | `["xy"]` | List of projection planes from `"xy"`, `"xz"`, `"yz"`; `true` is shorthand for `["xy"]`, and `false`, `null` or `[]` switches the 2D views off |
| `h_rel` | `true` | Relative Hamiltonian drift |
| `p_rel` | `true` | Relative linear momentum error |
| `l_rel` | `true` | Relative angular momentum error |
| `max_bodies` | `10` | Largest number of orbits drawn as lines |
| `highlight` | `null` | Explicit list of body numbers to draw (counted from 1); overrides `max_bodies`. Numbers beyond `N` are rejected once the bodies are built |
| `log_scale` | `true` | Logarithmic y-axis on the conservation panels |
| `format` | `"png"` | File type of the figures: `"png"`, `"pdf"` or `"svg"` |
| `dpi` | `150` | Resolution of PNG figures |
| `separate` | `false` | Also save every panel as a figure of its own (e.g. for inclusion in a report) |
| `show` | `false` | Open an interactive window after saving |
| `title` | `null` | Figure title; `null` generates the notebook's title from the name, duration, steps, `dt`, scheme and force routine |
| `width` | `16.0` | Width of the combined figure in inches |
| `row_height` | `5.5` | Height of each row of panels in inches (also the height of a separate panel) |

### 6.8 `report`

| Key | Default | Meaning |
|---|---|---|
| `closure` | `false` | Print the closure error `|r(t_total) − r(0)|` of every body (meaningful for periodic orbits run for a whole number of periods, as in Experiment 1); the values are also stored in the meta file |

### 6.9 `output`

| Key | Default | Meaning |
|---|---|---|
| `csv` | `null` | Destination of the CSV table; must end in `.csv`. `null` means `results/<experiment file name>/<experiment file name>.csv` |
| `plot_dir` | `null` | Folder for the figures; `null` means the folder of the CSV file, wherever that was set |
| `python` | `null` | Python interpreter for the plotter; `null` falls back on `NBODY_PYTHON` (Section 3.4) |
| `plotter` | `null` | Plotter script; `null` means `scripts/plot_log.py` |

All four paths are relative to the project root (Section 4.3). The command-line arguments override `csv`, `plot_dir` and `python`.

### 6.10 The example experiments

| File | Bodies | Integrator | Force | Plots and output | C++ runtime |
|---|---|---|---|---|---|
| `binary_quick.json` | explicit, 2 | L2 | direct | the minimal file: only the required keys and one plot switch; default output folder | < 0.01 s |
| `figure_eight.json` | explicit, 3 | VV4 | direct | all panels, closure report; explicit CSV path, figures beside it | ≈ 0.01 s |
| `figure_eight_euler.json` | explicit, 3 | FE1 | direct | only the x-y projection and `H_rel`, narrower figure; no `output` block | < 0.01 s |
| `plummer_barnes_hut.json` | Plummer, 64 | VV4 | Barnes-Hut, θ = 0.5 | 3D, x-y and x-z, all errors; 6 orbits; PDF, every panel also separately; data and figures in separate folders | ≈ 0.1 s |
| `hot_swap_random.json` | random sphere, 20 | L2 → RK2 → FR4 → RK4 → VV4 → FE1 | Barnes-Hut, θ = 0.5 | 3D, x-y, all errors with shaded segments; 8 orbits; 200 dpi | ≈ 0.1 s |

The runtimes are those of an optimised build. The same experiments take from under a second to about half a minute in the notebook. Running the figure-eight files through both implementations gives the same closure errors and maximum energy errors to the printed precision (the energy errors differ only at the level of rounding, about 10⁻¹⁴, because the pair forces are summed in a different order).

### 6.11 Writing a new experiment

1. Copy the example closest to what is needed into `experiments/` under a new name.
2. Change `name` and `description`, and record the purpose of the run in `_comment` keys.
3. Choose the `integrator` (or a schedule), the `force` and the `bodies`.
4. Set `time`: choose a convenient `unit`, then `duration`, `n_steps` (accuracy) and `n_frames` (resolution of the record). Keep `n_steps` divisible by `n_frames`, and `n_frames` divisible by the number of integrators.
5. Select the panels in `plots`, and choose the file format.
6. Optionally set the destinations in `output`; otherwise the results go to `results/<file name>/`.
7. Check the file with `./build/main experiments/<file>.json --check`, then run it without `--check`.

---

## 7. Output files

A run with the CSV destination `<dir>/<stem>.csv` writes three files into `<dir>`, all named after the CSV file:

| File | Written by | Content |
|---|---|---|
| `<stem>.csv` | `data_analysis::log_to_csv` | The log table (7.1) |
| `<stem>_segments.csv` | `data_analysis::log_to_csv` | One line per integrator segment, with the columns `row,t,label` |
| `<stem>_meta.json` | `pipeline::save_results` | The run description read by the plotter (7.2) |

and the plotter writes the figures into the plot folder (Section 8.4). Existing files are overwritten, and missing folders are created.

### 7.1 The CSV table

The first line is the header, followed by one line per logged frame (`n_frames + 1` lines, beginning with the initial state):

| Column(s) | Content |
|---|---|
| `t` | Simulated time of the frame, in simulation units |
| `H` | Absolute Hamiltonian `T + V` |
| `P_abs`, `L_abs` | Norms of the total linear and angular momentum |
| `H_rel`, `P_rel`, `L_rel` | Relative errors with respect to `t = 0` (Eq. (15)) |
| `x_1`, `y_1`, `z_1`, …, `x_N`, `y_N`, `z_N` | Displacement of every body, numbered from 1 |

Values are written in the shortest decimal form that reads back to exactly the same double, so no precision is lost between C++ and Python. The file loads directly with `pandas.read_csv`, with NumPy's `loadtxt` or `genfromtxt` (skipping or naming the header), or in any spreadsheet program. The conserved quantities are always evaluated with exact pair sums, also when the forces come from the tree, so runs with different force routines are judged on the true energy.

### 7.2 The meta file

The meta file is a JSON object that describes the run completely, so that the plotter needs no other input:

| Key | Content |
|---|---|
| `experiment` | name, description, source file and seed |
| `files` | the CSV file, the segments file and the plot folder, written relative to the meta file itself (e.g. `"."` or `"../plots"`), and the file-name stem of the figures |
| `title` | the figure title |
| `system` | `N`, `G`, softening and the kind of initial conditions |
| `integrator` | the schedule of keys and their readable labels |
| `force` | method, `theta` and a readable description |
| `time` | all keys of the `time` block together with the derived `t_total`, `dt`, `steps_per_frame` and `frames_per_segment` |
| `segments` | first row, start time and label of every integrator segment |
| `summary` | runtime, `H_0`, `|P_0|`, `|L_0|`, the maximum relative errors, the final energy error and, if requested, the closure errors |
| `plots` | the complete `plots` block with every default filled in |

Because all paths inside are relative, a results folder can be moved, archived or copied to another machine and still be plotted there. The meta file is written even when plotting is disabled, so figures can be made later.

---

## 8. The Python plotter

### 8.1 How it is started

After the files of a run have been written, `pipeline::plot_results` starts the script `scripts/plot_log.py` as a separate process, passing the meta file as its only argument, and waits for it to finish. The C++ program never passes plot settings on the command line: the `plots` block of the experiment file, checked and completed by the loader and copied into the meta file, is the single source of every setting. Changing a figure therefore means editing the experiment file, never the C++ code.

If the plotter cannot run (Python not found, Matplotlib missing, a script error), the simulation results are not lost: the CSV and meta files are already on disk, the exact command is printed, and the program finishes with exit status 3. An interpreter that cannot be found (exit code 127) produces a hint on how to name the right one.

### 8.2 Precedence of the settings

Each setting is taken from the first of the following that provides it: the command line of the C++ program (`--show`, `--no-show`, `--plots`), the command-line options of the script (8.5), the `plots` block in the meta file, and finally the script's defaults (`PLOT_DEFAULTS`, identical to those of the C++ loader and only relevant when a bare CSV file without meta file is plotted).

### 8.3 The figure

The combined figure has up to two rows, exactly as in the notebook:

- **Orbit row:** the 3D view and any of the 2D projections. The start of each orbit is marked with a cross and the end with a dot; all views share the same cubic limits (10 % beyond the furthest drawn point), and the 2D views use an equal aspect ratio, so lengths along different axes are directly comparable.
- **Conservation row:** `H_rel`, `P_rel` and `L_rel` against time in the experiment's `unit`. On logarithmic axes the exact zeros at `t = 0` are drawn at a floor of 10⁻¹⁸, and the axis begins one decade below the smallest non-zero value, so that the floor does not compress the error curve. For hot-swap schedules every integrator segment is shaded and labelled with its key.

Each row is a Matplotlib sub-figure with its own number of columns, so any combination of panels is laid out without gaps. A row without selected panels is left out; if every panel is switched off, nothing is drawn.

**Body selection.** If the system has more bodies than `max_bodies` and no `highlight` list is given, the `max_bodies` bodies that stay closest to the origin over the whole run are drawn, and the final positions of all bodies appear as grey dots. Escapers would otherwise stretch the axes and squash the rest of the system. The choice is deterministic, so the same run always produces the same figure.

**Overlapping orbits.** With up to five drawn bodies the line widths decrease from the first body to the last, so that bodies sharing one curve, as in the figure-eight, remain visible as nested bands. Legends appear on the orbit panels when they have at most eleven entries.

### 8.4 File names

The combined figure is saved as `<plot folder>/<stem>.<format>`, where `<stem>` is the name of the CSV file. With `separate`, every panel is additionally saved as a narrower figure of its own, named `<stem>_orbit_3d`, `<stem>_orbit_xy`, `<stem>_orbit_xz`, `<stem>_orbit_yz`, `<stem>_h_rel`, `<stem>_p_rel` and `<stem>_l_rel` (only the selected ones), each with the title wrapped above it.

### 8.5 Running the plotter by hand

The script can be run on its own, for instance to re-draw old results in another format. Its argument is either a meta file or a CSV file; given a CSV file, it looks for `<stem>_meta.json` beside it and, failing that, for `<stem>_segments.csv`, and otherwise uses its defaults.

```
python3 scripts/plot_log.py results/figure_eight/figure_eight_meta.json
python3 scripts/plot_log.py results/figure_eight/figure_eight.csv --format pdf --separate --out figures/
```

| Option | Meaning |
|---|---|
| `--out <dir>` | Folder for the figures (default: the plot folder named in the meta file, else the CSV file's folder) |
| `--format png\|pdf\|svg` | File type |
| `--dpi <n>` | Resolution of PNG figures |
| `--separate`, `--no-separate` | Also save every panel separately |
| `--show`, `--no-show` | Open an interactive window after saving |
| `--title <text>` | Figure title |

The script exits with status 0 on success, 1 if the run cannot be read, and 4 if Matplotlib is not installed for the interpreter that runs it (the message names that interpreter and how to install Matplotlib for it). Without `--show` it uses Matplotlib's non-interactive backend, so it also works on a machine without a display.

### 8.6 Structure of the script

The script mirrors the notebook's plotter. `Run` holds a loaded run: the column names, the table as a NumPy array, the number of bodies, the segments and the meta description; it offers single columns by name and the trajectories in the notebook's `(body, frame, coordinate)` layout. `load_run` builds a `Run` from a meta or CSV file. `choose_bodies` is the notebook's `choose_bodies_plot`. `Scene` computes everything the panels share (chosen bodies, colours, line widths, common limits, final positions) and draws the individual panels: the 3D view, a 2D projection, and a conservation panel. `plot_combined` arranges the panels into the two-row figure, and `plot_separate` produces one figure per panel. `main` reads the command line, merges the settings and saves the files.

---

## 9. Structure of Arrays in this framework

### 9.1 The idea

The notebook stores a system as a list of `Body` objects, each holding its own position, velocity and acceleration: an *Array of Structures* (AoS). In memory, the components of different bodies are interleaved, so a loop that only needs, say, the x-displacements of all bodies has to skip over everything else.

The C++ port stores the same information as a *Structure of Arrays* (SoA): every component of every body is held in an array of its own. The system of bodies, `Object`, consists of ten arrays of equal length,

| Arrays | Quantity |
|---|---|
| `dx`, `dy`, `dz` | displacement |
| `vx`, `vy`, `vz` | velocity |
| `ax`, `ay`, `az` | acceleration |
| `mass` | mass |

and **body `i` is the `i`-th entry of each of them**. There is no object that represents a single body; a body is an index.

The benefit lies in the loops that dominate the cost of a simulation. The force routine streams through `dx`, `dy`, `dz` and `mass`; an integrator update such as $r \mathrel{+}= h\,v$ streams through one displacement array and the matching velocity array at a time. Contiguous arrays of doubles are read with full use of every cache line, and they are the layout that compilers vectorise most readily.

### 9.2 Making SoA convenient: views

Writing three loops by hand for every vector operation is error-prone (a stray `vy` in the `z` loop is easily overlooked). The namespace `soa` therefore provides *views*, which bundle the three arrays of one vector quantity without owning or copying them:

- `soa::Vec3Span` is a mutable view of three arrays `x`, `y`, `z`. Reading entry `i` assembles body `i` as a `Vec3` (a copy), and `set`, `add` and `sub` write a `Vec3` back into the three arrays.
- `soa::ConstVec3Span` is the read-only counterpart. A mutable view converts to it implicitly, so a function that only reads declares a read-only parameter.
- `soa::Vec3Array` owns three arrays and hands out views of them; it is the scratch storage of the framework (the Runge-Kutta stages, the Barnes-Hut node centres, the force comparison buffers).

`Object` returns views of its own arrays through `displacement()`, `velocity()` and `acceleration()`. Code can therefore work on three levels with the same data: one component of one body (`dx[i]`), one body as a vector (a view's entry `i`), or all bodies at once (a bulk operation on whole views).

### 9.3 Bulk operations and `per_axis`

Every bulk operation of `soa` (Section 11.1) is written once and handles the three axes internally. They are built on `per_axis`, which calls a given function object three times: first with the `x` arrays of all the views it is given, then with the `y` arrays, then with the `z` arrays. The function object itself deals with one axis only and therefore cannot mix components by mistake. New vector operations are written the same way.

### 9.4 The invariant and the lifetime of views

All ten arrays of an `Object` must always have the same length. This is why bodies are only added with `add` and the size is only changed with `resize` or `reserve`, which act on all ten arrays together, and why `is_consistent` exists for tests. Writing into the public arrays directly is allowed as long as their lengths are left unchanged. Views refer to the arrays without owning them, so a view taken before `add`, `resize` or `reserve` on the same container must not be used afterwards.

### 9.5 SoA elsewhere in the framework

The same principle is applied wherever many entities share the same fields:

- **The Barnes-Hut octree** (`physics::Nodes`) stores all cells as parallel arrays (centre, centre of mass, half-size, mass, first child, first body), and nodes refer to each other by index rather than by pointer (Section 16.2).
- **The Runge-Kutta workspace** holds the trial configuration as a second `Object` and the stage slopes as `Vec3Array` buffers (Section 17.5).
- **JSON objects** (`json::Value`) keep their keys and their values in two parallel arrays, which preserves the order of the file and makes duplicate keys easy to detect (Section 19).

### 9.6 Where the layout changes: the log table

The log table of a run is the one place where the data is deliberately arranged by row rather than by quantity. A logged frame is a single row of `7 + 3N` values (time, conserved quantities, then `x_1, y_1, z_1, …`), and the table is one flat, row-major array of doubles. This matches the notebook's two-dimensional NumPy array and maps one-to-one onto a CSV file, in which a row is a line. When a frame is logged, the logger reads the system's SoA arrays and writes them into the row body by body; when the plotter reads the CSV file, NumPy reshapes the displacement columns into the `(body, frame, coordinate)` layout of the notebook. The SoA layout thus serves the computation, and the row layout serves the record.

---

## 10. Vectors: `Vec3`

Declared in `include/helpers/Vec3.h++`. `Vec3` is a plain aggregate of three `double` components `x`, `y` and `z`, used for single displacements, velocities and accelerations. Planar problems simply keep `z = 0`. Almost every operation is `constexpr`, so vectors can also be computed at compile time.

| Operation | Meaning |
|---|---|
| default construction, construction from three numbers | zero vector; vector with the given components |
| `+`, `-`, unary `-` | addition, subtraction, negation |
| `*` and `/` with a scalar (scalar on either side for `*`) | scalar multiplication and division |
| `+=`, `-=`, `*=`, `/=` | the in-place forms |
| `==` | exact component-wise comparison (intended for tests) |
| `dot(a, b)`, `cross(a, b)` | scalar and vector product (`np.dot`, `np.cross`) |
| `norm_sq(a)`, `norm(a)` | squared length and length (`np.linalg.norm`); `norm_sq` avoids the square root when lengths are only compared |
| stream output | prints `(x, y, z)` |

Division by zero throws `std::invalid_argument` rather than producing infinities.

---

## 11. Bulk operations and the system of bodies: `soa` and `Object`

### 11.1 Views, buffers and bulk operations

Declared in `include/helpers/soa.h++`; the principle is explained in Section 9.

| Type | Description |
|---|---|
| `soa::Vec3Span` | Mutable view of three arrays of equal length; entry `i` reads body `i`, `set`, `add`, `sub` write it; `size()` is the number of bodies |
| `soa::ConstVec3Span` | Read-only view; entry `i` and `size()` only |
| `soa::Vec3Array` | Owning buffer of `n` vectors; `view()` returns a mutable view (a read-only one on a `const` buffer); `resize(n)` resizes all three arrays together. It must be sized before it is written to |

| Function | Effect |
|---|---|
| `axpy(y, k, x)` | $y_i \mathrel{+}= k\,x_i$, the update behind $r \mathrel{+}= h\,v$ and $v \mathrel{+}= h\,a$ |
| `scale(v, k)` | $v_i \mathrel{*}= k$ |
| `fill(v, u)` | $v_i = u$ (with the zero vector, clears accelerations) |
| `translate(v, u)` | $v_i \mathrel{+}= u$ (e.g. subtracting the centre of mass) |
| `copy(src, dst)` | $dst_i = src_i$ |
| `sum(v)` | $\sum_i v_i$ |
| `weighted_sum(v, w)` | $\sum_i w_i v_i$ (total momentum with $w = m$) |
| `weighted_norm_sq(v, w)` | $\sum_i w_i \lvert v_i\rvert^2$ (twice the kinetic energy with $w = m$) |
| `weighted_cross_sum(a, b, w)` | $\sum_i w_i\,(a_i\times b_i)$ (angular momentum with $w = m$, $a = r$, $b = v$) |
| `per_axis(f, views...)` | calls `f` with the `x` arrays of all views, then the `y` arrays, then the `z` arrays; `f` may take its arguments as mutable or read-only spans of doubles |

The operations that take two views assert that their sizes match.

### 11.2 `Object`

Declared in `include/helpers/object.h++`.

| Member | Description |
|---|---|
| default construction; construction with `n` | empty system; empty system with memory reserved for `n` bodies |
| `add(m, r, v)` | appends one body with mass `m`, displacement `r` and velocity `v`; its acceleration starts at zero (the notebook's `Body(m, r, v)`) |
| `size()`, `empty()` | number of bodies; whether there are none |
| `reserve(n)`, `resize(n)` | act on all ten arrays together; bodies created by `resize` are zero, mass included |
| `displacement()`, `velocity()`, `acceleration()` | mutable views, or read-only views on a `const Object` |
| `total_mass()` | $\sum_i m_i$ |
| `is_consistent()` | whether all ten arrays have the same length |
| `dx` … `az`, `mass` | the ten public arrays |

---

## 12. Shared helpers: `minimal`

Declared in `include/helpers/minimal.h++` (port of the notebook's helper cell).

### 12.1 Random numbers

All randomness in the framework is drawn from one generator, a `std::mt19937_64` seeded with `minimal::default_seed` (256, as in the notebook). Every run of a program therefore produces the same initial conditions, which the comparisons between integrators require.

| Function | Description |
|---|---|
| `rng()` | the shared generator, usable with any distribution of `<random>` |
| `set_seed(seed)` | re-seeds the shared generator |
| `random_uniform()` | uniform number in $[0, 1)$ (`rnd.random()`) |
| `random_direction()` | unit vector distributed uniformly over the sphere |

Because the generator is shared, the order of the draws matters: generating a second system, or drawing a number in between, changes every later number. Calling `set_seed` immediately before a generator restores reproducibility; the pipeline does exactly this with the experiment's `seed` before building the bodies.

### 12.2 Systems and frames

| Function | Description |
|---|---|
| `copy_bodies(bodies)` | independent copy with the accelerations reset to zero, so that every run starts from identical conditions |
| `to_com_frame(bodies, M)` | subtracts the centre-of-mass displacement and velocity in place, using the sum of the masses unless a total mass `M` is given; throws if the total mass is zero |
| `euclidean_distance(bodies, i, j)` | $\lvert r_i - r_j\rvert$ |

### 12.3 Setting up orbits

| Function | Description |
|---|---|
| `vel_init(bodies, i, G, d)` | random speed in $[0, \sqrt{G m_i / d})$, i.e. below the circular speed about body `i`, so that no body is ejected |
| `get_perpendicular(v)` | a vector perpendicular to `v` (not normalised): $(-v_y, v_x, 0)$, or $(0, 1, 0)$ if `v` lies on the $z$ axis |
| `vel_direction(bodies, i, j, v)` | velocity of magnitude `v` perpendicular to $r_j - r_i$ |

Used together, they give a satellite a tangential velocity about a central body: the distance from `euclidean_distance`, a speed from `vel_init`, a direction from `vel_direction`, followed by `to_com_frame` to remove the net drift.

---

## 13. Initial conditions: `procgen`

Declared in `include/procgen/plummer.h++` and `include/procgen/virialise.h++`.

| Function | Description |
|---|---|
| `plummer_scale_length(G, M)` | $a = 3\pi G M^2/16$, which gives the total energy $E=-1/4$ (Hénon units); about 0.589 for $G=M=1$ |
| `init_plummer(N, G, M, a, r_cut = 10)` | $N$ bodies of mass $M/N$ sampled from the Plummer sphere (Aarseth, Hénon & Wielen, 1974; Eqs. (21) to (27)), returned in the centre-of-mass frame. Bodies beyond `r_cut` × `a` are redrawn. Throws `std::invalid_argument` if `N` is zero or `a`, `r_cut` are not positive. |
| `init_random_sphere(N, G, M, R, e, delta, q_vir)` | $N$ bodies with unequal masses, distributed uniformly inside a sphere of radius $R$ (Experiment 3). Raw masses are uniform in $[1-\delta, 1+\delta]$ and normalised so that $\sum_i m_i = M$ exactly; radii follow $r = R\,X^{1/3}$ (uniform in volume); directions of displacement and velocity are isotropic. The system is moved to the centre-of-mass frame and virialised to `q_vir` with the softening `e`. Throws if `N` is zero, `M` or `R` is not positive, or `delta` lies outside $[0, 1)$. |
| `virialise(bodies, G, e, q_vir = 0.5)` | rescales all velocities so that $T/\lvert V\rvert$ equals `q_vir` exactly; $0.5$ is virial equilibrium, smaller values give a collapsing system. Throws if the kinetic energy is zero. |

Sampling meets the virial ratio only on average; `virialise` removes the sampling noise. It should be given the same softening as the force routine, since $V$ depends on it, and because it scales the velocities uniformly, it preserves a zero total momentum. With `delta = 0` the random sphere has equal masses. After the shift to the centre-of-mass frame a few bodies may lie slightly outside the radius $R$. Both samplers draw their random numbers in the same order as the notebook.

---

## 14. Conserved quantities: `verify`

Declared in `include/helpers/verificators.h++`. These functions measure how well a run conserves the Hamiltonian, the linear momentum and the angular momentum. They always use exact pair sums, also when the forces come from the Barnes-Hut tree.

| Function | Description |
|---|---|
| `t_abs(bodies)` | kinetic energy $T=\sum_i m_i\lvert v_i\rvert^2/2$ (Eq. (10)) |
| `v_abs(bodies, G, e)` | softened potential energy $V=-G\sum_{i<j}m_im_j/\sqrt{\lvert r_{ij}\rvert^2+e^2}$ (Eq. (11)), $\mathcal{O}(N^2)$ |
| `h_abs(V, T)` | Hamiltonian $H=T+V$ (Eq. (12)); the potential energy is the first argument |
| `p_abs(bodies)`, `l_abs(bodies)` | total linear and angular momentum as vectors (Eqs. (13), (14)) |
| `p_scale(bodies)`, `l_scale(bodies)` | characteristic sizes $\sum_i m_i\lvert v_i\rvert$ and $\sum_i m_i\lvert r_i\times v_i\rvert$ |
| `h_rel(H_0, H_n)` | relative energy error $\lvert H_n-H_0\rvert/\lvert H_0\rvert$ (Eq. (15)) |
| `vec_rel(X_0, X_n, scale)` | relative error of a conserved vector, $\lvert X_n-X_0\rvert/\lvert X_0\rvert$, with `scale` in place of $\lvert X_0\rvert$ when $\lvert X_0\rvert<10^{-12}\,$`scale` |
| `p_rel`, `l_rel` | `vec_rel` under the names used for $P$ and $L$ |
| `conservation_state(bodies, G, e)` | the structure `ConservationState` with `H`, `P` and `L` in one call |

The softening must be the one used by the force routine, otherwise $H$ is not the quantity that the integrator actually conserves. The scales matter for systems in their centre-of-mass frame: there $P_0$ is zero up to rounding, and dividing by $\lvert P_0\rvert$ would turn rounding noise into an arbitrarily large relative error, so `vec_rel` divides by the characteristic momentum instead. The scales are taken at $t=0$ and kept fixed for the whole run; the logger does this automatically.

---

## 15. Force evaluation: direct summation

Declared in `include/physics/accelerations.h++`.

| Function | Description |
|---|---|
| `acc(G, r, m, e, out)` | The SoA kernel: accelerations of the displacements `r` (a read-only view) with masses `m`, written into `out`. It needs no `Object`, so it can evaluate any set of positions held in a scratch buffer. |
| `acc(G, bodies, e, out)` | The same for a system, into a separate output view; the system is not modified. |
| `acc(G, bodies, e)` | Writes the accelerations into the system's own `ax`, `ay`, `az`: the call form expected by the integrators. |

All three compute $a_i=-G\sum_{j\neq i}m_j\,r_{ij}/(\lvert r_{ij}\rvert^2+e^2)^{3/2}$ (Eq. (4)). Each unique pair is evaluated once and applied to both bodies (Newton's third law), which halves the work of the notebook's double loop and conserves the total momentum to rounding. They throw `std::invalid_argument` if the sizes do not match or if the output view overlaps the displacements or masses. Because `acc` is overloaded, it cannot be passed by name where a callable is expected; a small lambda that selects the third form is used instead (the pipeline's `build_force` does this).

---

## 16. Force evaluation: the Barnes-Hut octree

Declared in `include/physics/barnes_hut.h++`. This module is the C++ counterpart of the notebook's Barnes-Hut cell and offers an $\mathcal{O}(N\log N)$ replacement for `physics::acc`.

### 16.1 The method in brief

Direct summation (Eq. (4)) evaluates every pair of bodies and costs $\mathcal{O}(N^2)$ per force evaluation. The Barnes-Hut method (Barnes & Hut, 1986) replaces a compact group of distant bodies by a single pseudo-body carrying their total mass at their centre of mass. The bodies are organised in an *octree*: a hierarchy of cubic cells, each of which can be split into eight equal octants.

**Construction.** The root cell is the smallest cube that encloses all bodies, enlarged by a small margin. A body descends from the root into the octant that contains it (Eq. (16)),

$$k=[x\geq c_x]+2\,[y\geq c_y]+4\,[z\geq c_z],\qquad k\in\{0,\dots,7\}$$

until it reaches an empty leaf. If the leaf is occupied, it is subdivided (the centre of child $k$ is shifted by a quarter of the parent side along each axis, Eq. (17)), the resident body is pushed down, and the descent continues. Cells at the depth `Nodes::max_depth` (32) are never subdivided, so that bodies at (almost) identical positions cannot cause unbounded recursion; they share a leaf.

**Mass moments.** Every cell stores its total mass $M_c$ and its centre of mass $\hat{R}_c$ (Eq. (18)),

$$M_c=\sum_{j\in c}m_j,\qquad \hat{R}_c=\frac{1}{M_c}\sum_{j\in c}m_j\,\hat{r}_j$$

computed from the leaves upwards.

**Tree walk.** The acceleration of body $i$ is obtained by walking the tree from the root. A cell of side $s=2\,\mathrm{half}$ at the distance $d=\lvert\hat{r}_i-\hat{R}_c\rvert$ is accepted as one softened point mass if (Eq. (19))

$$\frac{s}{d}<\theta,$$

and is otherwise opened and its children examined. A cell that contains body $i$ is always opened, regardless of the criterion (Salmon & Warren, 1994). Leaves are summed exactly, skipping body $i$ itself. $\theta=0$ opens every cell and reproduces direct summation; $\theta\approx0.5$ to $1$ is the usual range. The softening is the Plummer softening of Eq. (4), identical to that of `physics::acc`. The tree is rebuilt at every force evaluation, because the bodies move between evaluations.

### 16.2 Data layout

The whole tree is held by one `physics::Nodes` object as a Structure of Arrays (Section 9.5). Node `n` is the `n`-th entry of every array, and nodes refer to each other by index, never by pointer, so the arrays may grow during construction. The root is node 0.

| Array | Meaning |
|---|---|
| `centre` | geometric centre of the cell (a `Vec3Array`) |
| `com` | centre of mass $\hat{R}_c$ (a `Vec3Array`) |
| `half` | half of the side length |
| `mass` | total mass $M_c$ |
| `first_child` | index of child 0, or `NONE` for a leaf |
| `first_body` | first body held by a leaf, or `NONE` if empty |
| `next_body` | next body in the same leaf; one entry per **body**, not per node |

- **Contiguous children.** The eight children of a node are allocated together, so child `o` of node `n` is node `first_child[n] + o`, and the octant number of Eq. (16) maps directly to a child index.
- **Parents precede children.** A child always has a larger index than its parent, so the bottom-up pass that computes the mass moments, and the depth computation of `stats()`, are plain reverse sweeps over the arrays, without recursion.
- **Leaf lists.** A leaf holds one body, except at `max_depth`, where its bodies are chained through `next_body`. The walk sums a leaf body by body and exactly, so sharing a leaf costs no accuracy.

The memory cost is 80 bytes per node and 8 bytes per body.

### 16.3 Interface

| Function / member | Description |
|---|---|
| `acc_bh(G, bodies, e, theta, out)` | Barnes-Hut accelerations into `out` (size $N$); builds a fresh tree. Throws if `out` has the wrong size or `theta` is negative. |
| `acc_bh(G, bodies, e, theta = 0.5)` | The same into the system's own `ax`, `ay`, `az`. |
| `acc_bh_theta(theta)` | Returns a callable with the integrators' call form and `theta` fixed (captured by value, so it is safe to create inside a loop over several angles). |
| `force_error(a_tree, a_direct)` | Relative force error of every body, $\lvert\hat{a}_i^{\mathrm{BH}}-\hat{a}_i^{\mathrm{direct}}\rvert/\lvert\hat{a}_i^{\mathrm{direct}}\rvert$. |
| `Nodes::build(bodies)` | Builds the tree for the current positions, reusing the memory of the previous tree. |
| `Nodes::acceleration(i, bodies, G, e, theta)` | Acceleration of body `i` from the walk; `const`, so concurrent calls for different bodies are safe. |
| `Nodes::stats()` | `TreeStats` with the number of nodes, the number of non-empty leaves and the maximum depth. |
| `Nodes::size()`, `is_leaf(n)`, `child(n, o)` | Number of nodes; whether `n` is a leaf; index of child `o` of `n`. |
| `Nodes::octant(n, r)`, `contains(n, r)` | The octant of Eq. (16), and the containment test of the opening rule. |
| `Nodes::NONE`, `Nodes::max_depth` | The "no child / no body" marker and the depth limit (32). |

The construction helpers (`add`, `subdivide`, `append`, `insert`, `moments`) are private. A program that evaluates forces many times can keep one `Nodes` object and call `build` before every evaluation to avoid reallocating the arrays; `acc_bh` itself constructs a new tree on every call. The single-body walk returns exactly the value that `acc_bh` writes for that body, which makes it suitable for inspecting individual bodies.

---

## 17. Time integrators and the registry

Declared in the headers of `include/integrators/`, all in the namespace `integrators`. These are the C++ counterparts of the six `run_*` functions of the notebook.

### 17.1 Overview

| Key | Scheme | Functions | Header | Order | Symplectic | Force evaluations per step |
|---|---|---|---|---|---|---|
| L2 | Leapfrog, kick-drift-kick | `leapfrog_step`, `leapfrog_run` | `leapfrog.h++` | 2 | yes | 1 |
| VV4 | Velocity Verlet, Yoshida composition | `vv4_step`, `vv4_run` (and the 2nd-order `vv_step`) | `verlet4.h++` | 4 | yes | 3 |
| FR4 | Forest-Ruth (Forest & Ruth, 1990) | `fr4_step`, `fr4_run` | `forest_ruth.h++` | 4 | yes | 3 |
| FE1 | Forward (explicit) Euler | `euler_step`, `euler_run` | `euler.h++` | 1 | no | 1 |
| RK2 | Runge-Kutta, explicit midpoint (Runge, 1895) | `rk2_step`, `rk2_run` | `runge_kutta.h++` | 2 | no | 2 |
| RK4 | classical Runge-Kutta (Kutta, 1901) | `rk4_step`, `rk4_run` | `runge_kutta.h++` | 4 | no | 4 |

The force evaluations per step include the evaluation at the new displacements, which the next step reuses as its starting acceleration, so no force is ever evaluated twice.

### 17.2 The common contract

- **`*_run(bodies, G, e, h, steps, force)`** first computes $a(r_0)$ with `force`, so the stored accelerations need not be valid on entry (e.g. straight after `Object::add` or `minimal::copy_bodies`), and then makes `steps` steps of size `h`, advancing the system in place. A run of $n$ steps costs $k\,n+1$ force evaluations, with $k$ from the table. It throws `std::invalid_argument` if `force` is empty.
- **`*_step(bodies, G, e, h, force)`** makes a single step. On entry `ax`, `ay`, `az` must hold $a(r_n)$; on exit they hold $a(r_{n+1})$, so consecutive steps can be chained without further force evaluations. `h` may be negative, which integrates backwards in time.
- On exit of either function, **the displacements and velocities refer to the same instant**: the half-step velocity of the Leapfrog and the sub-steps of the Yoshida, Forest-Ruth and Runge-Kutta schemes are all completed inside the step. The state left behind by one integrator is therefore an ordinary phase-space point from which any other integrator can continue; this is what makes hot-swap schedules exact.
- Because every `*_run` recomputes $a(r)$ on entry, which depends only on the displacements, splitting one run into several consecutive calls gives the same result as a single call. The pipeline relies on this: it calls the run function once per frame, at the cost of one extra force evaluation per frame. Where that cost matters, the step functions can be chained directly after one initial force evaluation.

### 17.3 Force routines

An integrator receives its force routine as an `integrators::Force` (declared in `integrators/force.h++`), a `std::function` taking `G`, the system and `e`, which must write the accelerations of the current displacements into the system's own `ax`, `ay`, `az`. Direct summation fits this form through a lambda that selects the third overload of `physics::acc`, and the Barnes-Hut tree through `physics::acc_bh_theta(theta)`. Any other callable with the same signature works as well; the notebook's `CountedForce`, which counts the force evaluations of a run, becomes a lambda that increments a captured counter before calling the actual force routine.

### 17.4 Using the integrators

All six `*_run` functions take the same arguments, so replacing one integrator by another, or direct summation by the tree, changes a single name and nothing else. To compare integrators fairly, every run should start from its own copy of the same initial conditions, made with `minimal::copy_bodies`. To record a run in frames by hand (as the pipeline does), a run function is called for `steps_per_frame` steps per frame, and the conserved quantities or a logger row are taken in between.

### 17.5 Scratch storage of the Runge-Kutta steps: `RKWorkspace`

A Runge-Kutta stage requires the accelerations of a *trial* configuration, $r_n + c\,h\,k_r$, which is not the state the bodies are in. The notebook's `acc_stage` writes the trial displacements into the bodies temporarily and restores them afterwards. The C++ port writes them into a separate system instead, `RKWorkspace::stage`, which carries the masses of the real system; the force routine is called on that system, so the real one is never modified before the step is complete, and any force routine works without change.

| Member | Description |
|---|---|
| `stage` | an `Object` with the masses of the system and the trial displacements; the force writes the stage slopes $k_v$ into its accelerations |
| `k_r` | displacement slope of the latest stage |
| `sum_r`, `sum_v` | weighted sums of the slopes (RK4 only) |
| `prepare(bodies)` | sizes all buffers and copies the masses; called by the step functions themselves |

`rk2_run` and `rk4_run` allocate one workspace and reuse it for every step. When steps are chained by hand, one workspace should likewise be created once and passed to every step; the step overloads without a workspace allocate a new one on every call and are meant for single steps only. A workspace may be passed in any state and reused for a system of a different size.

### 17.6 The registry

Declared in `include/integrators/registry.h++`. `integrators::registry` is a compile-time table of six `IntegratorInfo` entries, one per integrator, each holding the key, the readable label used in plot titles, the order, whether the scheme is symplectic, the force evaluations per step, and a pointer to the `*_run` function. It is the C++ form of the notebook's `integrator_registry` and the only place where the JSON keys are connected to the functions.

| Function | Description |
|---|---|
| `find_integrator(key)` | pointer to the entry with that key, or null if there is none |
| `get_integrator(key)` | the entry; throws `std::invalid_argument` naming the key and listing the available keys |
| `registry_keys()` | all keys as one comma-separated string, for messages |

A hot-swap schedule is simply a sequence of registry lookups whose run functions advance the same system one after another. A new integrator becomes available to every JSON file, every schedule and the `--list` command by implementing a `*_run` function with the common signature and contract (17.2) and adding one entry to the table.

### 17.7 Coefficients and relations between the schemes

| Constant | Value | Meaning |
|---|---|---|
| `yoshida::w1`, `yoshida::w0` | $1/(2-2^{1/3})$, $-2^{1/3}/(2-2^{1/3})$ | sub-step sizes of VV4, as fractions of `h` |
| `forest_ruth::chi` | $(2^{1/3}+2^{-1/3}-1)/6$ | real root of $48\chi^3+24\chi^2-1=0$ |
| `forest_ruth::c` | $(\chi+\tfrac12,\,-\chi,\,-\chi,\,\chi+\tfrac12)$ | kick coefficients of FR4 |
| `forest_ruth::d` | $(2\chi+1,\,-4\chi-1,\,2\chi+1,\,0)$ | drift coefficients of FR4 |

Two of the six integrators coincide algebraically with others, which should be kept in mind when their results are compared:

- **L2 and the Velocity Verlet step.** The kick-drift-kick Leapfrog and `vv_step` are the same scheme and produce identical results.
- **FR4 and VV4.** The drift coefficients of FR4 equal the Yoshida sub-steps, $d = (w_1, w_0, w_1, 0)$, and its kick coefficients equal the merged half-kicks of three consecutive Velocity Verlet steps, $c = (w_1/2,\,(w_1+w_0)/2,\,(w_0+w_1)/2,\,w_1/2)$. FR4 is therefore the same method as VV4; the two differ only in the rounding of the merged kicks, and their results agree to rounding error.

---

## 18. The logger: `data_analysis`

Declared in `include/analysis/logger.h++` (port of the notebook's logger). The log of one run is a `Log` structure whose central member is the table described in Section 7.1: a flat, row-major array of doubles with one row per frame and `7 + 3N` columns (Section 9.6). The table is preallocated for the whole run and filled with NaN, so logging a frame never reallocates and unwritten rows are recognisable.

| Member of `Log` | Content |
|---|---|
| `table`, `columns`, `index` | the table, its column names, and the map from name to column number |
| `n_rows`, `N` | rows written so far; number of bodies |
| `G`, `e` | constants used for every row |
| `H_0`, `P_0`, `L_0`, `P_scale`, `L_scale` | references of the relative errors, taken at row 0 |
| `segments` | (first row, label) of every integrator segment |
| `n_columns()`, `capacity()` | number of columns; number of rows allocated |

| Function | Description |
|---|---|
| `init_log(G, e, bodies, n_frames, t = 0)` | creates the log for `n_frames + 1` rows, stores the references and logs the initial state as row 0; throws if $H_0 = 0$, since the relative energy error would be undefined |
| `log_state(log, bodies, t)` | appends the current state as the next row (absolute and relative values computed in the same call); throws if the log is full or the number of bodies differs |
| `log_segment(log, label)` | marks the start of an integrator segment at the last logged row, which is the state handed over to the new integrator |
| `log_rows(log)` | read-only view of the rows written so far |
| `log_column(log, name)` | one column by name (a copy, since a column is strided in a row-major table); throws for an unknown name |
| `log_trajectories(log)` | trajectories with the body index first and the frame second, the notebook's `(N, rows, 3)` layout |
| `log_summary(log, os)` | prints $H_0$, $\lvert P_0\rvert$, $\lvert L_0\rvert$, the maximum relative errors (ignoring NaN) and the final energy error |
| `log_to_csv(log, path)` | writes the rows logged so far as CSV, plus the segments file if there are segments; creates missing folders |

Every accessor works on the written rows only, so a run that was interrupted half-way can still be inspected and saved.

---

## 19. The JSON module: `json`

Declared in `include/io/json.h++`. A small, dependency-free implementation of JSON, written for the experiment files and the meta file.

**Values.** A `json::Value` holds one of six types: null, boolean, number, string, array or object. Values are constructed directly from booleans, numbers and strings; empty arrays and objects are created with `Value::array()` and `Value::object()` and filled with `push_back` and `set` (which replaces an existing key and can be chained). Type queries (`is_null`, `is_bool`, `is_number`, `is_string`, `is_array`, `is_object`) and typed accessors (`as_bool`, `as_number`, `as_string`, `as_array`) are provided; an accessor used on the wrong type throws `json::TypeError`. Objects are searched with `find` (null if absent), `contains` and `at`, and list their keys in file order with `keys`. A number additionally remembers whether it was written as a whole number, which `is_integer` reports and the loader uses for counts.

**Objects in SoA form.** An object stores its keys and its values as two parallel arrays (Section 9.5). This keeps the order of the file, lets the writer reproduce the order in which an object was built, and makes duplicate keys trivial to detect. Experiment files have a few dozen keys at most, so a linear search is faster than a hash map here.

| Function | Description |
|---|---|
| `parse(text)` | parses a complete document; throws `json::ParseError` with line and column |
| `parse_file(path)` | reads and parses a file; errors read `file:line:column: invalid JSON: …`, a form that editors such as CLion turn into a link |
| `dump(value, indent = 2)` | serialises a value; numbers in shortest round-trip form, whole numbers written as fractions keep their decimal point (`1.0`), NaN and infinities become null, and arrays of plain values stay on one line |
| `write_file(value, path, indent = 2)` | writes a value to a file, creating missing folders |
| `type_name(type)` | name of a type for messages |

The parser is strict (Section 6.2), guards against excessive nesting, and decodes `\u` escapes including surrogate pairs to UTF-8.

---

## 20. The pipeline modules: `pipeline`

### 20.1 The experiment description: `experiment.h++`

`pipeline::Experiment` is the checked, fully resolved description of one experiment, the C++ form of the notebook's `cfg` dictionary. It consists of the name, description, source file, seed, `G` and softening, the integrator `schedule` (a list of keys), and one structure per block: `ForceConfig` (method and `theta`), `TimeConfig` (the keys of the `time` block and the derived `t_total`, `dt`, `steps_per_frame` and `frames_per_segment`), `BodiesConfig` (the type and the fields of every type, an explicit list being a list of `BodySpec` with mass, displacement and velocity), `PlotConfig`, `ReportConfig` and `OutputConfig`. Every field carries its default, so a default-constructed structure describes the defaults of Section 6.

| Function | Description |
|---|---|
| `load_experiment(path)` | reads, checks and completes a file; throws `pipeline::ExperimentError` naming the file and the key at fault, or `json::ParseError` for malformed JSON |
| `load_experiment(value, source)` | the same for an experiment already held as a `json::Value`, e.g. one built in code for a quick test (the notebook's dictionary form) |
| `plots_to_json(plots)` | the completed `plots` block as JSON, as written into the meta file |
| `force_method_name`, `bodies_type_name` | the JSON spellings of the enumerations |

Internally, every block is passed through a schema check, the notebook's `check_block`: a list of required keys, a list of optional keys, rejection of anything else, and the underscore rule. Each value is then read with a checker for its kind (positive number, non-negative number, whole number, boolean, string, three-vector), which produces the error messages of Section 6.

### 20.2 Running experiments: `runtime.h++`

| Function | Description |
|---|---|
| `build_force(cfg)` | the force routine of the experiment (the notebook's `build_force`) |
| `build_bodies(cfg)` | the initial conditions, after re-seeding the generator (the notebook's `build_bodies`) |
| `simulate(cfg, os)` | builds, prints the header, logs and integrates frame by frame through the schedule, and prints the summary and closure report; writes no file. Returns a `RunResult`. |
| `save_results(result, options, os)` | decides the CSV, meta and plot paths and writes the CSV, segments and meta files |
| `plot_results(result, options, os)` | starts the plotter unless plotting is disabled; returns whether figures were made |
| `run_experiment(cfg or path, options, os)` | the three steps above in sequence (the notebook's `run_experiment`) |

`RunResult` holds everything a run produced: the experiment, the log, an independent copy of the initial conditions, the bodies in their final state, the runtime inside the integrators, the closure errors, the paths of the CSV file, meta file and plot folder, and whether plotting succeeded. `RunOptions` carries the command-line overrides (CSV path, plot folder, plotting on or off, interactive window, interpreter). Since simulation, saving and plotting are separate functions, a program of one's own can, for example, simulate many variations of one experiment in a loop and save only some of them, or analyse a `RunResult` directly in C++ without writing any file.

### 20.3 Handing a run to Python: `plotter.h++`

| Function | Description |
|---|---|
| `project_root()` | the folder of `CMakeLists.txt` as recorded by CMake, or the working directory without it |
| `resolve_from_root(path)` | keeps absolute paths, takes relative ones relative to the project root |
| `python_interpreter(requested)` | the interpreter according to the precedence of Section 3.4 |
| `plotter_script(requested)` | the requested script, or `scripts/plot_log.py` in the project root |
| `plotter_command(call)` | the shell command for a `PlotterCall`, with every argument quoted |
| `run_plotter(call, os)` | prints and runs the command, waits for it, and reports failures with a hint; returns whether it succeeded |

A `PlotterCall` names the interpreter, the script, the meta file and an optional override of the interactive window. The plotter is started through the system shell; arguments are quoted so that paths with spaces or quotes are passed intact.

---

## 21. Correspondence with the notebook

**Helpers, initial conditions and conserved quantities**

| Notebook | C++ | Remark |
|---|---|---|
| `class Body` (list of objects) | `Object` (one object for all bodies) | SoA instead of a list of bodies |
| NumPy vector operations | `Vec3`, `soa::` bulk operations | |
| `rnd.seed(seed)`, `rnd.random()` | `minimal::set_seed`, `minimal::random_uniform` | same default seed, 256; a different generator, so the numbers differ |
| `copy_bodies`, `random_direction`, `to_com_frame` | `minimal::` functions of the same names | |
| `euclidian_distance` | `minimal::euclidean_distance` | spelling corrected |
| `vel_init`, `get_perpendicular`, `vel_direction` | `minimal::` functions of the same names | |
| `init_plummer`, `init_random_sphere`, `virialise` | `procgen::` functions of the same names | random numbers drawn in the same order; invalid arguments throw |
| `t_abs` | `verify::t_abs` | $m\lvert v\rvert^2/2$ instead of $\lvert p\rvert^2/(2m)$; no division |
| `v_abs`, `h_abs`, `h_rel`, `p_abs`, `p_scale`, `l_abs`, `l_scale`, `vec_rel` | `verify::` functions of the same names | plus the aliases `p_rel`, `l_rel` |
| `conservation_state` | `verify::conservation_state` | returns a structure `{H, P, L}` |
| `acc` | `physics::acc` | Newton's third law halves the work |

**Integrators**

| Notebook | C++ | Remark |
|---|---|---|
| `acc_func` argument of `run_*` | `integrators::Force` | any callable with the same call form |
| `CountedForce` | a capturing lambda (Section 17.3) | |
| `run_l_2`, `run_vv_4`, `run_fr_4`, `run_fe_1`, `run_rk_2`, `run_rk_4` | `leapfrog_run`, `vv4_run`, `fr4_run`, `euler_run`, `rk2_run`, `rk4_run` | each with a `*_step` function |
| `yoshida_x1`, `yoshida_x0`, `fr_chi`, `fr_c`, `fr_d` | `yoshida::w1`, `yoshida::w0`, `forest_ruth::chi`, `forest_ruth::c`, `forest_ruth::d` | |
| `acc_stage` | `RKWorkspace::stage` | trial displacements in a separate system |
| `integrator_registry` | `integrators::registry` | adds the force evaluations per step |

L2, FR4, FE1, RK2 and RK4 perform the same updates as the notebook in the same order, and VV4 uses the kick-drift-kick form of the Velocity Verlet step, which is algebraically identical to the notebook's form but needs no copy of $a_n$. Since `physics::acc` sums the pair forces in a different order, results agree with the notebook to rounding error rather than bit for bit.

**Barnes-Hut**

| Notebook | C++ | Remark |
|---|---|---|
| `max_depth_bh` | `Nodes::max_depth` | same value, 32 |
| `class Node` (one object per cell) | `Nodes` (one object for all cells) | SoA instead of a linked tree |
| `octant_bh`, `subdivide_bh`, `insert_bh`, `contains_bh` | `Nodes::octant`, `subdivide`, `insert`, `contains` | Eqs. (16), (17) |
| `moments_bh` | `Nodes::moments` | Eq. (18); reverse sweep instead of recursion |
| `build_tree_bh` | `Nodes::build` | same bounding cube and margin |
| `node_acc_bh` | `Nodes::acceleration` | Eq. (19); explicit stack instead of recursion |
| `acc_bh`, `acc_bh_theta` | `physics::acc_bh`, `physics::acc_bh_theta` | |
| `force_error_bh`, `tree_stats_bh` | `physics::force_error`, `Nodes::stats` | |

The intentional differences of the Barnes-Hut port do not change the algorithm: the walk uses an explicit stack of fixed size, since the depth is bounded; the opening test is evaluated as $s^2<\theta^2d^2$, which avoids a square root, so a negative $\theta$ is rejected; softened distances use `s * sqrt(s)` instead of a power function; and the leaf list is chained through `next_body` instead of a Python list.

**Logger, loader, runtime and plotter**

| Notebook | C++ / Python | Remark |
|---|---|---|
| `init_log`, `log_state`, `log_segment`, `log_rows`, `log_column`, `log_trajectories`, `log_summary` | `data_analysis::` functions of the same names | `log_column` returns a copy |
| saving the log (not implemented) | `data_analysis::log_to_csv` | plus the segments file |
| `schema_*`, `check_block`, `check_positive` | internal to `pipeline/experiment.cpp` | same rules; additionally rejects duplicate keys and checks every value's type |
| `load_experiment(source)` | `pipeline::load_experiment(path)` or `(json::Value)` | the dictionary form becomes a `json::Value` |
| `build_force`, `build_bodies` | `pipeline::build_force`, `pipeline::build_bodies` | |
| `run_experiment(source, show)` | `pipeline::run_experiment`, the `main` program | results are saved to disk; plotting runs in a separate process |
| `run_experiments(sources)` | `main` with several files or a folder | a failing experiment does not stop the others |
| the result dictionary | `pipeline::RunResult` | adds the output paths |
| `plot_defaults` | `pipeline::PlotConfig`, `PLOT_DEFAULTS` in the script | extended by file settings |
| `plot_log`, `choose_bodies_plot` | `scripts/plot_log.py` (`plot_combined`, `choose_bodies`) | adds per-panel files |
| – | the `output` block, the meta file | new |

---

## 22. Known limitations

**General**

- **`verify::v_abs` is $\mathcal{O}(N^2)$.** Monitoring the energy of a large system is as expensive as one direct force evaluation, also when the forces come from the tree. The pipeline evaluates it once per logged frame, so `n_frames` should be kept moderate for large $N$.
- **One shared random generator.** Reproducibility depends on the order of all draws in a program. The pipeline re-seeds before every experiment; programs of one's own should call `minimal::set_seed` before every generator whose output is to be compared. The C++ generator is not Python's, so the same seed gives different, though statistically equivalent, initial conditions in the notebook and here.
- **Views are not owning.** A view taken from an `Object` or a `Vec3Array` dangles after `add`, `resize` or `reserve` on that container.

**Integrators**

- **Fixed step size only.** All six integrators advance with a constant `h`; there is no adaptive or individual time-stepping, so the closest encounters of a collisional system limit the step size of the whole run.
- **One extra force evaluation per frame in the pipeline.** Calling a `*_run` function once per frame recomputes $a(r)$ on entry. For `steps_per_frame` of 1 or 2 this is a noticeable fraction of the cost; larger frame intervals make it negligible.
- **The Runge-Kutta step overloads without a workspace allocate on every call.** Loops over `rk2_step` or `rk4_step` should pass one `RKWorkspace`.

**Barnes-Hut**

- **Momentum is not conserved exactly.** The tree forces do not obey Newton's third law, so the total linear and angular momentum drift, and the energy error is larger than for direct summation.
- **The tree is rebuilt, and its memory reallocated, at every `acc_bh` call.** A persistent `Nodes` object whose `build` is called repeatedly reuses its memory; this is not yet exposed through `acc_bh` or the pipeline.
- **Monopole approximation only**, and **single-threaded**, although `Nodes::acceleration` is independent for different bodies and could be parallelised.
- **Relative force errors are ill-defined where the exact force vanishes**: `force_error` returns infinity or NaN for such a body.
- **Bodies closer together than about $2^{-32}$ of the root side share a leaf.** They are summed exactly, but a dense clump of such bodies would make that leaf expensive. This is the behaviour of the notebook.

**Pipeline**

- **One run per file.** A JSON file describes one run; comparisons, such as direct summation against Barnes-Hut, are made by running several files and comparing their CSV tables. Parameter sweeps are not yet expressed in the file format.
- **The whole log is held in memory** until the run ends, at $8\,(n_\text{frames}+1)(7+3N)$ bytes; 1000 frames of $10^4$ bodies take about 240 MB. The CSV file is correspondingly large (roughly two to three times the size in memory, since every value is written as text).
- **The plotter is started through the system shell.** This has been tested on macOS and Linux; on Windows the quoting follows `cmd.exe` rules but is untested.
- **Plots draw at most a few dozen orbits legibly.** For large $N$, `max_bodies` or `highlight` should be used, and the grey dots of the final positions become the main view of the system.

---

## References

- Aarseth, S. J., Hénon, M. and Wielen, R. (1974) A comparison of numerical methods for the study of star cluster dynamics. *Astronomy and Astrophysics*, 37, 183–187.
- Barnes, J. and Hut, P. (1986) A hierarchical $\mathcal{O}(N\log N)$ force-calculation algorithm. *Nature*, 324, 446–449.
- Chenciner, A. and Montgomery, R. (2000) A remarkable periodic solution of the three-body problem in the case of equal masses. *Annals of Mathematics*, 152(3), 881–901.
- Forest, E. and Ruth, R. D. (1990) Fourth-order symplectic integration. *Physica D*, 43(1), 105–117.
- Kutta, W. (1901) Beitrag zur näherungsweisen Integration totaler Differentialgleichungen. *Zeitschrift für Mathematik und Physik*, 46, 435–453.
- Moore, C. (1993) Braids in classical dynamics. *Physical Review Letters*, 70(24), 3675–3679.
- Plummer, H. C. (1911) On the problem of distribution in globular star clusters. *Monthly Notices of the Royal Astronomical Society*, 71, 460–470.
- Runge, C. (1895) Ueber die numerische Auflösung von Differentialgleichungen. *Mathematische Annalen*, 46, 167–178.
- Salmon, J. K. and Warren, M. S. (1994) Skeletons from the treecode closet. *Journal of Computational Physics*, 111(1), 136–155.
- Yoshida, H. (1990) Construction of higher order symplectic integrators. *Physics Letters A*, 150(5–7), 262–268.
