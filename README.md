# Comparative Reliability Performance of N-Body Simulation under Hamiltonian Framework Applying Barnes-Hut Trees

Hey! This repository is the port of the Python Jupyter notebook implementation for my dissertation project. I am trying
to find out the pros and cons of Barnes-Hut tree subdivision, compare it with various integrators, and show the results.
This framework is built through an idea of separation of concerns, where C++ is the backend and Python is the reporting
tool. This allows to quickly and efficiently compute mathematics behind all the algorithms, while using direct plotting and reporting techniques applied earlier in Python.

In this README I will briefly walk through on how things work around here and how to quickly start implementing the experiments. Obviously the more detailed stuff will go right into the dissertation paper. So you won't find here anything interesting like detailed algorithm descriptions, complex architectural decisions, parallelisation, etc. however, you will be able to learn how to run the framework and put your own experiments here.

## Folder Layout (for reference)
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
## Build
### Requirements
You need a C++23 compiler and CMake 4.3 or newer. Python 3.12 is the ideal option here and please use this version of Python. However, please make sure the libraries required in Python are all up to date. In addition to this, libraries like matplotlib function in the most stable way with Python 3.12.

### Compiling with CMake
Run this command from the folder with `CMakeLists.txt`:
```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

Please use the release build rather than a debug version of the framework, because runtime changes drastically that way.

### Building on Your Operating System
The commands above are the same everywhere, but every operating system has its own little quirks. Hence, below is a short walk through for each of them. In all cases, please run the commands from the `main/` folder (the one with `CMakeLists.txt`).

#### MacOS
First of all, install the Xcode Command Line Tools, which give you Apple's Clang compiler. Then install CMake and Python through Homebrew, since the versions that come with MacOS are usually too old:
```
xcode-select --install
brew install cmake python@3.12
python3.12 -m pip install numpy matplotlib
```

Then build the release version:
```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DNBODY_PYTHON=$(which python3.12)
cmake --build build
```

The executable ends up in `build/main`, so to run an experiment:
```
./build/main experiments/binary_quick.json
```

Please notice the `./` at the start. It means "the current folder", so typing `.build/main` (without the slash) will not work, because zsh will look for a hidden folder called `.build` and return `no such file or directory`. Trust me, it happens more often than you would think!

#### Linux
On Linux you need GCC 13 or newer (or Clang 17 or newer) for C++23. On Debian or Ubuntu based distributions:
```
sudo apt install build-essential python3 python3-pip python3-venv
```

However, the CMake shipped by most package managers is older than 4.3, which this project requires. The easiest remedy is to install a recent CMake through pip (or download it directly from Kitware's website):
```
python3 -m venv .venv
source .venv/bin/activate
pip install cmake numpy matplotlib
```

Then build and run in the same way as on MacOS necause UNIX rules:
```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DNBODY_PYTHON=$(which python3)
cmake --build build
./build/main experiments/binary_quick.json
```

#### Windows
On Windows the simplest option is Visual Studio 2022 (the free Community edition is enough) with the "Desktop development with C++" workload. Then install CMake 4.3 or newer from Kitware's website and Python 3.12 from python.org (please tick "Add Python to PATH" during installation). After that, open the "Developer PowerShell for VS 2022" and install the Python libraries:
```
py -3.12 -m pip install numpy matplotlib, numpy
```

Visual Studio is a multi-configuration generator, which means the build type is chosen at build time rather than at configuration time. Moreover, on Windows Python is usually called `py` or `python` rather than `python3`, so it is better to give the full path to the interpreter straight away:
```
cmake -S . -B build -DNBODY_PYTHON="$(py -3.12 -c 'import sys; print(sys.executable)')"
cmake --build build --config Release
```

As a result, the executable ends up in `build\Release\main.exe` instead of `build/main`:
```
.\build\Release\main.exe experiments\binary_quick.json
```

Alternatively, if you prefer MinGW or WSL, the Linux instructions above apply almost word for word.

### Building inside CLion (my IDE of Choice)
In essence CLion builds the same target from `CMakeLists.txt`. So, in order to run an experiment directly from the IDE, open `Run`, then `Edit Configurations` and enter the desired experiment in the following format `experiments_folder/experiment.json`.

### Python
Due to its nature Python needs an interpreter. Hence, it can be selected in the following ways:
- Command-line option with `--python`
- The key inside the experiment file `output.python`
- The environment variable `NBODY_PYTHON`
- And lastly the CMake cache variable `NBODY_PYTHON`, however defaults to `python3`.

This matters a lot for MacOS, because applications launched from the dock (like your IDE of choice) don't inherit the full shell's path. Hence Python may resolve to MacOS' built-in Python and usually pre-packaged Mac Python doesn't have matplotlib. The most robust remedy is to configure the full path once, by adding `-DNBODY_PYTHON=/full/path/to/python3` to CLion's CMake options (Settings, Build Execution Deployment, CMake).

### Build without CMake
Yes, it is possible!

This framework can also be compiled directly by adding `include/` to the include path and compiling all source files in `src/`, together with `main.cpp`, using `-std=c++23` ( or `-std=c++2b` for older GCC releases). Without CMake, the definition `NBODY_ROOT_DIR` is absent, and the current working directory takes the place of the project root. However, it can be supplied by hand with `-DNBODY_ROOT_DIR='"/path/to/main"'`.

## How to Run Experiments (It's Very Simple!)
### Commands
| Command | Effect |
|---|---|
| `./build/main experiments/figure_eight.json` | Runs one experiment. The output goes where the file's `output` block says, otherwise to `results/figure_eight/`. Obviously substitute with different experiment names to change the experiment. |
| `./build/main experiments/figure_eight.json runs/f8.csv` | The same effect, yet with the CSV table written to `runs/f8.csv` (relative to the working directory). The figures go right next to it.|
| `./build/main experiments/figure_eight.json runs/f8.csv --plots figures/` | As above, with the figures in `figures/` directory. More specific, yet more customisable.|
| `./build/main experiments` | Runs every `.json` file in the folder, in alphabetical order. |
| `./build/main experiments/a.json experiments/b.json` | Runs several experiments in turn. |
| `./build/main experiments --no-plot` | Simulates and saves everything on CSV but does not start Python |
| `./build/main experiments --check` | Only loads and checks the files; nothing is simulated |
| `./build/main --list` | Lists the integrator keys with their order, symplecticity and cost |

### Arguments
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
| `-h`, `--help` | Prints how to run experiments in summary.|

**Exit status.** The program returns 0 if every experiment completed successfully. 1 if at least one experiment failed (a corrupt file, a missing file, or an error during the run). 2 for an invalid command line. 3 if every experiment completed but at least one plotter call has failed. A failing experiment does not stop the others! In case of several experiments a final line reports how many completed.

### Paths
This is very important to note here, because paths are confusing and clarifying it all helps.
There are two simple rules on how the paths work here:
1. Paths that are given in a command line are relative to the current working folder. An experiment path given inside the CLI is first looked up in the working directory. Then, if it's not found, looks for the project's root folder. Hence, `experiments/figure_eight.json` works both from a terminal in `main/` and from CLion's build folder.
2. Paths that are written inside the experiment file on the other hand are relative to the project root, the exact folder containing `main.cpp` and `CMakeLists.txt`. CMake records this folder at configure time, so `"results/x/x.csv"` always lands in `main/results/x/`. However, the absolute paths are used unchanged in both cases.

# For Nerds
Here is the more detailed explanation on how things work, including the pipeline structure and the JSON format.

## The Experiment Pipeline
It starts with...

`experiments/the_experiment.json`, where the experiment is located.

`pipeline::load_experiment` parses the loaded file, checks every single building block of the file for mistakes/corruptions (and it's very rigid here), fills in defaults, derives the actual runtime (dt) and the frame layout.

`pipeline::build_bodies, build_force` initial conditions here a re-seeded, bodies are built, force routines are loaded.

`data_analysis::init_log` preallocates the log table, starting with 0. 

```
for every integrator of the schedule:
    data_analysis::log_segment # marks the segment
    for every frame of the segment:
        registry run function (steps_per_frame steps)
        data_analysis::log_state # one brand new row
```

Summary and closure report are printed upon the final run.

`pipeline::save_results` the results are saved, where the following files are created: `<stem>.csv`, `<stem>_segments.csv`, `<stem>_meta.json`

`pipeline::plot_results` is where the plotter is called and figures are served on the silver platter.

### Experiment Timing
The run is divided into `n_frames`, which are equal blocks of `steps_per_frame` timesteps, and one row is logged at the end of every block, so the log holds `n_frames + 1` rows including the initial state. The simulated time of a row is computed from the frame counter, as `frame × steps_per_frame × dt`, rather than accumulated, so no rounding error builds up in the time column.

### Hot-Swap Schedules
With a list of integrators, the frames are divided into equal segments, one per entry in the given order. Every segment advances the same system in place. Since every integrator leaves the displacements and velocities at the same instant, the state handed from one integrator to the next is an ordinary phase-space point and the swap introduces no error. The start of every segment is recorded in the log and shaded on the conservation plots.

## JSON Experiment Format
Every experiment file is loaded from JSON for convenience. Only `name`, `integrator`, `time` and `bodies` are required for obvious reasons (I hope).
```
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
### General Rules
- Standard JSON only. Strings are in "double quotation marks always", no trailing commas, no comments, and `NaN` on par with `Infinity` are strictly forbidden. A syntax error is reported as `file:line:column` with a description, for example a comment or a trailing comma.
- Comments are left like this: "_comment". Everything starting with an underscore is not read.
- Keys here are very strict. Any other key that the loader does not recognise is rejected with an error that lists the allowed keys. A typing error such as "orbit3d" therefore stops the run instead of silently falling back on the default value.
- Duplicate keys are prohibited. A key that appears twice in the same object is an error, since the later value would otherwise silently override the earlier one.
- Whole numbers only for `n_steps`, `n_frames`, `N`, `seed`, `max_bodies`, `dpi`, body numbers. 
- Types are strictly checked. A boolean is not accepted where a whole number is expected, and the reverse. Vectors must have exactly three numeric components. If a 2D vector is used, then z component has to be set to 0.

### General Keys
| Key | Required | Default | Meaning |
|---|---|---|---|
| `name` | yes | – | Name of the experiment (printed and used in the plot title) |
| `description` | no | `""` | Free-text description, printed under the name |
| `seed` | no | `256` | Seed of the random generator (non-negative integer). Matters only for randomised initial conditions |
| `G` | no | `1.0` | Constant of gravitational attraction (> 0) |
| `softening` | no | `0.0` | Plummer softening length `e` (≥ 0), used for the forces, for `H` and for virialisation |
| `integrator` | yes | – | One integrator key (`"VV4"`), or a list of keys for a hot-swap schedule (`["L2", "RK2", "VV4"]`); a key may appear more than once |
| `force` | no | `{"method": "direct"}` | Force routine|
| `time` | yes | – | Time discretisation |
| `bodies` | yes | – | Initial conditions |
| `plots` | no | all defaults | Plot selection and figure configs|
| `report` | no | `{}` | Extra printed checks|
| `output` | no | all defaults | Destinations of the results and the plotter set-up|

### Force Routine Keys
| `method` | Further keys | Meaning |
|---|---|---|
| `"direct"` (default) | – | Direct summation, `physics::acc` |
| `"barnes_hut"` | `theta` (default `0.5`, ≥ 0) | Barnes-Hut octree, `physics::acc_bh`, with opening angle `theta` |

`theta = 0` opens every cell and reproduces direct summation up to rounding by the way. `0.5` to `1.0` is the usual range.

### Time Discretisation Keys
| Key | Required | Default | Meaning |
|---|---|---|---|
| `duration` | yes | – | Length of the run in units of `unit` (> 0) |
| `unit` | no | `1.0` | The time unit in simulation units, could be the orbital period `6.326` or the Hénon crossing time `2.828` |
| `unit_name` | no | `"simulation time units"` | Name of the unit, used in the printout, the title and the time axes |
| `n_steps` | yes | – | Total number of timesteps (positive integer) |
| `n_frames` | yes | – | Number of logged frames after the initial state (positive integer) |

### Simulated System Keys
The key `type` selects one of three kinds of initial conditions.

**`"explicit"`: a list of bodies**

| Key | Required | Default | Meaning |
|---|---|---|---|
| `list` | yes | – | At least two bodies, each an object `{"m": mass, "r": [x, y, z], "v": [vx, vy, vz]}` with `m > 0` |
| `centre_of_mass_frame` | no | `false` | Shift displacements and velocities to the centre-of-mass frame, so that `P_0 = 0` and the system does not drift |

**`"plummer"`: a Plummer sphere** 

| Key | Required | Default | Meaning |
|---|---|---|---|
| `N` | yes | – | Number of bodies (integer ≥ 2) |
| `M` | no | `1.0` | Total mass (> 0) |
| `a` | no | `null` | Plummer scale length (> 0); `null` uses `3πGM²/16`, which gives `E = −1/4` (Hénon units) |
| `r_cut` | no | `10.0` | Radius cut-off in units of `a` |
| `virialise` | no | `true` | Rescale the velocities to exact virial equilibrium `2T + V = 0`, using `softening` |

**`"random_sphere"`: a uniform random sphere with unequal masses**

| Key | Required | Default | Meaning |
|---|---|---|---|
| `N` | yes | – | Number of bodies (integer ≥ 2) |
| `M` | no | `1.0` | Total mass (> 0) |
| `R` | no | `1.2` | Radius of the sphere (`R = 6/5` gives `E ≈ −1/4` in equilibrium) |
| `mass_spread` | no | `0.5` | Raw masses uniform in `[1 − spread, 1 + spread]` before normalisation to `M`; must lie in `[0, 1)` |
| `q_virial` | no | `0.5` | Virial ratio `T/|V|`; `0.5` is equilibrium, smaller values make the system collapse |

The shared random generator is re-seeded with `seed` immediately before the bodies are built, so a randomised experiment produces the same bodies on every run, whatever ran before it in the same program.

### Report Keys
| Key | Default | Meaning |
|---|---|---|
| `closure` | `false` | Print the closure error `|r(t_total) − r(0)|` of every body, which is meaningful for periodic orbits run for a whole number of periods. The values are also stored in the meta file |

### Output Keys
| Key | Default | Meaning |
|---|---|---|
| `csv` | `null` | Destination of the CSV table; must end in `.csv`. `null` means `results/<experiment file name>/<experiment file name>.csv` |
| `plot_dir` | `null` | Folder for the figures; `null` means the folder of the CSV file, wherever that was set |
| `python` | `null` | Python interpreter for the plotter; `null` falls back on `NBODY_PYTHON` (Section 3.4) |
| `plotter` | `null` | Plotter script; `null` means `scripts/plot_log.py` |
