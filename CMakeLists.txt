cmake_minimum_required(VERSION 4.3)
project(main)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Python interpreter that runs scripts/plot_log.py after every experiment. It needs NumPy and Matplotlib.
# Override with -DNBODY_PYTHON=/path/to/python3 (e.g. in CLion: Settings > Build > CMake > CMake options),
# with the environment variable NBODY_PYTHON at run time, or per experiment with "output.python".
set(NBODY_PYTHON "python3" CACHE STRING "Python interpreter used to run scripts/plot_log.py")

add_executable(
        main main.cpp

        src/helpers/minimal.cpp
        include/helpers/Vec3.h++
        include/helpers/soa.h++
        include/helpers/object.h++
        include/helpers/minimal.h++

        src/procgen/plummer.cpp
        src/procgen/virialise.cpp
        include/procgen/plummer.h++
        include/procgen/virialise.h++
        src/physics/accelerations.cpp
        include/physics/accelerations.h++
        src/helpers/verificators.cpp
        include/helpers/verificators.h++
        src/physics/barnes_hut.cpp
        include/physics/barnes_hut.h++
        include/integrators/verlet4.h++
        src/integrators/verlet4.cpp
        src/integrators/leapfrog.cpp
        include/integrators/leapfrog.h++
        include/integrators/force.h++
        src/integrators/euler.cpp
        include/integrators/euler.h++
        src/integrators/runge_kutta.cpp
        include/integrators/runge_kutta.h++
        src/integrators/forest_ruth.cpp
        include/integrators/forest_ruth.h++
        src/integrators/registry.cpp
        include/integrators/registry.h++
        src/analysis/logger.cpp
        include/analysis/logger.h++

        src/io/json.cpp
        include/io/json.h++
        src/pipeline/experiment.cpp
        include/pipeline/experiment.h++
        src/pipeline/runtime.cpp
        include/pipeline/runtime.h++
        src/pipeline/plotter.cpp
        include/pipeline/plotter.h++
)

# Lets sources include headers as "helpers/minimal.h++" or "procgen/plummer.h++"
target_include_directories(main PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)

# NBODY_ROOT_DIR: relative paths in experiment files (results/..., scripts/...) are resolved against this
# folder, so the program behaves the same whether it is started from a terminal or from CLion's build folder.
target_compile_definitions(main PRIVATE
        NBODY_ROOT_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
        NBODY_PYTHON="${NBODY_PYTHON}"
)
