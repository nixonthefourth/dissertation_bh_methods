#ifndef MAIN_REGISTRY_H
#define MAIN_REGISTRY_H

#include <array>
#include <cstddef>
#include <string>
#include <string_view>

#include "helpers/object.h++"
#include "integrators/force.h++"
#include "integrators/euler.h++"
#include "integrators/forest_ruth.h++"
#include "integrators/leapfrog.h++"
#include "integrators/runge_kutta.h++"
#include "integrators/verlet4.h++"

namespace integrators {

    /// @brief Call form shared by every *_run function: run(bodies, G, e, h, steps, force)
    using Run = void (*)(Object& bodies, double G, double e, double h, std::size_t steps, const Force& force);

    /// @brief One entry of the integrator registry (port of the notebook's integrator_registry)
    struct IntegratorInfo {
        std::string_view key;       // short name used in the JSON files and hot-swap schedules, e.g. "VV4"
        std::string_view label;     // readable name, used in plot titles, e.g. "Velocity Verlet (4th)"
        int order;                  // order of the global error, O(h^order)
        bool symplectic;            // whether the scheme is symplectic
        int force_evaluations;      // force evaluations per step (see the table in README Section 12.1)
        Run run;                    // the *_run function
    };

    /// @brief All six integrators under the keys of the notebook
    /// @details Every *_run function leaves r and v at the same instant on exit, so any of them can continue
    ///          from the state left behind by any other: the registry is therefore all that a hot-swap
    ///          schedule needs. A new integrator becomes available to the JSON files by adding one line here
    ///          (and enlarging the array).
    inline constexpr std::array<IntegratorInfo, 6> registry{{
        {"L2",  "Leapfrog (2nd)",        2, true,  1, leapfrog_run},
        {"FR4", "Forest-Ruth (4th)",     4, true,  3, fr4_run},
        {"VV4", "Velocity Verlet (4th)", 4, true,  3, vv4_run},
        {"FE1", "Forward Euler (1st)",   1, false, 1, euler_run},
        {"RK2", "Runge-Kutta (2nd)",     2, false, 2, rk2_run},
        {"RK4", "Runge-Kutta (4th)",     4, false, 4, rk4_run},
    }};

    /// @brief Looks an integrator up by its key
    /// @param key Registry key, e.g. "VV4" (case-sensitive, as in the notebook)
    /// @return Returns a pointer to the entry, or nullptr if there is no integrator with that key
    const IntegratorInfo* find_integrator(std::string_view key);

    /// @brief Looks an integrator up by its key, throwing if it does not exist
    /// @param key Registry key, e.g. "VV4"
    /// @throws std::invalid_argument naming the key and listing the available ones
    /// @return Returns the entry
    const IntegratorInfo& get_integrator(std::string_view key);

    /// @brief All keys, separated by ", " (for error messages and --help)
    std::string registry_keys();
}

#endif //MAIN_REGISTRY_H
