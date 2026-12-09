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

    /// @brief Call form shared by every integrator runtime function
    using Run = void (*)(Object& bodies, double G, double e, double h, std::size_t steps, const Force& force);

    /// @brief One entry of the integrator registry
    struct IntegratorInfo {
        std::string_view key; // short name used in the JSON files and hot-swap schedules
        std::string_view label; // name for the plot titles
        int order; // order of the global error
        bool symplectic; // whether the scheme is symplectic
        int force_evaluations; // force evaluations per step
        Run run; // the runtime function
    };

    /// @brief All six integrators under the keys of the notebook
    /// @details Every *_run function leaves r and v at the same instant on exit, so any of them can continue
    ///          from the state left behind by any other: the registry is therefore all that a hot-swap
    ///          schedule needs. A new integrator becomes available to the JSON files by adding one line here
    ///          (and enlarging the array).
    inline constexpr std::array<IntegratorInfo, 6> registry{{
        {"L2",  "Leapfrog (2nd)", 2, true,  1, leapfrog_run},
        {"FR4", "Forest-Ruth (4th)", 4, true,  3, fr4_run},
        {"VV4", "Velocity Verlet (4th)", 4, true,  3, vv4_run},
        {"EE1", "Explicit Euler (1st)",1, false, 1, euler_run},
        {"RK2", "Runge-Kutta (2nd)",2, false, 2, rk2_run},
        {"RK4", "Runge-Kutta (4th)", 4, false, 4, rk4_run},
    }};

    /// @brief Looks an integrator up by its key
    /// @param key Registry key
    /// @return Returns a pointer to the entry, or nullptr if there is no integrator with that key
    const IntegratorInfo* find_integrator(std::string_view key);

    /// @brief Looks an integrator up by its key, throwing if it does not exist
    /// @param key Registry key
    /// @throws std::invalid_argument naming the key and listing the available ones
    /// @return Returns the entry
    const IntegratorInfo& get_integrator(std::string_view key);

    /// @brief All keys, separated by ", "
    std::string registry_keys();
}

#endif //MAIN_REGISTRY_H
