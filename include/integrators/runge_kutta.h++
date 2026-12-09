//
// Created by Mykyta Khomiakov on 25/11/2026.
//

#ifndef MAIN_RUNGE_KUTTA_H
#define MAIN_RUNGE_KUTTA_H

#include <cstddef>

#include "helpers/object.h++"
#include "helpers/soa.h++"
#include "integrators/force.h++"

namespace integrators {

    /// @brief Scratch storage of the Runge-Kutta steps
    /// @details Unlike the kick-drift schemes, a Runge-Kutta stage needs the accelerations of a trial
    ///          configuration, which is not the state the bodies are in. The force routine is
    ///          called on a specific stage, so the real system is never touched until the step is complete.
    ///          Any force routine works without any kind of modification.
    struct RKWorkspace {
        Object stage;
        soa::Vec3Array k_r;
        soa::Vec3Array sum_r, sum_v;

        /// @brief Sizes every buffer for the system and copies its masses into an RK stage
        /// @param bodies The bodies
        void prepare(const Object& bodies);
    };

    /// @brief One second-order Runge-Kutta step
    /// @param bodies The system of stellar bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor
    /// @param h Step size
    /// @param force Force routine
    /// @param ws Scratch storage
    void rk2_step(Object& bodies, double G, double e, double h, const Force& force, RKWorkspace& ws);

    /// @brief One RK2 step with its own scratch storage
    void rk2_step(Object& bodies, double G, double e, double h, const Force& force);

    /// @brief Advances a system by a number of RK2 steps
    /// @param bodies The system of stellar bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor
    /// @param h Step size
    /// @param steps Number of steps
    /// @param force Force routine, see Force
    void rk2_run(Object& bodies, double G, double e, double h, std::size_t steps, const Force& force);

    /// @brief One fourth-order Runge-Kutta step
    /// @param bodies The system of stellar bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor
    /// @param h Step size
    /// @param force Force routine
    /// @param ws Scratch storage
    void rk4_step(Object& bodies, double G, double e, double h, const Force& force, RKWorkspace& ws);

    /// @brief One RK4 step with its own scratch storage
    void rk4_step(Object& bodies, double G, double e, double h, const Force& force);

    /// @brief Advances a system by a number of RK4 steps
    /// @param bodies The system of stellar bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor
    /// @param h Step size
    /// @param steps Number of steps
    /// @param force Force routine
    void rk4_run(Object& bodies, double G, double e, double h, std::size_t steps, const Force& force);
}

#endif //MAIN_RUNGE_KUTTA_H
