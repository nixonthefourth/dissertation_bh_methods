//
// Created by Mykyta Khomiakov on 24/11/2026.
//

#ifndef MAIN_VERLET4_H
#define MAIN_VERLET4_H

#include <cstddef>

#include "helpers/object.h++"
#include "helpers/soa.h++"
#include "integrators/force.h++"

namespace integrators {

    /// @brief Yoshida coefficients
    namespace yoshida {
        inline constexpr double cbrt2 = 1.2599210498948731647672106;    // 2^(1/3)
        inline constexpr double w1 = 1.0 / (2.0 - cbrt2);              //  1.3512071919596578
        inline constexpr double w0 = -cbrt2 / (2.0 - cbrt2);           // -1.7024143839193153
    }

    /// @brief Second-order Velocity Verlet step
    /// @param bodies the bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor
    /// @param h Step size
    /// @param force Force routine, see Force
    void vv_step(Object& bodies, double G, double e, double h, const Force& force);

    /// @brief One fourth-order Velocity Verlet step in Yoshida Composition
    /// @param bodies The bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor
    /// @param h Step size
    /// @param force Force routine, see Force
    void vv4_step(Object& bodies, double G, double e, double h, const Force& force);

    /// @brief Advances a system using VV4 steps
    /// @param bodies Bodies with all of their parameters
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor
    /// @param h Step size
    /// @param steps Number of steps
    /// @param force Force routine
    void vv4_run(Object& bodies, double G, double e, double h, std::size_t steps, const Force& force);
}

#endif //MAIN_VERLET4_H
