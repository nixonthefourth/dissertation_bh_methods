//
// Created by Mykyta Khomiakov on 25/11/2026.
//

#ifndef MAIN_FOREST_RUTH_H
#define MAIN_FOREST_RUTH_H

#include <array>
#include <cstddef>

#include "helpers/object.h++"
#include "integrators/force.h++"

namespace integrators {

    /// @brief Coefficients of the Forest-Ruth fourth-order scheme
    namespace forest_ruth {
        inline constexpr double cbrt2 = 1.2599210498948731647672106;        // 2^(1/3)
        inline constexpr double inv_cbrt2 = 0.7937005259840997373758528;    // 2^(-1/3)
        inline constexpr double chi = (cbrt2 + inv_cbrt2 - 1.0) / 6.0;      //  0.1756035959798288

        inline constexpr std::array<double, 4> c{chi + 0.5, -chi, -chi, chi + 0.5};                    // kicks
        inline constexpr std::array<double, 4> d{2.0 * chi + 1.0, -4.0 * chi - 1.0, 2.0 * chi + 1.0, 0.0};  // drifts
    }

    /// @brief One fourth-order Forest-Ruth step
    /// @param bodies The system of stellar bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor
    /// @param h Step size
    /// @param force Force routine, see Force
    void fr4_step(Object& bodies, double G, double e, double h, const Force& force);

    /// @brief Advances a system by a number of Forest-Ruth steps
    /// @param bodies The system of stellar bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor
    /// @param h Step size
    /// @param steps Number of steps
    /// @param force Force routine
    void fr4_run(Object& bodies, double G, double e, double h, std::size_t steps, const Force& force);
}

#endif //MAIN_FOREST_RUTH_H
