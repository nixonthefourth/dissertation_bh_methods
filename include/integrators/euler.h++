//
// Created by Mykyta Khomiakov on 25/11/2026.
//

#ifndef MAIN_EULER_H
#define MAIN_EULER_H

#include <cstddef>

#include "helpers/object.h++"
#include "integrators/force.h++"

namespace integrators {

    /// @brief One first-order Explicit Euler step
    /// @param bodies The system of stellar bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor
    /// @param h Step size
    /// @param force Force routine
    void euler_step(Object& bodies, double G, double e, double h, const Force& force);

    /// @brief Advances a system by a number of Forward Euler steps
    /// @param bodies The system of stellar bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor
    /// @param h Step size
    /// @param steps Number of steps
    /// @param force Force routine
    void euler_run(Object& bodies, double G, double e, double h, std::size_t steps, const Force& force);
}

#endif //MAIN_EULER_H
