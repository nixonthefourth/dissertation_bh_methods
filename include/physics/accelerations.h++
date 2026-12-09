//
// Created by Mykyta Khomiakov on 19/11/2026.
//

#ifndef MAIN_ACCELERATIONS_H
#define MAIN_ACCELERATIONS_H

#include <span>

#include "helpers/Vec3.h++"
#include "helpers/soa.h++"
#include "helpers/object.h++"

namespace physics {
    /// @brief Softened gravitational acceleration of every body by direct summation
    /// @param G Constant of gravitational attraction
    /// @param r Displacements of the N bodies, as three arrays x, y, z
    /// @param m Masses of the N bodies
    /// @param e Softening factor to prevent division by zero if bodies get too close and collide
    /// @param out Output view of size N
    void acc(double G, soa::ConstVec3Span r, std::span<const double> m, double e, soa::Vec3Span out);

    /// @brief Computes the accelerations of a system into a separate output view
    /// @param G Constant of gravitational attraction
    /// @param bodies Bodies
    /// @param e Softening factor
    /// @param out Output view of size N, which can't absolutely be a view of the displacements or masses
    void acc(double G, const Object& bodies, double e, soa::Vec3Span out);

    /// @brief Computes the accelerations and stores them in the system's ax, ay, az blocks
    /// @param G Constant of gravitational attraction
    /// @param bodies The bodies
    /// @param e Softening factor
    void acc(double G, Object& bodies, double e);
}

#endif //MAIN_ACCELERATIONS_H
