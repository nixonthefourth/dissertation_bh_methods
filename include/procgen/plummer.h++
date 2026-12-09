//
// Created by Mykyta Khomiakov on 19/11/2026.
//

#ifndef MAIN_PLUMMER_H
#define MAIN_PLUMMER_H

#include <cstddef>

#include "helpers/object.h++"

/// @brief Procedural generation of initial conditions
namespace procgen {

    /// @brief Regular Plummer scale length
    /// @param G Constant of gravitational attraction
    /// @param M Total mass of the cluster
    /// @return Returns the scale length a
    double plummer_scale_length(double G, double M);

    /// @brief Plummer sphere sampler
    /// @param N Number of bodies
    /// @param G Constant of gravitational attraction
    /// @param M Total mass of the cluster
    /// @param a Plummer scale length
    /// @param r_cut Radius cut-off in units
    /// @return Returns the system of bodies
    Object init_plummer(std::size_t N, double G, double M, double a, double r_cut = 10.0);

    /// @brief Uniform random sphere with unequal masses
    /// @param N Number of bodies
    /// @param G Constant of gravitational attraction
    /// @param M Total mass of the system
    /// @param R Radius of the sphere that the bodies are laid in
    /// @param e Softening factor
    /// @param delta Relative spread of the masses
    /// @param q_vir Target virial ratio Q = T / |V|
    /// @return Returns the system of bodies
    Object init_random_sphere(std::size_t N, double G, double M, double R, double e, double delta, double q_vir);
}

#endif //MAIN_PLUMMER_H
