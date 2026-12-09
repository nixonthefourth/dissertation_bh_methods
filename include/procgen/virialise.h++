//
// Created by Mykyta Khomiakov on 19/11/2026.
//

#ifndef MAIN_VIRIALISE_H
#define MAIN_VIRIALISE_H

#include "helpers/object.h++"
#include "helpers/verificators.h++"

namespace procgen {

    /// @brief Rescales all velocities which allows the system to have the virial ratio of Q = T / |V|
    /// @param bodies The system of stellar bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor
    /// @param q_vir Target virial ration, however defaults to equilibrium
    void virialise(Object& bodies, double G, double e, double q_vir = 0.5);
}

#endif //MAIN_VIRIALISE_H
