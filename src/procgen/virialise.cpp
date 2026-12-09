//
// Created by Mykyta Khomiakov on 19/11/2026.
//

#include "procgen/virialise.h++"

#include <cmath>
#include <stdexcept>

#include "procgen/virialise.h++"
#include "helpers/verificators.h++"

namespace procgen {

    /// @brief Rescales all velocities which allows the system to have the virial ratio of Q = T / |V|
    /// @param bodies The system of stellar bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor
    /// @param q_vir Target virial ration, however defaults to equilibrium
    void virialise(Object& bodies, double G, double e, double q_vir) {
        const double t = verify::t_abs(bodies);
        const double v = verify::v_abs(bodies, G, e);

        if (t <= 0.0) {
            throw std::invalid_argument("virialise: kinetic energy is zero, velocities cannot be rescaled");
        }

        soa::scale(bodies.velocity(), std::sqrt(q_vir * std::abs(v) / t));
    }
}
