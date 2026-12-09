//
// Created by Mykyta Khomiakov on 19/11/2026.
//

#ifndef MAIN_VERIFICATORS_H
#define MAIN_VERIFICATORS_H

#include <cstddef>
#include <cstdint>
#include <optional>
#include <random>

#include "Vec3.h++"
#include "soa.h++"
#include "object.h++"

namespace verify {
    /// @brief Kinetic energy
    /// @param bodies The system of stellar bodies
    /// @return Returns T
    double t_abs(const Object& bodies);

    /// @brief Softened potential energy
    /// @param bodies The system of bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor (it has to be the same one as in acc, otherwise H is not the
    ///          energy that the integrator is actually conserving)
    /// @return Returns V
    double v_abs(const Object& bodies, double G, double e);

    ///@brief Calculate the absolute Hamiltonian value H
    ///@param v_abs System's potential energy
    ///@param t_abs System's kinetic energy
    ///@return Returns the total Hamiltonian
    double h_abs(double v_abs, double t_abs);

    ///@brief Convert the Hamiltonian into a relative energy error H_rel
    ///@param h_0 initial Hamiltonian
    ///@param h_n current Hamiltonian
    ///@return Returns the relative Hamiltonian value
    double h_rel(double h_0, double h_n);

    /// @brief Total linear momentum
    /// @param bodies The system of stellar bodies
    /// @return Returns P
    Vec3 p_abs(const Object& bodies);

    /// @brief Characteristic linear momentum of the system
    /// @param bodies The system of stellar bodies
    /// @return Returns the scalar momentum scale
    double p_scale(const Object& bodies);

    /// @brief Total angular momentum L
    /// @param bodies The system of stellar bodies
    /// @details Cross product, not an element-wise product!!!
    /// @return Returns L
    Vec3 l_abs(const Object& bodies);

    /// @brief Characteristic angular momentum of the system
    /// @param bodies The system of stellar bodies
    /// @return Returns the scalar angular momentum scale
    double l_scale(const Object& bodies);

    /// @brief Relative error of a conserved vector value
    /// @param x_0 Initial vector at the start of the simulation
    /// @param x_n Current vector at the time of the reading
    /// @param scale Characteristic size
    /// @return Returns the relative error
    double vec_rel(const Vec3& x_0, const Vec3& x_n, double scale);

    /// @brief Relative linear momentum error P_rel
    inline double p_rel(const Vec3& p_0, const Vec3& p_n, const double scale) { return vec_rel(p_0, p_n, scale); }

    /// @brief Relative angular momentum error
    inline double l_rel(const Vec3& l_0, const Vec3& l_n, const double scale) { return vec_rel(l_0, l_n, scale); }

    /// @brief Snapshot of all conserved quantities at one instant
    struct ConservationState {
        double H;   // Hamiltonian
        Vec3 P;     // total linear momentum
        Vec3 L;     // total angular momentum,
    };

    /// @brief Snapshot of all conserved quantities at one instant: returns (H, P, L)
    /// @param bodies The system of stellar bodies
    /// @param G Constant of gravitational attraction
    /// @param e Softening factor (the same one as in acc)
    /// @return Returns the ConservationState {H, P, L}
    ConservationState conservation_state(const Object& bodies, double G, double e);
}

#endif //MAIN_VERIFICATORS_H
