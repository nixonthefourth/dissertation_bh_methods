//
// Created by Mykyta Khomiakov on 19/11/2026.
//

#include "procgen/plummer.h++"

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "helpers/minimal.h++"
#include "procgen/virialise.h++"

namespace procgen {

    /// @brief Regular Plummer scale length
    /// @param G Constant of gravitational attraction
    /// @param M Total mass of the cluster
    /// @return Returns the scale length a
    double plummer_scale_length(double G, double M) {
        return 3.0 * std::numbers::pi * G * M * M / 16.0;
    }

    /// @brief Plummer sphere sampler
    /// @param N Number of bodies
    /// @param G Constant of gravitational attraction
    /// @param M Total mass of the cluster
    /// @param a Plummer scale length
    /// @param r_cut Radius cut-off in units
    /// @return Returns the system of bodies
    Object init_plummer(std::size_t N, double G, double M, double a, double r_cut) {
        if (N == 0) {
            throw std::invalid_argument("init_plummer: N must be positive");
        }
        if (a <= 0.0 || r_cut <= 0.0) {
            throw std::invalid_argument("init_plummer: a and r_cut must be positive");
        }

        Object bodies(N);
        const double m = M / static_cast<double>(N);

        for (std::size_t k = 0; k < N; ++k) {
            // Radius: invert the cumulative mass profile
            double r;

            while (true) {
                const double X = minimal::random_uniform();
                if (X > 0.0) {
                    r = a / std::sqrt(std::pow(X, -2.0 / 3.0) - 1.0);
                    if (r < r_cut * a) {
                        break;
                    }
                }
            }

            // Speed: v = q * v_esc
            // The maximum of g on [0, 1] is about 0.092, so a box of height 0.1 encloses it.
            double q;
            while (true) {
                q = minimal::random_uniform();
                const double y = 0.1 * minimal::random_uniform();
                if (y < q * q * std::pow(1.0 - q * q, 3.5)) {
                    break;
                }
            }
            const double v_esc = std::sqrt(2.0 * G * M / std::sqrt(r * r + a * a)); // local escape speed

            const Vec3 position = r * minimal::random_direction();
            const Vec3 velocity = q * v_esc * minimal::random_direction();

            bodies.add(m, position, velocity);
        }

        // Move to the centre-of-mass frame position, so that the cluster does not drift
        minimal::to_com_frame(bodies, M);

        return bodies;
    }


    /// @brief Uniform random sphere with unequal masses
    /// @param N Number of bodies
    /// @param G Constant of gravitational attraction
    /// @param M Total mass of the system
    /// @param R Radius of the sphere that the bodies are laid in
    /// @param e Softening factor
    /// @param delta Relative spread of the masses
    /// @param q_vir Target virial ratio Q = T / |V|
    /// @return Returns the system of bodies
    Object init_random_sphere(std::size_t N, double G, double M, double R, double e, double delta, double q_vir) {
        // Edge Case Handling
        if (N == 0) {
            throw std::invalid_argument("init_random_sphere: N must be positive");
        }
        if (M <= 0.0 || R <= 0.0) {
            throw std::invalid_argument("init_random_sphere: M and R must be positive");
        }
        if (delta < 0.0 || delta >= 1.0) {
            throw std::invalid_argument("init_random_sphere: delta must lie in [0, 1)");
        }

        // Masses: draw the raw values first and then normalise them
        std::vector<double> masses(N);
        double raw_m_tot = 0.0;
        for (double& m : masses) {
            m = 1.0 + delta * (2.0 * minimal::random_uniform() - 1.0);
            raw_m_tot += m;
        }
        for (double& m : masses) {
            m = M * m / raw_m_tot;
        }

        Object bodies(N);
        for (const double m : masses) {
            // Draw radius
            const double r = R * std::pow(minimal::random_uniform(), 1.0 / 3.0);

            // Draw speed
            const double speed = minimal::random_uniform();

            const Vec3 position = r * minimal::random_direction();
            const Vec3 velocity = speed * minimal::random_direction();

            bodies.add(m, position, velocity);
        }

        // Centre of mass move
        minimal::to_com_frame(bodies, M);

        // Rescale the velocities to the chosen virial ratio
        virialise(bodies, G, e, q_vir);

        return bodies;
    }
}
