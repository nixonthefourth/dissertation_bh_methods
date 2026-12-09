//
// Created by Mykyta Khomiakov on 19/11/2026.
//

#ifndef MAIN_MINIMAL_H
#define MAIN_MINIMAL_H

#include <cstddef>
#include <cstdint>
#include <optional>
#include <random>

#include "Vec3.h++"
#include "soa.h++"
#include "object.h++"

namespace minimal {

    /// @brief Default randomisation seed, any would work really
    inline constexpr std::uint64_t default_seed = 256;

    /// @brief Shared random number generator
    /// @return Returns a reference to the generator
    std::mt19937_64& rng();

    /// @brief Re-seeds the shared random number generator
    /// @param seed New seed
    void set_seed(std::uint64_t seed);

    /// @brief Random unit vector distributed uniformly over the surface of a sphere
    /// @return Returns the random vector in the type of Vec3
    double random_uniform();

    /// @brief Random unit vector, uniformly distributed over the surface of a sphere
    Vec3 random_direction();

    /// @brief Independent copy of a system, so that every run starts from identical conditions
    /// @param bodies The system of stellar bodies
    /// @return Returns the copied system
    Object copy_bodies(const Object& bodies);

    /// @brief Moves a system to its centre-of-mass frame
    /// @param bodies The system of stellar bodies
    /// @param M Total mass of the system. Defaults to the sum of the masses; the generators pass the
    ///          nominal total mass instead, which differs from the sum only by rounding.
    /// @details Subtracts the mass-weighted mean displacement and velocity, so that the system doesn't
    ///          drift and its total linear momentum is effectively zero.
    void to_com_frame(Object& bodies, std::optional<double> M = std::nullopt);

    /// @brief Euclidean distance between bodies i and j
    double euclidean_distance(const Object& bodies, std::size_t i, std::size_t j);

    /// @brief Randomised initial speed of body i from its mass and a distance
    double vel_init(const Object& bodies, std::size_t i, double G, double distance);

    /// @brief Gets a vector perpendicular to v
    /// @param v Input vector
    /// @details (-y, x, 0) is perpendicular to (x, y, z); if v lies on the z axis, (0, 1, 0) is used.
    ///          The result is not normalised just yet.
    /// @return Returns the perpendicular vector
    Vec3 get_perpendicular(const Vec3& v);

    /// @brief Converts a scalar speed into a velocity vector perpendicular to r_j - r_i
    Vec3 vel_direction(const Object& bodies, std::size_t i, std::size_t j, double v);
}

#endif //MAIN_MINIMAL_H
