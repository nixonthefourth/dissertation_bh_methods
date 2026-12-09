//
// Created by Mykyta Khomiakov on 19/11/2026.
//

#ifndef MAIN_BARNES_HUT_H
#define MAIN_BARNES_HUT_H

#include <cstddef>
#include <limits>
#include <vector>

#include "helpers/Vec3.h++"
#include "helpers/object.h++"
#include "helpers/soa.h++"

namespace physics {
    /// @brief Size and shape of an octree
    struct TreeStats {
        std::size_t nodes; // total number of nodes, empty ones included
        std::size_t leaves; // number of leaves that hold at least one body
        int depth; // depth of the deepest node (the root has depth 0)
    };

    /// @brief Barnes-Hut octree in a SoA layout
    /// @details Node n is the n-th entry of every array, exactly like body i is the i-th entry of every
    ///          array of Object. Nodes refer to each other by index, never by pointer, so the arrays can
    ///          grow while the tree is being built. The root is node 0 obviously.
    ///              - centre[n] is the geometric centre of the cubic cell
    ///              - half[n] is half of the side length of the cell
    ///              - mass[n] is total mass M_c of all bodies inside the cell
    ///              - com[n] is the centre of mass R_c of those bodies
    ///              - first_child[n] index of child 0 of an internal node, NONE for a leaf
    ///              - first_body[n] index of the first body held by a leaf, NONE for an empty leaf
    ///              - next_body[b] index of the body that follows body b in the same leaf, NONE at the end
    ///                             (one entry per BODY, not per node however)
    ///
    ///          The 8 children of a node are allocated together.
    ///          A child always has a larger index than its parent, which
    ///          lets the bottom-to-upwards passes run as a simple reverse sweep over the arrays.
    ///
    ///          A leaf normally holds a single body. It holds several only at max_depth, where a cell can
    ///          no longer be subdivided; the bodies of such a leaf are chained through next_body.
    ///
    ///          The tree is a snapshot of one configuration: it has to be rebuilt with build() whenever
    ///          the bodies have moved (acc_bh does this at every call).
    class Nodes {
        public:
            /// @brief Marks "no child" / "no body"
            static constexpr std::size_t NONE = std::numeric_limits<std::size_t>::max();

            /// @brief Maximum depth of the tree
            static constexpr int max_depth = 32;

            soa::Vec3Array centre; // geometric centres of the cells
            soa::Vec3Array com; // centres of mass of the cells
            std::vector<double> half; // half side lengths
            std::vector<double> mass; // total masses
            std::vector<std::size_t> first_child; // index of child 0, NONE for a leaf
            std::vector<std::size_t> first_body; // first body of a leaf, NONE if empty
            std::vector<std::size_t> next_body; // next body in the same leaf, one entry per body

            /// @brief Number of nodes in the tree
            [[nodiscard]] std::size_t size() const { return mass.size(); }

            /// @brief True if the node has no children
            [[nodiscard]] bool is_leaf(std::size_t n) const { return first_child[n] == NONE; }

            /// @brief Index of child from 0 through 7 of the internal node
            [[nodiscard]] std::size_t child(std::size_t n, std::size_t o) const { return first_child[n] + o; }

            /// @brief Octant of node n that contains the displacement
            /// @param n Index of the node
            /// @param r Displacement vector
            /// @return Returns k in order of 0-7
            [[nodiscard]] std::size_t octant(std::size_t n, const Vec3& r) const;

             /// @brief True if the displacement lies inside the cube of node including the boundary
            /// @param n Index of a specific node
            /// @param r Displacement vector
            /// @return Essentially decides whether displacement lies inside the cube or not and returns
            [[nodiscard]] bool contains(std::size_t n, const Vec3& r) const;

            /// @brief Builds the complete octree for the current positions of all bodies
            /// @param bodies The system of stellar bodies (displacements and masses are read)
            void build(const Object& bodies);

            /// @brief Gravitational acceleration of body i which is summed over the tree
            /// @param i Index of the body that feels the force
            /// @param bodies The system of stellar bodies the tree was built from
            /// @param G Constant of gravitational attraction
            /// @param e Plummer softening factor
            /// @param theta Opening angle: theta = 0 opens every node and reproduces direct summation,
            ///        larger values are faster but less accurate (that's where the fun of science happens!)
            /// @return Returns a_i
            [[nodiscard]] Vec3 acceleration(std::size_t i, const Object& bodies, double G, double e, double theta) const;

            /// @brief Number of nodes, number of non-empty leaves and maximum depth of the tree
            [[nodiscard]] TreeStats stats() const;

        private:
            /// @brief Appends one empty leaf cell
            /// @param c Centre of the cell
            /// @param h Half side length of the cell
            /// @return Index of the new node
            std::size_t add(const Vec3& c, double h);

            /// @brief Splits the leaf into 8 empty children
            /// @param n Node index
            void subdivide(std::size_t n);

            /// @brief Appends body to the end of the list of bodies of the specific leaf
            /// @param n Node index
            /// @param b The body
            void append(std::size_t n, std::size_t b);

            /// @brief Inserts body into the subtree that starts at n
            /// @param n Current node of the descent
            /// @param b Index of the body
            /// @param bodies The system of stellar bodies
            /// @param depth Depth of node n (the root always has the depth of 0)
            void insert(std::size_t n, std::size_t b, const Object& bodies, int depth);

            /// @brief Computes the total mass and the centre of mass of every node
            /// @param bodies The system of stellar bodies
            void moments(const Object& bodies);
    };

    /// @brief Computes the gravitational acceleration of every body with the Barnes-Hut approximation
    /// @param G The constant of gravitational attraction
    /// @param bodies The bodies
    /// @param e Softening factor to prevent division by zero if bodies get too close
    /// @param theta Opening angle (can't be negative!!!)
    /// @param out Output view of size N
    void acc_bh(double G, const Object& bodies, double e, double theta, soa::Vec3Span out);

    /// @brief Computes the Barnes-Hut accelerations and stores them in the system's ax, ay, az
    /// @param G Constant of gravitational attraction
    /// @param bodies The system of stellar bodies
    /// @param e Softening factor
    /// @param theta Opening angle defaulting to 0.5, which is the usual setting
    void acc_bh(double G, Object& bodies, double e, double theta = 0.5);

    /// @brief Barnes-Hut force approximation routine with a fixed opening angle
    /// @param theta Opening angle
    /// @return Returns a callable with the signature void(double G, Object& bodies, double e)
    inline auto acc_bh_theta(double theta) {
        return [theta](double G, Object& bodies, double e) { acc_bh(G, bodies, e, theta); };
    }

    /// @brief Relative force error of every body
    /// @param a_tree Accelerations from acc_bh
    /// @param a_direct Accelerations from acc for the same configuration
    /// @return Returns one relative error per body
    std::vector<double> force_error(soa::ConstVec3Span a_tree, soa::ConstVec3Span a_direct);
}

#endif //MAIN_BARNES_HUT_H
