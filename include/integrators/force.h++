//
// Created by Mykyta Khomiakov on 25/11/2026.
//

#ifndef MAIN_FORCE_H
#define MAIN_FORCE_H

#include <functional>

#include "helpers/object.h++"

namespace integrators {

    /// @brief Force routine with the call form force(G, bodies, e), shared by every integrator
    using Force = std::function<void(double G, Object& bodies, double e)>;
}

#endif //MAIN_FORCE_H
