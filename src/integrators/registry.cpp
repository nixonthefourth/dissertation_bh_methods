#include "integrators/registry.h++"

#include <format>
#include <stdexcept>

namespace integrators {

    const IntegratorInfo* find_integrator(std::string_view key) {
        for (const IntegratorInfo& info : registry) {
            if (info.key == key) {
                return &info;
            }
        }
        return nullptr;
    }

    const IntegratorInfo& get_integrator(std::string_view key) {
        const IntegratorInfo* info = find_integrator(key);
        if (info == nullptr) {
            throw std::invalid_argument(std::format("unknown integrator '{}' (available: {})", key, registry_keys()));
        }
        return *info;
    }

    std::string registry_keys() {
        std::string keys;
        for (const IntegratorInfo& info : registry) {
            if (!keys.empty()) keys += ", ";
            keys += info.key;
        }
        return keys;
    }
}
