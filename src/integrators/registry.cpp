#include "integrators/registry.h++"

#include <format>
#include <stdexcept>

namespace integrators {

    /// @brief Looks an integrator up by its key
    /// @param key Registry key
    /// @return Returns a pointer to the entry, or nullptr if there is no integrator with that key
    const IntegratorInfo* find_integrator(std::string_view key) {
        for (const IntegratorInfo& info : registry) {
            if (info.key == key) {
                return &info;
            }
        }
        return nullptr;
    }

    /// @brief Looks an integrator up by its key, throwing if it does not exist
    /// @param key Registry key
    /// @throws std::invalid_argument naming the key and listing the available ones
    /// @return Returns the entry
    const IntegratorInfo& get_integrator(std::string_view key) {
        const IntegratorInfo* info = find_integrator(key);
        if (info == nullptr) {
            throw std::invalid_argument(std::format("unknown integrator '{}' (available: {})", key, registry_keys()));
        }
        return *info;
    }

    /// @brief All keys, separated by ", "
    std::string registry_keys() {
        std::string keys;
        for (const IntegratorInfo& info : registry) {
            if (!keys.empty()) keys += ", ";
            keys += info.key;
        }
        return keys;
    }
}
