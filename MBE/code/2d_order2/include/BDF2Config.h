#ifndef MBE_BDF2_CONFIG_H
#define MBE_BDF2_CONFIG_H

#include "Config.h"

#include <cmath>
#include <stdexcept>
#include <string>

namespace mbe {

// All first-order spatial and solver parameters keep their original names.
struct BDF2Config : Config {
    double stabilization_sigma = 0.125;

    void set(const std::string& name, const std::string& value) {
        if (name == "stabilization_sigma") {
            std::size_t parsed = 0;
            stabilization_sigma = std::stod(value, &parsed);
            if (parsed != value.size())
                throw std::invalid_argument("Invalid stabilization_sigma.");
        } else if (name == "time_scheme" || name == "startup") {
            const std::string expected = name == "time_scheme" ? "bdf2_cs_stabilized" : "be_cs";
            if (value != expected)
                throw std::invalid_argument("Unsupported BDF2 scheme or startup.");
        } else
            Config::set(name, value);
    }

    void validate() const {
        Config::validate();
        if (!std::isfinite(stabilization_sigma) || stabilization_sigma < 1.0 / 16.0)
            throw std::invalid_argument("stabilization_sigma must be at least 1/16.");
    }
};

} // namespace mbe

#endif
