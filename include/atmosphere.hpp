#pragma once

#include "constants.hpp"

namespace aero {

// ============================================================================
// ISA Standard Atmosphere (Density, Temperature, Speed of Sound)
// ============================================================================
struct Atmosphere {
    double density = kSeaLevelRho;  // kg/m^3
    double temperature = 288.15;    // K
    double speedOfSound = 340.294;  // m/s
};

Atmosphere sampleAtmosphere(double altitudeMeters);

} // namespace aero
