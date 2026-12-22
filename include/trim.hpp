#pragma once

#include "aero.hpp"

namespace aero {

// ============================================================================
// Longitudinal Level-Flight Trim Solver (udot = wdot = qdot = 0)
// ============================================================================
struct TrimResult {
    double alpha = 0.0;       // [rad]
    double elevator = 0.0;    // [rad]
    double throttle = 0.0;    // [0, 1]
    double maxResidual = 0.0; // max(|udot|, |wdot|, |qdot|)
    bool converged = false;
};

TrimResult solveLongitudinalTrim(double altitudeMeters,
                                 double targetMach,
                                 const AircraftParams& params);

} // namespace aero
