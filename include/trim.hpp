#pragma once

#include <string>

#include "aero.hpp"
#include "dynamics.hpp"

namespace aero {

// ============================================================================
// Longitudinal Steady-Flight Trim Solver (udot = wdot = qdot = 0)
// ============================================================================
struct TrimResult {
    double alpha = 0.0;       // [rad]
    double pitch = 0.0;       // [rad] alpha + flightPathAngle
    double elevator = 0.0;    // [rad]
    double throttle = 0.0;    // [0, 1]
    double maxResidual = 0.0; // max(|udot|, |wdot|, |qdot|)
    int iterations = 0;
    bool converged = false;
    std::string status;
};

TrimResult solveLongitudinalTrim(double altitudeMeters,
                                 double targetMach,
                                 const AircraftParams& params,
                                 double flightPathAngleRad = 0.0);

RigidBodyState makeTrimmedState(double altitudeMeters,
                                double targetMach,
                                const TrimResult& trim,
                                const AircraftParams& params);

} // namespace aero
