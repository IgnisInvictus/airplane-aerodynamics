#pragma once

#include <array>
#include <complex>
#include <string>
#include <vector>

#include "aero.hpp"
#include "trim.hpp"

namespace aero {

// ============================================================================
// Linearized State-Space Model & Flight-Dynamics Eigenmode Analysis
// ============================================================================
struct EigenMode {
    std::string name;
    double realPart = 0.0;           // [1/s]
    double imagPart = 0.0;           // [rad/s] (>= 0)
    double omegaN = 0.0;             // Undamped natural frequency [rad/s]
    double zeta = 0.0;               // Damping ratio [-]
    double periodSec = 0.0;          // Oscillation period [s] (0 if real)
    double halfDoubleTimeSec = 0.0;  // Time to half/double amplitude [s] (0 if |real| < 1e-12)
    bool isOscillatory = false;
    bool isStable = false;
};

struct LinearModel {
    // Longitudinal state: [u, w, q, theta], input: [elevator, throttle]
    std::array<std::array<double, 4>, 4> A_lon{};
    std::array<std::array<double, 2>, 4> B_lon{};

    // Lateral-directional state: [v, p, r, phi], input: [aileron, rudder]
    std::array<std::array<double, 4>, 4> A_lat{};
    std::array<std::array<double, 2>, 4> B_lat{};

    std::vector<EigenMode> longitudinalModes;
    std::vector<EigenMode> lateralModes;
};

std::vector<std::complex<double>> computeEigenvalues4x4(
    const std::array<std::array<double, 4>, 4>& A);

LinearModel linearizeAndAnalyze(double altitudeMeters,
                                double targetMach,
                                const TrimResult& trim,
                                const AircraftParams& params);

} // namespace aero
