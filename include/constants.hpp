#pragma once

#include <algorithm>

namespace aero {

// ============================================================================
// Physical Constants & Helpers
// ============================================================================
inline constexpr double kPi = 3.14159265358979323846;
inline constexpr double kGravity = 9.80665;        // m/s^2
inline constexpr double kSeaLevelRho = 1.225;      // kg/m^3
inline constexpr double kGammaAir = 1.4;           // Ratio of specific heats
inline constexpr double kGasConstAir = 287.05287;  // J / (kg*K)

constexpr double degToRad(double deg) { return deg * (kPi / 180.0); }
constexpr double radToDeg(double rad) { return rad * (180.0 / kPi); }

inline double smoothstep(double edge0, double edge1, double x) {
    double t = std::clamp((x - edge0) / (edge1 - edge0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

inline double hermite(double y0, double m0, double y1, double m1, double t) {
    double t2 = t * t;
    double t3 = t2 * t;
    double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
    double h10 = t3 - 2.0 * t2 + t;
    double h01 = -2.0 * t3 + 3.0 * t2;
    double h11 = t3 - t2;
    return h00 * y0 + h10 * m0 + h01 * y1 + h11 * m1;
}

} // namespace aero
