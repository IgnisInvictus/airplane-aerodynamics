#include "trim.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

#include "atmosphere.hpp"
#include "constants.hpp"
#include "dynamics.hpp"
#include "quaternion.hpp"

namespace aero {
namespace {

// Solve 3x3 linear system A * x = b via Gaussian elimination with partial pivoting
bool solve3x3(double A[3][3], const double b[3], double x[3]) {
    double M[3][4];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) M[i][j] = A[i][j];
        M[i][3] = b[i];
    }
    for (int col = 0; col < 3; ++col) {
        int pivot = col;
        for (int r = col + 1; r < 3; ++r) {
            if (std::abs(M[r][col]) > std::abs(M[pivot][col])) pivot = r;
        }
        if (std::abs(M[pivot][col]) < 1e-14) return false;
        if (pivot != col) {
            for (int j = col; j < 4; ++j) std::swap(M[col][j], M[pivot][j]);
        }
        for (int r = col + 1; r < 3; ++r) {
            double factor = M[r][col] / M[col][col];
            for (int j = col; j < 4; ++j) M[r][j] -= factor * M[col][j];
        }
    }
    for (int i = 2; i >= 0; --i) {
        double sum = M[i][3];
        for (int j = i + 1; j < 3; ++j) sum -= M[i][j] * x[j];
        x[i] = sum / M[i][i];
    }
    return true;
}

} // namespace

// ============================================================================
// Longitudinal Level-Flight Trim Solver (udot = wdot = qdot = 0)
// ============================================================================
TrimResult solveLongitudinalTrim(double altitudeMeters,
                                 double targetMach,
                                 const AircraftParams& params) {
    Atmosphere atm = sampleAtmosphere(altitudeMeters);
    double speed = targetMach * atm.speedOfSound;

    auto evalResiduals = [&](double alpha, double elevator, double throttle) -> std::array<double, 3> {
        RigidBodyState s;
        s.posNED = {0.0, 0.0, -altitudeMeters};
        s.orientation = Quaternion::fromEuler(0.0, alpha, 0.0); // gamma = 0 -> pitch = alpha
        s.velBody = {speed * std::cos(alpha), 0.0, speed * std::sin(alpha)};
        s.omegaBody = {0.0, 0.0, 0.0};
        s.engineThrottle = throttle;

        ControlInputs c{throttle, elevator, 0.0, 0.0};
        StateDeriv d = computeDerivatives(s, c, params);
        return {d.dVelBody.x, d.dVelBody.z, d.dOmegaBody.y};
    };

    double x[3] = {degToRad(3.0), degToRad(-2.0), 0.25}; // [alpha, elevator, throttle]
    constexpr double eps = 1e-6;
    constexpr int kMaxIter = 40;
    TrimResult res;

    for (int iter = 0; iter < kMaxIter; ++iter) {
        auto r = evalResiduals(x[0], x[1], x[2]);
        double maxRes = std::max({std::abs(r[0]), std::abs(r[1]), std::abs(r[2])});
        res = {x[0], x[1], x[2], maxRes, maxRes < 1e-10};
        if (res.converged) break;

        double J[3][3];
        for (std::size_t col = 0; col < 3; ++col) {
            double xp[3] = {x[0], x[1], x[2]};
            double xm[3] = {x[0], x[1], x[2]};
            xp[col] += eps;
            xm[col] -= eps;
            auto rp = evalResiduals(xp[0], xp[1], xp[2]);
            auto rm = evalResiduals(xm[0], xm[1], xm[2]);
            for (std::size_t row = 0; row < 3; ++row) {
                J[row][col] = (rp[row] - rm[row]) / (2.0 * eps);
            }
        }

        double rhs[3] = {-r[0], -r[1], -r[2]};
        double dx[3] = {0.0, 0.0, 0.0};
        if (!solve3x3(J, rhs, dx)) break;

        x[0] = std::clamp(x[0] + dx[0], degToRad(-12.0), degToRad(14.0));
        x[1] = std::clamp(x[1] + dx[1], degToRad(-24.0), degToRad(24.0));
        x[2] = std::clamp(x[2] + dx[2], 0.0, 1.0);
    }

    if (!res.converged) {
        auto r = evalResiduals(x[0], x[1], x[2]);
        double maxRes = std::max({std::abs(r[0]), std::abs(r[1]), std::abs(r[2])});
        res = {x[0], x[1], x[2], maxRes, maxRes < 1e-10};
    }

    return res;
}

} // namespace aero
