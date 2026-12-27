#include "trim.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <string>

#include "atmosphere.hpp"
#include "constants.hpp"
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

double residualNorm2(const std::array<double, 3>& r) {
    return std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
}

double residualMaxAbs(const std::array<double, 3>& r) {
    return std::max({std::abs(r[0]), std::abs(r[1]), std::abs(r[2])});
}

} // namespace

// ============================================================================
// Longitudinal Steady-Flight Trim Solver (udot = wdot = qdot = 0)
// ============================================================================
TrimResult solveLongitudinalTrim(double altitudeMeters,
                                 double targetMach,
                                 const AircraftParams& params,
                                 double flightPathAngleRad) {
    TrimResult res;
    if (!std::isfinite(altitudeMeters) || !std::isfinite(targetMach) || targetMach <= 0.0 ||
        !std::isfinite(flightPathAngleRad)) {
        res.status = "Invalid trim flight condition.";
        return res;
    }

    Atmosphere atm = sampleAtmosphere(altitudeMeters);
    double speed = targetMach * atm.speedOfSound;

    const std::array<double, 3> lb{degToRad(-12.0), degToRad(-24.0), 0.0};
    const std::array<double, 3> ub{degToRad(14.0),  degToRad(24.0),  1.0};

    auto evalResiduals = [&](double alpha, double elevator, double throttle) -> std::array<double, 3> {
        double pitch = alpha + flightPathAngleRad;
        RigidBodyState s;
        s.posNED = {0.0, 0.0, -altitudeMeters};
        s.orientation = Quaternion::fromEuler(0.0, pitch, 0.0);
        s.velBody = {speed * std::cos(alpha), 0.0, speed * std::sin(alpha)};
        s.omegaBody = {0.0, 0.0, 0.0};
        s.engineThrottle = throttle;
        s.elevatorPos = elevator;
        s.aileronPos = 0.0;
        s.rudderPos = 0.0;
        s.wingDownwashRad = computeSteadyDownwashRad(s.velBody, atm, params);

        ControlInputs c{throttle, elevator, 0.0, 0.0};
        StateDeriv d = computeDerivatives(s, c, params);
        return {d.dVelBody.x, d.dVelBody.z, d.dOmegaBody.y};
    };

    std::array<double, 3> x{degToRad(3.0), degToRad(-2.0), 0.25}; // [alpha, elevator, throttle]
    constexpr double eps = 1e-6;
    constexpr int kMaxIter = 60;
    constexpr double kTol = 1e-10;
    constexpr std::array<double, 6> kBacktrackScales{1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125};

    auto r = evalResiduals(x[0], x[1], x[2]);
    double normR = residualNorm2(r);

    for (int iter = 0; iter < kMaxIter; ++iter) {
        double maxRes = residualMaxAbs(r);
        res = {x[0], x[0] + flightPathAngleRad, x[1], x[2], maxRes, iter, maxRes < kTol, ""};
        if (res.converged) {
            res.status = "Converged";
            return res;
        }

        // Boundary-safe finite-difference Jacobian (one-sided when near box limits)
        double J[3][3];
        for (std::size_t col = 0; col < 3; ++col) {
            std::array<double, 3> xp = x;
            std::array<double, 3> xm = x;
            double denom = 0.0;
            if (x[col] + eps > ub[col]) {
                xm[col] = x[col] - eps;
                denom = eps;
            } else if (x[col] - eps < lb[col]) {
                xp[col] = x[col] + eps;
                denom = eps;
            } else {
                xp[col] = x[col] + eps;
                xm[col] = x[col] - eps;
                denom = 2.0 * eps;
            }
            auto rp = evalResiduals(xp[0], xp[1], xp[2]);
            auto rm = evalResiduals(xm[0], xm[1], xm[2]);
            for (std::size_t row = 0; row < 3; ++row) {
                J[row][col] = (rp[row] - rm[row]) / denom;
            }
        }

        double rhs[3] = {-r[0], -r[1], -r[2]};
        double dx[3] = {0.0, 0.0, 0.0};
        if (!solve3x3(J, rhs, dx)) {
            // Damped normal equations fallback: (J^T J + lambda I) dx = J^T rhs
            double JtJ[3][3] = {};
            double JtRhs[3] = {};
            constexpr double kLambda = 1e-6;
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    double sum = (i == j) ? kLambda : 0.0;
                    for (int k = 0; k < 3; ++k) sum += J[k][i] * J[k][j];
                    JtJ[i][j] = sum;
                }
                double rSum = 0.0;
                for (int k = 0; k < 3; ++k) rSum += J[k][i] * rhs[k];
                JtRhs[i] = rSum;
            }
            if (!solve3x3(JtJ, JtRhs, dx)) break;
        }

        // Backtracking line search to prevent overshoot across transonic/stall gradients
        bool accepted = false;
        std::array<double, 3> bestX = x;
        std::array<double, 3> bestR = r;
        double bestNorm = normR;

        for (std::size_t sIdx = 0; sIdx < kBacktrackScales.size(); ++sIdx) {
            double scale = kBacktrackScales[sIdx];
            std::array<double, 3> xCand{
                std::clamp(x[0] + scale * dx[0], lb[0], ub[0]),
                std::clamp(x[1] + scale * dx[1], lb[1], ub[1]),
                std::clamp(x[2] + scale * dx[2], lb[2], ub[2])
            };
            auto rCand = evalResiduals(xCand[0], xCand[1], xCand[2]);
            double candNorm = residualNorm2(rCand);
            if (sIdx == 0 || candNorm < bestNorm) {
                bestX = xCand;
                bestR = rCand;
                bestNorm = candNorm;
            }
            if (candNorm < normR) {
                x = xCand;
                r = rCand;
                normR = candNorm;
                accepted = true;
                break;
            }
        }

        if (!accepted) {
            if (std::abs(bestX[0] - x[0]) < 1e-12 &&
                std::abs(bestX[1] - x[1]) < 1e-12 &&
                std::abs(bestX[2] - x[2]) < 1e-12) {
                break;
            }
            x = bestX;
            r = bestR;
            normR = bestNorm;
        }
    }

    double finalMaxRes = residualMaxAbs(r);
    res = {x[0], x[0] + flightPathAngleRad, x[1], x[2], finalMaxRes, kMaxIter, finalMaxRes < kTol, ""};
    if (res.converged) {
        res.status = "Converged";
    } else if (x[2] >= ub[2] - 1e-4) {
        res.status = "Failed: thrust saturated at 100% throttle";
    } else if (x[2] <= lb[2] + 1e-4) {
        res.status = "Failed: idle thrust limited (0% throttle)";
    } else if (x[0] >= ub[0] - 1e-4 || x[0] <= lb[0] + 1e-4) {
        res.status = "Failed: angle-of-attack / stall bound reached";
    } else if (x[1] >= ub[1] - 1e-4 || x[1] <= lb[1] + 1e-4) {
        res.status = "Failed: elevator authority limit reached";
    } else {
        res.status = "Failed: Newton solver did not converge within iteration limit";
    }

    return res;
}

RigidBodyState makeTrimmedState(double altitudeMeters,
                                double targetMach,
                                const TrimResult& trim,
                                const AircraftParams& params) {
    Atmosphere atm = sampleAtmosphere(altitudeMeters);
    double speed = targetMach * atm.speedOfSound;

    RigidBodyState state;
    state.posNED = {0.0, 0.0, -altitudeMeters};
    state.orientation = Quaternion::fromEuler(0.0, trim.pitch, 0.0);
    state.velBody = {speed * std::cos(trim.alpha), 0.0, speed * std::sin(trim.alpha)};
    state.omegaBody = {0.0, 0.0, 0.0};
    state.engineThrottle = trim.throttle;
    state.elevatorPos = trim.elevator;
    state.aileronPos = 0.0;
    state.rudderPos = 0.0;
    state.wingDownwashRad = computeSteadyDownwashRad(state.velBody, atm, params);
    return state;
}

} // namespace aero
