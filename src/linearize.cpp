#include "linearize.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "atmosphere.hpp"
#include "constants.hpp"
#include "dynamics.hpp"
#include "quaternion.hpp"

namespace aero {
namespace {

using Mat4 = std::array<std::array<double, 4>, 4>;

// Reduce a real 4x4 matrix to upper Hessenberg form using Householder reflections
void toUpperHessenberg(Mat4& H) {
    constexpr std::size_t n = 4;
    for (std::size_t k = 0; k + 2 < n; ++k) {
        double normSq = 0.0;
        for (std::size_t i = k + 1; i < n; ++i) {
            normSq += H[i][k] * H[i][k];
        }
        double normX = std::sqrt(normSq);
        if (normX < 1e-15) continue;

        double sign = (H[k + 1][k] >= 0.0) ? 1.0 : -1.0;
        double u0 = H[k + 1][k] + sign * normX;
        std::array<double, 3> v{};
        std::size_t m = n - (k + 1);
        v[0] = 1.0;
        double vNormSq = 1.0;
        for (std::size_t i = 1; i < m; ++i) {
            v[i] = H[k + 1 + i][k] / u0;
            vNormSq += v[i] * v[i];
        }
        double beta = 2.0 / vNormSq;

        // Left multiply: H := (I - beta v v^T) H
        for (std::size_t j = k; j < n; ++j) {
            double dot = 0.0;
            for (std::size_t i = 0; i < m; ++i) dot += v[i] * H[k + 1 + i][j];
            double scale = beta * dot;
            for (std::size_t i = 0; i < m; ++i) H[k + 1 + i][j] -= scale * v[i];
        }

        // Right multiply: H := H (I - beta v v^T)
        for (std::size_t i = 0; i < n; ++i) {
            double dot = 0.0;
            for (std::size_t j = 0; j < m; ++j) dot += H[i][k + 1 + j] * v[j];
            double scale = beta * dot;
            for (std::size_t j = 0; j < m; ++j) H[i][k + 1 + j] -= scale * v[j];
        }

        for (std::size_t i = k + 2; i < n; ++i) {
            H[i][k] = 0.0;
        }
    }
}

std::pair<std::complex<double>, std::complex<double>> eig2x2(
    double a, double b, double c, double d) {
    double tr = a + d;
    double det = a * d - b * c;
    double disc = tr * tr - 4.0 * det;
    if (disc >= 0.0) {
        double sd = std::sqrt(disc);
        return {std::complex<double>(0.5 * (tr + sd), 0.0),
                std::complex<double>(0.5 * (tr - sd), 0.0)};
    }
    double sd = std::sqrt(-disc);
    return {std::complex<double>(0.5 * tr, 0.5 * sd),
            std::complex<double>(0.5 * tr, -0.5 * sd)};
}

// Compute a 3-element Householder reflector [v0, v1, v2] that maps [x, y, z] -> [*, 0, 0]
bool householderVector3(double x, double y, double z, std::array<double, 3>& v, double& beta) {
    double sigma = y * y + z * z;
    if (sigma == 0.0) {
        v = {1.0, 0.0, 0.0};
        beta = 0.0;
        return false;
    }
    double mu = std::sqrt(x * x + sigma);
    double v0 = (x <= 0.0) ? (x - mu) : (-sigma / (x + mu));
    v = {1.0, y / v0, z / v0};
    double v0Sq = v0 * v0;
    beta = (2.0 * v0Sq) / (sigma + v0Sq);
    return true;
}

// Single Francis implicit double-shift QR bulge chase on H[l..m, l..m]
void francisDoubleShiftStep(Mat4& H, std::size_t l, std::size_t m, double s, double t) {
    double p = H[l][l] * H[l][l] + H[l][l + 1] * H[l + 1][l] - s * H[l][l] + t;
    double q = H[l + 1][l] * (H[l][l] + H[l + 1][l + 1] - s);
    double r = (l + 2 <= m) ? (H[l + 2][l + 1] * H[l + 1][l]) : 0.0;

    for (std::size_t k = l; k < m; ++k) {
        bool isLast = (k + 2 > m);
        std::array<double, 3> v{};
        double beta = 0.0;
        if (!isLast) {
            householderVector3(p, q, r, v, beta);
        } else {
            double sigma = q * q;
            if (sigma == 0.0) {
                beta = 0.0;
            } else {
                double mu = std::sqrt(p * p + sigma);
                double v0 = (p <= 0.0) ? (p - mu) : (-sigma / (p + mu));
                v = {1.0, q / v0, 0.0};
                double v0Sq = v0 * v0;
                beta = (2.0 * v0Sq) / (sigma + v0Sq);
            }
        }

        if (beta != 0.0) {
            std::size_t dim = isLast ? 2 : 3;
            std::size_t colStart = (k > l) ? (k - 1) : l;
            for (std::size_t j = colStart; j < 4; ++j) {
                double dot = 0.0;
                for (std::size_t i = 0; i < dim; ++i) dot += v[i] * H[k + i][j];
                double scale = beta * dot;
                for (std::size_t i = 0; i < dim; ++i) H[k + i][j] -= scale * v[i];
            }

            std::size_t rowEnd = std::min<std::size_t>(m, k + 3);
            for (std::size_t i = 0; i <= rowEnd; ++i) {
                double dot = 0.0;
                for (std::size_t j = 0; j < dim; ++j) dot += H[i][k + j] * v[j];
                double scale = beta * dot;
                for (std::size_t j = 0; j < dim; ++j) H[i][k + j] -= scale * v[j];
            }
        }

        if (k + 1 < m) {
            p = H[k + 1][k];
            q = H[k + 2][k];
            r = (k + 3 <= m) ? H[k + 3][k] : 0.0;
        }
    }
}

EigenMode buildMode(double realPart, double imagPart) {
    EigenMode mode;
    mode.realPart = realPart;
    mode.imagPart = std::abs(imagPart);
    mode.isOscillatory = (mode.imagPart > 1e-6);
    mode.isStable = (mode.realPart < 0.0);
    mode.omegaN = std::hypot(mode.realPart, mode.imagPart);
    mode.zeta = (mode.omegaN > 1e-12) ? (-mode.realPart / mode.omegaN) : 0.0;
    mode.periodSec = mode.isOscillatory ? (2.0 * kPi / mode.imagPart) : 0.0;
    mode.halfDoubleTimeSec = (std::abs(mode.realPart) > 1e-12)
        ? (std::log(2.0) / std::abs(mode.realPart))
        : 0.0;
    return mode;
}

std::vector<EigenMode> extractModes(const std::vector<std::complex<double>>& eigs) {
    std::vector<EigenMode> modes;
    std::vector<bool> used(eigs.size(), false);
    for (std::size_t i = 0; i < eigs.size(); ++i) {
        if (used[i]) continue;
        used[i] = true;
        if (std::abs(eigs[i].imag()) > 1e-6) {
            // Pair with conjugate
            for (std::size_t j = i + 1; j < eigs.size(); ++j) {
                if (!used[j] &&
                    std::abs(eigs[j].real() - eigs[i].real()) < 1e-4 &&
                    std::abs(eigs[j].imag() + eigs[i].imag()) < 1e-4) {
                    used[j] = true;
                    break;
                }
            }
            modes.push_back(buildMode(eigs[i].real(), std::abs(eigs[i].imag())));
        } else {
            modes.push_back(buildMode(eigs[i].real(), 0.0));
        }
    }
    return modes;
}

} // namespace

std::vector<std::complex<double>> computeEigenvalues4x4(const Mat4& A) {
    Mat4 H = A;
    toUpperHessenberg(H);

    std::vector<std::complex<double>> result;
    result.reserve(4);

    std::size_t m = 3; // Active bottom-right index
    int iter = 0;
    int totalIter = 0;
    constexpr int kMaxTotalIter = 200;

    while (totalIter < kMaxTotalIter) {
        // Check for deflation along the subdiagonal ending at m
        std::size_t l = m;
        while (l > 0) {
            double scale = std::abs(H[l - 1][l - 1]) + std::abs(H[l][l]);
            if (scale < 1e-15) scale = 1.0;
            if (std::abs(H[l][l - 1]) <= 1e-13 * scale) {
                H[l][l - 1] = 0.0;
                break;
            }
            --l;
        }

        if (l == m) {
            result.emplace_back(H[m][m], 0.0);
            if (m == 0) break;
            --m;
            iter = 0;
            continue;
        }

        if (l + 1 == m) {
            auto pair = eig2x2(H[m - 1][m - 1], H[m - 1][m], H[m][m - 1], H[m][m]);
            result.push_back(pair.first);
            result.push_back(pair.second);
            if (m <= 1) break;
            m -= 2;
            iter = 0;
            continue;
        }

        // Wilkinson / trailing 2x2 shift, with exceptional shift every 10 iterations
        double s = 0.0;
        double t = 0.0;
        if (iter > 0 && iter % 10 == 0) {
            double w = std::abs(H[m][m - 1]) + std::abs(H[m - 1][m - 2]);
            s = 1.5 * w;
            t = 0.4375 * w * w;
        } else {
            s = H[m - 1][m - 1] + H[m][m];
            t = H[m - 1][m - 1] * H[m][m] - H[m - 1][m] * H[m][m - 1];
        }

        francisDoubleShiftStep(H, l, m, s, t);
        ++iter;
        ++totalIter;
    }

    // Fallback in the unlikely case iterations stopped with a remaining active block
    while (result.size() < 4) {
        std::size_t rem = 4 - result.size();
        if (rem >= 2) {
            auto pair = eig2x2(H[rem - 2][rem - 2], H[rem - 2][rem - 1],
                               H[rem - 1][rem - 2], H[rem - 1][rem - 1]);
            result.push_back(pair.first);
            result.push_back(pair.second);
        } else {
            result.emplace_back(H[0][0], 0.0);
        }
    }

    return result;
}

LinearModel linearizeAndAnalyze(double altitudeMeters,
                                double targetMach,
                                const TrimResult& trim,
                                const AircraftParams& params) {
    LinearModel model;
    Atmosphere atm = sampleAtmosphere(altitudeMeters);
    RigidBodyState s0 = makeTrimmedState(altitudeMeters, targetMach, trim, params);

    constexpr double kEpsVel = 1e-2;   // m/s
    constexpr double kEpsRate = 1e-4;  // rad/s
    constexpr double kEpsAngle = 1e-4; // rad
    constexpr double kEpsCtrl = 1e-4;  // rad or normalized throttle

    auto evalLon = [&](double du, double dw, double dq, double dtheta,
                       double de, double dthr) -> std::array<double, 4> {
        RigidBodyState s = s0;
        s.velBody.x += du;
        s.velBody.z += dw;
        s.omegaBody.y += dq;
        s.orientation = Quaternion::fromEuler(0.0, trim.pitch + dtheta, 0.0);
        s.elevatorPos = std::clamp(trim.elevator + de, degToRad(-25.0), degToRad(25.0));
        s.engineThrottle = std::clamp(trim.throttle + dthr, 0.0, 1.0);
        s.wingDownwashRad = computeSteadyDownwashRad(s.velBody, atm, params);

        ControlInputs c{s.engineThrottle, s.elevatorPos, 0.0, 0.0};
        StateDeriv d = computeDerivatives(s, c, params);
        return {d.dVelBody.x, d.dVelBody.z, d.dOmegaBody.y, s.omegaBody.y};
    };

    const std::array<double, 4> lonSteps{kEpsVel, kEpsVel, kEpsRate, kEpsAngle};
    for (std::size_t col = 0; col < 4; ++col) {
        std::array<double, 4> xp{};
        std::array<double, 4> xm{};
        xp[col] = lonSteps[col];
        xm[col] = -lonSteps[col];
        auto fp = evalLon(xp[0], xp[1], xp[2], xp[3], 0.0, 0.0);
        auto fm = evalLon(xm[0], xm[1], xm[2], xm[3], 0.0, 0.0);
        for (std::size_t row = 0; row < 4; ++row) {
            model.A_lon[row][col] = (fp[row] - fm[row]) / (2.0 * lonSteps[col]);
        }
    }

    // B_lon column 0: elevator
    {
        auto fp = evalLon(0.0, 0.0, 0.0, 0.0, kEpsCtrl, 0.0);
        auto fm = evalLon(0.0, 0.0, 0.0, 0.0, -kEpsCtrl, 0.0);
        for (std::size_t row = 0; row < 4; ++row) {
            model.B_lon[row][0] = (fp[row] - fm[row]) / (2.0 * kEpsCtrl);
        }
    }
    // B_lon column 1: throttle (boundary-safe)
    {
        double dp = (trim.throttle + kEpsCtrl <= 1.0) ? kEpsCtrl : 0.0;
        double dm = (trim.throttle - kEpsCtrl >= 0.0) ? -kEpsCtrl : 0.0;
        auto fp = evalLon(0.0, 0.0, 0.0, 0.0, 0.0, dp);
        auto fm = evalLon(0.0, 0.0, 0.0, 0.0, 0.0, dm);
        double denom = dp - dm;
        for (std::size_t row = 0; row < 4; ++row) {
            model.B_lon[row][1] = (denom > 0.0) ? ((fp[row] - fm[row]) / denom) : 0.0;
        }
    }

    auto evalLat = [&](double dv, double dp, double dr, double dphi,
                       double da, double drud) -> std::array<double, 4> {
        RigidBodyState s = s0;
        s.velBody.y += dv;
        s.omegaBody.x += dp;
        s.omegaBody.z += dr;
        s.orientation = Quaternion::fromEuler(dphi, trim.pitch, 0.0);
        s.aileronPos = std::clamp(da, degToRad(-25.0), degToRad(25.0));
        s.rudderPos = std::clamp(drud, degToRad(-25.0), degToRad(25.0));

        ControlInputs c{s.engineThrottle, s.elevatorPos, s.aileronPos, s.rudderPos};
        StateDeriv d = computeDerivatives(s, c, params);
        double phiDot = s.omegaBody.x + s.omegaBody.z * std::tan(trim.pitch);
        return {d.dVelBody.y, d.dOmegaBody.x, d.dOmegaBody.z, phiDot};
    };

    const std::array<double, 4> latSteps{kEpsVel, kEpsRate, kEpsRate, kEpsAngle};
    for (std::size_t col = 0; col < 4; ++col) {
        std::array<double, 4> xp{};
        std::array<double, 4> xm{};
        xp[col] = latSteps[col];
        xm[col] = -latSteps[col];
        auto fp = evalLat(xp[0], xp[1], xp[2], xp[3], 0.0, 0.0);
        auto fm = evalLat(xm[0], xm[1], xm[2], xm[3], 0.0, 0.0);
        for (std::size_t row = 0; row < 4; ++row) {
            model.A_lat[row][col] = (fp[row] - fm[row]) / (2.0 * latSteps[col]);
        }
    }

    // B_lat column 0: aileron, column 1: rudder
    {
        auto fp = evalLat(0.0, 0.0, 0.0, 0.0, kEpsCtrl, 0.0);
        auto fm = evalLat(0.0, 0.0, 0.0, 0.0, -kEpsCtrl, 0.0);
        for (std::size_t row = 0; row < 4; ++row) {
            model.B_lat[row][0] = (fp[row] - fm[row]) / (2.0 * kEpsCtrl);
        }
    }
    {
        auto fp = evalLat(0.0, 0.0, 0.0, 0.0, 0.0, kEpsCtrl);
        auto fm = evalLat(0.0, 0.0, 0.0, 0.0, 0.0, -kEpsCtrl);
        for (std::size_t row = 0; row < 4; ++row) {
            model.B_lat[row][1] = (fp[row] - fm[row]) / (2.0 * kEpsCtrl);
        }
    }

    // Extract & classify longitudinal modes
    auto lonModes = extractModes(computeEigenvalues4x4(model.A_lon));
    std::sort(lonModes.begin(), lonModes.end(), [](const EigenMode& a, const EigenMode& b) {
        if (a.isOscillatory != b.isOscillatory) return a.isOscillatory;
        return a.omegaN > b.omegaN;
    });
    int oscIdx = 0;
    for (EigenMode& mode : lonModes) {
        if (mode.isOscillatory) {
            mode.name = (oscIdx == 0) ? "Short Period"
                      : (oscIdx == 1) ? "Phugoid"
                                      : "Longitudinal Osc";
            ++oscIdx;
        } else {
            mode.name = "Longitudinal Real";
        }
    }
    model.longitudinalModes = std::move(lonModes);

    // Extract & classify lateral-directional modes
    auto latModes = extractModes(computeEigenvalues4x4(model.A_lat));
    std::vector<EigenMode> latOsc;
    std::vector<EigenMode> latReal;
    for (EigenMode& mode : latModes) {
        if (mode.isOscillatory) {
            mode.name = "Dutch Roll";
            latOsc.push_back(std::move(mode));
        } else {
            latReal.push_back(std::move(mode));
        }
    }
    std::sort(latReal.begin(), latReal.end(), [](const EigenMode& a, const EigenMode& b) {
        return std::abs(a.realPart) > std::abs(b.realPart);
    });
    for (std::size_t i = 0; i < latReal.size(); ++i) {
        latReal[i].name = (i == 0) ? "Roll Subsidence"
                        : (i == 1) ? "Spiral"
                                   : "Lateral Real";
    }
    model.lateralModes.reserve(latOsc.size() + latReal.size());
    for (auto& mode : latOsc) model.lateralModes.push_back(std::move(mode));
    for (auto& mode : latReal) model.lateralModes.push_back(std::move(mode));

    return model;
}

} // namespace aero
