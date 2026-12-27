#include "aero.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <stdexcept>
#include <string>

#include "constants.hpp"

namespace aero {
namespace {

// Helper to create an orthonormal strip frame with incidence & dihedral
// sideSign: +1 for right wing (+Y), -1 for left wing (-Y)
void makeHorizontalFrame(double incidenceRad, double dihedralRad, double sideSign,
                         Vec3& outFwd, Vec3& outUp) {
    // Start with FRD horizontal wing: fwd = (+1, 0, 0), up = (0, 0, -1)
    // Apply incidence (nose up around +Y)
    outFwd = Vec3{std::cos(incidenceRad), 0.0, -std::sin(incidenceRad)}.normalized();
    Vec3 baseUp{-std::sin(incidenceRad), 0.0, -std::cos(incidenceRad)};
    // Apply dihedral (tips up: right wing normal tilts toward -Y, left wing toward +Y)
    outUp = Vec3{
        baseUp.x * std::cos(dihedralRad),
        -sideSign * std::sin(dihedralRad),
        baseUp.z * std::cos(dihedralRad)
    }.normalized();
}

double sigmoid(double x) {
    double clamped = std::clamp(x, -50.0, 50.0);
    return 1.0 / (1.0 + std::exp(-clamped));
}

bool isFiniteVec3(const Vec3& v) {
    return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
}

AeroStripCache makeStripCacheEntry(const AeroStrip& s) {
    AeroStripCache c;
    c.spanAxis = s.forwardDir.cross(s.upDir).normalized();
    c.cosSweep = std::max(0.3, std::cos(s.sweepRad));
    c.sinSweep = std::sin(s.sweepRad);
    c.kInducedSub = 1.0 / (kPi * s.aspectRatio * s.oswaldEff);
    return c;
}

} // namespace

// ============================================================================
// Compressible Aerodynamics Helpers (Subsonic -> Transonic -> Supersonic)
// ============================================================================

// Convert quarter-chord sweep to half-chord sweep for a linearly tapered panel:
//   tan(Lambda_c/2) = tan(Lambda_c/4) - 0.25 * (cRoot - cTip) / panelSpan
double halfChordSweepFromQuarter(double quarterSweepRad, double cRoot,
                                 double cTip, double panelSpan) {
    double tanHalf = std::tan(quarterSweepRad) - 0.25 * (cRoot - cTip) / std::max(1e-6, panelSpan);
    return std::atan(tanHalf);
}

// DATCOM / Polhamus subsonic finite-wing lift-curve slope using half-chord sweep (Lambda_c/2)
double liftSlopeSubsonic(double mach, double ar, double halfChordSweepRad) {
    double beta2 = std::max(1e-4, 1.0 - mach * mach);
    double tanL = std::tan(halfChordSweepRad);
    double denom = 2.0 + std::sqrt(4.0 + ar * ar * (beta2 + tanL * tanL));
    return (2.0 * kPi * ar) / denom;
}

// Ackeret linearized supersonic lift-curve slope with finite-AR tip Mach-cone loss
double liftSlopeSupersonic(double mach, double ar) {
    double beta = std::sqrt(std::max(1e-4, mach * mach - 1.0));
    double tipFactor = std::max(0.5, 1.0 - 1.0 / (2.0 * ar * beta));
    return (4.0 / beta) * tipFactor;
}

// Smooth C1-continuous lift-curve slope across Subsonic, Transonic, and Supersonic regimes
double compressibleLiftSlope(double mach, double ar, double halfChordSweepRad) {
    constexpr double kM1 = 0.85; // End of purely subsonic Prandtl-Glauert regime
    constexpr double kM2 = 1.20; // Start of purely supersonic Ackeret regime

    if (mach <= kM1) {
        return liftSlopeSubsonic(mach, ar, halfChordSweepRad);
    }
    if (mach >= kM2) {
        return liftSlopeSupersonic(mach, ar);
    }

    // Cubic Hermite interpolation matching value and derivative at M1 and M2
    constexpr double eps = 1e-4;
    double y0 = liftSlopeSubsonic(kM1, ar, halfChordSweepRad);
    double dy0 = (liftSlopeSubsonic(kM1, ar, halfChordSweepRad) - liftSlopeSubsonic(kM1 - eps, ar, halfChordSweepRad)) / eps;

    double y1 = liftSlopeSupersonic(kM2, ar);
    double dy1 = (liftSlopeSupersonic(kM2 + eps, ar) - liftSlopeSupersonic(kM2, ar)) / eps;

    double dm = kM2 - kM1;
    double t = (mach - kM1) / dm;
    return hermite(y0, dy0 * dm, y1, dy1 * dm, t);
}

// C1-continuous Mach scaling for effective stall angle of attack:
//   M <= 0.60: 1.00 (low-subsonic baseline)
//   M =  0.92: 0.72 (transonic shock-induced boundary-layer separation dip)
//   M >= 1.30: 1.10 (attached supersonic oblique-shock flow to higher AoA)
double computeStallMachScale(double mach) {
    double transonicDip = -0.28 * smoothstep(0.60, 0.92, mach);
    double supersonicRecovery = 0.38 * smoothstep(0.92, 1.30, mach);
    return 1.0 + transonicDip + supersonicRecovery;
}

// Transonic & supersonic thickness wave drag for an airfoil strip
double computeStripWaveDrag(double mach, double sweepRad, double thicknessRatio, double clMag) {
    double cosL = std::max(0.3, std::cos(sweepRad));

    // Korn equation for drag-divergence Mach number (conventional supersonic thin airfoil kA = 0.87)
    constexpr double kAirfoilTech = 0.87;
    double mDD = (kAirfoilTech / cosL)
               - (thicknessRatio / (cosL * cosL))
               - (clMag / (10.0 * cosL * cosL * cosL));
    mDD = std::clamp(mDD, 0.68, 0.96);
    double mCrit = mDD - 0.10;

    if (mach <= mCrit) return 0.0;

    // Linearized supersonic wave drag: C_Dw = K_wave * (t/c)^2 / sqrt(M^2 - 1)
    // Scale by cos(sweep) for swept subsonic-leading-edge relief
    constexpr double kSupStart = 1.22;
    constexpr double kPeakMach = 1.06;
    constexpr double kWaveCoeff = 4.0; // Thin diamond/supersonic airfoil wave drag factor
    auto supWaveDrag = [&](double m) {
        double beta = std::sqrt(std::max(0.05, m * m - 1.0));
        return kWaveCoeff * thicknessRatio * thicknessRatio * cosL / beta;
    };

    double cdSupStart = supWaveDrag(kSupStart);
    double cdPeak = 1.35 * cdSupStart;

    if (mach >= kSupStart) {
        return supWaveDrag(mach);
    }
    if (mach <= kPeakMach) {
        // Steep transonic drag rise (Lock-like power profile smoothly peaking at kPeakMach)
        double u = std::clamp((mach - mCrit) / std::max(0.05, kPeakMach - mCrit), 0.0, 1.0);
        double rise = u * u * u * (10.0 + u * (-15.0 + 6.0 * u)); // C2 smootherstep-weighted rise
        return cdPeak * rise;
    }
    // Smooth decline from transonic peak (kPeakMach) to supersonic Ackeret curve (kSupStart)
    double t = (mach - kPeakMach) / (kSupStart - kPeakMach);
    constexpr double eps = 1e-4;
    double dSup = (supWaveDrag(kSupStart + eps) - cdSupStart) / eps;
    return hermite(cdPeak, 0.0, cdSupStart, dSup * (kSupStart - kPeakMach), t);
}

// ============================================================================
// AircraftParams Factory
// ============================================================================
AircraftParams AircraftParams::makeSupersonicTrainer() {
    AircraftParams p;

    // 1. Main Wing: 6 strips per side (12 total), tapered & swept, 3 deg dihedral
    constexpr int kWingStripsPerSide = 6;
    constexpr double yRoot = 0.55;
    constexpr double yTip = 4.05;
    constexpr double cRoot = 2.90;
    constexpr double cTip = 1.05;
    constexpr double xAcRoot = 0.85;      // Places swept-wing MAC AC near CG (~18% MAC static margin)
    constexpr double wingSweep = degToRad(24.0);
    const double wingSweepHalf = halfChordSweepFromQuarter(wingSweep, cRoot, cTip, yTip - yRoot);
    constexpr double wingDihedral = degToRad(3.0);
    constexpr double wingIncidence = degToRad(1.0);
    constexpr double wingAR = 3.8;

    double dy = (yTip - yRoot) / kWingStripsPerSide;
    for (int side : {-1, 1}) {
        for (int i = 0; i < kWingStripsPerSide; ++i) {
            double frac0 = static_cast<double>(i) / kWingStripsPerSide;
            double frac1 = static_cast<double>(i + 1) / kWingStripsPerSide;
            double fracMid = 0.5 * (frac0 + frac1);

            double yMid = yRoot + (yTip - yRoot) * fracMid;
            double chord = cRoot + (cTip - cRoot) * fracMid;
            double xAc = xAcRoot - (yMid - yRoot) * std::tan(wingSweep);
            double zAc = 0.15 - (yMid - yRoot) * std::sin(wingDihedral);

            AeroStrip s;
            s.posACSubsonic = {xAc, side * yMid, zAc};
            makeHorizontalFrame(wingIncidence, wingDihedral, static_cast<double>(side),
                                s.forwardDir, s.upDir);
            s.area = chord * dy;
            s.chord = chord;
            s.aspectRatio = wingAR;
            s.oswaldEff = 0.78;
            s.thicknessRatio = 0.048; // NACA 65A004.8-class supersonic thin section
            s.sweepRad = wingSweep;
            s.sweepHalfChordRad = wingSweepHalf;
            s.sweepSign = static_cast<double>(side);
            s.cl0 = 0.08; // Thin mildly cambered supersonic wing
            s.cm0 = -0.015;
            s.cd0 = 0.008;
            s.alphaStallPos = degToRad(14.5);
            s.alphaStallNeg = degToRad(-13.5);
            s.stallBlendRate = 38.0;

            // Outboard 3 strips carry ailerons (+delta_a = right roll: left TE down, right TE up)
            if (i >= 3) {
                s.aileronGain = -static_cast<double>(side) * 0.55;
            }
            p.strips.push_back(s);
        }
    }

    // 2. All-Moving Horizontal Stabilator: 2 strips per side (4 total)
    constexpr int kTailStripsPerSide = 2;
    constexpr double htYRoot = 0.35;
    constexpr double htYTip = 2.10;
    constexpr double htCRoot = 1.45;
    constexpr double htCTip = 0.65;
    constexpr double htXRoot = -4.25;
    constexpr double htSweep = degToRad(28.0);
    const double htSweepHalf = halfChordSweepFromQuarter(htSweep, htCRoot, htCTip, htYTip - htYRoot);
    constexpr double htIncidence = degToRad(-0.5);
    constexpr double htAR = 3.5;

    double htDy = (htYTip - htYRoot) / kTailStripsPerSide;
    for (int side : {-1, 1}) {
        for (int i = 0; i < kTailStripsPerSide; ++i) {
            double fracMid = (i + 0.5) / kTailStripsPerSide;
            double yMid = htYRoot + (htYTip - htYRoot) * fracMid;
            double chord = htCRoot + (htCTip - htCRoot) * fracMid;
            double xAc = htXRoot - (yMid - htYRoot) * std::tan(htSweep);

            AeroStrip s;
            s.posACSubsonic = {xAc, side * yMid, 0.05};
            makeHorizontalFrame(htIncidence, 0.0, static_cast<double>(side),
                                s.forwardDir, s.upDir);
            s.area = chord * htDy;
            s.chord = chord;
            s.aspectRatio = htAR;
            s.oswaldEff = 0.78;
            s.thicknessRatio = 0.045;
            s.sweepRad = htSweep;
            s.sweepHalfChordRad = htSweepHalf;
            s.sweepSign = static_cast<double>(side);
            s.cl0 = 0.0; // Symmetric stabilator airfoil
            s.cm0 = 0.0;
            s.cd0 = 0.008;
            s.alphaStallPos = degToRad(15.0);
            s.alphaStallNeg = degToRad(-15.0);
            s.stallBlendRate = 38.0;
            s.elevatorGain = 1.0; // All-moving stabilator (+TE down -> +alpha -> nose down)
            s.downwashFactor = 0.35; // Wing downwash attenuation at horizontal stabilator
            p.strips.push_back(s);
        }
    }

    // 3. Vertical Stabilizer & Rudder: 4 strips vertically
    constexpr int kFinStrips = 4;
    constexpr double vtZRoot = -0.35;
    constexpr double vtZTip = -2.35;
    constexpr double vtCRoot = 2.20;
    constexpr double vtCTip = 0.85;
    constexpr double vtXRoot = -4.10;
    constexpr double vtSweep = degToRad(34.0);
    const double vtSweepHalf = halfChordSweepFromQuarter(vtSweep, vtCRoot, vtCTip, std::abs(vtZTip - vtZRoot));
    constexpr double vtAR = 2.6; // Effective AR with fuselage reflection plane

    double vtDz = std::abs(vtZTip - vtZRoot) / kFinStrips;
    for (int i = 0; i < kFinStrips; ++i) {
        double fracMid = (i + 0.5) / kFinStrips;
        double zMid = vtZRoot + (vtZTip - vtZRoot) * fracMid;
        double hAboveRoot = std::abs(zMid - vtZRoot);
        double chord = vtCRoot + (vtCTip - vtCRoot) * fracMid;
        double xAc = vtXRoot - hAboveRoot * std::tan(vtSweep);

        AeroStrip s;
        s.posACSubsonic = {xAc, 0.0, zMid};
        s.forwardDir = {1.0, 0.0, 0.0};
        s.upDir = {0.0, -1.0, 0.0}; // Positive "lift" = -Y (left) -> weathercock stable for +beta
        s.area = chord * vtDz;
        s.chord = chord;
        s.aspectRatio = vtAR;
        s.oswaldEff = 0.75;
        s.thicknessRatio = 0.045;
        s.sweepRad = vtSweep;
        s.sweepHalfChordRad = vtSweepHalf;
        s.sweepSign = 0.0; // Vertical fin: no left/right sideslip sweep-dihedral coupling
        s.cl0 = 0.0;
        s.cm0 = 0.0;
        s.cd0 = 0.008;
        s.alphaStallPos = degToRad(15.0);
        s.alphaStallNeg = degToRad(-15.0);
        s.stallBlendRate = 38.0;
        // Rudder (+TE left -> pushes tail +Y -> negative lift along upDir -> nose yaws left)
        if (i < 3) {
            s.rudderGain = -0.55;
        }
        p.strips.push_back(s);
    }

    p.buildStripCache();

    std::string validationError;
    if (!validateAircraftParams(p, &validationError)) {
        throw std::logic_error("Invalid supersonic trainer configuration: " + validationError);
    }

    return p;
}

void AircraftParams::buildStripCache() {
    stripCache.clear();
    stripCache.reserve(strips.size());
    for (const AeroStrip& s : strips) {
        stripCache.push_back(makeStripCacheEntry(s));
    }
}

bool validateAircraftParams(const AircraftParams& p, std::string* errorOut) {
    auto fail = [&](const std::string& msg) {
        if (errorOut != nullptr) *errorOut = msg;
        return false;
    };

    if (!std::isfinite(p.mass) || !std::isfinite(p.ixx) || !std::isfinite(p.iyy) ||
        !std::isfinite(p.izz) || !std::isfinite(p.ixz) ||
        !std::isfinite(p.maxThrustSL) || !std::isfinite(p.thrustOffsetZ) ||
        !std::isfinite(p.engineSpoolUpTau) || !std::isfinite(p.engineSpoolDownTau) ||
        !std::isfinite(p.actuatorTau) || !std::isfinite(p.maxActuatorRateRadPerSec) ||
        !std::isfinite(p.fuselageRefArea) || !std::isfinite(p.fuselageLength) ||
        !std::isfinite(p.fuselageCd0) || !std::isfinite(p.fuselageWaveCdPeak) ||
        !std::isfinite(p.fuselageCrossflowCd) || !std::isfinite(p.fuselageMomentArmX) ||
        !std::isfinite(p.tailMomentArmX) || !std::isfinite(p.mainWingAspectRatio)) {
        return fail("AircraftParams contains non-finite (NaN/Inf) value.");
    }

    if (p.mass <= 0.0 || p.ixx <= 0.0 || p.iyy <= 0.0 || p.izz <= 0.0) {
        return fail("Mass and principal moments of inertia must be strictly positive.");
    }
    if (p.ixx * p.izz - p.ixz * p.ixz <= 0.0) {
        return fail("Inertia tensor is not positive definite (Ixx*Izz - Ixz^2 <= 0).");
    }
    if (p.maxThrustSL < 0.0 || p.engineSpoolUpTau <= 0.0 || p.engineSpoolDownTau <= 0.0) {
        return fail("Propulsion maxThrustSL must be non-negative and spool time constants strictly positive.");
    }
    if (p.actuatorTau <= 0.0 || p.maxActuatorRateRadPerSec <= 0.0) {
        return fail("Actuator time constant and rate limit must be strictly positive.");
    }
    if (p.fuselageRefArea < 0.0 || p.fuselageLength < 0.0 || p.fuselageCd0 < 0.0 ||
        p.fuselageWaveCdPeak < 0.0 || p.fuselageCrossflowCd < 0.0) {
        return fail("Fuselage area, length, and drag coefficients must be non-negative.");
    }
    if (p.tailMomentArmX <= 0.0 || p.mainWingAspectRatio <= 0.0) {
        return fail("tailMomentArmX and mainWingAspectRatio must be strictly positive.");
    }
    if (p.strips.empty()) {
        return fail("Aircraft must define at least one aerodynamic strip.");
    }

    for (std::size_t idx = 0; idx < p.strips.size(); ++idx) {
        const AeroStrip& s = p.strips[idx];
        if (!isFiniteVec3(s.posACSubsonic) || !isFiniteVec3(s.forwardDir) || !isFiniteVec3(s.upDir) ||
            !std::isfinite(s.area) || !std::isfinite(s.chord) || !std::isfinite(s.aspectRatio) ||
            !std::isfinite(s.oswaldEff) || !std::isfinite(s.thicknessRatio) ||
            !std::isfinite(s.sweepRad) || !std::isfinite(s.sweepHalfChordRad) ||
            !std::isfinite(s.sweepSign) || !std::isfinite(s.cl0) || !std::isfinite(s.cm0) ||
            !std::isfinite(s.cd0) || !std::isfinite(s.cn90) || !std::isfinite(s.alphaStallPos) ||
            !std::isfinite(s.alphaStallNeg) || !std::isfinite(s.stallBlendRate) ||
            !std::isfinite(s.elevatorGain) || !std::isfinite(s.aileronGain) ||
            !std::isfinite(s.rudderGain) || !std::isfinite(s.downwashFactor)) {
            std::ostringstream oss;
            oss << "AeroStrip[" << idx << "] contains non-finite (NaN/Inf) value.";
            return fail(oss.str());
        }
        if (s.area <= 0.0 || s.chord <= 0.0 || s.aspectRatio <= 0.0 || s.oswaldEff <= 0.0) {
            std::ostringstream oss;
            oss << "AeroStrip[" << idx << "] has non-positive area, chord, aspectRatio, or oswaldEff.";
            return fail(oss.str());
        }
        if (s.thicknessRatio < 0.0 || s.cd0 < 0.0 || s.cn90 < 0.0 ||
            s.stallBlendRate <= 0.0 || s.downwashFactor < 0.0) {
            std::ostringstream oss;
            oss << "AeroStrip[" << idx << "] has invalid thickness/drag/stall/downwash parameter.";
            return fail(oss.str());
        }
        if (s.alphaStallPos <= s.alphaStallNeg) {
            std::ostringstream oss;
            oss << "AeroStrip[" << idx << "] must satisfy alphaStallPos > alphaStallNeg.";
            return fail(oss.str());
        }
        double orthoErr = std::abs(s.forwardDir.dot(s.upDir));
        double fwdLenErr = std::abs(s.forwardDir.length() - 1.0);
        double upLenErr = std::abs(s.upDir.length() - 1.0);
        if (orthoErr >= 1e-9 || fwdLenErr >= 1e-9 || upLenErr >= 1e-9) {
            std::ostringstream oss;
            oss << "AeroStrip[" << idx << "] frame is not orthonormal "
                << "(|fwd.up|=" << orthoErr
                << ", ||fwd||=" << s.forwardDir.length()
                << ", ||up||=" << s.upDir.length() << ")";
            return fail(oss.str());
        }
    }

    return true;
}

double computeSteadyDownwashRad(const Vec3& velAirBody,
                                const Atmosphere& atm,
                                const AircraftParams& p) {
    (void)p;
    double speed = velAirBody.length();
    if (speed < 0.01 || atm.speedOfSound <= 0.0) return 0.0;

    double alpha = std::atan2(velAirBody.z, velAirBody.x);
    double mach = speed / atm.speedOfSound;
    // Downwash weakens slightly in supersonic flow as the wing Mach cone narrows
    double machRelief = 1.0 - 0.35 * smoothstep(0.90, 1.30, mach);
    double stallFade = std::cos(std::clamp(alpha, -0.5 * kPi, 0.5 * kPi));
    return alpha * machRelief * stallFade;
}

// ============================================================================
// BET + Compressible Supersonic Aerodynamics Solver
// ============================================================================
Wrench computeFuselageWrenchBody(const Vec3& velAirBody,
                                 const Atmosphere& atm,
                                 const AircraftParams& p,
                                 double& outWaveDragForce) {
    double speed = velAirBody.length();
    if (speed < 0.01 || atm.speedOfSound <= 0.0 || atm.density < 0.0) {
        outWaveDragForce = 0.0;
        return {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
    }

    double mach = speed / atm.speedOfSound;
    double qBar = 0.5 * atm.density * speed * speed;

    // Transonic/supersonic fuselage Sears-Haack-style wave drag (C1-continuous across Mach 1.08)
    double cdWave = 0.0;
    constexpr double kMachStart = 0.80;
    constexpr double kMachPeak = 1.08;
    constexpr double kMachSup = 1.22;
    constexpr double kJoinSq = kMachPeak * kMachPeak - 0.84;
    const double kJoinSqrt = std::sqrt(kJoinSq);
    auto supDecay = [kJoinSqrt](double m) {
        return kJoinSqrt / std::sqrt(std::max(0.16, m * m - 0.84));
    };
    if (mach > kMachStart) {
        if (mach <= kMachPeak) {
            cdWave = p.fuselageWaveCdPeak * smoothstep(kMachStart, kMachPeak, mach);
        } else if (mach < kMachSup) {
            double dm = kMachSup - kMachPeak;
            double t = (mach - kMachPeak) / dm;
            double y1 = supDecay(kMachSup);
            double dy1 = -kMachSup * y1 / (kMachSup * kMachSup - 0.84);
            cdWave = p.fuselageWaveCdPeak * hermite(1.0, 0.0, y1, dy1 * dm, t);
        } else {
            cdWave = p.fuselageWaveCdPeak * std::min(1.0, supDecay(mach));
        }
    }

    Vec3 vHat = velAirBody / speed;
    double dragParasitic = qBar * p.fuselageRefArea * p.fuselageCd0;
    double dragWave = qBar * p.fuselageRefArea * cdWave;
    outWaveDragForce = dragWave;

    // Axial drag opposing total velocity
    Vec3 forceBody = -vHat * (dragParasitic + dragWave);

    // Crossflow drag normal to fuselage axis (Y and Z) for high-AoA/sideslip damping
    double vCross = std::hypot(velAirBody.y, velAirBody.z);
    if (vCross > 1e-4) {
        double sideArea = p.fuselageLength * std::sqrt(p.fuselageRefArea);
        double crossDrag = 0.5 * atm.density * sideArea * p.fuselageCrossflowCd * vCross;
        forceBody.y -= crossDrag * velAirBody.y;
        forceBody.z -= crossDrag * velAirBody.z;
    }

    // Munk slender-body destabilizing pitch/yaw couple (pure moment, zero net inviscid force)
    Vec3 vPerp{0.0, velAirBody.y, velAirBody.z};
    Vec3 fSlender = -vPerp * (atm.density * p.fuselageRefArea * velAirBody.x);
    Vec3 rCp{p.fuselageMomentArmX, 0.0, 0.0};
    Vec3 momentBody = rCp.cross(fSlender);

    return {forceBody, momentBody};
}

AeroDiagnostics computeAeroBET(const Vec3& velAirBody,
                               const Vec3& omegaBody,
                               const Atmosphere& atm,
                               const ControlInputs& ctrl,
                               const AircraftParams& p,
                               double tailDownwashRad) {
    AeroDiagnostics diag;
    double cgSpeed = velAirBody.length();
    if (cgSpeed < 0.01 || atm.speedOfSound <= 0.0 || atm.density < 0.0) return diag;
    diag.mach = cgSpeed / atm.speedOfSound;
    diag.dynamicPressure = 0.5 * atm.density * cgSpeed * cgSpeed;

    double de = std::clamp(ctrl.elevator, degToRad(-25.0), degToRad(25.0));
    double da = std::clamp(ctrl.aileron,  degToRad(-25.0), degToRad(25.0));
    double dr = std::clamp(ctrl.rudder,   degToRad(-25.0), degToRad(25.0));

    // 1. Fuselage parasitic, wave, crossflow drag, and Munk destabilizing moment
    double bodyWaveDrag = 0.0;
    Wrench bodyWrench = computeFuselageWrenchBody(velAirBody, atm, p, bodyWaveDrag);
    diag.wrench.force += bodyWrench.force;
    diag.wrench.moment += bodyWrench.moment;
    diag.totalWaveDrag += bodyWaveDrag;

    // 2. Blade Element Integration over every discrete lifting-surface strip
    double totalStripArea = 0.0;
    double weightedStall = 0.0;
    const bool useCache = (p.stripCache.size() == p.strips.size());

    for (std::size_t idx = 0; idx < p.strips.size(); ++idx) {
        const AeroStrip& s = p.strips[idx];
        const AeroStripCache cache = useCache ? p.stripCache[idx] : makeStripCacheEntry(s);

        // Estimate local Mach at subsonic AC first to evaluate AC Mach-tuck shift
        Vec3 vLocalInit = velAirBody + omegaBody.cross(s.posACSubsonic);
        double localSpeedInit = vLocalInit.length();
        if (localSpeedInit < 0.01) continue;

        double localMach = localSpeedInit / atm.speedOfSound;

        // Supersonic Aerodynamic Center aft shift (25% chord subsonic -> 50% chord supersonic)
        double acShiftFrac = 0.25 * smoothstep(0.85, 1.20, localMach);
        Vec3 rStrip = s.posACSubsonic - s.forwardDir * (acShiftFrac * s.chord);

        // Local air velocity including rotational contribution (omega x r)
        Vec3 vLocal = velAirBody + omegaBody.cross(rStrip);
        double localSpeed = vLocal.length();
        if (localSpeed < 0.01) continue;
        localMach = localSpeed / atm.speedOfSound;

        // Decompose local velocity into strip chord/normal plane and spanwise component
        double vf = vLocal.dot(s.forwardDir);   // Along chord toward LE
        double vd = -vLocal.dot(s.upDir);       // Normal into lower surface (+alpha)
        double vPlaneSq = vf * vf + vd * vd;
        double vPlane = std::sqrt(vPlaneSq);
        if (vPlane < 0.01) continue;

        double alphaGeom = std::atan2(vd, vf);
        double cosA = vf / vPlane;
        double sinA = vd / vPlane;

        // Control surface effective AoA shift (reduced slightly in supersonic flow)
        double ctrlMachScale = 1.0 - 0.25 * smoothstep(0.95, 1.40, localMach);
        double deltaAlphaCtrl = (s.elevatorGain * de + s.aileronGain * da + s.rudderGain * dr)
                              * ctrlMachScale;
        double alphaEff = alphaGeom - s.downwashFactor * tailDownwashRad + deltaAlphaCtrl;

        // Compressible lift-curve slope across Subsonic (DATCOM half-chord sweep) / Transonic / Supersonic
        double clAlphaComp = compressibleLiftSlope(localMach, s.aspectRatio, s.sweepHalfChordRad);

        // Smooth C1-continuous Mach-dependent sigmoid stall blend weight
        double stallScale = computeStallMachScale(localMach);
        double alphaStallPosEff = s.alphaStallPos * stallScale;
        double alphaStallNegEff = s.alphaStallNeg * stallScale;
        double wPos = sigmoid(s.stallBlendRate * (alphaEff - alphaStallPosEff));
        double wNeg = sigmoid(-s.stallBlendRate * (alphaEff - alphaStallNegEff));
        double wStall = 1.0 - (1.0 - wPos) * (1.0 - wNeg);

        // Attached-flow lift & drag (subsonic induced drag transitions to supersonic vortex/wave lift drag)
        double clAttached = s.cl0 + clAlphaComp * alphaEff;
        double supBlend = smoothstep(0.95, 1.20, localMach);

        double kInducedSup = 1.0 / std::max(0.5, clAlphaComp); // Loss of LE suction in supersonic flow
        double kInduced = (1.0 - supBlend) * cache.kInducedSub + supBlend * kInducedSup;
        double cdAttached = s.cd0 + (clAttached * clAttached) * kInduced;

        // Post-stall separated flat-plate lift & drag
        double sinEff = std::sin(alphaEff);
        double cosEff = std::cos(alphaEff);
        double clSeparated = 0.5 * s.cn90 * (2.0 * sinEff * cosEff);
        double cdSeparated = s.cd0 + s.cn90 * (sinEff * sinEff);

        // Blended lift & base drag
        double cl = (1.0 - wStall) * clAttached + wStall * clSeparated;
        double cdBase = (1.0 - wStall) * cdAttached + wStall * cdSeparated;

        // Compressible transonic/supersonic thickness wave drag
        double cdWave = computeStripWaveDrag(localMach, s.sweepRad, s.thicknessRatio, std::abs(cl));
        double cd = cdBase + cdWave;

        // Effective dynamic pressure with simple-sweep sideslip coupling (Cl_beta):
        // Flow normal to the swept quarter-chord line is v_n = vf*cos(L) + sweepSign*vs*sin(L).
        // Under Jones simple sweep theory, lift scales as cos(L - sweepSign*beta)/cos(L) =
        // |v_n| / (v_plan * cos(L)), giving q_eff = 0.5*rho*(v_plan*|v_n|/cos(L) + vd^2).
        // At beta = 0 (vs = 0), this reduces identically to q_plane = 0.5*rho*(vf^2 + vd^2).
        double vEffSq = vPlaneSq;
        if (s.sweepSign != 0.0 && s.sweepRad != 0.0) {
            double vSpanSigned = vLocal.dot(cache.spanAxis);
            double vPlan = std::hypot(vf, vSpanSigned);
            double vNormalLE = vf * cache.cosSweep + s.sweepSign * vSpanSigned * cache.sinSweep;
            vEffSq = (vPlan * std::abs(vNormalLE) / cache.cosSweep) + vd * vd;
        }
        double qPlane = 0.5 * atm.density * vEffSq;
        double qS = qPlane * s.area;
        double lift = qS * cl;
        double drag = qS * cd;
        diag.totalWaveDrag += qS * cdWave;

        // Lift & Drag unit directions in FRD body frame
        Vec3 dirDrag = -s.forwardDir * cosA + s.upDir * sinA;
        Vec3 dirLift =  s.forwardDir * sinA + s.upDir * cosA;
        Vec3 forceStrip = dirLift * lift + dirDrag * drag;

        // Small spanwise skin-friction drag for pure sideslip/spanwise flow completeness
        Vec3 vPlaneVec = s.forwardDir * vf - s.upDir * vd;
        Vec3 vSpan = vLocal - vPlaneVec;
        double vSpanSpeed = vSpan.length();
        if (vSpanSpeed > 1e-4) {
            forceStrip += -vSpan * (0.5 * atm.density * s.area * s.cd0 * vSpanSpeed);
        }

        // Local camber pitching moment about strip AC (axis = forwardDir x upDir -> +Y for horizontal wing)
        Vec3 momentAC = cache.spanAxis * (qS * s.chord * s.cm0 * (1.0 - wStall));

        // Accumulate total wrench about CG: M += r x F + M_ac
        diag.wrench.force += forceStrip;
        diag.wrench.moment += rStrip.cross(forceStrip) + momentAC;

        totalStripArea += s.area;
        weightedStall += wStall * s.area;
    }

    if (totalStripArea > 0.0) {
        diag.avgStallWeight = weightedStall / totalStripArea;
    }

    // Resolve total aerodynamic force into signed orthogonal wind-axis Drag, Lift, and Side Force
    Vec3 vHat = velAirBody / cgSpeed;
    double vXZ = std::hypot(velAirBody.x, velAirBody.z);
    Vec3 liftDir = (vXZ > 1e-9)
        ? Vec3{velAirBody.z / vXZ, 0.0, -velAirBody.x / vXZ}
        : Vec3{0.0, 0.0, -1.0};
    Vec3 sideDir = vHat.cross(liftDir);

    diag.totalDrag = -diag.wrench.force.dot(vHat);
    diag.totalLift = diag.wrench.force.dot(liftDir);
    diag.totalSideForce = diag.wrench.force.dot(sideDir);

    return diag;
}

} // namespace aero
