#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "aero.hpp"
#include "atmosphere.hpp"
#include "constants.hpp"
#include "dynamics.hpp"
#include "linearize.hpp"
#include "quaternion.hpp"
#include "trim.hpp"
#include "vec3.hpp"

namespace {

int gTestsRun = 0;
int gTestsFailed = 0;

void expectTrue(bool cond, const std::string& msg, const char* file, int line) {
    if (!cond) {
        std::ostringstream oss;
        oss << file << ":" << line << ": assertion failed: " << msg;
        throw std::runtime_error(oss.str());
    }
}

void expectNear(double actual, double expected, double tol, const std::string& label,
                const char* file, int line) {
    if (!std::isfinite(actual) || std::abs(actual - expected) > tol) {
        std::ostringstream oss;
        oss << file << ":" << line << ": " << label
            << " expected " << expected << " (+/- " << tol << "), got " << actual;
        throw std::runtime_error(oss.str());
    }
}

#define EXPECT_TRUE(cond) expectTrue((cond), #cond, __FILE__, __LINE__)
#define EXPECT_NEAR(actual, expected, tol) expectNear((actual), (expected), (tol), #actual, __FILE__, __LINE__)

void runTest(const char* name, void (*fn)()) {
    ++gTestsRun;
    try {
        fn();
        std::cout << "[PASS] " << name << "\n";
    } catch (const std::exception& ex) {
        ++gTestsFailed;
        std::cerr << "[FAIL] " << name << " -> " << ex.what() << "\n";
    }
}

void testVec3AndQuaternion() {
    using namespace aero;

    Vec3 a{1.0, 2.0, 3.0};
    Vec3 b{-4.0, 5.0, -6.0};
    EXPECT_NEAR(a.dot(b), -12.0, 1e-12);
    Vec3 c = a.cross(b);
    EXPECT_NEAR(c.dot(a), 0.0, 1e-12);
    EXPECT_NEAR(c.dot(b), 0.0, 1e-12);
    Vec3 zero{};
    EXPECT_NEAR(zero.normalized().length(), 0.0, 1e-12);

    // Euler <-> Quaternion round-trip & vector rotation round-trip
    const double roll = degToRad(27.5);
    const double pitch = degToRad(-14.2);
    const double yaw = degToRad(118.0);
    Quaternion q = Quaternion::fromEuler(roll, pitch, yaw);
    EXPECT_NEAR(q.norm(), 1.0, 1e-12);

    EulerAngles e = q.toEuler();
    EXPECT_NEAR(e.roll, roll, 1e-11);
    EXPECT_NEAR(e.pitch, pitch, 1e-11);
    EXPECT_NEAR(e.yaw, yaw, 1e-11);

    Vec3 v{12.3, -4.5, 6.7};
    Vec3 vInertial = q.rotateToInertial(v);
    EXPECT_NEAR(vInertial.length(), v.length(), 1e-11);
    Vec3 vBack = q.rotateToBody(vInertial);
    EXPECT_NEAR(vBack.x, v.x, 1e-11);
    EXPECT_NEAR(vBack.y, v.y, 1e-11);
    EXPECT_NEAR(vBack.z, v.z, 1e-11);

    // Check FRD -> NED axis conventions
    Quaternion qYawEast = Quaternion::fromEuler(0.0, 0.0, degToRad(90.0));
    Vec3 noseEast = qYawEast.rotateToInertial({1.0, 0.0, 0.0});
    EXPECT_NEAR(noseEast.x, 0.0, 1e-12);
    EXPECT_NEAR(noseEast.y, 1.0, 1e-12);
    EXPECT_NEAR(noseEast.z, 0.0, 1e-12);

    Quaternion qPitchUp = Quaternion::fromEuler(0.0, degToRad(90.0), 0.0);
    Vec3 noseUp = qPitchUp.rotateToInertial({1.0, 0.0, 0.0});
    EXPECT_NEAR(noseUp.x, 0.0, 1e-12);
    EXPECT_NEAR(noseUp.y, 0.0, 1e-12);
    EXPECT_NEAR(noseUp.z, -1.0, 1e-12);

    Quaternion qRollRight = Quaternion::fromEuler(degToRad(90.0), 0.0, 0.0);
    Vec3 rightWingDown = qRollRight.rotateToInertial({0.0, 1.0, 0.0});
    EXPECT_NEAR(rightWingDown.x, 0.0, 1e-12);
    EXPECT_NEAR(rightWingDown.y, 0.0, 1e-12);
    EXPECT_NEAR(rightWingDown.z, 1.0, 1e-12);
}

void testQuaternionGimbalLockFreedom() {
    using namespace aero;

    // Integrate pure pitch rate q = 1.0 rad/s straight through +90 deg and +180 deg
    Quaternion q = Quaternion::fromEuler(0.0, 0.0, 0.0);
    const Vec3 omega{0.0, 1.0, 0.0};
    const double dt = 0.002;
    const int steps = static_cast<int>(std::lround(kPi / dt));
    const double actualTime = steps * dt;

    auto qDot = [&](const Quaternion& cur) {
        Quaternion omegaQ{0.0, omega.x, omega.y, omega.z};
        return (cur * omegaQ) * 0.5;
    };

    for (int i = 0; i < steps; ++i) {
        Quaternion k1 = qDot(q);
        Quaternion k2 = qDot((q + k1 * (0.5 * dt)).normalized());
        Quaternion k3 = qDot((q + k2 * (0.5 * dt)).normalized());
        Quaternion k4 = qDot((q + k3 * dt).normalized());
        q = (q + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (dt / 6.0)).normalized();
        EXPECT_NEAR(q.norm(), 1.0, 1e-12);
        EXPECT_TRUE(std::isfinite(q.w) && std::isfinite(q.x) &&
                    std::isfinite(q.y) && std::isfinite(q.z));
    }

    // After pitching ~180 deg up, nose (+X body) points along -X inertial
    Vec3 nose = q.rotateToInertial({1.0, 0.0, 0.0});
    EXPECT_NEAR(nose.x, std::cos(actualTime), 1e-4);
    EXPECT_NEAR(nose.y, 0.0, 1e-12);
    EXPECT_NEAR(nose.z, -std::sin(actualTime), 1e-4);
}

void testAtmosphereISA() {
    using namespace aero;

    Atmosphere sl = sampleAtmosphere(0.0);
    EXPECT_NEAR(sl.density, kSeaLevelRho, 1e-9);
    EXPECT_NEAR(sl.temperature, 288.15, 1e-9);
    EXPECT_NEAR(sl.speedOfSound, 340.294, 1e-3);

    Atmosphere trop = sampleAtmosphere(11000.0);
    EXPECT_NEAR(trop.temperature, 216.65, 1e-6);
    EXPECT_NEAR(trop.density, 0.363918, 1e-3);

    // Continuity across all internal US Standard Atmosphere 1976 layer boundaries
    const double boundaries[] = {11000.0, 20000.0, 32000.0, 47000.0, 51000.0, 71000.0};
    for (double h : boundaries) {
        Atmosphere below = sampleAtmosphere(h - 1e-3);
        Atmosphere above = sampleAtmosphere(h + 1e-3);
        EXPECT_NEAR(below.temperature, above.temperature, 1e-4);
        EXPECT_NEAR(below.speedOfSound, above.speedOfSound, 1e-4);
        double relRhoDiff = std::abs(below.density - above.density) / std::max(1e-12, below.density);
        EXPECT_TRUE(relRhoDiff < 1e-5);
    }

    // Density strictly decreases with altitude across valid range
    double prevRho = sampleAtmosphere(-5000.0).density;
    for (double h = -4000.0; h <= 86000.0; h += 1000.0) {
        Atmosphere atm = sampleAtmosphere(h);
        EXPECT_TRUE(atm.density > 0.0 && atm.density < prevRho);
        EXPECT_TRUE(atm.temperature > 0.0 && atm.speedOfSound > 0.0);
        prevRho = atm.density;
    }

    // Clamping outside [-5 km, 86 km]
    Atmosphere lowClamp = sampleAtmosphere(-20000.0);
    Atmosphere lowEdge = sampleAtmosphere(-5000.0);
    EXPECT_NEAR(lowClamp.density, lowEdge.density, 1e-12);

    Atmosphere highClamp = sampleAtmosphere(150000.0);
    Atmosphere highEdge = sampleAtmosphere(86000.0);
    EXPECT_NEAR(highClamp.density, highEdge.density, 1e-12);
}

void testCompressibleAeroHelpers() {
    using namespace aero;

    const double ar = 3.8;
    const double sweepHalf = degToRad(18.0);

    // Continuity across transonic Hermite splice boundaries M = 0.85 and M = 1.20
    constexpr double dm = 1e-5;
    EXPECT_NEAR(compressibleLiftSlope(0.85 - dm, ar, sweepHalf),
                compressibleLiftSlope(0.85 + dm, ar, sweepHalf), 1e-3);
    EXPECT_NEAR(compressibleLiftSlope(1.20 - dm, ar, sweepHalf),
                compressibleLiftSlope(1.20 + dm, ar, sweepHalf), 1e-3);

    // Stall Mach scaling profile
    EXPECT_NEAR(computeStallMachScale(0.50), 1.00, 1e-12);
    EXPECT_NEAR(computeStallMachScale(0.92), 0.72, 1e-12);
    EXPECT_NEAR(computeStallMachScale(1.35), 1.10, 1e-12);

    // Wave drag behavior: zero well below M_crit, peaks in transonic, decays at higher supersonic Mach
    const double sweep = degToRad(24.0);
    const double tc = 0.048;
    EXPECT_NEAR(computeStripWaveDrag(0.50, sweep, tc, 0.2), 0.0, 1e-12);
    double cdPeak = computeStripWaveDrag(1.06, sweep, tc, 0.1);
    double cdSup = computeStripWaveDrag(1.80, sweep, tc, 0.1);
    EXPECT_TRUE(cdPeak > 0.005);
    EXPECT_TRUE(cdSup > 0.0 && cdSup < cdPeak);
}

void testAircraftParamsValidation() {
    using namespace aero;

    AircraftParams jet = AircraftParams::makeSupersonicTrainer();
    std::string err;
    EXPECT_TRUE(validateAircraftParams(jet, &err));
    EXPECT_TRUE(jet.strips.size() == 20);
    EXPECT_TRUE(jet.stripCache.size() == 20);

    // Verify geometric left/right symmetry across all strips
    double signedAreaMomentY = 0.0;
    for (const AeroStrip& s : jet.strips) {
        signedAreaMomentY += s.posACSubsonic.y * s.area;
    }
    EXPECT_NEAR(signedAreaMomentY, 0.0, 1e-12);

    const double qnan = std::numeric_limits<double>::quiet_NaN();

    // Reject invalid & NaN configurations
    AircraftParams badMass = jet;
    badMass.mass = 0.0;
    EXPECT_TRUE(!validateAircraftParams(badMass, &err));

    AircraftParams nanMass = jet;
    nanMass.mass = qnan;
    EXPECT_TRUE(!validateAircraftParams(nanMass, &err));

    AircraftParams badInertia = jet;
    badInertia.ixz = 1e6;
    EXPECT_TRUE(!validateAircraftParams(badInertia, &err));

    AircraftParams badSpool = jet;
    badSpool.engineSpoolUpTau = 0.0;
    EXPECT_TRUE(!validateAircraftParams(badSpool, &err));

    AircraftParams badActuator = jet;
    badActuator.actuatorTau = -0.01;
    EXPECT_TRUE(!validateAircraftParams(badActuator, &err));

    AircraftParams badOswald = jet;
    badOswald.strips[0].oswaldEff = 0.0;
    EXPECT_TRUE(!validateAircraftParams(badOswald, &err));

    AircraftParams badStall = jet;
    badStall.strips[0].alphaStallPos = -0.2;
    badStall.strips[0].alphaStallNeg = 0.2;
    EXPECT_TRUE(!validateAircraftParams(badStall, &err));

    AircraftParams nanStrip = jet;
    nanStrip.strips[0].cd0 = qnan;
    EXPECT_TRUE(!validateAircraftParams(nanStrip, &err));

    AircraftParams badFrame = jet;
    badFrame.strips[0].upDir = badFrame.strips[0].forwardDir;
    EXPECT_TRUE(!validateAircraftParams(badFrame, &err));

    AircraftParams noStrips = jet;
    noStrips.strips.clear();
    EXPECT_TRUE(!validateAircraftParams(noStrips, &err));
}

void testBETAerodynamicsPhysics() {
    using namespace aero;

    AircraftParams jet = AircraftParams::makeSupersonicTrainer();
    Atmosphere atm = sampleAtmosphere(9000.0);
    const double speed = 0.75 * atm.speedOfSound;
    ControlInputs neutral{};

    // 1. Lateral symmetry at zero sideslip, rates, and lateral controls
    double alpha = degToRad(2.5);
    Vec3 velSym{speed * std::cos(alpha), 0.0, speed * std::sin(alpha)};
    AeroDiagnostics sym = computeAeroBET(velSym, {0.0, 0.0, 0.0}, atm, neutral, jet);
    EXPECT_NEAR(sym.wrench.force.y, 0.0, 1e-8);
    EXPECT_NEAR(sym.wrench.moment.x, 0.0, 1e-8);
    EXPECT_NEAR(sym.wrench.moment.z, 0.0, 1e-8);
    EXPECT_TRUE(sym.wrench.force.z < 0.0); // Upward lift in FRD (-Z)
    EXPECT_TRUE(sym.totalLift > 0.0);
    EXPECT_TRUE(sym.totalDrag > 0.0);
    EXPECT_NEAR(sym.totalSideForce, 0.0, 1e-8);

    // 2. Signed wind-axis lift at negative AoA
    double alphaNeg = degToRad(-6.0);
    Vec3 velNeg{speed * std::cos(alphaNeg), 0.0, speed * std::sin(alphaNeg)};
    AeroDiagnostics neg = computeAeroBET(velNeg, {0.0, 0.0, 0.0}, atm, neutral, jet);
    EXPECT_TRUE(neg.totalLift < 0.0);

    // 3. Lift increases with AoA and static pitch stability (dMy/dAlpha < 0)
    double alphaHigh = degToRad(6.0);
    Vec3 velHighAoA{speed * std::cos(alphaHigh), 0.0, speed * std::sin(alphaHigh)};
    AeroDiagnostics highAoA = computeAeroBET(velHighAoA, {0.0, 0.0, 0.0}, atm, neutral, jet);
    EXPECT_TRUE(highAoA.totalLift > sym.totalLift);
    EXPECT_TRUE(highAoA.wrench.moment.y < sym.wrench.moment.y);

    // 4. Weathercock directional stability (+beta -> restoring +Mz) & wind-axis Pythagoras invariant
    double beta = degToRad(5.0);
    Vec3 velSideslip{speed * std::cos(alpha) * std::cos(beta),
                     speed * std::sin(beta),
                     speed * std::sin(alpha) * std::cos(beta)};
    AeroDiagnostics ss = computeAeroBET(velSideslip, {0.0, 0.0, 0.0}, atm, neutral, jet);
    EXPECT_TRUE(ss.wrench.moment.z > 0.0);
    double windNormSq = ss.totalDrag * ss.totalDrag +
                        ss.totalLift * ss.totalLift +
                        ss.totalSideForce * ss.totalSideForce;
    EXPECT_NEAR(std::sqrt(windNormSq), ss.wrench.force.length(), 1e-8);

    // 5. Cached vs uncached strip evaluation must be bit-exact
    AircraftParams uncached = jet;
    uncached.stripCache.clear();
    AeroDiagnostics ssUncached = computeAeroBET(velSideslip, {0.1, -0.2, 0.15}, atm, neutral, uncached);
    AeroDiagnostics ssCached = computeAeroBET(velSideslip, {0.1, -0.2, 0.15}, atm, neutral, jet);
    EXPECT_NEAR(ssCached.wrench.force.x, ssUncached.wrench.force.x, 1e-12);
    EXPECT_NEAR(ssCached.wrench.force.y, ssUncached.wrench.force.y, 1e-12);
    EXPECT_NEAR(ssCached.wrench.force.z, ssUncached.wrench.force.z, 1e-12);
    EXPECT_NEAR(ssCached.wrench.moment.x, ssUncached.wrench.moment.x, 1e-12);
    EXPECT_NEAR(ssCached.wrench.moment.y, ssUncached.wrench.moment.y, 1e-12);
    EXPECT_NEAR(ssCached.wrench.moment.z, ssUncached.wrench.moment.z, 1e-12);

    // 6. Rotational rate damping in roll, pitch, and yaw
    AeroDiagnostics rollRate = computeAeroBET(velSym, {0.5, 0.0, 0.0}, atm, neutral, jet);
    AeroDiagnostics pitchRate = computeAeroBET(velSym, {0.0, 0.5, 0.0}, atm, neutral, jet);
    AeroDiagnostics yawRate = computeAeroBET(velSym, {0.0, 0.0, 0.5}, atm, neutral, jet);
    EXPECT_TRUE(rollRate.wrench.moment.x < 0.0);
    EXPECT_TRUE(pitchRate.wrench.moment.y < sym.wrench.moment.y);
    EXPECT_TRUE(yawRate.wrench.moment.z < 0.0);

    // 7. Control surface polarity
    ControlInputs elevDown = neutral;
    elevDown.elevator = degToRad(5.0);
    AeroDiagnostics dElev = computeAeroBET(velSym, {0.0, 0.0, 0.0}, atm, elevDown, jet);
    EXPECT_TRUE(dElev.wrench.moment.y < sym.wrench.moment.y); // +TE down -> nose down (-My)

    ControlInputs ailRight = neutral;
    ailRight.aileron = degToRad(5.0);
    AeroDiagnostics dAil = computeAeroBET(velSym, {0.0, 0.0, 0.0}, atm, ailRight, jet);
    EXPECT_TRUE(dAil.wrench.moment.x > 0.0); // +aileron -> right roll (+Mx)

    ControlInputs rudLeft = neutral;
    rudLeft.rudder = degToRad(5.0);
    AeroDiagnostics dRud = computeAeroBET(velSym, {0.0, 0.0, 0.0}, atm, rudLeft, jet);
    EXPECT_TRUE(dRud.wrench.moment.z < 0.0); // +TE left -> nose left (-Mz)
}

void testWindInvariance() {
    using namespace aero;

    AircraftParams jet = AircraftParams::makeSupersonicTrainer();
    const double alt = 9000.0;
    const double mach = 0.75;
    TrimResult trim = solveLongitudinalTrim(alt, mach, jet);
    EXPECT_TRUE(trim.converged);

    RigidBodyState still = makeTrimmedState(alt, mach, trim, jet);
    ControlInputs ctrl{trim.throttle, trim.elevator, 0.0, 0.0};
    StateDeriv dStill = computeDerivatives(still, ctrl, jet, {0.0, 0.0, 0.0});

    // Shift ground velocity by constant windNED; aerodynamic & rotational derivatives are invariant
    Vec3 windNED{12.0, -18.0, 4.0};
    RigidBodyState windy = still;
    windy.velBody = still.velBody + still.orientation.rotateToBody(windNED);
    StateDeriv dWindy = computeDerivatives(windy, ctrl, jet, windNED);

    EXPECT_NEAR(dWindy.dVelBody.x, dStill.dVelBody.x, 1e-10);
    EXPECT_NEAR(dWindy.dVelBody.y, dStill.dVelBody.y, 1e-10);
    EXPECT_NEAR(dWindy.dVelBody.z, dStill.dVelBody.z, 1e-10);
    EXPECT_NEAR(dWindy.dOmegaBody.x, dStill.dOmegaBody.x, 1e-10);
    EXPECT_NEAR(dWindy.dOmegaBody.y, dStill.dOmegaBody.y, 1e-10);
    EXPECT_NEAR(dWindy.dOmegaBody.z, dStill.dOmegaBody.z, 1e-10);
    EXPECT_NEAR(dWindy.dPosNED.x - dStill.dPosNED.x, windNED.x, 1e-10);
    EXPECT_NEAR(dWindy.dPosNED.y - dStill.dPosNED.y, windNED.y, 1e-10);
    EXPECT_NEAR(dWindy.dPosNED.z - dStill.dPosNED.z, windNED.z, 1e-10);
}

void testMachTuckAndPostStall() {
    using namespace aero;

    AircraftParams jet = AircraftParams::makeSupersonicTrainer();
    Atmosphere atmSub = sampleAtmosphere(9000.0);
    const double speedSub = 0.70 * atmSub.speedOfSound;
    const double qTarget = 0.5 * atmSub.density * speedSub * speedSub;

    // Match dynamic pressure qBar at supersonic Mach 1.35 by adjusting density
    Atmosphere atmSup = atmSub;
    const double speedSup = 1.35 * atmSup.speedOfSound;
    atmSup.density = 2.0 * qTarget / (speedSup * speedSup);

    const double alpha = degToRad(3.0);
    Vec3 velSub{speedSub * std::cos(alpha), 0.0, speedSub * std::sin(alpha)};
    Vec3 velSup{speedSup * std::cos(alpha), 0.0, speedSup * std::sin(alpha)};
    ControlInputs neutral{};

    AeroDiagnostics sub = computeAeroBET(velSub, {0.0, 0.0, 0.0}, atmSub, neutral, jet);
    AeroDiagnostics sup = computeAeroBET(velSup, {0.0, 0.0, 0.0}, atmSup, neutral, jet);
    // Aft AC shift (25% -> 50% chord) creates a nose-down Mach-tuck moment
    EXPECT_TRUE(sup.wrench.moment.y < sub.wrench.moment.y);

    // Post-stall flat-plate blend at 45 deg and 90 deg AoA
    const double a45 = degToRad(45.0);
    const double a90 = degToRad(90.0);
    Vec3 vel45{speedSub * std::cos(a45), 0.0, speedSub * std::sin(a45)};
    Vec3 vel90{speedSub * std::cos(a90), 0.0, speedSub * std::sin(a90)};
    AeroDiagnostics stall45 = computeAeroBET(vel45, {0.0, 0.0, 0.0}, atmSub, neutral, jet);
    AeroDiagnostics stall90 = computeAeroBET(vel90, {0.0, 0.0, 0.0}, atmSub, neutral, jet);
    EXPECT_TRUE(stall45.avgStallWeight > 0.70);
    EXPECT_TRUE(stall90.avgStallWeight > 0.70);
    EXPECT_TRUE(stall90.totalDrag > stall45.totalDrag);
    EXPECT_TRUE(std::abs(stall90.totalLift) < 0.25 * stall45.totalLift);
}

void testActuatorLagAndDownwash() {
    using namespace aero;

    AircraftParams jet = AircraftParams::makeSupersonicTrainer();
    const double alt = 9000.0;
    const double mach = 0.75;
    TrimResult trim = solveLongitudinalTrim(alt, mach, jet);
    EXPECT_TRUE(trim.converged);

    // Step command of -20 deg elevator tests rate-limit slew clamping
    RigidBodyState s = makeTrimmedState(alt, mach, trim, jet);
    ControlInputs stepCmd{trim.throttle, degToRad(-20.0), 0.0, 0.0};
    StateDeriv d = computeDerivatives(s, stepCmd, jet);
    EXPECT_NEAR(std::abs(d.dElevatorPos), jet.maxActuatorRateRadPerSec, 1e-12);

    // Verify tail downwash lowers tail lift at positive AoA (producing pitch-up delta My > 0)
    Atmosphere atm = sampleAtmosphere(alt);
    double speed = mach * atm.speedOfSound;
    double alpha = degToRad(4.0);
    Vec3 vel{speed * std::cos(alpha), 0.0, speed * std::sin(alpha)};
    ControlInputs neutral{};
    double eps = computeSteadyDownwashRad(vel, atm, jet);
    EXPECT_TRUE(eps > 0.0);
    AeroDiagnostics noWash = computeAeroBET(vel, {0.0, 0.0, 0.0}, atm, neutral, jet, 0.0);
    AeroDiagnostics withWash = computeAeroBET(vel, {0.0, 0.0, 0.0}, atm, neutral, jet, eps);
    EXPECT_TRUE(withWash.wrench.moment.y > noWash.wrench.moment.y);
}

void testTrimDampedAndClimb() {
    using namespace aero;

    AircraftParams jet = AircraftParams::makeSupersonicTrainer();
    struct FlightPoint {
        double alt;
        double mach;
        double gammaDeg;
    };
    const FlightPoint points[] = {
        { 1000.0, 0.45,  0.0 },
        { 9000.0, 0.75,  0.0 },
        { 9000.0, 0.98,  0.0 },
        {11000.0, 1.35,  0.0 },
        { 6000.0, 0.70,  5.0 },
        { 6000.0, 0.70, -5.0 }
    };

    for (const auto& pt : points) {
        TrimResult trim = solveLongitudinalTrim(pt.alt, pt.mach, jet, degToRad(pt.gammaDeg));
        EXPECT_TRUE(trim.converged);
        EXPECT_TRUE(trim.maxResidual < 1e-10);
        EXPECT_TRUE(trim.throttle > 0.0 && trim.throttle <= 1.0);
        EXPECT_TRUE(trim.alpha > degToRad(-5.0) && trim.alpha < degToRad(12.0));
        EXPECT_NEAR(trim.pitch, trim.alpha + degToRad(pt.gammaDeg), 1e-12);
    }

    // Low-altitude Mach 2.0 point exceeds available thrust and reports diagnostic status
    TrimResult impossible = solveLongitudinalTrim(2000.0, 2.00, jet);
    EXPECT_TRUE(!impossible.converged);
    EXPECT_TRUE(impossible.status.find("thrust saturated") != std::string::npos);
}

void testRK4TrimHoldSpoolAndConvergence() {
    using namespace aero;

    AircraftParams jet = AircraftParams::makeSupersonicTrainer();
    const double alt = 9000.0;
    const double mach = 0.75;
    TrimResult trim = solveLongitudinalTrim(alt, mach, jet);
    EXPECT_TRUE(trim.converged);

    RigidBodyState s = makeTrimmedState(alt, mach, trim, jet);
    ControlInputs ctrl{trim.throttle, trim.elevator, 0.0, 0.0};
    const double dt = 0.005;
    for (int i = 0; i < 1000; ++i) { // 5.0 seconds
        s = stepRK4(s, ctrl, jet, dt);
    }

    EXPECT_NEAR(-s.posNED.z, alt, 0.1);
    EXPECT_NEAR(s.velBody.length() / sampleAtmosphere(-s.posNED.z).speedOfSound, mach, 1e-3);
    EulerAngles e = s.orientation.toEuler();
    EXPECT_NEAR(e.roll, 0.0, 1e-6);
    EXPECT_NEAR(e.yaw, 0.0, 1e-6);
    EXPECT_NEAR(s.orientation.norm(), 1.0, 1e-12);

    // Engine spool-up lag test: step command from 0.2 -> 1.0 for 1 time constant (tau = 2.0 s)
    RigidBodyState spoolState = s;
    spoolState.engineThrottle = 0.2;
    ControlInputs fullPower = ctrl;
    fullPower.throttle = 1.0;
    const int spoolSteps = static_cast<int>(std::lround(jet.engineSpoolUpTau / dt));
    for (int i = 0; i < spoolSteps; ++i) {
        spoolState = stepRK4(spoolState, fullPower, jet, dt);
    }
    double expectedThrottle = 1.0 - (1.0 - 0.2) * std::exp(-1.0);
    EXPECT_NEAR(spoolState.engineThrottle, expectedThrottle, 1e-3);

    // RK4 4th-order convergence rate test on a perturbed trajectory
    auto integrate = [&](double stepDt) {
        RigidBodyState x = makeTrimmedState(alt, mach, trim, jet);
        ControlInputs c{trim.throttle, trim.elevator - degToRad(3.0), degToRad(1.5), 0.0};
        const int n = static_cast<int>(std::lround(0.4 / stepDt));
        for (int i = 0; i < n; ++i) x = stepRK4(x, c, jet, stepDt);
        return x;
    };
    RigidBodyState ref = integrate(0.0025);
    RigidBodyState coarse = integrate(0.04);
    RigidBodyState medium = integrate(0.02);
    double errCoarse = (coarse.velBody - ref.velBody).length() + (coarse.omegaBody - ref.omegaBody).length();
    double errMedium = (medium.velBody - ref.velBody).length() + (medium.omegaBody - ref.omegaBody).length();
    EXPECT_TRUE(errMedium > 0.0);
    EXPECT_TRUE((errCoarse / errMedium) > 12.0);
}

void testEigenSolverAndFlightModes() {
    using namespace aero;

    // Known block-diagonal 4x4 matrix: eigenvalues {-1 +/- 2i, -3, -0.5}
    std::array<std::array<double, 4>, 4> A{{
        {{-1.0,  2.0,  0.0,  0.0}},
        {{-2.0, -1.0,  0.0,  0.0}},
        {{ 0.0,  0.0, -3.0,  0.0}},
        {{ 0.0,  0.0,  0.0, -0.5}}
    }};
    auto eigs = computeEigenvalues4x4(A);
    EXPECT_TRUE(eigs.size() == 4);
    const std::vector<std::complex<double>> expected{
        {-1.0, 2.0}, {-1.0, -2.0}, {-3.0, 0.0}, {-0.5, 0.0}
    };
    for (const auto& target : expected) {
        bool found = false;
        for (const auto& actual : eigs) {
            if (std::abs(actual - target) < 1e-10) {
                found = true;
                break;
            }
        }
        EXPECT_TRUE(found);
    }

    // Linearize supersonic trainer at cruise and verify classical flight-dynamics modes
    AircraftParams jet = AircraftParams::makeSupersonicTrainer();
    TrimResult trim = solveLongitudinalTrim(9000.0, 0.75, jet);
    EXPECT_TRUE(trim.converged);
    LinearModel lin = linearizeAndAnalyze(9000.0, 0.75, trim, jet);

    bool hasShortPeriod = false;
    bool hasPhugoid = false;
    double wnSP = 0.0;
    double wnPH = 0.0;
    for (const EigenMode& m : lin.longitudinalModes) {
        if (m.name == "Short Period") {
            hasShortPeriod = true;
            wnSP = m.omegaN;
            EXPECT_TRUE(m.isStable && m.isOscillatory);
        } else if (m.name == "Phugoid") {
            hasPhugoid = true;
            wnPH = m.omegaN;
            EXPECT_TRUE(m.isOscillatory);
        }
    }
    EXPECT_TRUE(hasShortPeriod && hasPhugoid && wnSP > wnPH * 5.0);

    bool hasDutchRoll = false;
    bool hasRollSub = false;
    for (const EigenMode& m : lin.lateralModes) {
        if (m.name == "Dutch Roll") {
            hasDutchRoll = true;
            EXPECT_TRUE(m.isStable && m.isOscillatory);
        } else if (m.name == "Roll Subsidence") {
            hasRollSub = true;
            EXPECT_TRUE(m.isStable && !m.isOscillatory);
        }
    }
    EXPECT_TRUE(hasDutchRoll && hasRollSub);
}

} // namespace

int main() {
    runTest("Vec3AndQuaternion", testVec3AndQuaternion);
    runTest("QuaternionGimbalLockFreedom", testQuaternionGimbalLockFreedom);
    runTest("AtmosphereISA", testAtmosphereISA);
    runTest("CompressibleAeroHelpers", testCompressibleAeroHelpers);
    runTest("AircraftParamsValidation", testAircraftParamsValidation);
    runTest("BETAerodynamicsPhysics", testBETAerodynamicsPhysics);
    runTest("WindInvariance", testWindInvariance);
    runTest("MachTuckAndPostStall", testMachTuckAndPostStall);
    runTest("ActuatorLagAndDownwash", testActuatorLagAndDownwash);
    runTest("TrimDampedAndClimb", testTrimDampedAndClimb);
    runTest("RK4TrimHoldSpoolAndConvergence", testRK4TrimHoldSpoolAndConvergence);
    runTest("EigenSolverAndFlightModes", testEigenSolverAndFlightModes);

    std::cout << "\nSummary: " << (gTestsRun - gTestsFailed) << "/" << gTestsRun << " tests passed.\n";
    return (gTestsFailed == 0) ? 0 : 1;
}
