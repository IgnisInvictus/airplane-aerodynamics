#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "aero.hpp"
#include "atmosphere.hpp"
#include "constants.hpp"
#include "dynamics.hpp"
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

    // Verify geometric left/right symmetry across all strips
    double signedAreaMomentY = 0.0;
    for (const AeroStrip& s : jet.strips) {
        signedAreaMomentY += s.posACSubsonic.y * s.area;
    }
    EXPECT_NEAR(signedAreaMomentY, 0.0, 1e-12);

    // Reject invalid configurations
    AircraftParams badMass = jet;
    badMass.mass = 0.0;
    EXPECT_TRUE(!validateAircraftParams(badMass, &err));

    AircraftParams badInertia = jet;
    badInertia.ixz = 1e6;
    EXPECT_TRUE(!validateAircraftParams(badInertia, &err));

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
    EXPECT_TRUE(sym.totalDrag > 0.0);

    // 2. Lift increases with AoA and static pitch stability (dMy/dAlpha < 0)
    double alphaHigh = degToRad(6.0);
    Vec3 velHighAoA{speed * std::cos(alphaHigh), 0.0, speed * std::sin(alphaHigh)};
    AeroDiagnostics highAoA = computeAeroBET(velHighAoA, {0.0, 0.0, 0.0}, atm, neutral, jet);
    EXPECT_TRUE(highAoA.totalLift > sym.totalLift);
    EXPECT_TRUE(highAoA.wrench.moment.y < sym.wrench.moment.y);

    // 3. Weathercock directional stability (+beta -> restoring +Mz)
    double beta = degToRad(5.0);
    Vec3 velSideslip{speed * std::cos(beta), speed * std::sin(beta), 0.0};
    AeroDiagnostics ss = computeAeroBET(velSideslip, {0.0, 0.0, 0.0}, atm, neutral, jet);
    EXPECT_TRUE(ss.wrench.moment.z > 0.0);

    // 4. Rotational rate damping in roll, pitch, and yaw
    AeroDiagnostics rollRate = computeAeroBET(velSym, {0.5, 0.0, 0.0}, atm, neutral, jet);
    AeroDiagnostics pitchRate = computeAeroBET(velSym, {0.0, 0.5, 0.0}, atm, neutral, jet);
    AeroDiagnostics yawRate = computeAeroBET(velSym, {0.0, 0.0, 0.5}, atm, neutral, jet);
    EXPECT_TRUE(rollRate.wrench.moment.x < 0.0);
    EXPECT_TRUE(pitchRate.wrench.moment.y < sym.wrench.moment.y);
    EXPECT_TRUE(yawRate.wrench.moment.z < 0.0);

    // 5. Control surface polarity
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

void testTrimSolverAcrossEnvelope() {
    using namespace aero;

    AircraftParams jet = AircraftParams::makeSupersonicTrainer();
    struct FlightPoint {
        double alt;
        double mach;
    };
    const FlightPoint points[] = {
        { 1000.0, 0.45 },
        { 9000.0, 0.75 },
        { 11000.0, 1.25 }
    };

    for (const auto& pt : points) {
        TrimResult trim = solveLongitudinalTrim(pt.alt, pt.mach, jet);
        EXPECT_TRUE(trim.converged);
        EXPECT_TRUE(trim.maxResidual < 1e-10);
        EXPECT_TRUE(trim.throttle > 0.0 && trim.throttle <= 1.0);
        EXPECT_TRUE(trim.alpha > degToRad(-5.0) && trim.alpha < degToRad(12.0));
    }
}

void testRK4TrimHoldAndEngineSpool() {
    using namespace aero;

    AircraftParams jet = AircraftParams::makeSupersonicTrainer();
    const double alt = 9000.0;
    const double mach = 0.75;
    Atmosphere atm = sampleAtmosphere(alt);
    double speed = mach * atm.speedOfSound;

    TrimResult trim = solveLongitudinalTrim(alt, mach, jet);
    EXPECT_TRUE(trim.converged);

    RigidBodyState s;
    s.posNED = {0.0, 0.0, -alt};
    s.orientation = Quaternion::fromEuler(0.0, trim.alpha, 0.0);
    s.velBody = {speed * std::cos(trim.alpha), 0.0, speed * std::sin(trim.alpha)};
    s.omegaBody = {0.0, 0.0, 0.0};
    s.engineThrottle = trim.throttle;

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
}

} // namespace

int main() {
    runTest("Vec3AndQuaternion", testVec3AndQuaternion);
    runTest("AtmosphereISA", testAtmosphereISA);
    runTest("CompressibleAeroHelpers", testCompressibleAeroHelpers);
    runTest("AircraftParamsValidation", testAircraftParamsValidation);
    runTest("BETAerodynamicsPhysics", testBETAerodynamicsPhysics);
    runTest("TrimSolverAcrossEnvelope", testTrimSolverAcrossEnvelope);
    runTest("RK4TrimHoldAndEngineSpool", testRK4TrimHoldAndEngineSpool);

    std::cout << "\nSummary: " << (gTestsRun - gTestsFailed) << "/" << gTestsRun << " tests passed.\n";
    return (gTestsFailed == 0) ? 0 : 1;
}
