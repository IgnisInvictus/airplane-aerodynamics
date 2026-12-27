#include "dynamics.hpp"

#include <algorithm>
#include <cmath>

#include "constants.hpp"

namespace aero {

// ============================================================================
// Propulsion (Supersonic Jet with Density Lapse & Ram Pressure Recovery)
// ============================================================================
Wrench computeJetThrustBody(double throttle, double mach, const Atmosphere& atm,
                            const AircraftParams& p) {
    double t = std::clamp(throttle, 0.0, 1.0);
    double densityRatio = atm.density / kSeaLevelRho;
    double mClamped = std::clamp(mach, 0.0, 2.2);
    double ramFactor = 1.0 + 0.35 * mClamped + 0.15 * mClamped * mClamped;
    double thrust = p.maxThrustSL * t * std::pow(densityRatio, 0.75) * ramFactor;
    return {
        {thrust, 0.0, 0.0},
        {0.0, p.thrustOffsetZ * thrust, 0.0}
    };
}

// ============================================================================
// 6-DOF Rigid Body Equations of Motion & RK4 Integrator
// ============================================================================
StateDeriv computeDerivatives(const RigidBodyState& s,
                              const ControlInputs& ctrl,
                              const AircraftParams& p,
                              const Vec3& windNED) {
    Quaternion q = s.orientation.normalized();
    Vec3 windBody = q.rotateToBody(windNED);
    Vec3 velAirBody = s.velBody - windBody;

    constexpr double kMaxSurfaceRad = degToRad(25.0);

    Atmosphere atm = sampleAtmosphere(-s.posNED.z);

    // First-order turbojet spool lag: actual engineThrottle chases commanded ctrl.throttle
    double throttleCmd = std::clamp(ctrl.throttle, 0.0, 1.0);
    double throttleActual = std::clamp(s.engineThrottle, 0.0, 1.0);
    double spoolTau = (throttleCmd >= throttleActual) ? p.engineSpoolUpTau : p.engineSpoolDownTau;
    double dEngineThrottle = (throttleCmd - throttleActual) / std::max(1e-3, spoolTau);

    // First-order control-surface actuator lag with slew-rate limiting
    auto actuatorRate = [&](double cmd, double actual) {
        double clampedCmd = std::clamp(cmd, -kMaxSurfaceRad, kMaxSurfaceRad);
        double clampedAct = std::clamp(actual, -kMaxSurfaceRad, kMaxSurfaceRad);
        double rawRate = (clampedCmd - clampedAct) / std::max(1e-4, p.actuatorTau);
        return std::clamp(rawRate, -p.maxActuatorRateRadPerSec, p.maxActuatorRateRadPerSec);
    };
    double dElevatorPos = actuatorRate(ctrl.elevator, s.elevatorPos);
    double dAileronPos  = actuatorRate(ctrl.aileron,  s.aileronPos);
    double dRudderPos   = actuatorRate(ctrl.rudder,   s.rudderPos);

    ControlInputs actualCtrl{
        throttleActual,
        std::clamp(s.elevatorPos, -kMaxSurfaceRad, kMaxSurfaceRad),
        std::clamp(s.aileronPos,  -kMaxSurfaceRad, kMaxSurfaceRad),
        std::clamp(s.rudderPos,   -kMaxSurfaceRad, kMaxSurfaceRad)
    };
    AeroDiagnostics aeroDiag = computeAeroBET(velAirBody, s.omegaBody, atm, actualCtrl, p,
                                              s.wingDownwashRad);

    // First-order wake convection downwash lag: tau = l_t / V
    double steadyDownwash = computeSteadyDownwashRad(velAirBody, atm, p);
    double wakeTau = std::max(0.015, p.tailMomentArmX / std::max(velAirBody.length(), 10.0));
    double dWingDownwashRad = (steadyDownwash - s.wingDownwashRad) / wakeTau;

    Wrench prop = computeJetThrustBody(throttleActual, aeroDiag.mach, atm, p);
    Vec3 gravityBody = q.rotateToBody({0.0, 0.0, p.mass * kGravity});

    Vec3 totalForceBody = aeroDiag.wrench.force + prop.force + gravityBody;
    Vec3 totalMomentBody = aeroDiag.wrench.moment + prop.moment;

    // Translational kinematics & rotating-frame Newton's 2nd law
    Vec3 dPosNED = q.rotateToInertial(s.velBody);
    Vec3 dVelBody = (totalForceBody / p.mass) - s.omegaBody.cross(s.velBody);

    // Quaternion kinematics: q_dot = 0.5 * q * (0, omega_B)
    Quaternion omegaQuat{0.0, s.omegaBody.x, s.omegaBody.y, s.omegaBody.z};
    Quaternion dOrientation = (q * omegaQuat) * 0.5;

    // Euler rotational dynamics with symmetric-aircraft inertia tensor (I_xz included)
    const Vec3& w = s.omegaBody;
    Vec3 H{
        p.ixx * w.x - p.ixz * w.z,
        p.iyy * w.y,
        -p.ixz * w.x + p.izz * w.z
    };
    Vec3 netTorque = totalMomentBody - w.cross(H);
    double gamma = p.ixx * p.izz - p.ixz * p.ixz;
    Vec3 dOmegaBody{
        (p.izz * netTorque.x + p.ixz * netTorque.z) / gamma,
        netTorque.y / p.iyy,
        (p.ixz * netTorque.x + p.ixx * netTorque.z) / gamma
    };

    return {
        dPosNED, dVelBody, dOrientation, dOmegaBody,
        dEngineThrottle, dElevatorPos, dAileronPos, dRudderPos, dWingDownwashRad
    };
}

RigidBodyState advanceState(const RigidBodyState& s, const StateDeriv& d, double dt) {
    constexpr double kMaxSurfaceRad = degToRad(25.0);
    return {
        s.posNED + d.dPosNED * dt,
        s.velBody + d.dVelBody * dt,
        (s.orientation + d.dOrientation * dt).normalized(),
        s.omegaBody + d.dOmegaBody * dt,
        std::clamp(s.engineThrottle + d.dEngineThrottle * dt, 0.0, 1.0),
        std::clamp(s.elevatorPos + d.dElevatorPos * dt, -kMaxSurfaceRad, kMaxSurfaceRad),
        std::clamp(s.aileronPos  + d.dAileronPos * dt,  -kMaxSurfaceRad, kMaxSurfaceRad),
        std::clamp(s.rudderPos   + d.dRudderPos * dt,   -kMaxSurfaceRad, kMaxSurfaceRad),
        s.wingDownwashRad + d.dWingDownwashRad * dt
    };
}

RigidBodyState stepRK4(const RigidBodyState& state,
                       const ControlInputs& ctrl,
                       const AircraftParams& params,
                       double dt,
                       const Vec3& windNED) {
    StateDeriv k1 = computeDerivatives(state, ctrl, params, windNED);
    StateDeriv k2 = computeDerivatives(advanceState(state, k1, 0.5 * dt), ctrl, params, windNED);
    StateDeriv k3 = computeDerivatives(advanceState(state, k2, 0.5 * dt), ctrl, params, windNED);
    StateDeriv k4 = computeDerivatives(advanceState(state, k3, dt),       ctrl, params, windNED);

    StateDeriv weighted = (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (1.0 / 6.0);
    return advanceState(state, weighted, dt);
}

} // namespace aero
