#pragma once

#include "aero.hpp"
#include "atmosphere.hpp"
#include "quaternion.hpp"
#include "vec3.hpp"

namespace aero {

// ============================================================================
// Rigid-Body State & 6-DOF Equations of Motion / RK4 Integrator
// ============================================================================
struct RigidBodyState {
    Vec3 posNED;
    Vec3 velBody;
    Quaternion orientation;
    Vec3 omegaBody;
    double engineThrottle = 0.0;  // Actual lagged engine spool state in [0.0, 1.0]
    double elevatorPos = 0.0;     // Actual lagged elevator deflection [rad]
    double aileronPos = 0.0;      // Actual lagged aileron deflection [rad]
    double rudderPos = 0.0;       // Actual lagged rudder deflection [rad]
    double wingDownwashRad = 0.0; // Lagged wing downwash angle at tail [rad]
};

struct StateDeriv {
    Vec3 dPosNED;
    Vec3 dVelBody;
    Quaternion dOrientation;
    Vec3 dOmegaBody;
    double dEngineThrottle = 0.0;
    double dElevatorPos = 0.0;
    double dAileronPos = 0.0;
    double dRudderPos = 0.0;
    double dWingDownwashRad = 0.0;

    StateDeriv operator+(const StateDeriv& o) const {
        return {
            dPosNED + o.dPosNED,
            dVelBody + o.dVelBody,
            dOrientation + o.dOrientation,
            dOmegaBody + o.dOmegaBody,
            dEngineThrottle + o.dEngineThrottle,
            dElevatorPos + o.dElevatorPos,
            dAileronPos + o.dAileronPos,
            dRudderPos + o.dRudderPos,
            dWingDownwashRad + o.dWingDownwashRad
        };
    }
    StateDeriv operator*(double s) const {
        return {
            dPosNED * s,
            dVelBody * s,
            dOrientation * s,
            dOmegaBody * s,
            dEngineThrottle * s,
            dElevatorPos * s,
            dAileronPos * s,
            dRudderPos * s,
            dWingDownwashRad * s
        };
    }
};

Wrench computeJetThrustBody(double throttle, double mach, const Atmosphere& atm,
                            const AircraftParams& p);

StateDeriv computeDerivatives(const RigidBodyState& s,
                              const ControlInputs& ctrl,
                              const AircraftParams& p,
                              const Vec3& windNED = {0.0, 0.0, 0.0});

RigidBodyState advanceState(const RigidBodyState& s, const StateDeriv& d, double dt);

RigidBodyState stepRK4(const RigidBodyState& state,
                       const ControlInputs& ctrl,
                       const AircraftParams& params,
                       double dt,
                       const Vec3& windNED = {0.0, 0.0, 0.0});

} // namespace aero
