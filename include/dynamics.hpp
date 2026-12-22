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
    double engineThrottle = 0.0; // Actual lagged engine spool state in [0.0, 1.0]
};

struct StateDeriv {
    Vec3 dPosNED;
    Vec3 dVelBody;
    Quaternion dOrientation;
    Vec3 dOmegaBody;
    double dEngineThrottle = 0.0;

    StateDeriv operator+(const StateDeriv& o) const {
        return {
            dPosNED + o.dPosNED,
            dVelBody + o.dVelBody,
            dOrientation + o.dOrientation,
            dOmegaBody + o.dOmegaBody,
            dEngineThrottle + o.dEngineThrottle
        };
    }
    StateDeriv operator*(double s) const {
        return {
            dPosNED * s,
            dVelBody * s,
            dOrientation * s,
            dOmegaBody * s,
            dEngineThrottle * s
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
