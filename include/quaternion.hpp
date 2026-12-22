#pragma once

#include <algorithm>
#include <cmath>

#include "vec3.hpp"

namespace aero {

// ============================================================================
// Math Primitives: EulerAngles & Unit Quaternion (Body FRD -> Inertial NED)
// ============================================================================
struct EulerAngles {
    double roll = 0.0;   // phi   [rad], right wing down (+)
    double pitch = 0.0;  // theta [rad], nose up (+)
    double yaw = 0.0;    // psi   [rad], clockwise from North (+)
};

// Unit quaternion q = (w, x, y, z): rotation from Body (FRD) to Inertial (NED).
struct Quaternion {
    double w = 1.0;
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    Quaternion operator+(const Quaternion& o) const {
        return {w + o.w, x + o.x, y + o.y, z + o.z};
    }
    Quaternion operator*(double s) const {
        return {w * s, x * s, y * s, z * s};
    }
    Quaternion operator*(const Quaternion& o) const {
        return {
            w * o.w - x * o.x - y * o.y - z * o.z,
            w * o.x + x * o.w + y * o.z - z * o.y,
            w * o.y - x * o.z + y * o.w + z * o.x,
            w * o.z + x * o.y - y * o.x + z * o.w
        };
    }

    double norm() const { return std::sqrt(w * w + x * x + y * y + z * z); }

    Quaternion normalized() const {
        double n = norm();
        if (n < 1e-12) return {1.0, 0.0, 0.0, 0.0};
        return {w / n, x / n, y / n, z / n};
    }

    // Body (FRD) -> Inertial (NED)
    Vec3 rotateToInertial(const Vec3& vBody) const {
        Vec3 u{x, y, z};
        Vec3 t = 2.0 * u.cross(vBody);
        return vBody + w * t + u.cross(t);
    }

    // Inertial (NED) -> Body (FRD)
    Vec3 rotateToBody(const Vec3& vInertial) const {
        Vec3 u{-x, -y, -z};
        Vec3 t = 2.0 * u.cross(vInertial);
        return vInertial + w * t + u.cross(t);
    }

    static Quaternion fromEuler(double roll, double pitch, double yaw) {
        double cr = std::cos(0.5 * roll),  sr = std::sin(0.5 * roll);
        double cp = std::cos(0.5 * pitch), sp = std::sin(0.5 * pitch);
        double cy = std::cos(0.5 * yaw),   sy = std::sin(0.5 * yaw);
        return Quaternion{
            cr * cp * cy + sr * sp * sy,
            sr * cp * cy - cr * sp * sy,
            cr * sp * cy + sr * cp * sy,
            cr * cp * sy - sr * sp * cy
        }.normalized();
    }

    EulerAngles toEuler() const {
        double roll = std::atan2(2.0 * (w * x + y * z), 1.0 - 2.0 * (x * x + y * y));
        double pitch = std::asin(std::clamp(2.0 * (w * y - z * x), -1.0, 1.0));
        double yaw = std::atan2(2.0 * (w * z + x * y), 1.0 - 2.0 * (y * y + z * z));
        return {roll, pitch, yaw};
    }
};

} // namespace aero
