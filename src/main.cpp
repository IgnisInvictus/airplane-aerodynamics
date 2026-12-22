#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

#include "aero.hpp"
#include "atmosphere.hpp"
#include "constants.hpp"
#include "dynamics.hpp"
#include "quaternion.hpp"
#include "trim.hpp"
#include "vec3.hpp"

namespace {

struct SimConfig {
    double initAlt = 9000.0;
    double initMach = 0.75;
    double dt = 0.005;       // 200 Hz RK4 integration
    double duration = 75.0;  // seconds
    double csvInterval = 0.05; // 20 Hz CSV logging when enabled
    std::string csvPath;
    bool quiet = false;
    bool showHelp = false;
};

void printUsage(const char* prog) {
    std::cout << "Usage: " << prog << " [options]\n\n"
              << "Options:\n"
              << "  --alt <meters>        Initial cruise altitude in meters (default: 9000)\n"
              << "  --mach <value>        Initial cruise Mach number (default: 0.75)\n"
              << "  --dt <seconds>        RK4 integration timestep (default: 0.005)\n"
              << "  --duration <seconds>  Total simulation duration (default: 75)\n"
              << "  --csv <path>          Export flight telemetry to a CSV file\n"
              << "  --csv-dt <seconds>    Telemetry CSV sampling interval (default: 0.05)\n"
              << "  --quiet               Suppress console telemetry table\n"
              << "  -h, --help            Show this help message\n";
}

bool parseDoubleArg(const std::string& flag, const char* raw, double& out) {
    try {
        std::size_t idx = 0;
        double val = std::stod(raw, &idx);
        if (idx != std::string(raw).size() || !std::isfinite(val)) {
            std::cerr << "ERROR: Invalid numeric value for " << flag << ": " << raw << "\n";
            return false;
        }
        out = val;
        return true;
    } catch (...) {
        std::cerr << "ERROR: Invalid numeric value for " << flag << ": " << raw << "\n";
        return false;
    }
}

bool parseArgs(int argc, char* argv[], SimConfig& cfg) {
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto needValue = [&](const std::string& flag) -> const char* {
            if (i + 1 >= argc) {
                std::cerr << "ERROR: Missing value after " << flag << "\n";
                return nullptr;
            }
            return argv[++i];
        };

        if (arg == "-h" || arg == "--help") {
            cfg.showHelp = true;
            return true;
        } else if (arg == "--quiet") {
            cfg.quiet = true;
        } else if (arg == "--csv") {
            const char* val = needValue(arg);
            if (!val) return false;
            cfg.csvPath = val;
        } else if (arg == "--alt") {
            const char* val = needValue(arg);
            if (!val || !parseDoubleArg(arg, val, cfg.initAlt)) return false;
        } else if (arg == "--mach") {
            const char* val = needValue(arg);
            if (!val || !parseDoubleArg(arg, val, cfg.initMach)) return false;
        } else if (arg == "--dt") {
            const char* val = needValue(arg);
            if (!val || !parseDoubleArg(arg, val, cfg.dt)) return false;
        } else if (arg == "--duration") {
            const char* val = needValue(arg);
            if (!val || !parseDoubleArg(arg, val, cfg.duration)) return false;
        } else if (arg == "--csv-dt") {
            const char* val = needValue(arg);
            if (!val || !parseDoubleArg(arg, val, cfg.csvInterval)) return false;
        } else {
            std::cerr << "ERROR: Unknown argument: " << arg << "\n";
            return false;
        }
    }

    if (cfg.dt <= 0.0 || cfg.duration < 0.0 || cfg.initMach <= 0.0 || cfg.csvInterval <= 0.0) {
        std::cerr << "ERROR: dt, mach, and csv-dt must be positive, and duration must be non-negative.\n";
        return false;
    }
    return true;
}

struct DemoAutopilot {
    double altErrIntegral = 0.0;
    double recClimbIntegral = 0.0;

    aero::ControlInputs compute(double t, double dt, double initAlt,
                                const aero::TrimResult& trim,
                                const aero::RigidBodyState& state,
                                double mach,
                                const char*& outPhase) {
        double machTrimDe = trim.elevator - aero::degToRad(1.4) * aero::smoothstep(0.85, 1.25, mach);
        aero::ControlInputs ctrl{trim.throttle, machTrimDe, 0.0, 0.0};
        outPhase = "Subsonic Cruise";

        if (t >= 3.0 && t < 3.6) {
            ctrl.aileron = aero::degToRad(1.8);   // Crisp ~30 deg right bank
            outPhase = "BET Roll Right";
        } else if (t >= 3.6 && t < 7.0) {
            ctrl.elevator = machTrimDe - aero::degToRad(0.7);
            outPhase = "Banked Turn";
        } else if (t >= 7.0 && t < 7.6) {
            ctrl.aileron = aero::degToRad(-1.8);  // Level wings
            outPhase = "Roll Level";
        } else if (t >= 9.0 && t < 62.0) {
            ctrl.throttle = 1.0; // Full afterburner through transonic into supersonic
            aero::EulerAngles e = state.orientation.toEuler();
            aero::Vec3 velNED = state.orientation.rotateToInertial(state.velBody);
            double climbRate = -velNED.z; // + = climbing [m/s]
            double altErr = (-state.posNED.z) - initAlt;
            altErrIntegral = std::clamp(altErrIntegral + altErr * dt, -3000.0, 3000.0);
            ctrl.elevator = std::clamp(
                machTrimDe + 0.0025 * climbRate + 0.0003 * altErr
                           + 0.00005 * altErrIntegral + 0.15 * state.omegaBody.y,
                aero::degToRad(-15.0), aero::degToRad(15.0));
            ctrl.aileron = std::clamp(
                -0.12 * e.roll - 0.05 * state.omegaBody.x,
                aero::degToRad(-10.0), aero::degToRad(10.0));
            outPhase = (mach < 0.90) ? "Accel Subsonic"
                     : (mach < 1.15) ? "Transonic Barrier"
                                     : "Supersonic Dash";
        } else if (t >= 62.0 && t < 65.0) {
            ctrl.throttle = 0.05;
            ctrl.elevator = aero::degToRad(-18.0); // High-AoA pull into stall + asymmetric roll
            ctrl.aileron = aero::degToRad(1.5);
            outPhase = "High-AoA Stall/Roll";
        } else if (t >= 65.0) {
            ctrl.throttle = 0.7;
            aero::EulerAngles e = state.orientation.toEuler();
            aero::Vec3 velNED = state.orientation.rotateToInertial(state.velBody);
            double climbRate = -velNED.z;
            double levelWeight = std::max(0.0, std::cos(e.roll));
            if (levelWeight > 0.5) {
                recClimbIntegral = std::clamp(recClimbIntegral + climbRate * dt, -300.0, 300.0);
            }
            ctrl.aileron = std::clamp(
                -0.12 * e.roll - 0.05 * state.omegaBody.x,
                aero::degToRad(-12.0), aero::degToRad(12.0));
            ctrl.rudder = std::clamp(
                0.15 * state.omegaBody.z,
                aero::degToRad(-10.0), aero::degToRad(10.0));
            ctrl.elevator = std::clamp(
                machTrimDe + levelWeight * (0.0035 * climbRate + 0.0008 * recClimbIntegral)
                           + 0.15 * state.omegaBody.y,
                aero::degToRad(-15.0), aero::degToRad(15.0));
            outPhase = "Recovery";
        }

        return ctrl;
    }
};

} // namespace

// ============================================================================
// Demonstration: Subsonic Turn -> Transonic/Supersonic Dash -> High-AoA Pull
// ============================================================================
int main(int argc, char* argv[]) {
    SimConfig cfg;
    if (!parseArgs(argc, argv, cfg)) {
        printUsage(argv[0]);
        return 1;
    }
    if (cfg.showHelp) {
        printUsage(argv[0]);
        return 0;
    }

    aero::AircraftParams jet = aero::AircraftParams::makeSupersonicTrainer();
    aero::Atmosphere initAtm = aero::sampleAtmosphere(cfg.initAlt);
    double initSpeed = cfg.initMach * initAtm.speedOfSound;

    aero::TrimResult trim = aero::solveLongitudinalTrim(cfg.initAlt, cfg.initMach, jet);
    if (!trim.converged) {
        std::cerr << "ERROR: Longitudinal trim solver failed to converge (maxResidual="
                  << trim.maxResidual << ")\n";
        return 1;
    }

    std::ofstream csvFile;
    if (!cfg.csvPath.empty()) {
        std::filesystem::path outPath(cfg.csvPath);
        if (outPath.has_parent_path()) {
            std::error_code ec;
            std::filesystem::create_directories(outPath.parent_path(), ec);
            if (ec) {
                std::cerr << "ERROR: Could not create directory for CSV output: "
                          << outPath.parent_path().string() << " (" << ec.message() << ")\n";
                return 1;
            }
        }
        csvFile.open(outPath);
        if (!csvFile.is_open()) {
            std::cerr << "ERROR: Could not open CSV output file: " << cfg.csvPath << "\n";
            return 1;
        }
        csvFile << std::fixed << std::setprecision(6);
        csvFile << "t_s,alt_m,mach,speed_mps,aoa_deg,beta_deg,roll_deg,pitch_deg,yaw_deg,"
                << "p_dps,q_dps,r_dps,throttle_pct,thrust_kn,lift_kn,drag_kn,wave_drag_kn,"
                << "stall_weight,phase\n";
    }

    if (!cfg.quiet) {
        std::cout << std::fixed << std::setprecision(4);
        std::cout << "Trim solution (Alt=" << cfg.initAlt << " m, Mach=" << cfg.initMach << "): "
                  << "alpha=" << aero::radToDeg(trim.alpha) << " deg, "
                  << "elevator=" << aero::radToDeg(trim.elevator) << " deg, "
                  << "throttle=" << (trim.throttle * 100.0) << "% "
                  << "(maxResidual=" << std::scientific << trim.maxResidual << std::fixed << ")\n\n";

        std::cout << std::fixed << std::setprecision(2);
        std::cout << "  t(s) |  Alt(m) |  Mach | AoA(deg) | Roll(deg) | Pitch(deg) | Eng(%) | Thrust(kN) | WaveD(kN) | Phase\n";
        std::cout << "-------+---------+-------+----------+-----------+------------+--------+------------+-----------+--------------------\n";
    }

    aero::RigidBodyState state;
    state.posNED = {0.0, 0.0, -cfg.initAlt};
    state.orientation = aero::Quaternion::fromEuler(0.0, trim.alpha, 0.0);
    state.velBody = {initSpeed * std::cos(trim.alpha), 0.0, initSpeed * std::sin(trim.alpha)};
    state.omegaBody = {0.0, 0.0, 0.0};
    state.engineThrottle = trim.throttle;

    const int totalSteps = static_cast<int>(std::lround(cfg.duration / cfg.dt));
    const int printStep2s = std::max(1, static_cast<int>(std::lround(2.0 / cfg.dt)));
    const int printStep1s = std::max(1, static_cast<int>(std::lround(1.0 / cfg.dt)));
    const int csvStride = std::max(1, static_cast<int>(std::lround(cfg.csvInterval / cfg.dt)));

    DemoAutopilot autopilot;

    for (int step = 0; step <= totalSteps; ++step) {
        double t = step * cfg.dt;
        aero::Atmosphere atm = aero::sampleAtmosphere(-state.posNED.z);
        double speed = state.velBody.length();
        double mach = speed / atm.speedOfSound;

        const char* phase = "Subsonic Cruise";
        aero::ControlInputs ctrl = autopilot.compute(t, cfg.dt, cfg.initAlt, trim, state, mach, phase);

        bool shouldPrint = !cfg.quiet && (step % printStep2s == 0
                                          || (t >= 3.0 && t <= 9.0 && step % printStep1s == 0)
                                          || (t >= 62.0 && step % printStep1s == 0));
        bool shouldWriteCsv = csvFile.is_open() && (step % csvStride == 0 || step == totalSteps);

        if (shouldPrint || shouldWriteCsv) {
            aero::AeroDiagnostics diag = aero::computeAeroBET(state.velBody, state.omegaBody, atm, ctrl, jet);
            aero::Wrench prop = aero::computeJetThrustBody(state.engineThrottle, diag.mach, atm, jet);
            aero::EulerAngles e = state.orientation.toEuler();
            double aoa = std::atan2(state.velBody.z, state.velBody.x);
            double beta = (speed > 1e-6) ? std::asin(std::clamp(state.velBody.y / speed, -1.0, 1.0)) : 0.0;

            if (shouldPrint) {
                std::cout << std::setw(6) << t << " | "
                          << std::setw(7) << (-state.posNED.z) << " | "
                          << std::setw(5) << diag.mach << " | "
                          << std::setw(8) << aero::radToDeg(aoa) << " | "
                          << std::setw(9) << aero::radToDeg(e.roll) << " | "
                          << std::setw(10) << aero::radToDeg(e.pitch) << " | "
                          << std::setw(6) << (state.engineThrottle * 100.0) << " | "
                          << std::setw(10) << (prop.force.x / 1000.0) << " | "
                          << std::setw(9) << (diag.totalWaveDrag / 1000.0) << " | "
                          << phase << "\n";
            }

            if (shouldWriteCsv) {
                csvFile << t << ','
                        << (-state.posNED.z) << ','
                        << diag.mach << ','
                        << speed << ','
                        << aero::radToDeg(aoa) << ','
                        << aero::radToDeg(beta) << ','
                        << aero::radToDeg(e.roll) << ','
                        << aero::radToDeg(e.pitch) << ','
                        << aero::radToDeg(e.yaw) << ','
                        << aero::radToDeg(state.omegaBody.x) << ','
                        << aero::radToDeg(state.omegaBody.y) << ','
                        << aero::radToDeg(state.omegaBody.z) << ','
                        << (state.engineThrottle * 100.0) << ','
                        << (prop.force.x / 1000.0) << ','
                        << (diag.totalLift / 1000.0) << ','
                        << (diag.totalDrag / 1000.0) << ','
                        << (diag.totalWaveDrag / 1000.0) << ','
                        << diag.avgStallWeight << ','
                        << phase << '\n';
            }
        }

        state = aero::stepRK4(state, ctrl, jet, cfg.dt);
    }

    if (!cfg.quiet && csvFile.is_open()) {
        std::cout << "\nSaved CSV telemetry to: " << cfg.csvPath << "\n";
    }

    return 0;
}
