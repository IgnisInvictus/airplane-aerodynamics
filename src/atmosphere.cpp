#include "atmosphere.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

#include "constants.hpp"

namespace aero {
namespace {

struct AtmosLayer {
    double hBase;   // Layer base altitude [m]
    double hTop;    // Layer top altitude [m]
    double lapse;   // Temperature lapse rate dT/dh [K/m]
    double tBase;   // Temperature at hBase [K]
    double rhoBase; // Density at hBase [kg/m^3]
};

std::array<AtmosLayer, 7> buildAtmosphereLayers() {
    std::array<AtmosLayer, 7> layers = {{
        {    0.0, 11000.0, -0.0065, 288.15, kSeaLevelRho}, // Troposphere (also [-5, 0] km)
        {11000.0, 20000.0,  0.0,    0.0,    0.0         }, // Tropopause / Lower Stratosphere
        {20000.0, 32000.0,  0.0010, 0.0,    0.0         }, // Stratosphere 1
        {32000.0, 47000.0,  0.0028, 0.0,    0.0         }, // Stratosphere 2
        {47000.0, 51000.0,  0.0,    0.0,    0.0         }, // Stratopause
        {51000.0, 71000.0, -0.0028, 0.0,    0.0         }, // Mesosphere 1
        {71000.0, 86000.0, -0.0020, 0.0,    0.0         }  // Mesosphere 2
    }};
    for (std::size_t i = 0; i + 1 < layers.size(); ++i) {
        const AtmosLayer& cur = layers[i];
        double dh = cur.hTop - cur.hBase;
        if (cur.lapse == 0.0) {
            // Isothermal: rho = rho_b * exp(-g * dh / (R * T_b))
            double scaleHeight = (kGasConstAir * cur.tBase) / kGravity;
            layers[i + 1].tBase = cur.tBase;
            layers[i + 1].rhoBase = cur.rhoBase * std::exp(-dh / scaleHeight);
        } else {
            // Constant lapse rate: rho = rho_b * (T / T_b)^(-g / (R * L) - 1)
            double nextT = cur.tBase + cur.lapse * dh;
            double exponent = -(kGravity / (kGasConstAir * cur.lapse)) - 1.0;
            layers[i + 1].tBase = nextT;
            layers[i + 1].rhoBase = cur.rhoBase * std::pow(nextT / cur.tBase, exponent);
        }
    }
    return layers;
}

} // namespace

Atmosphere sampleAtmosphere(double altitudeMeters) {
    // US Standard Atmosphere 1976 geopotential layers from -5 km to 86 km.
    // Layer base temperatures and densities are propagated once from sea level
    // using the hydrostatic + ideal-gas relations so T, rho, and speed of sound
    // are continuous to machine precision at every layer boundary.
    static const std::array<AtmosLayer, 7> kLayers = buildAtmosphereLayers();

    // Clamp to US Standard Atmosphere 1976 valid range [-5 km, 86 km]
    double h = std::clamp(altitudeMeters, -5000.0, 86000.0);

    std::size_t idx = kLayers.size() - 1;
    for (std::size_t i = 0; i < kLayers.size(); ++i) {
        if (h <= kLayers[i].hTop) {
            idx = i;
            break;
        }
    }

    const AtmosLayer& layer = kLayers[idx];
    double dh = h - layer.hBase;
    double temp = layer.tBase;
    double rho = layer.rhoBase;

    if (layer.lapse == 0.0) {
        double scaleHeight = (kGasConstAir * layer.tBase) / kGravity;
        rho = layer.rhoBase * std::exp(-dh / scaleHeight);
    } else {
        temp = layer.tBase + layer.lapse * dh;
        double exponent = -(kGravity / (kGasConstAir * layer.lapse)) - 1.0;
        rho = layer.rhoBase * std::pow(temp / layer.tBase, exponent);
    }

    double a = std::sqrt(kGammaAir * kGasConstAir * temp);
    return {rho, temp, a};
}

} // namespace aero
