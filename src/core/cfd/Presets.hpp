#pragma once
#include "cfd/NavierStokes2D.hpp"

#include <string>
#include <vector>

namespace mf::cfd {

/// A ready-made boundary-driven case. Every wall's (u, v), temperature and flux remain editable.
struct Case {
    std::string name, description;
    Params params;
    double velocityScale = 1.0;  ///< for colouring, steadiness checks and Re
    double timeScale = 1.0;      ///< reference time for runToSteady
    double tCold = 0.0, tHot = 1.0;
    std::string reynoldsNote;    ///< e.g. "Re = 100" or "Ra = 1e5, Pr = 0.71"
    double rho = 1.0;            ///< density for pressures and powers (kg/m^3; 1 in non-dimensional cases)
    double depth = 1.0;          ///< out-of-plane depth of one physical channel, m (2-D results x depth)
    int channels = 1;            ///< identical channels per device (50 in the GPU)
};

/// Names: "lid-cavity", "heated-cavity", "rayleigh-benard", "mixed-convection",
///        "microchannel", "poiseuille". `value` is Re (lid, mixed, poiseuille), Ra (heated, RB) or
///        the mean inlet velocity in m/s (microchannel); <= 0 picks the default. n = cells on the short side.
///        `coolant` ("water", "PG25", "EG25", ...) sets the microchannel fluid's real properties at 40 C.
Case makeCase(const std::string& name, double value = -1.0, int n = -1, const std::string& coolant = "water");
std::vector<std::string> caseNames();

} // namespace mf::cfd
