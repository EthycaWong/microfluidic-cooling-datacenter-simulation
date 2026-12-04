#include <doctest/doctest.h>
#include "Units.hpp"
#include "config/Config.hpp"
#include "system/Climate.hpp"
#include "system/DataCenter.hpp"
#include "workload/Workload.hpp"

#include <cmath>
#include <numeric>

using namespace mf;

namespace {
std::shared_ptr<WaterIAPWS> water() { static auto w = std::make_shared<WaterIAPWS>(); return w; }

/// The microfluidic GPU of the plant configs (hotspot map: 50 % of the power in the central 25 %).
ChipParams microGpu() {
    ChipParams g = defaultConfig().server.gpu;
    g.power.map.pattern = "hotspot";
    return g;
}

/// The conventional GPU cold plate of configs/plant_coldplate.json.
ChipParams coldPlateGpu() {
    ChipParams g = microGpu();
    g.mode = CoolingMode::ColdPlate;
    g.coldPlate.timResistance = 1.2e-5;
    g.coldPlate.baseThickness = 3e-3;
    g.coldPlate.hARef = 22.0;
    g.coldPlate.qRefLpm = 0.5;
    g.coldPlate.hAExponent = 0.5;
    g.coldPlate.fluidVolume = 6e-6;
    g.coldPlate.dpRefPa = 8000.0;
    g.coldPlate.laminarFraction = 0.6;
    return g;
}

double chipPeak(const ChipParams& p, double inletC) {
    ChipGrid c(p, water());
    c.setMassFlow(water()->props(35.0).rho * lpmToM3s(0.5));
    c.setInletT(inletC);
    c.setActivity(1.0);
    c.solveSteady();
    return c.peakT();
}

std::unique_ptr<DataCenter> dataCenter(const ChipParams& gpu, bool realism) {
    SimConfig c = defaultConfig();
    c.server.gpu = gpu;
    c.server.gpu.leakage.enabled = realism;
    c.server.gpu.throttle.enabled = realism;
    auto dc = std::make_unique<DataCenter>(c.rack, c.server, c.plant, water(), true, water());
    dc->rack().setAllWorkloads(std::make_shared<ConstantWorkload>(1.0));
    return dc;
}
} // namespace

TEST_CASE("Synthetic climate year: 8760 hours, preset mean and extremes, bins add up") {
    for (const auto& name : climateNames()) {
        const ClimatePreset cp = climatePreset(name);
        const auto y = cp.hourlyYear();
        REQUIRE(y.size() == 8760);
        const double mean = std::accumulate(y.begin(), y.end(), 0.0) / y.size();
        CHECK(mean == doctest::Approx(cp.annualMeanC).epsilon(0.01));
        double mx = -1e9, mn = 1e9;
        for (double t : y) { mx = std::max(mx, t); mn = std::min(mn, t); }
        CHECK(mx <= cp.maxC() + 1e-9);
        CHECK(mx > cp.maxC() - 0.5);
        CHECK(mn >= cp.minC() - 1e-9);
        double hours = 0;
        for (const auto& b : binHours(y, 1.0)) hours += b.hours;
        CHECK(hours == doctest::Approx(8760.0));
        const WeatherParams d = cp.hottestDay();
        CHECK(d.at(17 * 3600.0) == doctest::Approx(cp.maxC()).epsilon(1e-6)); // warmest at 17:00
    }
}

TEST_CASE("GPU cold plates: own hydraulic branch, balanced flow, hotter silicon than microchannels") {
    SimConfig c = defaultConfig();
    c.server.gpu = coldPlateGpu();
    Rack r(c.rack, c.server, water());
    r.setAllWorkloads(std::make_shared<ConstantWorkload>(1.0));
    r.solveSteady();
    const double rho = water()->props(35.0).rho;
    for (int b = 0; b < 2; ++b)
        CHECK(m3sToLpm(r.server(0).branchFlow(b) / rho) == doctest::Approx(0.5).epsilon(0.03));
    CHECK(r.ledger().relResidual() < 1e-3);
    // Same coolant, flow and power: the TIM + copper + fin stack runs the silicon hotter.
    const double micro = chipPeak(microGpu(), 35.0), plate = chipPeak(coldPlateGpu(), 35.0);
    CHECK(plate > micro + 5.0);
}

TEST_CASE("GPU leakage rises with silicon temperature and the chip energy balance still closes") {
    ChipParams p = microGpu();
    p.leakage.enabled = true;
    auto run = [&](double inlet) {
        ChipGrid c(p, water());
        c.setMassFlow(water()->props(35.0).rho * lpmToM3s(0.5));
        c.setInletT(inlet);
        c.setActivity(1.0);
        c.solveSteady();
        CHECK(std::abs(c.ledger().relResidual()) < 1e-3);
        return std::pair<double, double>{c.power(), c.meanSiliconT()};
    };
    const auto [p30, t30] = run(30.0);
    const auto [p45, t45] = run(45.0);
    CHECK(p45 > p30 + 2.0);
    // P = P(u) - ref + ref exp(beta (Tm - refC))
    CHECK(p45 == doctest::Approx(300.0 - 30.0 + 30.0 * std::exp(0.017 * (t45 - 60.0))).epsilon(1e-3));
}

TEST_CASE("Thermal throttling holds the hottest cell at the limit, steady and transient") {
    ChipParams p = coldPlateGpu();
    p.throttle.enabled = true;
    ChipGrid c(p, water());
    c.setMassFlow(water()->props(35.0).rho * lpmToM3s(0.5));
    c.setActivity(1.0);
    c.setInletT(45.0);
    c.solveSteady();
    CHECK(c.peakT() <= 85.0 + 1e-6);
    CHECK(c.peakT() > 84.0);
    CHECK(c.effectiveActivity() < 0.8);
    // Transient: cool coolant (no throttling), then a step to warm coolant.
    c.setInletT(22.0);
    c.solveSteady();
    CHECK(c.throttleCap() == doctest::Approx(1.0));
    for (int n = 0; n < 400; ++n) { c.setInletT(45.0); c.step(0.05); }
    CHECK(c.peakT() < 85.5);
    CHECK(c.throttled());
}

TEST_CASE("Outdoor climate: cold plates need colder coolant, more chiller power, and throttle sooner") {
    auto micro = dataCenter(microGpu(), true);
    auto plate = dataCenter(coldPlateGpu(), true);
    const double dsMicro = micro->designSupplyT(80.0), dsPlate = plate->designSupplyT(80.0);
    CHECK(dsPlate < dsMicro - 5.0);
    for (auto* d : {micro.get(), plate.get()}) d->plant().setOutdoorMean(35.0);
    micro->plant().setSetpoint(dsMicro);
    plate->plant().setSetpoint(dsPlate);
    // Chiller allowed: the climate costs electricity, more for the colder setpoint.
    micro->solveSteady();
    plate->solveSteady();
    CHECK(plate->rack().gpuThroughput() == doctest::Approx(1.0));
    CHECK(plate->coolingPower() > micro->coolingPower() + 200.0);
    // Dry cooler only: the climate costs throughput instead, more for cold plates.
    micro->plant().setChillerEnabled(false);
    plate->plant().setChillerEnabled(false);
    micro->solveSteady();
    plate->solveSteady();
    CHECK(plate->rack().hotspot().t <= 85.0 + 1e-3);
    CHECK(plate->rack().gpuThroughput() < micro->rack().gpuThroughput() - 0.1);
}
