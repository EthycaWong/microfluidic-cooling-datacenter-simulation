#include "system/Climate.hpp"

#include <cmath>
#include <map>
#include <stdexcept>

namespace mf {

namespace {
constexpr double kPi = 3.14159265358979323846;
}

double ClimatePreset::at(int day, double hour) const {
    return annualMeanC - seasonalAmpK * std::cos(2 * kPi * (day - coldestDay) / 365.0) -
           dailyAmpK * std::cos(2 * kPi * (hour - 5.0) / 24.0);
}

std::vector<double> ClimatePreset::hourlyYear() const {
    std::vector<double> t;
    t.reserve(8760);
    for (int d = 0; d < 365; ++d)
        for (int h = 0; h < 24; ++h) t.push_back(at(d, h + 0.5)); // hour-mean sample at mid-hour
    return t;
}

WeatherParams ClimatePreset::hottestDay() const {
    WeatherParams w;
    w.meanC = annualMeanC + seasonalAmpK;
    w.amplitudeK = dailyAmpK;
    w.periodS = 86400.0;
    w.phaseS = 5.0 * 3600.0; // minimum at 05:00
    return w;
}

std::vector<TemperatureBin> binHours(const std::vector<double>& hourly, double width) {
    std::map<long, double> m;
    for (double t : hourly) m[std::lround(t / width)] += 1.0;
    std::vector<TemperatureBin> out;
    for (const auto& [k, h] : m) out.push_back({k * width, h});
    return out;
}

std::vector<std::string> climateNames() { return {"cool", "temperate", "hot"}; }

ClimatePreset climatePreset(const std::string& name) {
    ClimatePreset c;
    c.name = name;
    if (name == "cool") {
        c.annualMeanC = 8.0; c.seasonalAmpK = 9.0; c.dailyAmpK = 5.0;
        c.description = "cool (northern-European type): -6 to 22 C";
    } else if (name == "temperate") {
        c.annualMeanC = 14.0; c.seasonalAmpK = 10.0; c.dailyAmpK = 6.0;
        c.description = "temperate (mid-latitude type): -2 to 30 C";
    } else if (name == "hot") {
        c.annualMeanC = 24.0; c.seasonalAmpK = 8.0; c.dailyAmpK = 8.0;
        c.description = "hot (hot-dry type): 8 to 40 C";
    } else {
        throw std::runtime_error("unknown climate " + name + " (cool, temperate, hot)");
    }
    return c;
}

} // namespace mf
