#pragma once
#include "system/CoolingPlant.hpp"

#include <string>
#include <vector>

namespace mf {

/// Synthetic outdoor climate: a seasonal and a daily cosine around an annual mean. The presets are
/// illustrative climate types, not data for any named city.
///   T(day d, hour h) = mean - A_season cos(2 pi (d - coldestDay) / 365) - A_day cos(2 pi (h - 5) / 24)
/// so the coldest hour of each day is 05:00 and the warmest 17:00.
struct ClimatePreset {
    std::string name, description;
    double annualMeanC = 14.0;
    double seasonalAmpK = 10.0;
    double dailyAmpK = 6.0;
    int coldestDay = 15;          ///< day of year with the lowest daily mean (mid-January)

    double at(int day, double hour) const;
    std::vector<double> hourlyYear() const;          ///< 8760 hourly temperatures
    /// The hottest day as a daily sine for CoolingPlant (time 0 = midnight).
    WeatherParams hottestDay() const;
    double maxC() const { return annualMeanC + seasonalAmpK + dailyAmpK; }
    double minC() const { return annualMeanC - seasonalAmpK - dailyAmpK; }
};

/// HVAC bin method: hours of the year in bins of `width` K, centred on multiples of `width`.
struct TemperatureBin { double centerC; double hours; };
std::vector<TemperatureBin> binHours(const std::vector<double>& hourly, double width = 1.0);

ClimatePreset climatePreset(const std::string& name); ///< "cool", "temperate", "hot"
std::vector<std::string> climateNames();

} // namespace mf
