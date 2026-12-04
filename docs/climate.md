# Outdoor climate: microfluidic GPUs vs conventional GPU cold plates

Two simulations with the same outdoor-temperature physics. They differ only in how the GPUs are cooled:

| | Microfluidic | Conventional |
|---|---|---|
| GPU cooler | Silicon microchannels etched into the die (50 × 200 × 500 µm) | Copper cold plate on a lidded package, through TIM |
| Config | [`configs/plant_baseline.json`](../configs/plant_baseline.json) | [`configs/plant_coldplate.json`](../configs/plant_coldplate.json) |
| Rack, flow (12 L/min), CPU cold plates, air group | same | same |
| CDU, facility loop, outdoor dry cooler, trim chiller | same | same |

![Climate comparison](report/fig16_climate_compare.png)

## How outdoor temperature reaches the GPUs

```
outdoor air ─(dry cooler approach)→ facility water ─(CDU approach)→ coolant supply ─(chip resistance)→ hottest GPU cell
                     └── trim chiller makes up the difference when the air is too warm (COP falls as the air warms)
```

1. **Heat-rejection chain.** A dry cooler can only bring the coolant down to outdoor air plus its own approach and the CDU's. When the air is warmer than that, the trim chiller has to run (chiller allowed). Otherwise the coolant supply rises with the air (dry cooler only).
2. **Allowable supply temperature.** For each system, the warmest coolant that keeps its hottest GPU at **80 °C** (5 K below the limit) at full load. It is found by bisection and becomes the plant setpoint.
   - Microfluidic: **33.4 °C**. The hottest GPU reaches 81.7 °C with 35 °C coolant.
   - Cold plate: **22.8 °C**. The hottest GPU reaches 93.2 °C with 35 °C coolant.

   The 11 K difference comes from the TIM and lid between the die and the coolant. The microchannels put the coolant inside the silicon.
3. **GPU leakage** rises with silicon temperature: P = P(u) − 30 W + 30 W · exp(0.017 (T̄_si − 60 °C)). Warmer coolant therefore also raises IT power.
4. **Thermal throttling.** When the hottest cell passes 85 °C, the GPU lowers its activity cap (DVFS) until it is back at 85 °C. It recovers once the cell is 2 K below the limit. The work it could not do is reported as lost throughput.

## Climates and method

Synthetic years: T(day, hour) = mean − A_season · cos(2π(d − 15)/365) − A_day · cos(2π(h − 5)/24). These are illustrative climate types, not data for any city.

| Preset | Annual mean | Seasonal ± | Daily ± | Range |
|---|---|---|---|---|
| `cool` | 8 °C | 9 K | 5 K | −6 to 22 °C |
| `temperate` | 14 °C | 10 K | 6 K | −2 to 30 °C |
| `hot` | 24 °C | 8 K | 8 K | 8 to 40 °C |

**Annual energy uses the HVAC bin method:**
- the 8760 hourly temperatures are grouped into 1 K bins;
- each bin is solved once to steady state (rack, plant, leakage and throttling coupled);
- results are weighted by the hours in the bin.

This is valid because the plant's thermal time constants (minutes) are much shorter than an hour. The **hottest day** of the hot climate is also run over time (30 s steps): thermal mass, fan and chiller control, and the throttle controller.

Each case runs with the chiller **allowed** (the climate costs electricity) and **off** (dry cooler only: the climate costs throughput). Neither evaporates water.

## Results (full load all year, 8 servers)

| Climate | System | Cooling kWh/yr (chiller allowed) | Chiller hours | pPUE | Throttled h/yr (no chiller) | GPU work lost (no chiller) |
|---|---|---|---|---|---|---|
| cool | microfluidic | 497 | 0 | 1.0071 | 0 | 0.00 % |
| cool | cold plate | 1627 | 1284 | 1.0230 | 328 | 0.03 % |
| temperate | microfluidic | 920 | 476 | 1.0131 | 0 | 0.00 % |
| temperate | cold plate | 3711 | 3580 | 1.0526 | 2096 | 1.84 % |
| hot | microfluidic | 3048 | 2844 | 1.0433 | 1516 | 1.67 % |
| hot | cold plate | 7986 | 7028 | 1.1131 | 5904 | 9.79 % |

**Steady state vs outdoor air:**
- With the chiller allowed, the chiller starts at about 17 °C outdoors for cold plates and about 28 °C for microfluidic GPUs.
- With the dry cooler only, cold-plate GPUs start throttling at about 21 °C outdoors and microfluidic GPUs at about 33 °C. At 40 °C, throughput is 62 % vs 81 %.

**Hottest day (24 to 40 °C):**

| | Microfluidic | Cold plate |
|---|---|---|
| Cooling energy, chiller allowed | 16.8 kWh | 31.9 kWh |
| Lowest throughput, dry cooler only | 81 % | 63 % |
| GPU time lost, dry cooler only | 6.8 % | 23.1 % |

The cold-plate GPUs are throttled even overnight, because 24 °C air is already warmer than their 22.8 °C design coolant.

**Leakage** (hot climate, chiller allowed): 4313 kWh/yr for cold plates vs 4006 kWh/yr for microfluidic GPUs. At the same peak temperature, the cold-plate die is hotter on average.

**What it means:** a GPU cooler that tolerates warmer coolant widens the range of weather the dry cooler alone can handle. In every climate, the microfluidic rack needs the chiller for fewer hours (none at all in the cool climate) and loses less work when there is no chiller.

## Assumptions and sensitivity

- **Cold-plate stack (ASSUMED):** TIM1 + lid + TIM2 lumped as 0.12 cm²K/W, 3 mm copper base, fin-side 22 W/K at 0.5 L/min (∝ Q^0.5), 8 kPa. It was chosen so the area-specific junction-to-coolant resistance (≈ 0.4 cm²K/W) matches liquid-cooled data-center GPUs (≈ 0.05 K/W for a 700 W, ≈ 8 cm² die).
  - A better cold plate (thin bare-die TIM, larger fin area) raises its allowable supply temperature and narrows the gap.
  - A worse one widens it.
  - Change `cold_plate` in `configs/plant_coldplate.json`, or pass another file with `--coldplate-config`.
- **Same flow** (0.5 L/min per GPU) for both, so only the cooler differs. A real cold-plate system might run more flow to offset its higher resistance, at a pumping cost.
- **Leakage and throttling parameters** are generic CMOS-like assumptions ([parameters.md](parameters.md) §2b). Turn them off with `--leakage off` and `--throttle off`.
- **Air-cooled group:** the 1.6 kW of air-cooled components is outside this comparison. The room air system is not modelled.

## Running it

```bash
./build/mfsim climate-compare
```

```bash
./build/mfsim climate-compare --climates hot --chiller off --day hot --load 0.8
```

```bash
./build/mfsim climate-sweep --config configs/plant_coldplate.json
```

```bash
./build/mfsim_viewer --config configs/plant_coldplate.json --scene server --outdoor 35 --gpu-realism on
```

**Viewer controls:**
- **GPU cooling** switches between microfluidic and cold plate, rebuilding the rack with the same settings.
- **Leakage + throttle** turns the GPU realism on.
- **Set design supply** finds the warmest coolant for an 80 °C GPU and makes it the setpoint.
- The readouts show GPU leakage, throughput and the number of throttled GPUs.

Outputs go to `results/climate_compare/`:
- `design.csv`;
- `bins.csv` (per outdoor temperature);
- `annual.csv` (per climate);
- `day_<system>_chiller_<on|off>.csv`.

| Cold-plate GPUs at 35 °C outdoors (throttled, 84 %) | Microfluidic GPUs, same conditions |
|---|---|
| ![Cold plate](screenshots/climate_coldplate.png) | ![Microfluidic](screenshots/climate_microfluidic.png) |
