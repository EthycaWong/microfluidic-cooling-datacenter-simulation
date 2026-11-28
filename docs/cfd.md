# Navier–Stokes and energy equations: what the simulation solves

## Two levels of fluid physics

| Level | Where | Equations | Why |
|---|---|---|---|
| **Reduced-order** (runs the rack, plant and ML co-simulation) | `src/core/thermal`, `hydraulics`, `system` | Energy equation as a finite-volume network (silicon conduction + coolant advection, implicit, energy conserved to about 1e-8 W). Momentum as 1-D pressure balances, with Δp from laminar duct correlations (Shah & London f·Re, Hagenbach K∞) and heat transfer from Nusselt correlations. | Fast enough to run 24 chips, 8 servers and the cooling plant for a simulated day. |
| **First-principles CFD** (verifies the reduced model, and supports boundary-driven studies) | `src/core/cfd` | Full 2-D incompressible Navier–Stokes + energy with Boussinesq buoyancy. Fully developed Navier–Stokes + energy on the duct cross-section. | Shows that the correlations above are what the governing equations give for this geometry. |

The Shah & London correlations are not empirical guesses: they are tabulated solutions of the laminar Navier–Stokes and energy equations for rectangular ducts. `mfsim cfd --case duct` re-derives them for the actual 200 × 500 µm channel:

| Quantity | Navier–Stokes (64 × 160 cells) | Chip model (correlation) | Difference |
|---|---|---|---|
| Fanning f·Re | 16.359 | 16.377 | −0.1 % |
| Nu, three heated walls (H1) | 4.925 | 4.893 | +0.65 % |

## The equations (2-D solver)

```
∂u/∂t + (u·∇)u = −∇p/ρ + ν ∇²u − β (T − T_ref) g      momentum (Boussinesq)
∇·u = 0                                                mass (incompressible)
∂T/∂t + u·∇T = α ∇²T                                   energy
```

Here u = (u, v) is velocity, p pressure, T temperature, ν kinematic viscosity, α thermal diffusivity, β thermal expansion and g gravity.

**Method:**
- finite volumes on a **staggered (MAC) grid**: pressure and temperature at cell centres, u on vertical faces, v on horizontal faces;
- **Chorin projection**: an explicit momentum predictor with donor-cell / central blending for convection, then a pressure Poisson equation solved by Jacobi-preconditioned conjugate gradients, then a velocity correction, so ∇·u ≈ 0 to round-off (about 1e-7 to 1e-5 s⁻¹);
- **adaptive time step**: τ × min(CFL, viscous and thermal diffusion limits).

## Boundary conditions (all editable, live)

Each of the four walls has two independent settings.

**Velocity:**
- `Wall`: both components prescribed. The default is **u = v = 0** (no-slip, at rest). A tangential value gives a moving wall (lid-driven flow). A normal value gives an inflow, uniform or parabolic.
- `Outflow`: zero gradient, pressure fixed at 0. The outflow velocity comes from the pressure projection, so mass in = mass out exactly.

**Temperature:**
- **fixed temperature**: a hot or cold wall;
- **fixed heat flux**: q, where q = 0 is insulated.

How to change them:
- **Viewer** (CFD scene, key 5): pick Left, Right, Bottom or Top, then set *Wall u*, *Wall v*, *Hot / Cold / Insulated*, *Wall T* or *Outflow*. Changes act on the running flow.
- **Command line:** `--left-u`, `--left-v`, `--left-T`, `--left-q`, `--left-insulated`, `--left-outflow` (and the same for `right`, `bottom`, `top`).

## Ready-made cases (`mfsim cfd --case …`)

| Case | Boundaries | Benchmark / purpose | Result |
|---|---|---|---|
| `lid-cavity` | lid u = 1, other walls u = v = 0 | Ghia, Ghia & Shin (1982), Re = 100 | centreline velocity within 0.005 of the lid speed |
| `heated-cavity` | hot left (T = 1), cold right (T = 0), insulated top and bottom, all walls u = v = 0 | de Vahl Davis (1983) | Nu 2.252 vs 2.243 (Ra 1e4); 4.575 vs 4.519 (Ra 1e5), 64 × 64 grid |
| `rayleigh-benard` | hot floor, cold lid, insulated sides, all walls at rest | onset of convection near Ra ≈ 1708 | Nu = 1.00 at Ra 1e3; 1.46 at 3e3; 3.91 at 1e5 |
| `mixed-convection` | cold lid moving at u = 1 over a hot floor | shear plus buoyancy | — |
| `poiseuille` | uniform cold inflow, outflow, hot plates | analytic dp/dx = −12 μU/h², u_max = 1.5 U | pressure gradient within 0.3 %; with a parabolic inlet the whole drop is viscous and equals 12μUL/h² within 1 % |
| `microchannel` | water at 1.67 m/s and 35 °C into the 200 µm gap between silicon ribs held at 65 °C (real water properties) | thermal entrance in the actual channel | the local Nu stays above the fully developed 7.54 over all 20 mm, as the chip model assumes |
| `duct` | fully developed flow in the 200 × 500 µm cross-section | Shah & London | see the table above |

```bash
./build/mfsim cfd --case heated-cavity --value 1e5 --n 64
```

```bash
./build/mfsim cfd --case lid-cavity --value 400 --top-u -1 --bottom-T 1 --top-T 0
```

```bash
./build/mfsim cfd --case microchannel --value 1.0 --bottom-insulated
```

Every run writes `fields.csv` (x, y, u, v, p, T) and `streamfunction.csv`. The microchannel and channel cases also write `along_flow.csv`: pressure, bulk temperature and local Nu along the flow.

## Pumping power and the viscous share of the pressure drop

For channel flows (inflow on the left, outflow on the right) the solver computes the cost of pushing the fluid through, from two independent integrals, and splits the pressure drop by cause:

```
pumping power   W = ∫ p u dy |in − ∫ p u dy |out                 (pressure work, Δp·Q)
dissipation     Φ = ∫∫ μ [ 2u_x² + 2v_y² + (u_y + v_x)² ] dA      (friction turning work into heat)
energy balance  W + ½ρ∫u³dy |in − ½ρ∫u³dy |out = Φ
momentum        Δp·h = ∫ τ_wall dx  +  (ρ∫u²dy |out − ρ∫u²dy |in)
                       └ viscous ┘     └──────── inertial ────────┘
```

The inlet pressure is extrapolated to the inlet face; the outflow face is at p = 0. 2-D results are per metre of depth: the microchannel case multiplies by the 500 µm etched depth for one channel and by 50 for one GPU.

| Microchannel, water, 0.5 L/min per GPU (Re_Dh 1014) | Value |
|---|---|
| Pressure drop | 7.35 kPa (fully developed plates alone: 6.53 kPa) |
| Viscous (wall friction) / inertial share | **93 % / 7 %** |
| Pumping power | 1.23 mW per channel, **0.061 W per GPU** |
| Mechanical energy balance error | 0.4 % (1e-5 for fully developed Poiseuille) |

**The flow is viscosity dominated.** The inertial 7 % is the momentum needed to reshape the flat inlet profile into a parabola over the first few millimetres. The reduced chip model's 3-D duct gives 13.5 kPa and 0.11 W per GPU, because it also includes friction on the channel floor and cover (the 2-D slice treats the gap as infinitely deep) and the header losses.

`mfsim cfd-viscosity` changes only the viscosity, at fixed flow:

| μ multiplier | Re_Dh | Δp (kPa) | viscous share | pumping, W per GPU | heat into water, W per GPU (walls at 65 °C) |
|---|---|---|---|---|---|
| 1 | 1014 | 7.35 | 93.1 % | 0.061 | 411 |
| 2 | 507 | 13.78 | 96.3 % | 0.115 | 403 |
| 4 | 253 | 26.64 | 98.2 % | 0.222 | 399 |

Pumping power follows viscosity almost one-for-one: 3.6× at 4× μ, slightly less than 4× because the inertial part and the developing-flow excess do not scale with μ. Heat transfer changes by only −3 %, because at fixed flow Re·Pr does not contain μ. This is the channel-level version of the rack result in [parameters.md](parameters.md): viscosity costs pumping energy, not cooling performance, as long as the pump delivers the flow.

```bash
./build/mfsim cfd --case microchannel
```

**Glycol mixtures** (`--coolants water,PG25,PG40,EG25`): real properties at 40 °C, same flow, multiplier 1×:

| Coolant | μ (mPa·s) | Pr | Re_Dh | Δp (kPa) | viscous share | pumping, W per GPU | heat, W per GPU |
|---|---|---|---|---|---|---|---|
| water | 0.65 | 4.3 | 1014 | 7.35 | 93.1 % | 0.061 | 411 |
| EG25 | 1.20 | 9.2 | 570 | 12.77 | 95.9 % | 0.106 | 343 |
| PG25 | 1.38 | 11.3 | 488 | 14.55 | 96.5 % | 0.121 | 338 |
| PG40 | 2.20 | 20.2 | 309 | 22.62 | 97.7 % | 0.189 | 299 |

Comparing each glycol with water whose viscosity alone is raised to the same value separates the two effects:
- **Pumping: a viscosity effect.** PG25 is 2.1× as viscous as water and needs 2.0× the pumping power. Water made equally viscous also needs 2.0×. All glycol points sit on the water-viscosity line.
- **Heat: not a viscosity effect.** PG25 takes 18 % less heat from the walls than water. Water made equally viscous loses only 2 %. The rest comes from glycol's lower thermal conductivity and heat capacity.
- Every glycol case is more than 95 % viscous, so the pressure drop is set almost entirely by wall friction.

With glycols at 2× and 4× their own viscosity (for example a cold start), pumping keeps scaling with μ and heat keeps falling only by 1–2 %. PG40 at 4× reaches Re_Dh 77, 87.5 kPa and 0.73 W per GPU.

```bash
./build/mfsim cfd-viscosity --scales 1,2,4
```

```bash
./build/mfsim cfd-viscosity --coolants water,PG25,PG40,EG25 --scales 1,2,4
```

The viewer's CFD scene shows the same quantities live for the microchannel and Poiseuille cases.

![Pumping power in the viewer](screenshots/cfd_pumping.png)

## The CNN workload on the Navier–Stokes solver

The recorded PyTorch job ([ml_workload.md](ml_workload.md)) also drives this solver, through `mfsim cfd-job` and the viewer's CFD scene ("Drive walls with the CNN job"):

1. **Activity → power.** Device activity u(t) sets the GPU power, P = 60 + u (300 − 60) W.
2. **Power → wall heat flux.** One channel's share, P / 50, enters the water through the two silicon rib walls of the microchannel slice: q = P / (50 × 2 × L × depth), about 3 × 10⁵ W/m² at full load. It is shaped along the flow by the GPU's power map for the channel that crosses the hotspot.
3. **Flow.** The velocity field is solved once with the full Navier–Stokes equations. Buoyancy is negligible in this forced flow, so the flow does not depend on temperature.
4. **Energy.** The energy equation is then marched with an implicit (backward-Euler, upwind) step on that flow, 0.05 s per step through the whole job. It is unconditionally stable, so the 173 s job takes about 4 s instead of millions of explicit steps.
5. **Comparison.** The reduced chip model follows the same trace with the same coolant and flow.

| Peak during training (8-epoch job, 0.5 L/min) | Water | PG25 |
|---|---|---|
| Hottest rib wall, Navier–Stokes | 83.1 °C | **92.8 °C** |
| Hottest silicon, chip model | 81.7 °C | 88.9 °C |
| Training-phase mean wall temperature (NS) | 63.0 °C | 68.7 °C |
| Energy into / out of the channel over the job | 948.96 / 948.96 J | 948.96 / 948.96 J |

The two independent models agree within a few kelvin, and both put PG25 above the 85 °C limit at this flow.

```bash
./build/mfsim cfd-job --config configs/plant_baseline.json --coolants water,PG25 --snapshot-at 65
```

```bash
./build/mfsim_viewer --scene cfd --cfd-job on --job-speed 3
```

## Limits

- **2-D and laminar.** The real channel is 3-D: the slice shows the gap between two ribs and leaves out the floor and the cover. The fully developed duct solve covers the 3-D cross-section, but not entrance effects together with it.
- **Explicit time stepping.** Steady-state runs on very thin channels take tens of seconds.
- **Constant properties** within a CFD run (Boussinesq): density varies only in the buoyancy term.
