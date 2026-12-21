# Ground freezing: energy demand and freezing-front advance in saturated soil

A small, self-contained model of two questions that matter for artificial ground
freezing (AGF) used to support underground mining:

1. **How much energy must be removed to freeze a volume of water-saturated ground?**
2. **How fast does a freezing front advance from a cold boundary into saturated ground?**

Author: Kezia Quarm (B.Tech Petroleum Engineering, Takoradi Technical University).
Built with Claude (an AI assistant); the equations, assumptions and results are
documented below so they can be checked line by line.

## Why this project

AGF freezes water-bearing ground to make it strong and watertight around shafts and
tunnels. It is energy intensive: published work on AGF for underground mines notes
the large economic and environmental cost of the refrigeration systems normally used
(Zueter et al., 2024, *International Journal of Mining Science and Technology*
34(5), 643-654, doi:10.1016/j.ijmst.2024.04.010). Two physical facts drive that cost:
most of the energy goes into the **latent heat** of the pore water, and the front
slows as the frozen zone thickens because heat must be conducted through it.

My background is petroleum engineering. My undergraduate project reviewed natural
gas utilisation in Ghana: energy supply and demand, flaring and emissions,
infrastructure limits and hydrate formation as a pipeline risk (a low-temperature phase change that
blocks flow). This project applies the same energy-and-phase-change thinking, plus
the thermodynamics and numerical methods from my coursework, to a ground-freezing
problem.

## What is in the model

**Part 1: energy to freeze 1 m3 of saturated ground** (`energy_per_m3`)

E = C_u (T_0 - T_f) + n rho_w L + C_f (T_f - T_final)

sensible heat of the unfrozen soil + latent heat of the pore water + sensible heat of
the frozen soil. Output: `results/energy_to_freeze.csv`.

**Part 2: 1D freezing front**

- *Numerical:* enthalpy-method finite differences (explicit, harmonic-mean
  conductivity at cell faces, fixed-temperature boundary at x = 0, insulated far end).
- *Analytical check:* the classical one-phase Stefan (Neumann) solution,
  s(t) = 2 lambda sqrt(alpha_f t), with lambda exp(lambda^2) erf(lambda) = Ste / sqrt(pi) and
  Ste = C_f (T_f - T_s) / L_v.
- *Checks run by the script:* agreement with the analytical front, grid
  convergence, and an energy balance (energy removed at the boundary equals the energy
  stored in the final temperature profile).

Run it with `pip install -r requirements.txt` then `python freezing_model.py`.
Everything in `results/` is regenerated (about a minute).

## Results (boundary at -20 C, soil initially at 0 C, 90 days)

| Check | Result |
|---|---|
| Stefan number | 0.359 |
| Front after 7 / 30 / 60 / 90 days (analytical) | 0.695 / 1.438 / 2.034 / 2.491 m |
| Front after 7 / 30 / 60 / 90 days (numerical, dx = 5 mm) | 0.694 / 1.438 / 2.034 / 2.491 m |
| Error at 90 days, dx = 40 / 20 / 10 / 5 mm | 0.14 / 0.07 / 0.03 / 0.02 % |
| Energy balance | boundary history and final profile agree (342.1 MJ per m2 of boundary) |
| Energy to freeze 1 m3, +5 C to -10 C | 152 MJ (42 kWh); latent heat is 77 % of it |

Figures: `results/front_vs_time.png`, `results/temperature_profile.png`,
`results/convergence.png`.

What the numbers say: the front advances roughly with the square root of time
(about 0.7 m in the first week but only about 0.45 m more between day 60 and day 90),
and latent heat of the pore water dominates the energy needed. Cooling the soil
further below freezing adds sensible heat but does not change the latent part, so
the share of latent heat falls as the target temperature gets colder.

## Assumptions and limits (please read)

- 1D, constant properties in each phase; all pore water freezes at exactly 0 C (no
  unfrozen water content); no groundwater flow; no heave or mechanics.
- Property values are typical textbook-range numbers for saturated sand
  (porosity 0.35, k_u = 2.0 and k_f = 2.6 W/m/K, C_u = 2.9 and C_f = 2.1 MJ/m3/K).
  They are **illustrative, not site data**. Real design needs measured properties.
- The analytical comparison uses the one-phase case (soil initially at the freezing
  temperature). Soil warmer than 0 C is supported by the solver but has no analytical
  check here.
- This is a teaching-scale model. It is not a substitute for 2D/3D multiphysics
  simulation (CFD or finite element), which I have not done.

## Possible extensions

- Radial geometry around a single freeze pipe, then a ring of pipes
- Unfrozen water content and soil-specific freezing curves
- Effect of groundwater flow on closure of the frozen wall
- Energy per tonne of ore, or per metre of shaft, for different freezing designs
