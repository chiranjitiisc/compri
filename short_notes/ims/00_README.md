# IMS: Short Notes (syllabus only)

There is one file per syllabus topic. Each file has: **what problem we are solving**, the key results (boxed), **derivations**, the algorithm, and **exam points**. Where your handwritten notes contain a typo, a ⚠ line gives the correct form.

**Start with [Symbols and terms](00_symbols_and_terms.md).** It covers probability vs probability density, the symbols that have more than one meaning ($\rho$, $f$, $\alpha$, $Q$, $\mu$, ...), and a glossary for every note.

| # | Topic | Main source in `ims/` |
|---|---|---|
| 01 | [Force fields](01_force_fields.md) | lec_02, lec_03, lec_07, lec_11; Intermolecular Forces slides |
| 02 | [Periodic boundary conditions](02_periodic_boundary_conditions.md) | lec_03 |
| 03 | [Minimum image convention](03_minimum_image_convention.md) | lec_03 |
| 04 | [Long-range corrections](04_long_range_corrections.md) | lec_03, lec_15 slides |
| 05 | [Monte Carlo integration](05_monte_carlo_integration.md) | lec_04 |
| 06 | [Importance sampling](06_importance_sampling.md) | lec_04 |
| 07 | [Markov chains](07_markov_chains.md) | lec_05 |
| 08 | [Metropolis algorithm](08_metropolis_algorithm.md) | lec_05 |
| 09 | [NVT, NPT and GCMC (μVT) Monte Carlo](09_nvt_npt_monte_carlo.md): partition function → probability → detailed balance → acceptance | lec_06, lec_08, lec_10 |
| 10 | [Pressure calculation](10_pressure_calculation.md) | lec_06 |
| 11 | [Radial distribution function](11_radial_distribution_function.md) | lec_15 slides |
| 12 | [Verlet algorithm (+ leap-frog)](12_verlet_algorithm.md) | lec_11 |
| 13 | [Velocity-Verlet algorithm](13_velocity_verlet_algorithm.md) | lec_11, lec_13 |
| 14 | [Thermostats](14_thermostats.md) | lec_13 |
| 15 | [Barostats](15_barostats.md) | lec_14 |
| 16 | [Ewald summation](16_ewald_summation.md) | lec_15 slides |

## Left out (in your notes but not in the IMS syllabus)
- Lec 6: Widom test-particle insertion (chemical potential)
- Lec 9: block averaging and error estimation
- Lec 12: transport coefficients (MSD, VACF, Green–Kubo). These are in the **Stat Thermo** syllabus; see `stat_thermo/` notes 12–15.
- Lec 15: PME and cell-multipole details beyond the cost comparison

## Suggested revision order
Setup (01–04) → Monte Carlo (05–09) → measuring things (10–11) → MD (12–15) → Ewald (16).

*Math is written in LaTeX (`$...$`). It renders in VS Code's Markdown preview, Obsidian and Typora.*
