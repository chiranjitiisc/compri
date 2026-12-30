# Statistical Thermodynamics: Short Notes (syllabus only)

There is one file per syllabus topic. Each file has: **what problem we are solving**, the key results (boxed), **derivations**, and **exam points**. Where the lecture notes contain a typo, a ⚠ line gives the correct form.

| # | Topic | Main source |
|---|---|---|
| 01 | [Lagrangian and Hamiltonian forms](01_lagrangian_and_hamiltonian_forms.md) | Stat_Thermo/lec_01 (Topic 1); IMS lec_13 |
| 02 | [Hamilton's equations (+ phase space, Liouville)](02_hamiltons_equations.md) | Stat_Thermo/lec_01 |
| 03 | [Conservation laws](03_conservation_laws.md) | Stat_Thermo/lec_01 |
| 04 | [Ensembles and thermodynamics: overview](04_ensembles_overview.md) | Stat_Thermo/lec_02 (Ensembles notes); IMS lec_01 |
| 05 | [NVT: canonical](05_nvt_canonical_ensemble.md) | Stat_Thermo/lec_02 |
| 06 | [μVT: grand canonical](06_muvt_grand_canonical_ensemble.md) | Stat_Thermo/lec_02 |
| 07 | [NPT: isothermal–isobaric](07_npt_isothermal_isobaric_ensemble.md) | Stat_Thermo/lec_02 |
| 08 | [NVE: microcanonical](08_nve_microcanonical_ensemble.md) | Stat_Thermo/lec_02 |
| 09 | [Radial distribution function g(r)](09_radial_distribution_function.md) | Stat_Thermo/lec_03 |
| 10 | [Coordination number](10_coordination_number.md) | Stat_Thermo/lec_03 |
| 11 | [Energy and pressure from g(r)](11_energy_and_pressure_from_gr.md) | Stat_Thermo/lec_03 |
| 12 | [Autocorrelation functions](12_autocorrelation_functions.md) | IMS lec_12 |
| 13 | [Velocity autocorrelation function (VACF)](13_velocity_autocorrelation_function.md) | IMS lec_12 |
| 14 | [MSD and the Einstein relation](14_msd_and_einstein_relation.md) | IMS lec_12 |
| 15 | [Green–Kubo relation for diffusion](15_green_kubo_diffusion.md) | IMS lec_12 |

## Left out (in the folder but not in the syllabus)
- Intermolecular forces (CH236 lecture PDF and slides, Maitland book chapter): multipole expansion and potentials
- Talbot 1984 paper (MD of N₂ on graphite)
- Ideal-system examples (rotor, Einstein crystal, adsorption) are mentioned only briefly inside note 05

## How the topics connect
Mechanics gives $H(q,p)$ (01–03) → ensembles weight microstates by $e^{-\beta H}$ (04–08) → structure from $g(r)$ gives $E$ and $P$ (09–11) → dynamics from time correlations gives $D$ (12–15).

*Math is written in LaTeX (`$...$`). It renders in VS Code's Markdown preview, Obsidian and Typora.*
