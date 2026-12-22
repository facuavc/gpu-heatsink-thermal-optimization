# GPU Heat Sink Thermal Optimization

**Thermal design, finite volume simulation and mass minimization for an NVIDIA GeForce RTX 5090**

MATLAB · Heat transfer · Finite Volume Method (FVM) · Engineering optimization

[Español](README.es.md) | [Full technical report (Spanish, PDF)](docs/technical-report-es.pdf) | [Model details](docs/model.md)

## Overview

This academic engineering project develops a two-stage methodology for selecting and optimizing a forced-air plate-fin cooling system for a GPU intended for AI computing. The design addresses a **575 W thermal load** and aims to keep the modeled GPU temperature at or below **85 °C**, with an assumed inlet air temperature of 35 °C.

Ten commercial Boyd/Aavid aluminum extrusion profiles are screened using the Teertstra et al. heat transfer correlation. The selected profile is then optimized with a custom coupled solid–air finite volume model in MATLAB, minimizing aluminum mass while retaining its modeled operating velocity range.

> **Main result:** a 21.71% reduction in heat sink mass per module, from 452.9 g to 354.6 g, with a predicted GPU temperature of 84.90 °C at the original profile's minimum operating channel velocity (5.413 m/s).

![Proposed thermal architecture: two heat sinks, vapor chamber and thermal interface](assets/thermal-architecture.jpeg)

*Proposed thermal architecture with two independent airflow paths, a copper vapor chamber and a liquid-metal thermal interface. Figure 1 of the project report.*

## Results

All values and figures below are taken from the final project report. They are numerical design predictions, not experimental measurements.

At a nominal mean channel velocity of 6 m/s, **Boyd_83250** was the only one of the ten commercial profiles that satisfied both the thermal design requirement and the model applicability criteria. The analytical selection model predicted a thermal resistance of 0.1416 K/W per module and a GPU temperature of 82.98 °C.

The following geometry comparison uses the FVM at the catalog profile's minimum operating velocity, **5.413 m/s** (report Tables 5–6).

| Parameter | Catalog | Optimized |
|---|---:|---:|
| Mass per heat sink | 452.9 g | **354.6 g** |
| Number of fins | 40 | 40 |
| Base thickness | 6.40 mm | **3.05 mm** |
| Fin height | 25.81 mm | 25.60 mm |
| Width × length | 101.22 × 105 mm | 101.22 × 105 mm |
| Thermal resistance per heat sink | 0.14864 K/W | 0.14829 K/W |
| GPU temperature | 85.00 °C | **84.90 °C** |
| Minimum channel velocity | 5.413 m/s | 5.391 m/s |
| Volume flow rate per module | 19.07 CFM | 18.91 CFM |
| Frictional pressure drop per module | 57.29 Pa | 57.35 Pa |

The two aluminum modules save **196.6 g** in total, excluding fans, vapor chamber, mounting and housing. Most of the savings come from reducing the base thickness—the model assumes an isothermal lower base surface supplied by the vapor chamber.

![Mass comparison at the original heat sink's minimum operating velocity](assets/mass-comparison.png)

*Figure 8: catalog and optimized module mass.*

![Solid temperature field and axial temperature profiles](assets/temperature-field.png)

*Figure 9: the optimized temperature field in the solid and the evolution of the bulk air, base and fin-tip temperatures.*

![Surface convective heat flux for the catalog and optimized designs](assets/convective-heat-flux.png)

*Figure 11: comparison of the convective heat flux distribution.*

## Engineering methodology

1. **Thermal architecture and resistance budget.** Model the TIM, vapor chamber and two heat sinks in parallel, with 287.5 W assigned to each module.
2. **Commercial profile selection.** Calculate effective thermal resistance using the Teertstra correlation, fin efficiency, a 1D equivalent axial air-heating reconstruction and applicability filters (Reynolds number, modified Reynolds number, aspect ratio and Biot number).
3. **Coupled finite volume model.** Discretize steady-state 2D conduction in the solid and couple it to the 1D bulk-air energy balance along each channel. Assemble a sparse linear system using thermal conductances at the control-volume faces.
4. **Geometry optimization.** Search base thickness and fin height; determine the minimum admissible integer number of fins from the cell thermal resistance. Keep the extrusion's fin thickness, spacing and cut length fixed.
5. **Numerical verification and sensitivity.** Compare against the global model and an analytical fin solution, refine the mesh, check energy conservation and evaluate the effect of channel velocity and geometric constraints.

![Comparison of GPU temperature versus mean channel velocity](assets/operating-range.png)

*Figure 12: the optimized profile maintains the catalog profile's modeled operating range over the analyzed velocities.*

### Verification reported in the study

- For the selected profile at 6 m/s, the global model and fine-grid FVM yield 0.141604 and 0.140103 K/W, respectively (1.06% difference).
- In the auxiliary fixed-air analytical test, the relative thermal-resistance error decreases from 0.01760% on the search mesh (720 solid volumes) to 0.001956% on the fine mesh (5,760 volumes), and to 0.000869% on the refined mesh (12,720 volumes).
- In the coupled optimized model, the search and fine meshes produce 0.1482888 and 0.1482870 K/W, respectively, a relative difference of approximately 0.00123%.
- The reported relative energy-balance residual is of the order of 10⁻¹² for the selected candidate.

These comparisons verify numerical consistency and agreement between models; they are not experimental validation.

## Repository structure

```text
gpu-heatsink-thermal-optimization/
├── README.md
├── README.es.md
├── CITATION.cff
├── matlab/
│   ├── Eleccion_disipador_Teertstra.m
│   ├── Optimizacion_peso_FVM_version2.m
│   └── catalogo_boyd.csv
├── assets/                  # Original report figures (Spanish labels)
├── docs/
│   ├── technical-report-es.pdf
│   └── model.md
└── results/                 # Tables transcribed from the final report
```

## Requirements and execution

- MATLAB (R2025b recommended).
- The scripts use built-in MATLAB tables, sparse matrices, linear algebra and plotting; no additional toolbox is indicated by the supplied source.
- Keep the catalog CSV next to both MATLAB scripts. Source comments and console output are in Spanish.

From the repository root in MATLAB:

```matlab
run('matlab/Eleccion_disipador_Teertstra.m')
run('matlab/Optimizacion_peso_FVM_version2.m')
```

The scripts independently read the catalog and save their outputs under `matlab/Resultados_Teertstra/` and `matlab/Resultados_FVM/`, each with a timestamped run directory. Outputs include CSV tables, MATLAB data and figures. The FVM exhaustive search and sensitivity analyses may take substantial computation time.

The supplied MATLAB sources are preserved; file names have been normalized for GitHub and the catalog path. Both scripts use the report's 85 °C design criterion. Some inherited comments/diagnostic labels use the original 90 °C terminology; the report distinguishes the operating design target (85 °C) from the reference limit (90 °C).

The published reference tables and plots are from the final report, not new simulation runs performed for this repository.

## Scope and limitations

- Steady state, constant material/fluid properties and idealized confined parallel channels; two heat sinks receive equal thermal loads.
- All 575 W is assigned to the die as a conservative modeling assumption.
- The vapor chamber is modeled with an equivalent thermal resistance and an isothermal lower base boundary for each aluminum module.
- The Teertstra-derived local-bulk-referenced convection coefficient is a uniform equivalent coefficient, not a resolved local convection field or CFD solution.
- The optimized design has only 0.10 °C of nominal margin relative to the 85 °C objective. The report recommends verifying thermal spreading/contact, mechanical integrity, manufacturing tolerances, complete pressure losses and the fan operating point before hardware implementation.
- The estimated pressure drop accounts for developed laminar friction only, not local losses or inlet/outlet effects. No physical prototype or experimental performance is claimed.
- The optimum is the minimum found in the discrete geometric search and model domain, not a universal optimum.

## References

- P. Teertstra, M. M. Yovanovich, J. R. Culham and T. Lemczyk, *Analytical Forced Convection Modeling of Plate Fin Heat Sinks*, IEEE SEMI-THERM XV, 1999, pp. 34–41.
- Boyd/Aavid, [Aluminum Extrusion Selection Guide](https://www.mouser.com/datasheet/2/2/Boyd_Aluminum_Extrusion_Selection_Guide-2307514.pdf).
- NVIDIA, [GeForce RTX 5090 specifications](https://www.nvidia.com/en-us/geforce/graphics-cards/50-series/rtx-5090/).
- J. P. Holman, *Heat Transfer*, 10th ed., McGraw-Hill, 2010.

See the [full report](docs/technical-report-es.pdf) for the complete bibliography.

## Authors

Group academic project — **Termofluidos II (30.48)**, Instituto Tecnológico de Buenos Aires (ITBA), December 2026.

- [Facundo Aguilera Van Cauwlaert](https://github.com/facuavc)
- Martín Alemañy
- María del Pilar Scigliano

Instructors: Ing. Patricio Hernán Pedreira and Dr. Roberto Eduardo Vieytes.

The work is presented as a group project. The code, report, plots and catalog data are attributed to their respective authors and sources. No open-source license is asserted pending agreement from the authors.
