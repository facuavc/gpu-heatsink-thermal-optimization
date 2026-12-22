# Technical model

[Back to the README](../README.md) · [Original report in Spanish](technical-report-es.pdf)

This document summarizes the methodology and numerical results reported in the submitted academic work.

## 1. Design inputs and resistance network

| Input | Value |
|---|---:|
| Total thermal power, assigned to die | 575 W |
| Identical parallel heat sinks | 2 |
| Heat per module | 287.5 W |
| Inlet air temperature | 35 °C |
| Reference GPU limit | 90 °C |
| GPU design target | 85 °C |
| GPU die area | 750 mm² |
| Module cut length | 105 mm |
| Maximum module width / height | 137 / 80 mm |
| Aluminum 6063-T5 thermal conductivity | 209 W/(m·K) |
| Aluminum density | 2700 kg/m³ |
| Air thermal conductivity | 0.0289 W/(m·K) |
| Air kinematic viscosity | 19.30 × 10⁻⁶ m²/s |
| Air Prandtl number | 0.700 |
| Air density | 1.049 kg/m³ |
| Air specific heat | 1008 J/(kg·K) |

The report adopts constant air properties at a reference film temperature of 62.5 °C. The thermal path includes a liquid-metal TIM, an equivalent copper vapor chamber resistance, and two modules in parallel.

$$
R_{\mathrm{total}}=R_{\mathrm{TIM}}+R_{\mathrm{VC}}+\frac{R_{\mathrm{sink}}}{2}
$$

The allowed module thermal resistance follows from the 85 °C target:

$$
R_{\mathrm{req}}=2\left(\frac{85-35}{575}-R_{\mathrm{TIM}}-R_{\mathrm{VC}}\right)=0.14864\;\mathrm{K/W}
$$

The report models the TIM and vapor chamber resistances as 0.000913 and 0.011723 K/W, respectively.

## 2. Analytical selection (Part 1)

For an extrusion with fin thickness $t_f$, fin height $H_f$, width $W$, cut length $L$, base thickness $t_b$, and $N$ fins:

$$
s=\frac{W-Nt_f}{N-1}, \quad D_h=\frac{2sH_f}{s+H_f}, \quad A_f=2LH_f(N-1).
$$

Teertstra's composite Nusselt correlation combines developed and developing flow limits, using modified Reynolds number $Re^*=us^2/(\nu L)$ and air Prandtl number $Pr$.

$$
Nu_{fd}=\frac{Re^*Pr}{2},\qquad Nu_{dev}=0.664\sqrt{Re^*}Pr^{1/3}\sqrt{1+\frac{3.65}{\sqrt{Re^*}}}
$$

$$
Nu_i=(Nu_{fd}^{-3}+Nu_{dev}^{-3})^{-1/3},\qquad h_g=\frac{k_{air}Nu_i}{s}.
$$

The global coefficient is referenced to the inlet air temperature. The global model incorporates the fin efficiency $\eta_f$ and base conduction:

$$
R_{\mathrm{sink}}=\frac{t_b}{k_mWL}+\frac{1}{\eta_f h_g A_f}.
$$

The axial bulk-air temperature is reconstructed through an equivalent effectiveness–NTU model; it is not a local heat transfer correlation. No additional air-heating resistance is added to the thermal network, since the global correlation already incorporates that effect.

The adopted applicability filters are $Re_{D_h}<2300$, $0.1\le Re^*\le100$, $s/H_f\le0.20$, and $Bi<0.1$, with physical effectiveness and geometry checks. The hydraulic Reynolds and aspect-ratio cutoffs are engineering screening assumptions. The estimated pressure drop uses the fully developed laminar parallel-plate Darcy friction expression $f_D=96/Re_{D_h}$.

![Catalog selection results](../assets/catalog-selection.png)

*Figure 5 from the report: thermal resistance versus velocity and thermal resistance versus mass at nominal velocity.*

## 3. Coupled FVM (Part 2)

One repeating cell represents one active channel: an entire fin with two convective faces and a base strip of width $t_f+s$. A module has $N-1$ identical active cells in parallel. The solid model resolves conduction in the longitudinal and height directions; the temperature gradient across the fin thickness is neglected under the adopted Biot criterion.

The ideal-fin form of the global correlation is converted to an equivalent local-bulk-air-referenced coefficient with $\varepsilon_i=h_g A_f/C$, $NTU_i=-\ln(1-\varepsilon_i)$ and $h_b=C NTU_i/A_f$, using area and heat capacity rate for the same set of channels.

A finite volume energy balance includes solid face conductances and convection to the neighboring bulk air. For each axial segment, the air balance is

$$
C_c(T_{a,i}-T_{a,i-1})=\sum_j h_b A_{ij}\left(T_{s,ij}-\frac{T_{a,i}+T_{a,i-1}}{2}\right).
$$

The resulting coupled solid–air problem is solved as a sparse linear system. The lower base face is isothermal, representing an ideal heat distribution from the vapor chamber; the tip, exposed base and other non-active faces are adiabatic. A uniform-flux lower-base alternative is also evaluated for comparison.

The main model solves a normalized unit temperature-difference problem and obtains the module resistance as

$$
R_{\mathrm{sink}}=\frac{R_{\mathrm{cell}}}{N-1}.
$$

![Solid temperature and heat flux direction comparison](../assets/temperature-comparison.png)

*Figure 10 from the report: comparison of solid temperature and conductive heat-flux direction.*

## 4. Optimization

The objective is the aluminum mass per module,

$$
M=\rho_m L(W t_b+N t_f H_f),\qquad W=Nt_f+(N-1)s.
$$

Design variables are base thickness, height and number of fins, subject to geometric bounds, model applicability and $R_{\mathrm{sink}}\le R_{\mathrm{req}}$. Fin thickness and spacing remain fixed to the extrusion dimensions. The base and fin-height search steps are 0.25 and 0.1 mm, respectively; the minimum nominal base thickness is 3.05 mm.

For each admissible $(t_b,H_f)$, the required integer fin count is determined from the cell thermal resistance rather than adding a third exhaustive loop:

$$
N_{\min}=\max\left(2,1+\left\lceil\frac{R_{\mathrm{cell}}}{R_{\mathrm{req}}}-10^{-6}\right\rceil\right).
$$

The selected candidate is reassessed on the fine mesh. Bisection determines the minimum modeled operating velocity of the original profile, and the optimization is conducted at that velocity, rather than simply at the nominal 6 m/s. The report evaluates whether the optimized design maintains the original operating range over the analyzed velocities.

![Admissible design space for minimum base thickness](../assets/design-space.png)

*Figure 7 from the report: admissible mass and required fin count versus fin height.*

## 5. Numerical verification

The report distinguishes three checks: comparison with the analytical global model, an auxiliary fixed-air analytical fin problem (verification of solid conduction discretization), and coupled-model energy balance and mesh convergence.

| Mesh | Axial divisions | Base divisions | Fin divisions | Solid volumes per cell |
|---|---:|---:|---:|---:|
| Initial | 15 | 2 | 10 | 180 |
| Search | 30 | 4 | 20 | 720 |
| Intermediate | 60 | 8 | 40 | 2880 |
| Fine | 80 | 12 | 60 | 5760 |
| Refined | 120 | 16 | 90 | 12720 |

The report identifies near-second-order convergence for the auxiliary problem. These are numerical verification results; no experimental validation was performed.

## 6. Source and runtime details

The two supplied MATLAB scripts are retained as provided. Names were normalized to remove attachment suffixes; the required CSV is adjacent to the scripts. The updated selection code and the FVM code both apply the 85 °C design threshold. The report describes 90 °C separately as the hardware reference limit. Some inherited comments, the FVM diagnostic label for the reference limit, and the selection script's calculated film-temperature metadata do not make this distinction (the air-property constants are those tabulated in the report).

For a new run, the selection script exports `Resultados_todos.csv`, `Resultados_nominal.csv`, and `Ranking_nominal.csv`, among other files. The FVM script exports `Ganador_comparacion.csv`, `Validacion_FVM_vs_V2.csv`, `Verificacion_analitica.csv`, `Optimos_por_perfil.csv` and sensitivity tables. Both also save MAT files and figures.

The artifacts in `assets/` and `results/` are sourced from the final report, not generated by a new execution. The MAT files and generated CSV data from the original MATLAB run are not included.
