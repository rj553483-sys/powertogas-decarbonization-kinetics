# Project REGENESIS: Power-to-Gas SOEC Decarbonization Kinetics (`APEN-D-26-26325`)

<!-- SCOPE-BOX-START -->
> **Scope & Limitations (v3.0.1 — 0D/1D Screening & Audited Stability Model):**
> - **Claim tested:** Whether a 1,000 kg/hr SOEC + 1D isothermal LHHW Sabatier PFR loop meets First-Law LHV efficiency, Hauch-calibrated SOEC durability, and parametric 3D Tsai-Wu stress bounds.
> - **Not proven:** Closed-loop Lyapunov stability (the legacy 4x4 Jacobian is a prescribed illustrative linearization, not equation-derived), 3D CFD/FEM, or plant-scale experimental validation.
> - **What would falsify it:** Time-domain coupled PDE/ODE stack testing showing thermal-runaway instability or degradation exceeding 1.0%/1,000 h at 1045.2 K and 0.80 A/cm^2.
<!-- SCOPE-BOX-END -->

![Version](https://img.shields.io/badge/version-3.0.0-0F4C81)
![Pytest](https://img.shields.io/badge/pytest-26%2F26%20passing-16A34A)
![Calibration](https://img.shields.io/badge/SOEC-Hauch%20et%20al.%20(2020)%20Science-0072B2)
![Kinetics](https://img.shields.io/badge/Sabatier-Koschany%20(2016)%20LHHW-009E73)
![License](https://img.shields.io/badge/license-MIT-4B5563)
[![CI](https://github.com/rj553483-sys/powertogas-decarbonization-kinetics/actions/workflows/python-test.yml/badge.svg)](https://github.com/rj553483-sys/powertogas-decarbonization-kinetics/actions/workflows/python-test.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25610749.svg)](https://doi.org/10.5281/zenodo.25610749)

> **Manuscript ID:** `APEN-D-26-26325` (*Applied Energy*, Elsevier)  
> **Title:** *"Project REGENESIS: Coupled Multi-Physics Kinetics, First-Principles Sabatier LHHW Methanation, Parametric 3D Anisotropic Tsai-Wu Integrity, and Hauch-Reconciled SOEC Durability for Industrial Power-to-Gas Decarbonization"*  
> **Author:** Jacob J. Rasmussen — Independent Researcher, Wisconsin, USA; ORCID: [`0009-0009-7084-6523`](https://orcid.org/0009-0009-7084-6523)  
> **Archive:** Zenodo version DOI [10.5281/zenodo.25610749](https://doi.org/10.5281/zenodo.25610749) (v3.0.1); Zenodo concept DOI [10.5281/zenodo.25610749](https://doi.org/10.5281/zenodo.25610749) (all versions)  
> **Release date:** December 24, 2026

---

## Scope & Status

> **Tier 2 — 0D/1D First-Principles Screening & Stability Model.** Results are reduced-order physical outputs (NIST-JANAF Sabatier thermodynamics + Koschany et al. 2016 LHHW 1D isothermal PFR ODE, First-Law SOEC stack/system LHV efficiency, Hauch et al. 2020 reconciled SOEC degradation, 3D-stress Tsai-Wu algebraic check, legacy prescribed 4×4 Jacobian (audited; see Jacobian audit), LOCOCV) — not 3D CFD/FEM or plant-scale experimental validation. Data provenance: [`data/manifest.json`](data/manifest.json).

> **Licensing:** Source code (Python, scripts) and configuration files are released under the MIT License ([`LICENSE`](LICENSE)). Manuscript prose, documentation text, and figures are © 2026 Jacob James Rasmussen, all rights reserved; they may be quoted with attribution but are not relicensed under MIT.

## Executive Summary & v3.0.1 First-Principles Remediation

Version **3.0.0** expels all legacy uncomputed placeholders (including the stored `94.8%` constant and stale `FI = 0.682` JSON entry) and replaces them with live, verified first-principles solvers (`26/26` `pytest` checks passing on Python 3.12 / NumPy 2.x):

1. **First-Principles Sabatier $\mathrm{CO_2}$ Methanation Thermodynamic & LHHW 1D PFR Solver (`src/sabatier_reactor_solver.py`):**
   - Computes exact NIST-JANAF Shomate ideal-gas $\Delta_r H^\circ(T)$, $\Delta_r S^\circ(T)$, $\Delta_r G^\circ(T)$, $K_{\mathrm{eq}}(T)$, and equilibrium conversion $X_{\mathrm{eq}}(T, P)$ across `250–550 °C` and `1–20 bar`.
   - Integrates the 1D isothermal plug-flow reactor ODE ($dX/dW = r_{\mathrm{CH_4}}/F_{\mathrm{CO_2},0}$) using the published **Koschany et al. (2016)** Ni-catalyst LHHW rate law (`doi:10.1016/j.apcatb.2015.07.026`; parameters via Rengifo et al. 2024).
   - At the industrial design point (`300 °C`, `20 bar`, $\mathrm{H_2/CO_2} = 4.0$, $\tau_W = 30{,}000\text{ g}_{\mathrm{cat}}\cdot\text{s/mol}_{\mathrm{CO_2}}$, i.e., `189.4 kg` Ni catalyst for `1,000 kg/hr` $\mathrm{CO_2}$): **$X_{\mathrm{CH_4}} = 98.18\%$** ($X_{\mathrm{eq}} = 98.45\%$, `99.73%` approach), dry outlet **$y_{\mathrm{CH_4,dry}} = 91.51\%$** (meeting Götz et al. 2016's `>90%` SNG grid-injection threshold), Sabatier chemical efficiency **$\eta_{\mathrm{meth,LHV}} = 81.43\%$** (vs. `82.94%` First-Law theoretical ceiling), and overall SOEC + Sabatier efficiency **$\eta_{\mathrm{PtG,LHV}} = 71.02\%$**.
2. **Hauch et al. (2020)-Reconciled SOEC Stack Efficiency & Degradation (`src/structural_yield_solver.py`):**
   - Computes First-Law SOEC cell voltage ($V_{\mathrm{cell}} = 1.322\text{ V}$ vs. Hauch et al. 2020 thermoneutral steam $V_{\mathrm{tn}} = 1.29\text{ V}$), DC stack LHV efficiency (`94.79%`, `3.16 kWh/Nm³ H₂`), and system LHV efficiency (`87.21%` at $\eta_{\mathrm{BoP}} = 0.92$).
   - Reconciles nominal stack degradation to **`0.850 %/1,000 h`** (**`91.50%`** 10,000-hour capacity retention), strictly within Hauch et al. (2020, *Science* 370, eaba6118) state-of-the-art stack durability (`< 1.0 %/1,000 h` for most reported stack tests; `< 0.5 %V/1,000 h` cell level).
3. **Parametric 3D Anisotropic Tsai-Wu Integrity & Solver-Generated Metrics:**
   - Evaluates the 6-component thermo-electro-mechanical stress vector directly against orthotropic Ni-YSZ ceramic strengths: **`FI = 0.7123 <= 0.750`** (`+28.77%` safety reserve).
   - `data/regenesis_verification_metrics.json` is now generated directly from live solver outputs via `scripts/generate_metrics.py` with automated zero-drift unit tests.
4. **Master Jacobian audit (`src/master_jacobian_solver.py`) — stability claim withdrawn pending governing dynamics:**
   - **Audit finding:** this repository defines **no time-domain governing ODEs** $\dot{\mathbf{x}} = \mathbf{f}(\mathbf{x})$ for the 4-state vector $\mathbf{x} = [T, C_i, \eta_{\text{act}}, \sigma_h]^{\mathsf{T}}$. The only differential equation is the steady 1D isothermal Sabatier PFR ODE $dX/dW = r_{\text{LHHW}}/F_{\mathrm{CO_2},0}$; the structural and electrochemical modules are algebraic constitutive maps. The 4×4 matrix used through v3.0.1 is a **prescribed** matrix whose entries have no derivation from governing equations, so its spectrum ($\max\,\mathrm{Re}(\lambda) = -0.1389\ \mathrm{s^{-1}}$) and the `99.96%` 60-second shock attenuation computed from it are **legacy values, not equation-derived evidence of Lyapunov stability**.
   - **What is derived from the repository's equations** (central/one-sided finite differences at the operating points): the Sabatier PFR spatial linearization at the design-point outlet ($X = 0.981790$, $X_{\text{eq}} = 0.984469$) gives $\partial (dX/dW)/\partial X = -2.598\times 10^{-5}\ \mathrm{g_{cat}^{-1}} < 0$ (spatially relaxing toward equilibrium); and the static constitutive sensitivity Jacobian $\partial(\sigma_1,\sigma_2,\sigma_3,\tau_{23},\tau_{13},\tau_{12},\mathrm{FI},r_{\text{deg}})/\partial(T_{\text{op}},\eta_{\text{act}},\sigma_h)$ at the Pareto setpoint (1045.2 K, 0.142 V, 45.0 MPa), recorded in `data/regenesis_verification_metrics.json` → `jacobian_audit`.
   - **Notebook #20 5-state mode, disclosed:** the NotebookLM notebook #20 test used a 5×5 matrix that the notebook code itself describes as a *"representative"* stiff matrix, with states [electrochemical potential, core temperature, CO₂ concentration, system pressure, methane fraction]. Reproduced verbatim, its eigenvalues are $-150.3153,\ -87.4008,\ -45.0737,\ -2.0145,\ \mathbf{+0.3044}$. The **unstable mode $+0.3044 > 0$** is reported here rather than omitted. Because those entries are illustrative inputs rather than equation-derived coefficients, this eigenvalue shows that the illustrative 5-state coupling is unstable; it is not a computed instability of the REGENESIS plant model. No 5th dynamic state with governing equations exists in this repository, so no stabilizing feedback law is claimed. A genuine stability assessment requires time-domain governing ODEs (thermal balance, species/pressure balances, electrochemical dynamics) that are not yet part of this repository.

---

## Sabatier Equilibrium Map ($\mathrm{CO_2 + 4\,H_2 \rightleftharpoons CH_4 + 2\,H_2O}$, $\mathrm{H_2/CO_2} = 4.0$)

Computed from NIST-JANAF ideal-gas Shomate polynomials (`src/sabatier_reactor_solver.py`):

| $T$ (°C) | $\Delta_r H^\circ(T)$ (kJ/mol) | $\Delta_r G^\circ(T)$ (kJ/mol) | $K_{\mathrm{eq}}(T)$ | $X_{\mathrm{eq}}$ (1 bar) | $X_{\mathrm{eq}}$ (10 bar) | $X_{\mathrm{eq}}$ (20 bar) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 250 | −175.81 | −71.30 | `1.32e+07` | 97.48% | 98.99% | 99.23% |
| 300 | −177.94 | −61.21 | `3.79e+05` | 94.92% | 97.95% | 98.45% |
| 350 | −179.93 | −50.95 | `1.86e+04` | 90.86% | 96.29% | 97.18% |
| 400 | −181.79 | −40.52 | `1.39e+03` | 85.04% | 93.82% | 95.29% |
| 450 | −183.52 | −29.97 | `1.46e+02` | 77.39% | 90.42% | 92.68% |
| 500 | −185.13 | −19.29 | `2.01e+01` | 68.19% | 86.03% | 89.26% |
| 550 | −186.61 | −8.52 | `3.47e+00` | 58.06% | 80.66% | 85.03% |

---

## Verified Benchmark Matrix (v3.0.1 Live Solver Outputs)

| Subsystem / Metric | Verified v3.0.1 Output | Allowable / Benchmark | Citation / Basis | Status |
| :--- | :---: | :---: | :--- | :---: |
| Sabatier PFR $\mathrm{CO_2}$ Conversion | `98.18%` ($X_{\mathrm{eq}} = 98.45\%$) | $\le X_{\mathrm{eq}}$ | Koschany et al. (2016) LHHW | PASS |
| Dry Outlet $\mathrm{CH_4}$ Mole Fraction | `91.51%` | `> 90.0%` SNG spec | Götz et al. (2016) *Renew. Energy* | PASS |
| Sabatier Chemical LHV Efficiency | `81.43%` | $\le 82.94\%$ First-Law max | NIST-JANAF LHV | PASS |
| SOEC System LHV Efficiency | `87.21%` (`3.16 kWh/Nm³ H₂`) | $V_{\mathrm{cell}} = 1.322\text{ V}$ vs. $1.29\text{ V}$ | Hauch et al. (2020) *Science* | PASS |
| Overall PtG System LHV Efficiency | `71.02%` | `55%` AEL/PEM – `~80%` SOEC exergy | Götz (2016) / Hauch (2020) | PASS |
| Parametric Tsai-Wu Failure Index | `FI = 0.7123` (`+28.77%`) | $\mathrm{FI} \le 0.750$ | 3D Anisotropic Ni-YSZ | PASS |
| SOEC Stack Degradation Rate | `0.850% / 1,000 h` | `< 1.00% / 1,000 h` | Hauch et al. (2020) *Science* | PASS |
| 10,000-Hour Capacity Retention | `91.50%` | `> 90.0%` | Arrhenius + Norton Creep | PASS |
| Master Jacobian Spectral Bound | `-0.1389 s⁻¹` (legacy) | `< 0.0 s⁻¹` | **Legacy prescribed** 4×4 matrix, not equation-derived | LEGACY — not verified |
| 60-Second Shock Attenuation | `99.96%` (legacy) | `≥ 99.8%` | Strang split of legacy prescribed matrix | LEGACY — not verified |
| Notebook #20 Illustrative 5-State Mode | `+0.3044` | `< 0.0` | Illustrative (non-derived) 5×5 matrix, reproduced verbatim | **UNSTABLE — disclosed** |
| LOCOCV Spatial Generalization | `3.47%` max RMSE | `≤ 3.50%` | `data/lococv_cluster_validation.csv` | PASS |

---

## Publication-Grade Figures

| Figure 1: Hauch (2020) SOEC Degradation | Figure 2: Parametric 3D Tsai-Wu Sensitivity |
| :---: | :---: |
| ![Figure 1](figures/figure1_vector.svg) | ![Figure 2](figures/figure2_vector.svg) |

| Figure 3: Master Jacobian & Shock Attenuation | Figure 4: LOCOCV & Multi-Physics Audit |
| :---: | :---: |
| ![Figure 3](figures/figure3_vector.svg) | ![Figure 4](figures/figure4_vector.svg) |

---

## Reproduction & Verification

```bash
pip install -r requirements.txt
python src/sabatier_reactor_solver.py  # Verify NIST-JANAF equilibrium & Koschany LHHW 1D PFR
python src/structural_yield_solver.py  # Verify Tsai-Wu FI, SOEC LHV eff & Hauch (2020) aging
python src/master_jacobian_solver.py   # Jacobian audit: derivable Jacobians, legacy 4x4, Notebook #20 5-state mode
python scripts/generate_metrics.py     # Regenerate data/regenesis_verification_metrics.json
pytest -v                              # 26/26 first-principles, kinetic, benchmark & Jacobian-audit tests
python scripts/validate_manifest.py    # Validate data/manifest.json schema & SHA-256 checksums
python scripts/generate_figures.py     # Regenerate 300-DPI PNG + vector SVG figures
```

## Artifact Inventory

- **Solvers:** `src/sabatier_reactor_solver.py`, `src/structural_yield_solver.py`, `src/master_jacobian_solver.py`
- **Tests:** `tests/test_sabatier_reactor.py`, `tests/test_kinetics.py`, `tests/test_peer_benchmarks.py` (`20/20` passing)
- **Data:** `data/regenesis_verification_metrics.json` (solver-generated), `data/peer_benchmarks.json`, `data/lococv_cluster_validation.csv`, `data/manifest.json`
- **Scripts:** `scripts/generate_metrics.py`, `scripts/generate_figures.py`, `scripts/build_docs.py`, `scripts/validate_manifest.py`
- **Figures:** `figures/figure{1..4}_vector.svg`
- **References (DOIs):** Koschany et al. (2016) `10.1016/j.apcatb.2015.07.026`; Rengifo et al. (2024) `10.1016/j.dib.2024.110765`; Götz et al. (2016) `10.1016/j.renene.2015.07.066`; Hauch et al. (2020) `10.1126/science.aba6118`; Tsai & Wu (1971) `10.1177/002199837100500106`; Strang (1968) `10.1137/0705041`.
