# Changelog

## Unreleased — 2026-12-24 (Master Jacobian audit: legacy provenance and Notebook #20 5-state disclosure)

### Audit finding
- `src/master_jacobian_solver.py` previously built its 4x4 "Master Jacobian" from hardcoded entries. The repository defines **no time-domain governing ODEs** `dx/dt = f(x)` for the state vector `[T, C_i, eta_act, sigma_h]`; the only differential equation is the steady 1D isothermal Sabatier PFR ODE `dX/dW = r_LHHW / F_CO2,0`, and the structural/electrochemical modules are algebraic constitutive maps. An equation-derived time-domain stability Jacobian therefore cannot be computed without inventing dynamics, and none was invented.

### Changed
- The hardcoded matrix is retained only as `LEGACY_PRESCRIBED_JACOBIAN_4STATE`, explicitly labeled as prescribed and not derived; its spectrum (`max Re(lambda) = -0.1389 s^-1`) and the 60 s shock attenuation (`99.96%`) are reported as legacy values, not as evidence of Lyapunov stability.
- Added finite-difference Jacobians of the repository's actual equations: the Sabatier PFR spatial linearization at the design-point outlet (`d(dX/dW)/dX = -2.598e-5 g_cat^-1 < 0`, spatially relaxing; plus `d/dT` and `d/dP`), and the static constitutive sensitivity Jacobian of `(sigma_1, sigma_2, sigma_3, tau_23, tau_13, tau_12, FI, r_deg)` with respect to `(T_op, eta_act, sigma_h)` at the Pareto setpoint.
- **Notebook #20 5-state mode disclosed:** the notebook's 5x5 matrix (described in the notebook code as "representative"; states: electrochemical potential, core temperature, CO2 concentration, system pressure, methane fraction) is reproduced verbatim and has eigenvalues `-150.3153, -87.4008, -45.0737, -2.0145, +0.3044`. The unstable mode `+0.3044` is reported in code output, `README.md`, tests, and `data/regenesis_verification_metrics.json` (`jacobian_audit`). Its entries are illustrative, not equation-derived, and no 5th dynamic state with governing equations exists in this repository, so no stabilizing control law is claimed.
- `scripts/generate_metrics.py` writes the `jacobian_audit` block and provenance labels; Figure 3 labels now read "Legacy prescribed"; README benchmark rows for the Jacobian and shock attenuation are marked legacy. Added `tests/test_jacobian_audit.py` (6 tests): **26/26 passing**.

## v3.0.0 — 2026-12-24 (First-Principles Sabatier LHHW Kinetics, Hauch 2020 Reconciliation & Solver-Generated Metrics)

### Added
- **First-principles Sabatier CO2 methanation solver (`src/sabatier_reactor_solver.py`):** Implements exact NIST-JANAF ideal-gas Shomate thermodynamics ($\Delta_r H^\circ(T)$, $\Delta_r G^\circ(T)$, $K_{\mathrm{eq}}(T)$, equilibrium conversion $X_{\mathrm{eq}}(T,P)$ across 250–550 °C and 1–20 bar) and a stiff 1D isothermal plug-flow reactor (PFR) ODE ($dX/dW = r_{\mathrm{CH_4}}/F_{\mathrm{CO_2},0}$) using the published Koschany et al. (2016) Ni-catalyst LHHW rate expression (`doi:10.1016/j.apcatb.2015.07.026`; parameters via Rengifo et al. 2024).
- **First-Law SOEC stack/system LHV efficiency (`StructuralYieldSolver.compute_soec_stack_efficiency()`):** Computes $V_{\mathrm{cell}} = 1.322\text{ V}$ (vs. Hauch et al. 2020 $V_{\mathrm{tn}} = 1.29\text{ V}$ steam), `94.79%` DC stack LHV efficiency (`3.16 kWh/Nm³ H₂`), and `87.21%` system LHV efficiency.
- **Direct solver-to-JSON generator (`scripts/generate_metrics.py`):** Generates `data/regenesis_verification_metrics.json` directly from live solver outputs with zero hand-entered constants.
- **Expanded test suite (`tests/test_sabatier_reactor.py`):** Suite expanded from 13 to **20/20** passing tests covering NIST-JANAF Hess's Law, Le Chatelier equilibrium trends, LHHW rate vanishing at equilibrium, 1D PFR ODE integration, First-Law efficiency bounds, and zero-drift JSON consistency.

### Fixed
- **Expelled legacy stored constant `94.8%`:** Removed all uncomputed `94.8%` methane conversion efficiency claims from `data/regenesis_verification_metrics.json`, `README.md`, `scripts/generate_figures.py`, `scripts/build_docs.py`, and committed SVG figures. Replaced with computed PFR conversion (`98.18%`, $X_{\mathrm{eq}} = 98.45\%$), dry outlet CH4 (`91.51%`), Sabatier chemical LHV efficiency (`81.43%`), and overall PtG LHV efficiency (`71.02%`).
- **Reconciled SOEC degradation against Hauch et al. (2020):** Removed the unverified `"0.4-2.0%"` docstring quote and recalibrated the nominal stack degradation rate to `0.850 %/1,000 h` (`91.50%` 10,000-hour retention), strictly within Hauch et al. (2020) state-of-the-art stack durability (`< 1.0 %/1,000 h`).
- **Reconciled Tsai-Wu FI & README test badge:** Fixed `data/regenesis_verification_metrics.json` (`FI = 0.712304`, `safety_margin_percent = 28.7696`), fixed stale `"FI ~ 0.682"` docstring, updated `README.md` pytest badge from `3/3` to `20/20`, updated `data/peer_benchmarks.json` `repo_comparison`, regenerated SVG figures, and refreshed `data/manifest.json` SHA-256 checksums.

## Peer-Reviewed Benchmark Dataset - 2026-12-24

- Added `data/peer_benchmarks.json`: verified published reference values with DOIs and per-value provenance for Sabatier CO2 methanation kinetics (Koschany et al. 2016 LHHW parameters, transcribed from Rengifo et al. 2024 *Data in Brief*; Lunde & Kester 1973/1974 via Falbo et al. 2018), thermodynamics (Götz et al. 2016: CO2 methanation ΔH_r = −165.1 kJ/mol, CO methanation −206.3 kJ/mol, RWGS +41.2 kJ/mol), electrolysis/PtG efficiency (Götz et al. 2016 Sankey 70% × 78% → 55%; bin Jumah 2024), SNG costs and LCOM (Götz et al. 2016; Al-Breiki & Bicer 2023, 1.75 USD/kg), Thema et al. 2019 project statistics, and Hauch et al. 2020 SOEC durability.
- Added `tests/test_peer_benchmarks.py` (10 tests; suite now 13/13): citation/DOI completeness, Hess-law consistency of the methanation enthalpies, physical Koschany rate behaviour, Lunde-Kester parameter bands, PtG chain-efficiency product, SOEC operating-temperature range, and explicit flags that the stored 94.8% "methane conversion efficiency" is not computed by any solver.
- Listed `data/peer_benchmarks.json` in `data/manifest.json` (SHA-256).
- Recorded discrepancies for follow-up: `data/regenesis_verification_metrics.json` stores FI = 0.682 / 31.8% while the solver computes FI = 0.7123 / 28.8%; the 1.845%/1,000 h degradation rate exceeds Hauch et al. (2020) state-of-the-art statements (<1%/1,000 h for most stack tests).

## Repository Metadata Polish - 2026-12-24

- Added live GitHub Actions CI badge to `README.md`.
- Added `.zenodo.json` deposition metadata (used by Zenodo for any future archived release).

## Compliance Pass — 2026-12-24 (GitHub Repository Compliance Checklist)

- Added Tier 2 0D/1D Screening & Stability Model Scope & Status banner and code vs. prose/figures licensing note.
- Added `.gitignore`, `pyproject.toml`, `data/manifest.json` (SHA-256 of `data/*.json` / `data/*.csv`) and `scripts/validate_manifest.py`; CI now validates the manifest.


## v2.0.0 — 2026-12-23 (Parametric SOEC Kinetics & Hauch et al. 2020 Calibration)

### Fixed
- **Replaced Hardcoded `FI = 0.682`:** `verify_pareto_setpoint_integrity()` in `src/structural_yield_solver.py` now constructs the 6-component stress tensor from `(T_op, eta_act, sigma_h)` via `compute_pareto_stress_tensor()` and evaluates `compute_tsai_wu_index(sigma)` directly.
- **Replaced Hardcoded `1.845%/1,000 h`:** `compute_10000hr_aging()` now delegates to `compute_degradation_rate(T_op, j_A_cm2, sigma_h)` implementing Arrhenius Ni-YSZ coarsening ($E_a = 112.5\text{ kJ/mol}$), current-density scaling ($j^{1.5}$), and Norton hydrostatic creep ($n = 2.40$) calibrated to **Hauch et al. (2020, *Science* 370, eaba6118)**.

### Added
- Unit test suite `tests/test_kinetics.py` verifying parametric sensitivity of Tsai-Wu FI, degradation rate, and Jacobian spectral stability.
