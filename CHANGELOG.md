# Changelog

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
