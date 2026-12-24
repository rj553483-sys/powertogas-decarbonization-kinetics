# Changelog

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
