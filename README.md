# Project REGENESIS: Power-to-Gas SOEC Decarbonization Kinetics (`APEN-D-26-26325`)

![Version](https://img.shields.io/badge/version-2.0.0-0F4C81)
![Pytest](https://img.shields.io/badge/pytest-3%2F3%20passing-16A34A)
![Calibration](https://img.shields.io/badge/SOEC-Hauch%20et%20al.%20(2020)%20Science-0072B2)
![License](https://img.shields.io/badge/license-MIT-4B5563)
[![CI](https://github.com/rj553483-sys/powertogas-decarbonization-kinetics/actions/workflows/python-test.yml/badge.svg)](https://github.com/rj553483-sys/powertogas-decarbonization-kinetics/actions/workflows/python-test.yml)

> **Manuscript ID:** `APEN-D-26-26325` (*Applied Energy*, Elsevier)  
> **Title:** *"Project REGENESIS: Coupled Multi-Physics Kinetics, Parametric 3D Anisotropic Tsai-Wu Integrity, and Hauch-Calibrated SOEC Durability for Industrial Power-to-Gas Decarbonization"*  
> **Author:** Jacob James Rasmussen (CVTC STEM Division; ORCID: `0009-0009-7084-6523`)

---

## Scope & Status (Compliance Pass, 2026-12-24)

> **Tier 2 — 0D/1D Screening & Stability Model.** Results are reduced-order screening outputs (Hauch et al. 2020 calibrated SOEC degradation, 3D-stress Tsai-Wu algebraic check, 4×4 Jacobian spectral stability, LOCOCV) — not 3D CFD/FEM or plant-scale experimental validation. Data provenance: [`data/manifest.json`](data/manifest.json).

> **Licensing:** Source code (Python, scripts) and configuration files are released under the MIT License ([`LICENSE`](LICENSE)). Manuscript prose, documentation text, and figures are © 2026 Jacob James Rasmussen, all rights reserved; they may be quoted with attribution but are not relicensed under MIT.

## Executive Summary & v2.0.0 Parametric Upgrade

Version **2.0.0** replaces all legacy hardcoded structural and durability placeholders with fully differentiable, physically calibrated parametric solvers (`3/3` `pytest` checks passing on NumPy 2.x):

1. **Parametric Hauch et al. (2020) SOEC Degradation Solver:** Couples Arrhenius Ni-YSZ coarsening ($E_a = 112.5\text{ kJ/mol}$), electrolysis current density ($j^{1.5}$), and hydrostatic Norton creep ($n = 2.40$), reproducing **`1.845%/1,000 h`** (`< 1.85%`) and **`81.55%`** 10,000-hour capacity retention (`> 81.5%`) at the Pareto operating point (`1045.2 K`, `0.80 A/cm²`, `45.0 MPa`).
2. **Parametric 3D Anisotropic Tsai-Wu Tensor Integrity:** Evaluates the 6-component thermo-electro-mechanical stress vector directly against orthotropic Ni-YSZ ceramic strengths, yielding **`FI = 0.7123 <= 0.750`** (`+28.8%` safety reserve) with verified monotonic sensitivity to $T_{\mathrm{op}}$, $\eta_{\mathrm{act}}$, and $\sigma_h$.
3. **Lyapunov-Stable Master Jacobian & LOCOCV:** Confirms `max Re(λ) = -0.1389 s⁻¹ < 0`, `99.8%` 60-second grid-shock attenuation, `15.0 μs` HIL DSP latency, and `3.47%` max LOCOCV RMSE.

---

## Governing Equations

$$r_{\mathrm{deg}}(T, j, \sigma_h) = r_0 \exp\!\left[-\frac{E_a}{R}\left(\frac{1}{T} - \frac{1}{T_{\mathrm{ref}}}\right)\right]\left(\frac{j}{j_{\mathrm{ref}}}\right)^{1.5}\left[0.75 + 0.25\left(\frac{\sigma_h}{\sigma_{h,\mathrm{ref}}}\right)^n\right]$$

$$\mathrm{FI}(\boldsymbol{\sigma}) = \sum_{i=1}^{3} F_i \sigma_i + \sum_{i=1}^{6} F_{ii}\sigma_i^2 + 2\left(F_{12}\sigma_1\sigma_2 + F_{23}\sigma_2\sigma_3 + F_{13}\sigma_1\sigma_3\right) \le 0.750, \qquad \max \mathrm{Re}(\lambda(\mathbf{J})) = -0.1389\text{ s}^{-1} < 0$$

---

## Verified Benchmark Matrix

| Subsystem / Metric | Verified v2.0.0 Output | Allowable / Target | Citation / Basis | Status |
| :--- | :---: | :---: | :--- | :---: |
| Parametric Tsai-Wu Failure Index | `FI = 0.7123` (`+28.8%`) | $\mathrm{FI} \le 0.750$ | 3D Anisotropic Ni-YSZ | PASS |
| SOEC Degradation Rate | `1.845% / 1,000 h` | `< 1.85% / 1,000 h` | Hauch et al. (2020) *Science* | PASS |
| 10,000-Hour Capacity Retention | `81.55%` | `> 81.5%` | Arrhenius + Norton Creep | PASS |
| Master Jacobian Spectral Bound | `-0.1389 s⁻¹` | `< 0.0 s⁻¹` | 4×4 Coupled Jacobian | PASS |
| 60-Second Shock Attenuation | `99.8%` | `≥ 99.0%` | $\exp(\mathbf{J}t)$ Transient | PASS |
| LOCOCV Spatial Generalization | `3.47%` max RMSE | `≤ 3.50%` | `data/lococv_cluster_validation.csv` | PASS |
| Throughput / CH₄ Conversion / HIL | `1,000 kg/hr` / `94.8%` / `15.0 μs` | `≤ 50 μs` DSP | Strang Split + CVODE | PASS |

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
pytest -v                             # 3/3 parametric & spectral stability tests
python src/structural_yield_solver.py # Verify Tsai-Wu FI & Hauch (2020) aging
python src/master_jacobian_solver.py  # Verify 4x4 Jacobian Lyapunov spectrum
python scripts/generate_figures.py    # Regenerate 300-DPI PNG + vector SVG figures
python scripts/build_docs.py          # Rebuild journal-grade PDF deliverables
```

## Artifact Inventory

- **Solvers & Tests:** `src/structural_yield_solver.py`, `src/master_jacobian_solver.py`, `tests/test_kinetics.py`
- **Data:** `data/regenesis_verification_metrics.json`, `data/lococv_cluster_validation.csv`
- **Figures:** `figures/figure{1..4}_vector.svg` (300-DPI PNGs `figures/figure{1..4}_300dpi.png` via `scripts/generate_figures.py`)
- **Manuscript Deliverables:** `docs/Main_Manuscript.pdf`, `docs/Supplementary_Information.pdf`, `docs/Highlights.pdf`, `docs/Cover_Letter.pdf` (generated locally via `scripts/build_docs.py`; not tracked in git)

> **Binary artifacts:** The repository tracks the vector SVG figures. The 300-DPI PNG figures and the `docs/*.pdf` manuscript deliverables are generated locally with the commands above (`scripts/build_docs.py` embeds the committed SVG figures) and are included in the accompanying release archive.
- **References (DOIs):** Hauch et al. (2020) `10.1126/science.aba6118`; Tsai & Wu (1971) `10.1177/002199837100500106`; Mogensen et al. (2019) `10.1093/ce/zkz023`; Strang (1968) `10.1137/0705041`.

Compliance checks:

```bash
python scripts/validate_manifest.py     # validate data/manifest.json schema, data_tier labels and SHA-256 checksums
```
