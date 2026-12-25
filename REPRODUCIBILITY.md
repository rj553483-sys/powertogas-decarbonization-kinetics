# Reproducibility & Artifact Lineage — Project REGENESIS (v3.0.1)

**Author:** Jacob J. Rasmussen — Independent Researcher, Wisconsin, USA (ORCID: 0009-0009-7084-6523)
**Concept DOI:** 10.5281/zenodo.25610749

## Environment
Install dependencies with `python3 -m pip install -r requirements.txt`.

## Script-to-Artifact Map
| Artifact | Generator Script | Primary Inputs | Deterministic / Seed | Runtime |
|---|---|---|---|---|
| `data/regenesis_verification_metrics.json` | `scripts/generate_metrics.py` | `src/` constitutive & kinetics solvers | Deterministic (no RNG) | ~2 s |
| `figures/figure1_*` – `figure4_*` (300 DPI PNG + SVG) | `scripts/generate_figures.py` | `src/` solvers + `data/lococv_cluster_validation.csv` | Deterministic | ~4 s |
| `docs/Main_Manuscript.pdf`, `Cover_Letter.pdf`, `Highlights.pdf`, `Supplementary_Information.pdf` | `scripts/build_docs.py` | `data/regenesis_verification_metrics.json` + `figures/*.png` | Deterministic | ~4 s |
| Verification test suite & manifest audit | `pytest -q && python3 scripts/validate_manifest.py` | `tests/` + `data/manifest.json` | Deterministic | ~2 s |

## Full Reproduction
Run `python3 scripts/generate_metrics.py && python3 scripts/generate_figures.py && python3 scripts/build_docs.py && pytest -q`.
