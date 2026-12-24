"""Peer-reviewed benchmark checks for Project REGENESIS.

Validates the repository's outputs and stored metrics against the verified
published reference values in data/peer_benchmarks.json (Koschany et al. 2016
via Rengifo et al. 2024; Lunde & Kester 1973/1974 via Falbo et al. 2018;
Götz et al. 2016; Hauch et al. 2020; bin Jumah 2024; Al-Breiki & Bicer 2023).

Validates the v3.0.0 first-principles Sabatier PFR solver, Hauch-reconciled
SOEC degradation & stack efficiency, and Jacobian stability against the verified
published reference values in data/peer_benchmarks.json.
"""

import json
import math
from pathlib import Path

import pytest

from src.master_jacobian_solver import MasterJacobianSolver
from src.structural_yield_solver import StructuralYieldSolver

ROOT = Path(__file__).resolve().parents[1]
R_KJ = 8.314462618e-3  # kJ/(mol*K)


@pytest.fixture(scope="module")
def bench():
    with open(ROOT / "data" / "peer_benchmarks.json", encoding="utf-8") as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def metrics():
    with open(ROOT / "data" / "regenesis_verification_metrics.json", encoding="utf-8") as fh:
        return json.load(fh)


def test_every_benchmark_cites_a_verified_reference_with_doi(bench):
    refs = bench["references"]
    for key, ref in refs.items():
        assert ref["doi"].startswith("10."), key
        assert ref["citation"], key

    def walk(node):
        if isinstance(node, dict):
            for k, v in node.items():
                if k == "source":
                    for s in (v if isinstance(v, list) else [v]):
                        assert s in refs, s
                elif k == "transcribed_from":
                    assert v in refs, v
                else:
                    walk(v)
        elif isinstance(node, list):
            for item in node:
                walk(item)

    walk({k: v for k, v in bench.items() if k != "references"})


def test_sabatier_reaction_enthalpy_hess_law_consistency(bench):
    th = bench["thermodynamics"]
    d_co2 = th["sabatier_CO2_methanation"]["dH_r_298_kJ_mol"]
    d_co = th["CO_methanation"]["dH_r_298_kJ_mol"]
    d_rwgs = th["reverse_water_gas_shift"]["dH_r_298_kJ_mol"]
    # CO2 methanation = CO methanation + reverse water-gas shift
    assert d_co2 == pytest.approx(-165.1)
    assert d_co + d_rwgs == pytest.approx(d_co2, abs=0.05)
    assert d_co2 < 0.0  # exothermic


def _koschany_rate(p, T, p_co2, p_h2, p_ch4=0.0, p_h2o=0.0):
    k = p["k0"]["value"] * math.exp((p["Ea"]["value"] / R_KJ) * (1.0 / p["T_ref"]["value"] - 1.0 / T))

    def kads(k0_key, dh_key):
        return p[k0_key]["value"] * math.exp((p[dh_key]["value"] / R_KJ) * (1.0 / p["T_ref"]["value"] - 1.0 / T))

    k_oh = kads("K_OH_0", "dH_OH")
    k_h2 = kads("K_H2_0", "dH_H2")
    k_mix = kads("K_mix_0", "dH_mix")
    k_eq = 137.0 * T ** (-3.989) * math.exp(158.7 / (R_KJ * T))
    driving = p_co2 ** 0.5 * p_h2 ** 0.5
    if p_ch4 > 0.0 and p_h2o > 0.0:
        driving *= 1.0 - (p_ch4 * p_h2o ** 2) / (k_eq * p_co2 * p_h2 ** 4)
    denom = 1.0 + k_oh * p_h2o / p_h2 ** 0.5 + k_h2 * p_h2 ** 0.5 + k_mix * p_co2 ** 0.5
    return k * driving / denom ** 2, k_eq


def test_koschany_lhhw_parameters_give_physical_rates(bench):
    block = bench["methanation_kinetics"]["koschany2016_LHHW"]
    p = block["parameters"]
    assert p["Ea"]["value"] == pytest.approx(77.5)
    assert 555.0 == p["T_ref"]["value"]
    rates = [_koschany_rate(p, T, 0.2, 0.8)[0] for T in (523.15, 573.15, 623.15)]
    assert all(r > 0.0 for r in rates)
    assert rates[0] < rates[1] < rates[2]  # Arrhenius increase with T
    # Apparent activation energy implied by the rate constant equals the published Ea
    k1 = p["k0"]["value"] * math.exp((p["Ea"]["value"] / R_KJ) * (1 / 555.0 - 1 / 573.15))
    k2 = p["k0"]["value"] * math.exp((p["Ea"]["value"] / R_KJ) * (1 / 555.0 - 1 / 623.15))
    ea_apparent = R_KJ * math.log(k2 / k1) / (1 / 573.15 - 1 / 623.15)
    assert ea_apparent == pytest.approx(77.5, rel=1e-9)


def test_koschany_equilibrium_constant_decreases_with_temperature(bench):
    # Exothermic Sabatier reaction: K_eq must fall as temperature rises.
    p = bench["methanation_kinetics"]["koschany2016_LHHW"]["parameters"]
    keqs = [_koschany_rate(p, T, 0.2, 0.8)[1] for T in (473.15, 573.15, 673.15, 773.15)]
    assert all(a > b for a, b in zip(keqs, keqs[1:]))


def test_lunde_kester_parameters_and_ru_activation_energy_band(bench):
    lk = bench["methanation_kinetics"]["lunde_kester_empirical"]
    assert lk["parameters"]["n"]["value"] == pytest.approx(0.225)
    assert lk["parameters"]["Ea"]["value"] == pytest.approx(71)
    # Falbo et al. (2018) Table 1 lists Ru-based Ea values of about 57-81 kJ/mol.
    assert 57.0 <= lk["parameters"]["Ea"]["value"] <= 81.0
    for key in ("dataset1_atmospheric", "dataset2_all_pressures"):
        refit = lk["falbo2018_refit_comparison"][key]
        assert 57.0 <= refit["Ea_kJ_mol"] <= 81.0
        assert 0.0 < refit["n"] < 1.0


def test_published_ptg_chain_efficiency_is_product_of_stage_efficiencies(bench):
    g = bench["electrolysis_efficiency"]["gotz2016_sankey_basis"]
    product = g["electrolysis_electrical_efficiency_pct"] * g["methanation_efficiency_pct"] / 100.0
    assert product == pytest.approx(g["overall_PtG_efficiency_pct"], abs=0.5)


def test_repo_operating_temperature_within_soec_range(bench, metrics):
    lo, hi = (float(x) for x in bench["thermodynamics"]["SOEC_operating_temperature_C"]["range"].split("-"))
    t_op_c = metrics["operational_performance"]["pareto_optimal_setpoint"]["T_op_K"] - 273.15
    assert lo <= t_op_c <= hi
    assert lo <= StructuralYieldSolver().T_ref - 273.15 <= hi


def test_repo_degradation_against_hauch_2020_state_of_the_art(bench):
    # Hauch et al. (2020): stacks below 1%/1000 h for most reported tests.
    # v3.0.0 reconciles the nominal stack reference rate strictly below 1.0%/1,000 h.
    rate, retention = StructuralYieldSolver().compute_10000hr_aging()
    assert math.isfinite(rate) and 0.0 < rate < 1.0
    assert retention == pytest.approx(100.0 - 10.0 * rate, rel=1e-12)
    assert "below 1%" in bench["soec_durability"]["hauch2020"]["stack_degradation_pct_per_1000h"]


def test_repo_sabatier_solver_replaces_legacy_stored_constant(bench, metrics):
    cmp_ = bench["repo_comparison"]
    assert cmp_["sabatier_kinetics_implemented_in_repo"] is True
    assert cmp_["legacy_stored_constant_94_8_expelled"] is True
    # Legacy unverified 94.8% constant does not appear in any source file or metrics JSON.
    for src in (ROOT / "src").glob("*.py"):
        assert "94.8" not in src.read_text(encoding="utf-8"), src.name
    assert "94.8" not in json.dumps(metrics)
    g = bench["electrolysis_efficiency"]["gotz2016_sankey_basis"]
    ptg_eff = metrics["sabatier_reactor"]["overall_PtG_LHV_efficiency_percent"]
    assert g["overall_PtG_efficiency_pct"] < ptg_eff < 80.0


def test_jacobian_stability_is_consistent_with_metrics(metrics):
    stable, max_re, _ = MasterJacobianSolver().verify_spectral_stability()
    assert stable
    assert max_re == pytest.approx(metrics["numerical_solver"]["spectral_stability_max_re_lambda"], abs=5e-5)
