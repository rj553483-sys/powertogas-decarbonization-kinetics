"""Unit tests for first-principles Sabatier CO2 methanation thermodynamics and Koschany LHHW 1D PFR solver."""

import json
import math
from pathlib import Path

import pytest

from src.sabatier_reactor_solver import (
    LHV_CH4_KJ_MOL,
    LHV_H2_KJ_MOL,
    SabatierReactorSolver,
)
from src.structural_yield_solver import StructuralYieldSolver

ROOT = Path(__file__).resolve().parents[1]


def test_nist_janaf_standard_enthalpy_and_hess_law():
    solver = SabatierReactorSolver()
    th_298 = solver.reaction_thermo(298.15)
    # Standard Sabatier enthalpy at 298.15 K is -165.0 kJ/mol (Gotz 2016 cites -165.1)
    assert th_298["dH_r_kJ_mol"] == pytest.approx(-165.00, abs=0.15)
    # Exact First-Law identity: 4*LHV(H2) - LHV(CH4) == -Delta_r H^0(298.15 K)
    assert 4.0 * LHV_H2_KJ_MOL - LHV_CH4_KJ_MOL == pytest.approx(-th_298["dH_r_kJ_mol"], abs=1e-2)
    # Exothermic reaction has negative dS_r (5 mol gas -> 3 mol gas)
    assert th_298["dS_r_J_mol_K"] < -150.0


def test_equilibrium_constant_and_van_t_hoff_monotonicity():
    solver = SabatierReactorSolver()
    temps_c = (250.0, 300.0, 350.0, 400.0, 450.0, 500.0, 550.0)
    keqs = [solver.reaction_thermo(t + 273.15)["K_eq"] for t in temps_c]
    # Strongly exothermic: K_eq decreases monotonically with T
    assert all(a > b for a, b in zip(keqs, keqs[1:]))
    # NIST-JANAF K_eq agrees within 10% of the Rengifo/Koschany correlation across 250-550 C
    for t in temps_c:
        th = solver.reaction_thermo(t + 273.15)
        ratio = th["K_eq"] / th["K_eq_koschany"]
        assert 0.90 <= ratio <= 1.10


def test_equilibrium_conversion_le_chatelier_trends_250_to_550C():
    solver = SabatierReactorSolver()
    # At fixed P = 10 bar, increasing T must decrease X_eq (exothermic)
    x_by_T = [solver.solve_equilibrium_conversion(t + 273.15, 10.0) for t in (250.0, 350.0, 450.0, 550.0)]
    assert all(a > b for a, b in zip(x_by_T, x_by_T[1:]))
    assert x_by_T[0] > 0.98
    assert x_by_T[-1] < 0.85

    # At fixed T = 400 C, increasing P must increase X_eq (Delta_nu = -2 < 0)
    x_by_P = [solver.solve_equilibrium_conversion(673.15, p) for p in (1.0, 5.0, 10.0, 20.0)]
    assert all(a < b for a, b in zip(x_by_P, x_by_P[1:]))


def test_lhhw_rate_vanishes_at_equilibrium():
    solver = SabatierReactorSolver()
    T_K, P_bar = 623.15, 10.0
    x_eq = solver.solve_equilibrium_conversion(T_K, P_bar)
    assert solver.lhhw_rate(T_K, P_bar, 0.1) > 0.0
    assert solver.lhhw_rate(T_K, P_bar, x_eq) == pytest.approx(0.0, abs=1e-12)
    assert solver.lhhw_rate(T_K, P_bar, min(0.999, x_eq + 0.01)) < 0.0


def test_isothermal_pfr_conversion_and_first_law_efficiency():
    solver = SabatierReactorSolver()
    soec = StructuralYieldSolver().compute_soec_stack_efficiency()
    res = solver.solve_isothermal_pfr(
        T_K=573.15,
        P_bar=20.0,
        tau_W_g_s_mol=30000.0,
        V_cell_SOEC=soec["V_cell_V"],
        eta_bop=soec["eta_bop"],
    )
    # Kinetic conversion strictly bounded by thermodynamic equilibrium
    assert 0.95 < res["X_CH4"] <= res["X_eq"]
    # Dry gas CH4 meets Gotz et al. (2016) >90% SNG threshold
    assert res["y_CH4_dry_percent"] > 90.0
    # Sabatier chemical LHV efficiency strictly below First-Law ceiling (82.94%)
    assert res["eta_meth_LHV_percent"] < res["eta_meth_LHV_theoretical_max_percent"]
    assert 78.0 < res["eta_meth_LHV_percent"] < 82.95
    # Overall SOEC + Sabatier PtG LHV efficiency physically between Gotz AEL/PEM (55%) and Hauch exergy (~80%)
    assert 65.0 < res["eta_PtG_LHV_percent"] < 78.0

    # Increasing catalyst space-time must increase conversion monotonically toward X_eq
    r_small = solver.solve_isothermal_pfr(T_K=573.15, P_bar=20.0, tau_W_g_s_mol=5000.0)
    r_large = solver.solve_isothermal_pfr(T_K=573.15, P_bar=20.0, tau_W_g_s_mol=60000.0)
    assert r_small["X_CH4"] < res["X_CH4"] < r_large["X_CH4"] <= res["X_eq"]


def test_metrics_json_matches_live_solver_outputs_with_zero_drift():
    with open(ROOT / "data" / "regenesis_verification_metrics.json", encoding="utf-8") as fh:
        metrics = json.load(fh)

    struct = StructuralYieldSolver()
    ok, fi, margin = struct.verify_pareto_setpoint_integrity()
    deg, ret = struct.compute_10000hr_aging()
    soec_eff = struct.compute_soec_stack_efficiency()

    sab = SabatierReactorSolver()
    pfr = sab.solve_isothermal_pfr(
        T_K=573.15,
        P_bar=20.0,
        tau_W_g_s_mol=30000.0,
        V_cell_SOEC=soec_eff["V_cell_V"],
        eta_bop=soec_eff["eta_bop"],
    )

    assert metrics["structural_integrity"]["failure_index_FI"] == pytest.approx(fi, abs=1e-5)
    assert metrics["structural_integrity"]["safety_margin_percent"] == pytest.approx(margin, abs=1e-3)
    assert metrics["structural_integrity"]["within_allowable_limit"] is ok
    assert metrics["durability"]["degradation_rate_per_1000hr_percent"] == pytest.approx(deg, abs=1e-4)
    assert metrics["durability"]["capacity_retention_10000hr_percent"] == pytest.approx(ret, abs=1e-3)
    assert metrics["sabatier_reactor"]["pfr_CO2_conversion_percent"] == pytest.approx(pfr["X_CH4_percent"], abs=1e-3)
    assert metrics["sabatier_reactor"]["equilibrium_CO2_conversion_percent"] == pytest.approx(pfr["X_eq_percent"], abs=1e-3)
    assert metrics["sabatier_reactor"]["overall_PtG_LHV_efficiency_percent"] == pytest.approx(pfr["eta_PtG_LHV_percent"], abs=1e-3)
    # Legacy unverified 94.8% constant must be completely expelled
    assert "methane_conversion_efficiency_percent" not in metrics["operational_performance"]
    assert "94.8" not in json.dumps(metrics)
