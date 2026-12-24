"""Unit tests verifying parametric SOEC kinetics, degradation sensitivity, stack efficiency, and Jacobian stability."""

import pytest
from src.structural_yield_solver import StructuralYieldSolver
from src.master_jacobian_solver import MasterJacobianSolver


def test_parametric_tsai_wu_sensitivity():
    solver = StructuralYieldSolver()
    ok, fi_nom, reserve = solver.verify_pareto_setpoint_integrity()
    assert ok is True
    assert fi_nom == pytest.approx(0.712304, abs=1e-4)
    assert reserve == pytest.approx((1.0 - fi_nom) * 100.0, rel=1e-9)

    # Increasing hydrostatic stress, overpotential, or temperature must increase FI
    _, fi_high_stress, _ = solver.verify_pareto_setpoint_integrity(sigma_h=55.0)
    _, fi_high_eta, _ = solver.verify_pareto_setpoint_integrity(eta_act=0.22)
    _, fi_high_T, _ = solver.verify_pareto_setpoint_integrity(T_op=1100.0)
    assert fi_high_stress > fi_nom
    assert fi_high_eta > fi_nom
    assert fi_high_T > fi_nom


def test_hauch_2020_degradation_parametric_sensitivity():
    solver = StructuralYieldSolver()
    r_nom, ret_nom = solver.compute_10000hr_aging()
    # Reconciled to Hauch et al. (2020) stack benchmark (< 1.0 %/1,000 h)
    assert r_nom == pytest.approx(0.850, rel=1e-3)
    assert r_nom < solver.hauch_stack_limit
    assert ret_nom == pytest.approx(91.50, abs=0.05)

    # Higher temperature, current density, or stress must increase degradation rate
    r_hot = solver.compute_degradation_rate(T_op=1100.0)
    r_cool = solver.compute_degradation_rate(T_op=990.0)
    r_high_j = solver.compute_degradation_rate(j_A_cm2=1.00)
    r_high_s = solver.compute_degradation_rate(sigma_h=60.0)
    assert r_cool < r_nom < r_hot
    assert r_high_j > r_nom
    assert r_high_s > r_nom


def test_soec_first_law_stack_efficiency():
    solver = StructuralYieldSolver()
    eff = solver.compute_soec_stack_efficiency()
    assert eff["V_cell_V"] == pytest.approx(1.322, abs=1e-4)
    assert eff["V_cell_V"] > eff["V_tn_steam_V"]  # slightly exothermic operation
    assert 90.0 < eff["eta_SOEC_stack_LHV_percent"] < 100.0
    assert 80.0 < eff["eta_SOEC_sys_LHV_percent"] < eff["eta_SOEC_stack_LHV_percent"]
    # Comparable to Hauch et al. (2020) 3.07 kWh/Nm^3 H2 pilot
    assert 2.9 < eff["specific_energy_DC_kWh_Nm3_H2"] < 3.4


def test_master_jacobian_spectral_stability():
    jsolver = MasterJacobianSolver()
    stable, max_re, _ = jsolver.verify_spectral_stability()
    assert bool(stable) is True
    assert max_re < 0.0
    _, _, atten = jsolver.simulate_transient_shock()
    assert atten >= 99.8
