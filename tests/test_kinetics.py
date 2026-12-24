"""Unit tests verifying parametric SOEC kinetics, degradation sensitivity, and Jacobian stability."""

import pytest
from src.structural_yield_solver import StructuralYieldSolver
from src.master_jacobian_solver import MasterJacobianSolver


def test_parametric_tsai_wu_sensitivity():
    solver = StructuralYieldSolver()
    ok, fi_nom, _ = solver.verify_pareto_setpoint_integrity()
    assert ok is True
    assert 0.55 <= fi_nom <= 0.75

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
    assert r_nom == pytest.approx(1.845, rel=1e-3)
    assert ret_nom == pytest.approx(81.55, abs=0.1)

    # Higher temperature, current density, or stress must increase degradation rate
    r_hot = solver.compute_degradation_rate(T_op=1100.0)
    r_cool = solver.compute_degradation_rate(T_op=990.0)
    r_high_j = solver.compute_degradation_rate(j_A_cm2=1.00)
    r_high_s = solver.compute_degradation_rate(sigma_h=60.0)
    assert r_cool < r_nom < r_hot
    assert r_high_j > r_nom
    assert r_high_s > r_nom


def test_master_jacobian_spectral_stability():
    jsolver = MasterJacobianSolver()
    stable, max_re, _ = jsolver.verify_spectral_stability()
    assert bool(stable) is True
    assert max_re < 0.0
    _, _, atten = jsolver.simulate_transient_shock()
    assert atten >= 99.8
