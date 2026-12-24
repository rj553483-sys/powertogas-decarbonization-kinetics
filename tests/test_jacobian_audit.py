"""Equation-derived Jacobian audit: legacy provenance, derivable Jacobians, Notebook #20 5-state mode."""

import json
from pathlib import Path

import numpy as np
import pytest

from src.master_jacobian_solver import (
    LEGACY_PRESCRIBED_JACOBIAN_4STATE,
    NOTEBOOK20_5STATE_ILLUSTRATIVE_JACOBIAN,
    MasterJacobianSolver,
)
from src.sabatier_reactor_solver import SabatierReactorSolver
from src.structural_yield_solver import StructuralYieldSolver

ROOT = Path(__file__).resolve().parents[1]


def test_no_hardcoded_matrix_literal_in_solver_class():
    src = (ROOT / "src" / "master_jacobian_solver.py").read_text(encoding="utf-8")
    body = src[src.index("class MasterJacobianSolver:"):]
    assert "-0.1200" not in body and "-3.5000" not in body


def test_audit_reports_no_time_domain_odes():
    a = MasterJacobianSolver().stability_audit()
    assert a["time_domain_governing_odes_defined"] is False
    assert a["equation_derived_time_domain_jacobian"] is None
    assert a["legacy_prescribed_4state_max_re"] == pytest.approx(-0.138878, abs=1e-6)


def test_sabatier_pfr_spatial_eigenvalue_matches_direct_rate_slope():
    j = MasterJacobianSolver().sabatier_pfr_spatial_jacobian()
    sab = SabatierReactorSolver()
    X = j["X_outlet"]
    h = 1.0e-6
    slope = (sab.lhhw_rate(573.15, 20.0, X) - sab.lhhw_rate(573.15, 20.0, X - h)) / h
    assert j["spatial_eigenvalue_dg_dX_per_g"] == pytest.approx(slope / j["F_CO2_0_mol_s"], rel=1e-6)
    assert j["spatial_eigenvalue_dg_dX_per_g"] < 0.0
    assert X < j["X_eq"]


def test_constitutive_sensitivities_match_analytical_stress_map():
    cs = MasterJacobianSolver().constitutive_sensitivity_jacobian()
    J = np.array(cs["jacobian"])
    st = StructuralYieldSolver()
    # sigma_3 = 13.5 * sigma_h / 45 -> d/d sigma_h = 0.3; tau_23 = 10.5 * eta / 0.142
    assert J[2, 2] == pytest.approx(13.5 / st.sigma_h_ref, rel=1e-6)
    assert J[3, 1] == pytest.approx(10.5 / st.eta_ref, rel=1e-6)
    assert J[0, 2] == pytest.approx(43.2 / st.sigma_h_ref, rel=1e-6)
    # one-sided slopes of sigma_1 w.r.t. T_op: 0 below T_ref, 0.25 above
    below = st.compute_pareto_stress_tensor(T_op=1045.1)[0]
    at = st.compute_pareto_stress_tensor(T_op=1045.2)[0]
    above = st.compute_pareto_stress_tensor(T_op=1045.3)[0]
    assert (at - below) / 0.1 == pytest.approx(0.0, abs=1e-9)
    assert (above - at) / 0.1 == pytest.approx(0.25, rel=1e-9)
    assert J[0, 0] == pytest.approx(0.125, rel=1e-6)


def test_notebook20_five_state_unstable_mode_is_reproduced_and_disclosed():
    five = MasterJacobianSolver.notebook20_five_state_spectrum()
    direct = np.sort(np.real(np.linalg.eigvals(NOTEBOOK20_5STATE_ILLUSTRATIVE_JACOBIAN)))
    assert np.allclose(np.real(five["eigenvalues"]), direct)
    assert five["max_re"] == pytest.approx(0.3044, abs=5e-5)
    assert five["unstable"] is True
    assert five["equation_derived"] is False
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert "+0.3044" in readme


def test_metrics_json_contains_jacobian_audit():
    m = json.loads((ROOT / "data" / "regenesis_verification_metrics.json").read_text(encoding="utf-8"))
    a = m["jacobian_audit"]
    assert a["time_domain_governing_odes_defined"] is False
    assert a["notebook20_illustrative_5state"]["unstable"] is True
    assert a["notebook20_illustrative_5state"]["max_re_lambda"] == pytest.approx(0.3044, abs=5e-5)
    assert m["master_jacobian_matrix"] == LEGACY_PRESCRIBED_JACOBIAN_4STATE.tolist()
    assert "LEGACY" in m["numerical_solver"]["spectral_stability_basis"]
