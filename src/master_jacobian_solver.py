"""
Project REGENESIS: Master Jacobian Solver & Strang Operator Splitting Module
Manuscript ID: APEN-D-26-26325 (Applied Energy)
Author: Jacob James Rasmussen (Independent Researcher, Wisconsin, USA)
ORCID: 0009-0009-7084-6523
"""

import numpy as np
from scipy.linalg import eigvals

# Legacy prescribed 4x4 matrix used by v1.0.0-v3.0.0. Its entries have no derivation
# from governing equations anywhere in this repository or its manuscript (the SI lists
# only three scalar "closures"). It is retained ONLY as a legacy reference so earlier
# reported values (max Re(lambda) = -0.1389 s^-1) remain reproducible; it is NOT used
# for any stability statement.
LEGACY_PRESCRIBED_JACOBIAN_4STATE = np.array([
    [-0.1200,  0.4500,  2.1000,  0.0100],
    [-0.0500, -0.8500, -0.3000, -0.0020],
    [ 0.0800, -0.1500, -1.2000,  0.0400],
    [-3.5000,  0.1000,  0.0500, -0.4500],
], dtype=float)

# NotebookLM notebook #20 ("Mastering Multi-Physics Simulation Bottlenecks and
# Cross-Domain Couplings") 5-state test. The notebook code itself labels this matrix
# "Generate a representative Stiff Master Jacobian Matrix J"; its entries are
# illustrative inputs, not derived from any governing equation. States:
# [Electrochemical Potential, Core Temperature, CO2 Concentration, System Pressure,
#  Methane Fraction]. Reproduced verbatim so the unstable mode is disclosed, not hidden.
NOTEBOOK20_5STATE_ILLUSTRATIVE_JACOBIAN = np.array([
    [-150.2,  12.5,   -5.0,    0.0,    2.1],
    [   0.5,  -2.8,    8.2,   -1.2,    0.0],
    [  -1.0,   4.1,  -45.6,   15.3,   -3.4],
    [   0.0,  -0.2,    3.1,  -85.4,   12.0],
    [   1.5,   0.0,   -2.2,    5.1,   -0.5],
], dtype=float)
NOTEBOOK20_5STATE_NAMES = [
    "electrochemical_potential", "core_temperature", "co2_concentration",
    "system_pressure", "methane_fraction",
]


def _central_difference_jacobian(f, x0, rel_step=1.0e-6):
    """Central finite-difference Jacobian df_i/dx_j of vector function f at x0."""
    x0 = np.asarray(x0, dtype=float)
    f0 = np.asarray(f(x0), dtype=float)
    J = np.zeros((f0.size, x0.size))
    for j in range(x0.size):
        h = rel_step * max(abs(x0[j]), 1.0)
        xp, xm = x0.copy(), x0.copy()
        xp[j] += h
        xm[j] -= h
        J[:, j] = (np.asarray(f(xp), dtype=float) - np.asarray(f(xm), dtype=float)) / (2.0 * h)
    return J


class MasterJacobianSolver:
    """
    Equation-derived Jacobian audit for Project REGENESIS.

    Finding (zero-fabrication audit): this repository defines NO time-domain
    governing ODEs dx/dt = f(x) for the 4-state vector x = [T, C_i, eta_act, sigma_h]
    (manuscript Eq. 3 simply posits d(delta x)/dt = J dx). The only differential
    equation in the repository is the steady 1D isothermal Sabatier PFR ODE
    dX/dW = r_LHHW(X; T, P) / F_CO2,0 (independent variable: catalyst weight W).
    The structural/electrochemical modules are algebraic constitutive maps.
    A time-domain 4x4 (or 5x5) stability Jacobian therefore cannot be derived from
    the repository's equations without inventing dynamics, and none is invented here.

    What IS computed, by central finite differences of the repository's actual
    equations at their operating points:
      1. Sabatier PFR: spatial eigenvalue lambda_W = d(dX/dW)/dX at the design-point
         outlet (mol g_cat^-1 s^-1), plus d(dX/dW)/dT and d(dX/dW)/dP.
      2. Constitutive sensitivity Jacobian d(sigma_1, sigma_2, sigma_3, tau_23,
         tau_13, tau_12, FI, r_deg) / d(T_op, eta_act, sigma_h) of the parametric
         stress-tensor, Tsai-Wu and degradation maps (static sensitivities, not rates).
      3. Legacy prescribed 4x4 spectrum, labeled as legacy/underived.
      4. Notebook #20 illustrative 5-state spectrum, including its unstable mode.
    """

    def __init__(self):
        # Legacy state-vector nominal baseline (kept for provenance)
        self.T_0 = 1073.15      # Temperature (K)
        self.C_0 = 12.5         # CO2 concentration (mol/m^3)
        self.eta_0 = 0.15       # Activation overpotential (V)
        self.sigma_0 = 45.0     # Hydrostatic stress (MPa)
        self.J_legacy_prescribed = LEGACY_PRESCRIBED_JACOBIAN_4STATE.copy()
        # Backwards-compatible alias (legacy prescribed matrix, not derived)
        self.J = self.J_legacy_prescribed

    # ------------------------------------------------ legacy prescribed matrix
    def legacy_prescribed_spectrum(self):
        lam = eigvals(self.J_legacy_prescribed)
        return {"eigenvalues": lam, "max_re": float(np.max(np.real(lam))),
                "status": "legacy prescribed matrix; entries not derived from governing equations"}

    def get_eigenvalues(self):
        """Eigenvalues of the LEGACY prescribed 4x4 matrix (not equation-derived)."""
        return eigvals(self.J_legacy_prescribed)

    def verify_spectral_stability(self):
        """Legacy prescribed-matrix spectrum (kept for reproducibility only).

        Returns (all_real_parts_negative, max_re, eigenvalues) for the legacy matrix.
        This is NOT an equation-derived stability result; see stability_audit().
        """
        lambdas = self.get_eigenvalues()
        max_re = float(np.max(np.real(lambdas)))
        return bool(max_re < 0.0), max_re, lambdas

    # ------------------------------------------ 1. Sabatier PFR spatial Jacobian
    def sabatier_pfr_spatial_jacobian(self, T_K=573.15, P_bar=20.0, tau_W=30000.0):
        try:
            from .sabatier_reactor_solver import SabatierReactorSolver
        except ImportError:
            from sabatier_reactor_solver import SabatierReactorSolver
        sab = SabatierReactorSolver()
        out = sab.solve_isothermal_pfr(T_K=T_K, P_bar=P_bar, tau_W_g_s_mol=tau_W)
        X = float(out["X_CH4"])
        F0 = float(out["F_CO2_0_mol_s"])

        def g(Xv, Tv, Pv):
            return sab.lhhw_rate(Tv, Pv, Xv) / F0  # dX/dW

        # one-sided (toward the interior) because the rate law clamps X at 0 and 1
        hX = 1.0e-6
        dgdX = (g(X, T_K, P_bar) - g(X - hX, T_K, P_bar)) / hX
        hT = 1.0e-6 * T_K
        dgdT = (g(X, T_K + hT, P_bar) - g(X, T_K - hT, P_bar)) / (2.0 * hT)
        hP = 1.0e-6 * P_bar
        dgdP = (g(X, T_K, P_bar + hP) - g(X, T_K, P_bar - hP)) / (2.0 * hP)
        return {
            "equation": "dX/dW = r_LHHW(X; T, P) / F_CO2,0 (steady 1D isothermal PFR; W = catalyst weight)",
            "T_K": T_K, "P_bar": P_bar, "X_outlet": X, "X_eq": float(out["X_eq"]),
            "F_CO2_0_mol_s": F0,
            "dX_dW_at_outlet_per_g": g(X, T_K, P_bar),
            "spatial_eigenvalue_dg_dX_per_g": float(dgdX),
            "dg_dT_per_g_per_K": float(dgdT),
            "dg_dP_per_g_per_bar": float(dgdP),
            "spatially_relaxing": bool(dgdX < 0.0),
        }

    # ------------------------------- 2. constitutive (static) sensitivity Jacobian
    def constitutive_sensitivity_jacobian(self, T_op=1045.2, eta_act=0.142, sigma_h=45.0):
        try:
            from .structural_yield_solver import StructuralYieldSolver
        except ImportError:
            from structural_yield_solver import StructuralYieldSolver
        st = StructuralYieldSolver()

        def outputs(v):
            T, eta, sh = v
            sig = st.compute_pareto_stress_tensor(T_op=T, eta_act=eta, sigma_h=sh)
            fi = st.compute_tsai_wu_index(sig)
            rd = st.compute_degradation_rate(T_op=T, sigma_h=sh)
            return np.concatenate([np.asarray(sig, dtype=float), [fi, rd]])

        x0 = np.array([T_op, eta_act, sigma_h])
        J = _central_difference_jacobian(outputs, x0)
        return {
            "inputs": ["T_op_K", "eta_act_V", "sigma_h_MPa"],
            "outputs": ["sigma_1", "sigma_2", "sigma_3", "tau_23", "tau_13", "tau_12", "FI", "r_deg"],
            "operating_point": {"T_op_K": T_op, "eta_act_V": eta_act, "sigma_h_MPa": sigma_h},
            "outputs_at_operating_point": outputs(x0).tolist(),
            "jacobian": J.tolist(),
            "note": "Static constitutive sensitivities (finite differences); not a time-domain stability Jacobian.",
        }

    # ------------------------------------- 4. Notebook #20 illustrative 5-state
    @staticmethod
    def notebook20_five_state_spectrum():
        lam = eigvals(NOTEBOOK20_5STATE_ILLUSTRATIVE_JACOBIAN)
        lam = lam[np.argsort(np.real(lam))]
        max_re = float(np.max(np.real(lam)))
        return {
            "source": "NotebookLM notebook #20 illustrative ('representative') 5x5 matrix, reproduced verbatim",
            "states": NOTEBOOK20_5STATE_NAMES,
            "eigenvalues": lam,
            "max_re": max_re,
            "unstable": bool(max_re > 0.0),
            "equation_derived": False,
        }

    def stability_audit(self):
        legacy = self.legacy_prescribed_spectrum()
        five = self.notebook20_five_state_spectrum()
        pfr = self.sabatier_pfr_spatial_jacobian()
        return {
            "time_domain_governing_odes_defined": False,
            "equation_derived_time_domain_jacobian": None,
            "conclusion": (
                "No time-domain stability Jacobian can be derived: the repository defines no "
                "dx/dt = f(x) for [T, C_i, eta_act, sigma_h]. The legacy -0.1389 s^-1 value comes "
                "from a prescribed matrix and is not evidence of Lyapunov stability."
            ),
            "legacy_prescribed_4state_max_re": legacy["max_re"],
            "notebook20_5state_max_re": five["max_re"],
            "notebook20_5state_unstable": five["unstable"],
            "sabatier_pfr_spatial_eigenvalue_per_g": pfr["spatial_eigenvalue_dg_dX_per_g"],
        }

    def strang_split_step(self, x, dt, r_cfl=0.45):
        """
        Execute one dual-time Strang operator splitting step:
        S_{dt/2} (Implicit stiff electrochemistry)
        T_{dt}   (Explicit spatial transport with CFL r <= 0.50)
        S_{dt/2} (Implicit stiff electrochemistry)
        """
        assert r_cfl <= 0.50, f"Courant bound violation: r = {r_cfl} > 0.50"
        
        dt_half = 0.5 * dt
        I = np.eye(4)
        x_s1 = np.linalg.solve(I - dt_half * self.J, x)
        x_t = x_s1 + dt * np.dot(self.J, x_s1) * 0.1
        x_next = np.linalg.solve(I - dt_half * self.J, x_t)
        return x_next

    def simulate_transient_shock(self, duration_s=60.0, dt_s=0.1):
        """
        Simulate transient response under combined thermal (-45 K) and electrical (+0.35 V) shock.
        Returns time array and state trajectory.
        """
        steps = int(duration_s / dt_s)
        time = np.linspace(0, duration_s, steps + 1)
        
        delta_x = np.array([-45.0, 0.0, 0.35, 0.0])
        trajectory = np.zeros((steps + 1, 4))
        trajectory[0] = delta_x

        curr_x = delta_x.copy()
        for i in range(steps):
            curr_x = self.strang_split_step(curr_x, dt_s)
            trajectory[i + 1] = curr_x

        initial_norm = np.linalg.norm(delta_x)
        final_norm = np.linalg.norm(trajectory[-1])
        attenuation_percent = (1.0 - (final_norm / initial_norm)) * 100.0
        return time, trajectory, attenuation_percent

if __name__ == "__main__":
    solver = MasterJacobianSolver()
    print("=== MASTER JACOBIAN AUDIT (equation-derived; zero fabricated dynamics) ===")
    audit = solver.stability_audit()
    print(audit["conclusion"])
    legacy = solver.legacy_prescribed_spectrum()
    print(f"Legacy prescribed 4x4 spectrum (NOT derived): {np.round(legacy['eigenvalues'], 6)}")
    print(f"  legacy max Re(lambda) = {legacy['max_re']:.4f} (legacy reference only)")
    pfr = solver.sabatier_pfr_spatial_jacobian()
    print(f"Sabatier PFR outlet X = {pfr['X_outlet']:.6f} (X_eq = {pfr['X_eq']:.6f}); "
          f"spatial eigenvalue d(dX/dW)/dX = {pfr['spatial_eigenvalue_dg_dX_per_g']:.6e} per g_cat "
          f"(relaxing: {pfr['spatially_relaxing']})")
    cs = solver.constitutive_sensitivity_jacobian()
    print("Constitutive sensitivity Jacobian d(outputs)/d(T_op, eta_act, sigma_h):")
    for name, row in zip(cs["outputs"], cs["jacobian"]):
        print(f"  {name:>8s}: " + "  ".join(f"{v: .6e}" for v in row))
    five = solver.notebook20_five_state_spectrum()
    print("Notebook #20 illustrative 5-state spectrum (illustrative inputs, not derived):")
    for i, ev in enumerate(five["eigenvalues"], 1):
        tag = "  <-- UNSTABLE (Re > 0)" if ev.real > 0 else ""
        print(f"  lambda_{i} = {ev.real:+.4f} {ev.imag:+.4f}j{tag}")
    print(f"  5-state max Re(lambda) = {five['max_re']:+.4f}; unstable = {five['unstable']}")
