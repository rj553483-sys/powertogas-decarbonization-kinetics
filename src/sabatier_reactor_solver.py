"""
Project REGENESIS: First-Principles Sabatier CO2 Methanation Thermodynamic & LHHW Kinetic PFR Solver
Manuscript ID: APEN-D-26-26325 (Applied Energy)
Author: Jacob James Rasmussen (Independent Researcher, Wisconsin, USA)
ORCID: 0009-0009-7084-6523

Reaction:
    CO2(g) + 4 H2(g) <-> CH4(g) + 2 H2O(g)

Thermodynamics:
    NIST Chemistry WebBook / Chase (1998, JANAF 4th ed.) ideal-gas Shomate polynomials
    for CO2, H2, CH4, and H2O(g), yielding exact temperature-dependent Delta_r H^0(T),
    Delta_r S^0(T), Delta_r G^0(T), and K_eq(T) = exp(-Delta_r G^0(T) / (R * T)) at P^0 = 1 bar.

Kinetics:
    Koschany, Schlereth & Hinrichsen (2016), Appl. Catal. B 181, 504-516,
    doi:10.1016/j.apcatb.2015.07.026 (LHHW rate expression and parameters transcribed
    from Rengifo et al. 2024, Data in Brief 56, 110765, doi:10.1016/j.dib.2024.110765,
    Appendix E, Table E.2).

v3.0.0 Remediation:
    Replaces the legacy unverified methane conversion efficiency placeholder and
    computes real equilibrium conversion X_eq(T, P), 1D isothermal PFR LHHW conversion
    X_CH4, dry outlet CH4 mole fraction, and First-Law LHV chemical & PtG efficiencies.
"""

from __future__ import annotations

import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

R_GAS_J = 8.314462618       # J/(mol*K)
R_GAS_KJ = 8.314462618e-3   # kJ/(mol*K)
FARADAY = 96485.33212       # C/mol
M_CO2_G_MOL = 44.0095       # g/mol
M_CH4_G_MOL = 16.0425       # g/mol

# NIST Chemistry WebBook / Chase (1998, JANAF 4th ed.) ideal-gas Shomate parameters:
# (A, B, C, D, E, F, G, H, dHf_298_kJ_mol)
NIST_SHOMATE = {
    "CO2": (24.99735, 55.18696, -33.69137, 7.948387, -0.136638, -403.6075, 228.2431, -393.5224, -393.5224),
    "H2":  (33.066178, -11.363417, 11.432816, -2.772874, -0.158558, -9.980797, 172.707974, 0.0, 0.0),
    "CH4": (-0.703029, 108.4773, -42.52157, 5.862788, 0.678565, -76.84376, 158.7163, -74.87310, -74.87310),
    "H2O": (30.09200, 6.832514, 6.793435, -2.534480, 0.082139, -250.8810, 223.3967, -241.8264, -241.8264),
}

# Standard lower heating values (298.15 K, gaseous H2O product) consistent with NIST_SHOMATE
LHV_H2_KJ_MOL = -NIST_SHOMATE["H2O"][8]  # 241.8264 kJ/mol
LHV_CH4_KJ_MOL = (
    -NIST_SHOMATE["CO2"][8]
    - 2.0 * NIST_SHOMATE["H2O"][8]
    + NIST_SHOMATE["CH4"][8]
)  # 802.3021 kJ/mol

V_LHV_H2 = (LHV_H2_KJ_MOL * 1000.0) / (2.0 * FARADAY)  # 1.25318 V
V_TN_STEAM_HAUCH = 1.29  # V, Hauch et al. (2020), Science 370, eaba6118


class SabatierReactorSolver:
    """
    First-principles Sabatier CO2 methanation thermodynamic equilibrium and
    Koschany et al. (2016) LHHW 1D plug-flow reactor (PFR) solver.
    """

    def __init__(self):
        # Koschany et al. (2016) LHHW parameters (via Rengifo et al. 2024, Table E.2)
        self.T_ref = 555.0        # K
        self.k0 = 3.46e-4         # mol bar^-1 s^-1 g_cat^-1
        self.Ea = 77.5            # kJ/mol
        self.K_OH_0 = 0.50        # bar^-0.5
        self.dH_OH = 22.4         # kJ/mol
        self.K_H2_0 = 0.44        # bar^-0.5
        self.dH_H2 = -6.2         # kJ/mol
        self.K_mix_0 = 0.88       # bar^-0.5
        self.dH_mix = -10.0       # kJ/mol

    @staticmethod
    def species_thermo(species: str, T_K: float) -> tuple[float, float, float]:
        """Return (Cp_J_mol_K, H_kJ_mol, S_J_mol_K) for an ideal-gas species at T_K (P^0 = 1 bar)."""
        A, B, C, D, E, F, G, H, dHf = NIST_SHOMATE[species]
        t = T_K / 1000.0
        cp = A + B * t + C * t**2 + D * t**3 + E / (t**2)
        dH_sens = A * t + 0.5 * B * t**2 + (C / 3.0) * t**3 + 0.25 * D * t**4 - E / t + F - H
        H_abs = dHf + dH_sens
        S_abs = A * math.log(t) + B * t + 0.5 * C * t**2 + (D / 3.0) * t**3 - E / (2.0 * t**2) + G
        return cp, H_abs, S_abs

    def reaction_thermo(self, T_K: float) -> dict[str, float]:
        """Compute exact Sabatier reaction thermodynamics at T_K (P^0 = 1 bar)."""
        _, h_co2, s_co2 = self.species_thermo("CO2", T_K)
        _, h_h2, s_h2 = self.species_thermo("H2", T_K)
        _, h_ch4, s_ch4 = self.species_thermo("CH4", T_K)
        _, h_h2o, s_h2o = self.species_thermo("H2O", T_K)

        dH_r = h_ch4 + 2.0 * h_h2o - h_co2 - 4.0 * h_h2
        dS_r = s_ch4 + 2.0 * s_h2o - s_co2 - 4.0 * s_h2  # J/(mol*K)
        dG_r = dH_r - T_K * (dS_r * 1e-3)                # kJ/mol
        K_eq = math.exp(-dG_r / (R_GAS_KJ * T_K))
        K_eq_kosch = self.koschany_keq_correlation(T_K)
        return {
            "T_K": float(T_K),
            "T_C": float(T_K - 273.15),
            "dH_r_kJ_mol": float(dH_r),
            "dS_r_J_mol_K": float(dS_r),
            "dG_r_kJ_mol": float(dG_r),
            "K_eq": float(K_eq),
            "K_eq_koschany": float(K_eq_kosch),
        }

    @staticmethod
    def koschany_keq_correlation(T_K: float) -> float:
        """Equilibrium constant correlation printed in Rengifo et al. (2024) Eq. E.3."""
        return float(137.0 * (T_K ** -3.989) * math.exp(158.7 / (R_GAS_KJ * T_K)))

    def solve_equilibrium_conversion(
        self,
        T_K: float,
        P_bar: float,
        h2_co2_ratio: float = 4.0,
        keq_mode: str = "janaf",
    ) -> float:
        """Solve exact thermodynamic equilibrium CO2 conversion X_eq(T, P)."""
        if P_bar <= 0.0:
            raise ValueError("Pressure P_bar must be positive.")
        if h2_co2_ratio <= 0.0:
            raise ValueError("H2/CO2 molar ratio must be positive.")

        if keq_mode == "janaf":
            K_eq = self.reaction_thermo(T_K)["K_eq"]
        elif keq_mode == "koschany":
            K_eq = self.koschany_keq_correlation(T_K)
        else:
            raise ValueError(f"Unknown keq_mode: {keq_mode}")

        ln_Keq = math.log(K_eq)
        theta = float(h2_co2_ratio)
        x_max = min(1.0, theta / 4.0)

        def residual(X: float) -> float:
            num = X * ((2.0 * X) ** 2) * ((1.0 + theta - 2.0 * X) ** 2)
            den = (1.0 - X) * ((theta - 4.0 * X) ** 4)
            return math.log(num / den) - 2.0 * math.log(P_bar) - ln_Keq

        return float(brentq(residual, 1e-13, x_max - 1e-13, xtol=1e-12, rtol=1e-12))

    def compute_equilibrium_map(
        self,
        T_C_values=(250.0, 300.0, 350.0, 400.0, 450.0, 500.0, 550.0),
        P_bar_values=(1.0, 5.0, 10.0, 20.0),
        h2_co2_ratio: float = 4.0,
    ) -> list[dict[str, float]]:
        """Compute exact equilibrium conversion X_eq(T, P) across T and P grids."""
        rows = []
        for T_C in T_C_values:
            T_K = T_C + 273.15
            th = self.reaction_thermo(T_K)
            for P_bar in P_bar_values:
                x_eq = self.solve_equilibrium_conversion(T_K, P_bar, h2_co2_ratio=h2_co2_ratio)
                y_ch4_dry = self.dry_methane_mole_fraction(x_eq, h2_co2_ratio=h2_co2_ratio)
                rows.append({
                    "T_C": float(T_C),
                    "T_K": float(T_K),
                    "P_bar": float(P_bar),
                    "dH_r_kJ_mol": th["dH_r_kJ_mol"],
                    "dG_r_kJ_mol": th["dG_r_kJ_mol"],
                    "K_eq": th["K_eq"],
                    "X_eq": x_eq,
                    "X_eq_percent": 100.0 * x_eq,
                    "y_CH4_dry_percent": 100.0 * y_ch4_dry,
                })
        return rows

    def lhhw_rate(
        self,
        T_K: float,
        P_bar: float,
        X: float,
        h2_co2_ratio: float = 4.0,
        keq_mode: str = "janaf",
    ) -> float:
        """Koschany et al. (2016) LHHW rate of CO2 methanation r_CH4 [mol s^-1 g_cat^-1]."""
        theta = float(h2_co2_ratio)
        x_max = min(1.0, theta / 4.0)
        X_clamped = max(0.0, min(X, x_max - 1e-12))

        inv_diff = (1.0 / self.T_ref) - (1.0 / T_K)
        k = self.k0 * math.exp((self.Ea / R_GAS_KJ) * inv_diff)
        K_OH = self.K_OH_0 * math.exp((self.dH_OH / R_GAS_KJ) * inv_diff)
        K_H2 = self.K_H2_0 * math.exp((self.dH_H2 / R_GAS_KJ) * inv_diff)
        K_mix = self.K_mix_0 * math.exp((self.dH_mix / R_GAS_KJ) * inv_diff)

        if keq_mode == "janaf":
            K_eq = self.reaction_thermo(T_K)["K_eq"]
        elif keq_mode == "koschany":
            K_eq = self.koschany_keq_correlation(T_K)
        else:
            raise ValueError(f"Unknown keq_mode: {keq_mode}")

        n_tot = 1.0 + theta - 2.0 * X_clamped
        p_co2 = max(((1.0 - X_clamped) / n_tot) * P_bar, 1e-30)
        p_h2 = max(((theta - 4.0 * X_clamped) / n_tot) * P_bar, 1e-30)
        p_ch4 = max((X_clamped / n_tot) * P_bar, 0.0)
        p_h2o = max(((2.0 * X_clamped) / n_tot) * P_bar, 0.0)

        driving = (p_co2 ** 0.5) * (p_h2 ** 0.5) * (
            1.0 - (p_ch4 * (p_h2o ** 2)) / (K_eq * p_co2 * (p_h2 ** 4))
        )
        denom = (
            1.0
            + K_OH * p_h2o / (p_h2 ** 0.5)
            + K_H2 * (p_h2 ** 0.5)
            + K_mix * (p_co2 ** 0.5)
        )
        return float(k * driving / (denom ** 2))

    @staticmethod
    def dry_methane_mole_fraction(X: float, h2_co2_ratio: float = 4.0) -> float:
        """Dry outlet gas CH4 mole fraction after complete H2O condensation."""
        return float(X / (1.0 + h2_co2_ratio - 4.0 * X))

    @staticmethod
    def compute_lhv_efficiencies(
        X_CH4: float,
        h2_co2_ratio: float = 4.0,
        V_cell_SOEC: float = 1.322,
        eta_bop: float = 0.92,
    ) -> dict[str, float]:
        """
        Compute First-Law LHV efficiencies:
          - Sabatier chemical efficiency: eta_meth_LHV = (X * LHV_CH4) / (theta * LHV_H2)
          - SOEC DC stack LHV efficiency: eta_SOEC_stack_LHV = V_LHV_H2 / V_cell_SOEC
          - SOEC system LHV efficiency:   eta_SOEC_sys_LHV = eta_SOEC_stack_LHV * eta_bop
          - Overall PtG LHV efficiency:   eta_PtG_LHV = eta_SOEC_sys_LHV * eta_meth_LHV
        """
        eta_meth_lhv = (X_CH4 * LHV_CH4_KJ_MOL) / (h2_co2_ratio * LHV_H2_KJ_MOL)
        eta_soec_stack_lhv = V_LHV_H2 / V_cell_SOEC
        eta_soec_sys_lhv = eta_soec_stack_lhv * eta_bop
        eta_ptg_lhv = eta_soec_sys_lhv * eta_meth_lhv
        return {
            "eta_meth_LHV_percent": float(100.0 * eta_meth_lhv),
            "eta_meth_LHV_theoretical_max_percent": float(100.0 * LHV_CH4_KJ_MOL / (4.0 * LHV_H2_KJ_MOL)),
            "eta_SOEC_stack_LHV_percent": float(100.0 * eta_soec_stack_lhv),
            "eta_SOEC_sys_LHV_percent": float(100.0 * eta_soec_sys_lhv),
            "eta_PtG_LHV_percent": float(100.0 * eta_ptg_lhv),
            "V_cell_SOEC_V": float(V_cell_SOEC),
            "eta_bop": float(eta_bop),
        }

    def solve_isothermal_pfr(
        self,
        T_K: float = 573.15,
        P_bar: float = 20.0,
        tau_W_g_s_mol: float = 30000.0,
        F_CO2_0_mol_s: float | None = None,
        W_cat_g: float | None = None,
        h2_co2_ratio: float = 4.0,
        V_cell_SOEC: float = 1.322,
        eta_bop: float = 0.92,
        keq_mode: str = "janaf",
        n_points: int = 101,
    ) -> dict[str, object]:
        """
        Integrate the 1D isothermal plug-flow reactor (PFR) ODE:
            dX / dW = r_CH4(T, P, X) / F_CO2,0
        Default industrial design point:
            T = 300 C (573.15 K), P = 20 bar (Gotz et al. 2016 benchmark pressure),
            H2/CO2 = 4.0, tau_W = 30,000 g_cat*s/mol_CO2
            (189.4 kg Ni catalyst for 1,000 kg/hr CO2 feed = 6.312 mol/s).
        """
        if F_CO2_0_mol_s is not None and W_cat_g is not None:
            tau_final = float(W_cat_g) / float(F_CO2_0_mol_s)
            F_co2 = float(F_CO2_0_mol_s)
            W_total = float(W_cat_g)
        else:
            tau_final = float(tau_W_g_s_mol)
            F_co2 = (1000.0 * 1000.0) / (3600.0 * M_CO2_G_MOL) if F_CO2_0_mol_s is None else float(F_CO2_0_mol_s)
            W_total = tau_final * F_co2

        x_eq = self.solve_equilibrium_conversion(T_K, P_bar, h2_co2_ratio=h2_co2_ratio, keq_mode=keq_mode)
        tau_eval = np.linspace(0.0, tau_final, n_points)

        def ode_rhs(_tau: float, y: np.ndarray) -> list[float]:
            return [self.lhhw_rate(T_K, P_bar, float(y[0]), h2_co2_ratio=h2_co2_ratio, keq_mode=keq_mode)]

        sol = solve_ivp(
            ode_rhs,
            (0.0, tau_final),
            [0.0],
            method="Radau",
            t_eval=tau_eval,
            rtol=1e-9,
            atol=1e-11,
        )
        if not sol.success:
            raise RuntimeError(f"PFR ODE integration failed: {sol.message}")

        X_out = float(sol.y[0, -1])
        y_ch4_dry = self.dry_methane_mole_fraction(X_out, h2_co2_ratio=h2_co2_ratio)
        eff = self.compute_lhv_efficiencies(
            X_out, h2_co2_ratio=h2_co2_ratio, V_cell_SOEC=V_cell_SOEC, eta_bop=eta_bop
        )
        th = self.reaction_thermo(T_K)
        ch4_mass_kg_hr = (F_co2 * X_out * M_CH4_G_MOL * 3600.0) / 1000.0

        return {
            "T_K": float(T_K),
            "T_C": float(T_K - 273.15),
            "P_bar": float(P_bar),
            "h2_co2_ratio": float(h2_co2_ratio),
            "tau_W_g_s_mol": float(tau_final),
            "F_CO2_0_mol_s": float(F_co2),
            "W_cat_kg": float(W_total / 1000.0),
            "X_eq": x_eq,
            "X_eq_percent": float(100.0 * x_eq),
            "X_CH4": X_out,
            "X_CH4_percent": float(100.0 * X_out),
            "approach_to_equilibrium_percent": float(100.0 * X_out / x_eq),
            "y_CH4_dry_percent": float(100.0 * y_ch4_dry),
            "CH4_production_kg_hr": float(ch4_mass_kg_hr),
            "dH_r_kJ_mol": th["dH_r_kJ_mol"],
            "dG_r_kJ_mol": th["dG_r_kJ_mol"],
            "K_eq": th["K_eq"],
            "tau_profile": sol.t,
            "X_profile": sol.y[0],
            **eff,
        }


if __name__ == "__main__":
    solver = SabatierReactorSolver()
    print("=== SABATIER CO2 METHANATION THERMODYNAMIC & LHHW PFR VERIFICATION ===")
    print(f"Standard LHV_H2 = {LHV_H2_KJ_MOL:.2f} kJ/mol, LHV_CH4 = {LHV_CH4_KJ_MOL:.2f} kJ/mol")
    print(f"Max theoretical Sabatier chemical LHV efficiency (X=1): {100.0*LHV_CH4_KJ_MOL/(4*LHV_H2_KJ_MOL):.2f}%")
    print("\n--- Equilibrium Conversion X_eq(T, P) [H2/CO2 = 4.0] ---")
    for T_C in (250.0, 300.0, 350.0, 400.0, 450.0, 500.0, 550.0):
        T_K = T_C + 273.15
        th = solver.reaction_thermo(T_K)
        xs = [100.0 * solver.solve_equilibrium_conversion(T_K, P) for P in (1.0, 5.0, 10.0, 20.0)]
        print(
            f"  T={T_C:5.1f} C: dHr={th['dH_r_kJ_mol']:7.2f} kJ/mol, "
            f"dGr={th['dG_r_kJ_mol']:7.2f} kJ/mol, K_eq={th['K_eq']:9.2e} | "
            f"X_eq(1,5,10,20 bar) = {xs[0]:5.2f}%, {xs[1]:5.2f}%, {xs[2]:5.2f}%, {xs[3]:5.2f}%"
        )

    res = solver.solve_isothermal_pfr()
    print("\n--- Nominal Industrial Koschany (2016) LHHW 1D PFR Design Point ---")
    print(
        f"  T={res['T_C']:.1f} C, P={res['P_bar']:.1f} bar, tau_W={res['tau_W_g_s_mol']:.0f} g_cat*s/mol "
        f"(W_cat={res['W_cat_kg']:.1f} kg for 1,000 kg/hr CO2)"
    )
    print(
        f"  X_CH4={res['X_CH4_percent']:.2f}% (X_eq={res['X_eq_percent']:.2f}%, "
        f"approach={res['approach_to_equilibrium_percent']:.2f}%), "
        f"y_CH4_dry={res['y_CH4_dry_percent']:.2f}%"
    )
    print(
        f"  eta_meth_LHV={res['eta_meth_LHV_percent']:.2f}%, "
        f"eta_SOEC_sys_LHV={res['eta_SOEC_sys_LHV_percent']:.2f}%, "
        f"eta_PtG_LHV={res['eta_PtG_LHV_percent']:.2f}%"
    )
    assert res["X_CH4"] <= res["X_eq"]
    assert res["y_CH4_dry_percent"] > 90.0
    print("All Sabatier Reactor Solver checks PASSED successfully.")
