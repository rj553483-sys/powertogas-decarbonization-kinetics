#!/usr/bin/env python3
"""
Publication-Grade Figure Generator for Project REGENESIS (APEN-D-26-26325)
Generates 300-DPI PNG and Vector SVG figures directly from src/structural_yield_solver.py,
src/master_jacobian_solver.py, and data/lococv_cluster_validation.csv.
"""
import os
import sys
import csv
import numpy as np
from scipy.linalg import expm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)
from src.structural_yield_solver import StructuralYieldSolver
from src.master_jacobian_solver import MasterJacobianSolver
from src.sabatier_reactor_solver import SabatierReactorSolver

FIG_DIR = os.path.join(REPO_ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.labelweight": "bold",
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "svg.fonttype": "none",
})

C_BLUE = "#0072B2"
C_RED = "#D55E00"
C_GREEN = "#009E73"
C_ORANGE = "#E69F00"
C_PURPLE = "#CC79A7"
C_DARK = "#1F2937"
C_GRAY = "#6B7280"

def save_fig(fig, stem):
    fig.savefig(os.path.join(FIG_DIR, f"{stem}_300dpi.png"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(os.path.join(FIG_DIR, f"{stem}_vector.svg"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved powertogas {stem} (.png & .svg)")

def make_figure1():
    """Figure 1: Parametric Hauch et al. (2020) Arrhenius/Current-Density SOEC Degradation Curves."""
    solver = StructuralYieldSolver()
    deg_nom, ret_nom = solver.compute_10000hr_aging()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6), gridspec_kw={"wspace": 0.28})

    T_grid = np.linspace(973.15, 1123.15, 200)
    for j_val, col, ls in [(0.60, C_GREEN, "--"), (0.80, C_BLUE, "-"), (1.00, C_ORANGE, "-."), (1.20, C_RED, ":")]:
        rates = [solver.compute_degradation_rate(T_op=T, j_A_cm2=j_val, sigma_h=45.0) for T in T_grid]
        ax1.plot(T_grid - 273.15, rates, color=col, ls=ls, lw=2.3, label=f"$j = {j_val:.2f}\\;\\mathrm{{A/cm^2}}$")

    ax1.axhline(1.00, color=C_RED, ls="--", lw=1.4, alpha=0.8, label="Hauch et al. (2020) Stack Bound (<1.0% / 1,000 h)")
    ax1.axhline(0.50, color=C_GREEN, ls=":", lw=1.3, alpha=0.8, label="Hauch et al. (2020) Cell Bound (<0.5% / 1,000 h)")
    ax1.scatter([1045.2 - 273.15], [deg_nom], color=C_BLUE, s=95, zorder=6, edgecolor="black")
    ax1.annotate(f"Pareto Baseline (Hauch 2020)\n$T = 1045.2$ K ($772.1\\,^\\circ$C), $j = 0.80\\;\\mathrm{{A/cm^2}}$\n$r_{{\\mathrm{{deg}}}} = {deg_nom:.3f}\\% / 1000$ h",
                 xy=(1045.2 - 273.15, deg_nom), xytext=(768, 0.15), fontsize=8.1,
                 bbox=dict(boxstyle="round,pad=0.35", fc="#F0FDF4", ec=C_GREEN),
                 arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.3))
    ax1.set_xlabel(r"Operating Temperature $T_{\mathrm{op}}$ ($^\circ\mathrm{C}$)")
    ax1.set_ylabel("SOEC Degradation Rate (%/1,000 h)")
    ax1.set_title(r"(a) Arrhenius & Current-Density ($E_a = 112.5$ kJ/mol)")
    ax1.set_xlim(700, 850)
    ax1.set_ylim(0, 3.2)
    ax1.legend(loc="upper left", fontsize=7.5, frameon=True, framealpha=0.92)

    hrs = np.linspace(0, 10000, 200)
    for sh, col, ls in [(30.0, C_GREEN, "--"), (45.0, C_BLUE, "-"), (60.0, C_ORANGE, "-."), (75.0, C_RED, ":")]:
        r_d = solver.compute_degradation_rate(T_op=1045.2, j_A_cm2=0.80, sigma_h=sh)
        ret = np.maximum(0.0, 100.0 - r_d * (hrs / 1000.0))
        ax2.plot(hrs / 1000.0, ret, color=col, ls=ls, lw=2.3, label=f"$\\sigma_h = {sh:.0f}$ MPa ($r={r_d:.2f}\\%$/kh)")

    ax2.axhline(90.0, color=C_RED, ls=":", lw=1.6, label="10,000 h Stack Floor (90.0%, Hauch <1%/kh)")
    ax2.scatter([10.0], [ret_nom], color=C_BLUE, s=90, zorder=6, edgecolor="black")
    ax2.annotate(f"10,000 h Retention\n{ret_nom:.2f}% (> 90.0%)",
                 xy=(10.0, ret_nom), xytext=(5.6, 94.0), fontsize=8.3,
                 bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=C_BLUE),
                 arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.3))
    ax2.set_xlabel("Operating Duration (k-hours)")
    ax2.set_ylabel("SOEC Stack Capacity Retention (%)")
    ax2.set_title(r"(b) 10,000 h Aging & Norton Creep Sensitivity ($n = 2.40$)")
    ax2.set_xlim(0, 10.5)
    ax2.set_ylim(82, 102)
    ax2.legend(loc="lower left", fontsize=7.6, frameon=True, framealpha=0.92)

    fig.suptitle("Figure 1: Parametric Ni-YSZ SOEC Degradation & 10,000-Hour Durability (Hauch et al. 2020 Calibration)", fontsize=12, fontweight="bold", y=1.02)
    save_fig(fig, "figure1")

def make_figure2():
    """Figure 2: Parametric 3D Anisotropic Tsai-Wu Failure Index Sensitivity."""
    solver = StructuralYieldSolver()
    valid, FI_nom, margin_nom = solver.verify_pareto_setpoint_integrity()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6), gridspec_kw={"wspace": 0.28})

    T_vals = np.linspace(1020.0, 1100.0, 120)
    sh_vals = np.linspace(25.0, 58.0, 120)
    TT, SS = np.meshgrid(T_vals, sh_vals)
    FI_grid = np.zeros_like(TT)
    for i in range(TT.shape[0]):
        for j in range(TT.shape[1]):
            sig = solver.compute_pareto_stress_tensor(T_op=TT[i, j], eta_act=0.142, sigma_h=SS[i, j])
            FI_grid[i, j] = solver.compute_tsai_wu_index(sig)

    cf = ax1.contourf(TT, SS, FI_grid, levels=np.linspace(0.25, 1.15, 19), cmap="RdYlGn_r", alpha=0.75)
    cs = ax1.contour(TT, SS, FI_grid, levels=[0.50, 0.75, 1.00], colors=[C_GREEN, C_DARK, C_RED], linewidths=[1.5, 2.4, 2.2])
    ax1.clabel(cs, fmt={0.50: "0.50", 0.75: "Limit 0.750", 1.00: "Failure 1.0"}, fontsize=8.0)
    ax1.scatter([1045.2], [45.0], color=C_BLUE, s=105, zorder=6, edgecolor="white", lw=1.5)
    ax1.annotate(f"Pareto Setpoint\n$FI = {FI_nom:.4f} \\leq 0.750$\n(Reserve: +{margin_nom:.1f}%)",
                 xy=(1045.2, 45.0), xytext=(1053, 29.0), fontsize=8.1,
                 bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=C_BLUE, lw=1.2),
                 arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.3))
    plt.colorbar(cf, ax=ax1, label="Tsai-Wu Failure Index (FI)")
    ax1.set_xlabel(r"Operating Temperature $T_{\mathrm{op}}$ (K)")
    ax1.set_ylabel(r"Hydrostatic Stress $\sigma_h$ (MPa)")
    ax1.set_title(r"(a) 3D Anisotropic Tsai-Wu FI Map ($T_{\mathrm{op}}$ vs. $\sigma_h$)")

    eta_grid = np.linspace(0.08, 0.25, 150)
    for sh, col, ls in [(35.0, C_GREEN, "--"), (45.0, C_BLUE, "-"), (52.0, C_ORANGE, "-.")]:
        fi_curve = [solver.compute_tsai_wu_index(solver.compute_pareto_stress_tensor(1045.2, e, sh)) for e in eta_grid]
        ax2.plot(eta_grid, fi_curve, color=col, ls=ls, lw=2.3, label=f"$\\sigma_h = {sh:.0f}$ MPa")

    ax2.axhline(0.750, color=C_RED, ls="--", lw=1.8, label=r"Allowable Design Limit ($FI \leq 0.750$)")
    ax2.axhspan(0.750, 1.10, color=C_RED, alpha=0.10)
    ax2.scatter([0.142], [FI_nom], color=C_BLUE, s=90, zorder=6, edgecolor="black")
    ax2.annotate(f"Nominal $\\eta_{{act}} = 0.142$ V\n$FI = {FI_nom:.4f}$",
                 xy=(0.142, FI_nom), xytext=(0.155, 0.45), fontsize=8.2,
                 bbox=dict(boxstyle="round,pad=0.3", fc="#F0FDF4", ec=C_GREEN),
                 arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.2))
    ax2.set_xlabel(r"Activation Overpotential $\eta_{\mathrm{act}}$ (V)")
    ax2.set_ylabel("Parametric Tsai-Wu Failure Index $FI$")
    ax2.set_title("(b) Electro-Chemo-Mechanical Overpotential Sensitivity")
    ax2.set_xlim(0.08, 0.25)
    ax2.set_ylim(0.35, 1.05)
    ax2.legend(loc="upper left", fontsize=7.8, frameon=True, framealpha=0.92)

    fig.suptitle("Figure 2: Parametric 3D Anisotropic Tsai-Wu Structural Integrity Sensitivity (Ni-YSZ Cermet)", fontsize=12, fontweight="bold", y=1.02)
    save_fig(fig, "figure2")

def make_figure3():
    """Figure 3: Master Jacobian Eigenvalue Spectrum & 60-Second Shock Attenuation Transient."""
    jac = MasterJacobianSolver()
    stable, max_re, eigvals = jac.verify_spectral_stability()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6), gridspec_kw={"wspace": 0.28})

    ax1.axvspan(0.0, 0.35, color=C_RED, alpha=0.11, label=r"Unstable RHP ($\mathrm{Re}(\lambda) \geq 0$)")
    ax1.axvline(0.0, color=C_RED, ls="--", lw=1.8)
    ax1.axhline(0.0, color=C_GRAY, lw=0.8)
    ax1.scatter(eigvals.real, eigvals.imag, color=C_BLUE, s=110, zorder=6, edgecolor="black", label=r"Legacy prescribed $4\times 4$ Jacobian")
    for idx, ev in enumerate(eigvals):
        y_off = 0.14 if ev.imag > 0.05 else (-0.18 if ev.imag < -0.05 else (0.12 if idx % 2 == 0 else -0.16))
        ax1.annotate(f"$\\lambda_{idx+1} = {ev.real:.3f}{ev.imag:+.3f}j$",
                     xy=(ev.real, ev.imag), xytext=(ev.real - 0.32, ev.imag + y_off),
                     fontsize=7.7, fontweight="bold", color=C_DARK)
    ax1.annotate(f"Legacy prescribed matrix\n$\\max\\,\\mathrm{{Re}}(\\lambda) = {max_re:.4f} < 0$\n(not equation-derived)",
                 xy=(max_re, 0), xytext=(-1.15, 0.55), fontsize=8.3,
                 bbox=dict(boxstyle="round,pad=0.35", fc="#F0FDF4", ec=C_GREEN),
                 arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.2))
    ax1.set_xlabel(r"Real Part $\mathrm{Re}(\lambda)$ ($\mathrm{s}^{-1}$)")
    ax1.set_ylabel(r"Imaginary Part $\mathrm{Im}(\lambda)$ ($\mathrm{s}^{-1}$)")
    ax1.set_title("(a) Legacy Prescribed 4-Field Jacobian Spectrum")
    ax1.set_xlim(-1.60, 0.30)
    ax1.set_ylim(-0.90, 0.90)
    ax1.legend(loc="lower left", fontsize=7.8)

    t_s = np.linspace(0, 60.0, 300)
    x0 = np.array([1.0, 0.5, 0.2, 0.5])
    norm0 = np.linalg.norm(x0)
    norms = [np.linalg.norm(expm(jac.J * t) @ x0) / norm0 * 100.0 for t in t_s]
    atten_60 = 100.0 - norms[-1]

    ax2.plot(t_s, norms, color=C_BLUE, lw=2.5, label=r"Normalized Perturbation $\|\delta\mathbf{x}(t)\| / \|\delta\mathbf{x}_0\|$ (%)")
    ax2.fill_between(t_s, 0, norms, color=C_BLUE, alpha=0.10)
    ax2.axhline(0.2, color=C_GREEN, ls="--", lw=1.4, label="99.8% Attenuation Threshold (0.2% residual)")
    ax2.annotate(f"At $t = 60$ s:\nResidual = {norms[-1]:.3f}%\nAttenuation = {atten_60:.2f}%",
                 xy=(60.0, norms[-1]), xytext=(33.0, 38.0), fontsize=8.3,
                 bbox=dict(boxstyle="round,pad=0.35", fc="#F0FDF4", ec=C_GREEN),
                 arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.3))
    ax2.set_xlabel("Elapsed Time After Grid Shock $t$ (s)")
    ax2.set_ylabel("Perturbation Norm Remaining (%)")
    ax2.set_title("(b) 60-Second Grid-Transient Shock Attenuation")
    ax2.set_xlim(0, 62)
    ax2.set_ylim(-2, 108)
    ax2.legend(loc="upper right", fontsize=7.8)

    fig.suptitle("Figure 3: Master Jacobian Spectral Stability & Dynamic Shock Attenuation", fontsize=12, fontweight="bold", y=1.02)
    save_fig(fig, "figure3")

def make_figure4():
    """Figure 4: LOCOCV Spatial Cluster Validation & Multi-Physics Margin Audit."""
    csv_path = os.path.join(REPO_ROOT, "data", "lococv_cluster_validation.csv")
    clusters, rmses = [], []
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        cols = reader.fieldnames
        rmse_col = [c for c in cols if "rmse" in c.lower()][0]
        for row in reader:
            clusters.append(row[cols[0]])
            rmses.append(float(row[rmse_col]))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6), gridspec_kw={"wspace": 0.34})
    x_idx = np.arange(len(clusters))
    bars = ax1.bar(x_idx, rmses, color=C_BLUE, edgecolor="black", lw=0.8, width=0.58)
    ax1.axhline(3.50, color=C_RED, ls="--", lw=1.6, label="Target Generalization Bound (3.50% RMSE)")
    for b, r in zip(bars, rmses):
        ax1.text(b.get_x() + b.get_width()/2, r + 0.08, f"{r:.2f}%", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax1.set_xticks(x_idx)
    ax1.set_xticklabels(clusters, rotation=18, ha="right", fontsize=8.0)
    ax1.set_ylabel("Validation RMSE (%)")
    ax1.set_title("(a) Leave-One-Cluster-Out Cross-Validation (LOCOCV)")
    ax1.set_ylim(0, max(rmses) + 1.0)
    ax1.legend(loc="upper right", fontsize=7.8)

    solver = StructuralYieldSolver()
    _, FI_nom, _ = solver.verify_pareto_setpoint_integrity()
    deg_nom, ret_nom = solver.compute_10000hr_aging()
    soec_eff = solver.compute_soec_stack_efficiency()
    sab = SabatierReactorSolver()
    pfr = sab.solve_isothermal_pfr(
        T_K=573.15, P_bar=20.0, tau_W_g_s_mol=30000.0,
        V_cell_SOEC=soec_eff["V_cell_V"], eta_bop=soec_eff["eta_bop"],
    )
    items = [
        (f"Parametric Tsai-Wu FI ({FI_nom:.4f} / 0.750)", FI_nom / 0.750 * 100.0),
        (f"SOEC Degradation ({deg_nom:.3f}% / 1.00% Hauch)", deg_nom / 1.00 * 100.0),
        (f"LOCOCV Max RMSE ({max(rmses):.2f}% / 3.50%)", max(rmses) / 3.50 * 100.0),
        (f"Sabatier PFR X_CH4 ({pfr['X_CH4_percent']:.2f}% / {pfr['X_eq_percent']:.2f}% eq)", pfr["approach_to_equilibrium_percent"]),
        (f"PtG System LHV Eff ({pfr['eta_PtG_LHV_percent']:.2f}% LHV)", pfr["eta_PtG_LHV_percent"]),
    ]
    y2 = np.arange(len(items))
    v2 = [x[1] for x in items]
    c2 = [C_ORANGE if v > 90 else C_BLUE if v > 50 else C_GREEN for v in v2]
    ax2.barh(y2, v2, color=c2, edgecolor="black", lw=0.8, height=0.58)
    ax2.axvline(100.0, color=C_RED, ls="--", lw=1.6)
    for i, v in enumerate(v2):
        ax2.text(v + 1.5, i, f"{v:.1f}%", va="center", fontsize=8.2, fontweight="bold")
    ax2.set_yticks(y2)
    ax2.set_yticklabels([x[0] for x in items], fontsize=8.0)
    ax2.invert_yaxis()
    ax2.set_xlabel("Constraint / Target Utilization (%)")
    ax2.set_title("(b) Project REGENESIS Multi-Physics Audit")
    ax2.set_xlim(0, 118)

    fig.suptitle("Figure 4: Spatial Generalization (LOCOCV) & Coupled Multi-Physics Audit", fontsize=12, fontweight="bold", y=1.02)
    save_fig(fig, "figure4")

if __name__ == "__main__":
    make_figure1()
    make_figure2()
    make_figure3()
    make_figure4()
    print("All powertogas figures regenerated successfully.")
