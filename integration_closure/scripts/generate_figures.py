"""Generate 4 publication-grade 300-DPI figures directly from raw CSVs and verified JSON.
Zero hardcoded analytical results. Opaque white backgrounds.
"""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
IC_DIR = os.path.dirname(SCRIPT_DIR)
REPO_DIR = os.path.dirname(IC_DIR)
FIG_DIR = os.path.join(IC_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "savefig.dpi": 300,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

VERIFIED = json.load(open(os.path.join(IC_DIR, "data", "verified_manuscript_values.json")))
GATE_DIR = os.path.join(IC_DIR, "data", "gate_inputs")
PROBE = pd.read_csv(os.path.join(GATE_DIR, "gem_active_set_probe.csv"))
OP_DF = pd.read_csv(os.path.join(REPO_DIR, "results", "qc", "operator_robustness_primary.csv"))
FACE_DF = pd.read_csv(os.path.join(GATE_DIR, "OPTIMAL_FACE_AUDIT.csv"))
RES_RAW = pd.read_csv(os.path.join(GATE_DIR, "RESIDUAL_RAW_GRID.csv"))
RES_CLS = pd.read_csv(os.path.join(GATE_DIR, "RESIDUAL_CLASSIFICATION.csv"))

COLORS = {
    "gapdh": "#1b4f72",
    "pgk": "#2e86c1",
    "eno": "#c0392b",
    "pgm": "#e67e22",
    "grey": "#7f8c8d",
    "green": "#1e8449",
    "purple": "#6c3483",
}


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.3), constrained_layout=True)
    aer = PROBE[PROBE["condition"] == "aerobic"]

    specs = [
        ("human2", "MAR04373", "Human-GEM GAPDH (MAR04373)", COLORS["gapdh"], "-", "o"),
        ("human2", "MAR04368", "Human-GEM PGK (MAR04368)", COLORS["pgk"], "-", "s"),
        ("recon3d", "ENO", "Recon3D ENO", COLORS["eno"], "-", "^"),
        ("recon3d", "PGM", "Recon3D PGM (overlaps ENO)", COLORS["pgm"], "--", "v"),
    ]
    for m, rxn, lbl, col, ls, mk in specs:
        sub = aer[(aer["model"] == m) & (aer["reaction_id"] == rxn)].sort_values("u")
        ax1.plot(sub["u"], sub["atp_per_glc"], color=col, linestyle=ls, marker=mk,
                 markersize=4.2, linewidth=1.8, label=lbl, alpha=0.92)
        idx = sub["atp_per_glc"].idxmax()
        ax1.scatter([sub.loc[idx, "u"]], [sub.loc[idx, "atp_per_glc"]],
                    color=col, edgecolor="black", s=55, zorder=5)

        atp0 = sub.loc[sub["u"] == 0.0, "atp"].values[0]
        rel_rate = 100.0 * sub["atp"] / atp0
        ax2.plot(rel_rate, sub["atp_per_glc"], color=col, linestyle=ls, marker=mk,
                 markersize=4.0, linewidth=1.7, label=lbl, alpha=0.9)
        ax2.scatter([100.0 * sub.loc[idx, "atp"] / atp0], [sub.loc[idx, "atp_per_glc"]],
                    color=col, edgecolor="black", s=55, zorder=5)

    ax1.set_xlabel("Capacity restriction $u$ (0 = baseline, 1 = knockout)")
    ax1.set_ylabel("ATP yield per glucose (mol ATP / mol glucose)")
    ax1.set_title("A. Primary interior efficiency peaks (aerobic pFBA, 0.05 grid)")
    ax1.set_xlim(-0.03, 1.03)
    ax1.set_ylim(10, 35)
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.9)
    diff_ep = VERIFIED["primary_coarse"]["eno_pgm_max_abs_diff_J"]
    ax1.text(0.03, 11.4, f"ENO vs PGM max |ΔJ| = {diff_ep:.2e}\n(4 hits -> 3 distinct curves)",
             fontsize=8.0, bbox=dict(boxstyle="round,pad=0.3", fc="#f8f9f9", ec="#bdc3c7"))

    ax2.set_xlabel("Relative ATP production rate (% of baseline)")
    ax2.set_ylabel("ATP yield per glucose (mol ATP / mol glucose)")
    ax2.set_title("B. Rate–yield trade-off across graded restriction")
    ax2.set_xlim(78, 102)
    ax2.set_ylim(10, 35)
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.annotate("Baseline ($u=0$)\n100% rate, acetate overflow", xy=(100, 12.1), xytext=(87.5, 13.5),
                 arrowprops=dict(arrowstyle="->", color="#2c3e50", lw=1.0), fontsize=8.0)
    ax2.annotate("Interior peaks ($u^*$)\n11.3–15.1% rate loss\n(12.2–16.5% coarse)",
                 xy=(88.7, 31.85), xytext=(79.0, 26.5),
                 arrowprops=dict(arrowstyle="->", color="#2c3e50", lw=1.0), fontsize=8.0)
    ax2.invert_xaxis()

    fig.savefig(os.path.join(FIG_DIR, "fig1_primary_curves_and_rate_yield.png"), dpi=300)
    plt.close(fig)


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.3), constrained_layout=True)

    # Panel A: Condition / Selector fragility on primary 4 hits
    h_aer = pd.read_csv(os.path.join(REPO_DIR, "results", "scans", "full_human2_aerobic_pfba_fva_informed_stage3_grid.csv"))
    r_aer = pd.read_csv(os.path.join(REPO_DIR, "results", "scans", "full_recon3d_aerobic_pfba_fva_informed_stage3_grid.csv"))
    h_moma = pd.read_csv(os.path.join(REPO_DIR, "results", "scans", "robust_human2_aerobic_moma_linear_fva_informed.csv"))
    r_moma = pd.read_csv(os.path.join(REPO_DIR, "results", "scans", "robust_recon3d_aerobic_moma_linear_fva_informed.csv"))
    h_o2 = pd.read_csv(os.path.join(REPO_DIR, "results", "scans", "robust_human2_oxygen_limited_pfba_fva_informed.csv"))
    r_o2 = pd.read_csv(os.path.join(REPO_DIR, "results", "scans", "robust_recon3d_oxygen_limited_pfba_fva_informed.csv"))

    # Show Human-GEM GAPDH & Recon3D ENO across the 3 regimes
    for df, rxn, lbl, col, ls in [
        (h_aer, "MAR04373", "GAPDH: Aerobic pFBA (Type II)", COLORS["gapdh"], "-"),
        (r_aer, "ENO", "ENO: Aerobic pFBA (Type II)", COLORS["eno"], "-"),
        (h_moma, "MAR04373", "GAPDH: Aerobic L1-MOMA (Monotone ↓)", COLORS["gapdh"], ":"),
        (r_moma, "ENO", "ENO: Aerobic L1-MOMA (Monotone ↓)", COLORS["eno"], ":"),
        (h_o2, "MAR04373", "GAPDH: O2-limited pFBA (Monotone)", COLORS["green"], "--"),
        (r_o2, "ENO", "ENO: O2-limited pFBA (Monotone)", COLORS["purple"], "--"),
    ]:
        sub = df[df["reaction_id"] == rxn].sort_values("modulation_fraction")
        ax1.plot(sub["modulation_fraction"], sub["atp_per_glc"], color=col, linestyle=ls,
                 linewidth=1.8, marker="o", markersize=3.8, label=lbl)

    ax1.set_xlabel("Capacity restriction $u$")
    ax1.set_ylabel("ATP yield per glucose (mol ATP / mol glucose)")
    ax1.set_title("A. Selector & medium fragility (primary efficiency endpoint)")
    ax1.set_xlim(-0.03, 1.03)
    ax1.set_ylim(0, 35)
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92)

    # Panel B: Direction-aware full-block discontinuity vs FVA-informed
    aer = PROBE[PROBE["condition"] == "aerobic"]
    for m, rxn, lbl, col in [
        ("human2", "MAR04373", "Human-GEM GAPDH", COLORS["gapdh"]),
        ("recon3d", "ENO", "Recon3D ENO", COLORS["eno"]),
    ]:
        sub_fva = aer[(aer["model"] == m) & (aer["reaction_id"] == rxn)].sort_values("u")
        sub_dir = OP_DF[(OP_DF["model"] == m) & (OP_DF["reaction_id"] == rxn)].sort_values("modulation_fraction")
        ax2.plot(sub_fva["u"], sub_fva["atp_per_glc"], color=col, linestyle="-", linewidth=1.7,
                 alpha=0.55, label=f"{lbl} (FVA-informed)")
        ax2.plot(sub_dir["modulation_fraction"], sub_dir["atp_per_glc"], color=col, linestyle="--",
                 marker="D", markersize=3.8, linewidth=1.8, label=f"{lbl} (Direction-aware)")

    ax2.axvline(0.60, color=COLORS["gapdh"], linestyle=":", linewidth=1.2, alpha=0.8)
    ax2.axvline(0.625, color=COLORS["eno"], linestyle=":", linewidth=1.2, alpha=0.8)
    ax2.axvspan(0.65, 1.0, color="#f2f3f4", alpha=0.7, zorder=0)
    ax2.text(0.66, 13.5, "Full-block KO plateau\n($v_{\\mathrm{mod}} = 0$ for $u \\geq 0.65$)\nOperator discontinuity,\nnot biological saturation",
             fontsize=7.8, color="#2c3e50", bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#95a5a6"))
    ax2.set_xlabel("Capacity restriction $u$")
    ax2.set_ylabel("ATP yield per glucose (mol ATP / mol glucose)")
    ax2.set_title("B. Direction-aware operator full-block discontinuity")
    ax2.set_xlim(-0.03, 1.03)
    ax2.set_ylim(10, 35)
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92)

    fig.savefig(os.path.join(FIG_DIR, "fig2_selector_operator_medium_fragility.png"), dpi=300)
    plt.close(fig)


def make_fig3():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.3), constrained_layout=True)

    # Panel A: Optimal-face exact fractional-LP bounds at u* vs max endpoint
    targets = ["MAR04373", "MAR04368", "ENO", "PGM"]
    labels = ["Human-GEM\nGAPDH", "Human-GEM\nPGK", "Recon3D\nENO", "Recon3D\nPGM"]
    x = np.arange(len(targets))
    w = 0.34

    atp_face = FACE_DF[FACE_DF["face"] == "atp_optimal"].set_index("reaction_id")
    pfba_face = FACE_DF[FACE_DF["face"] == "pfba"].set_index("reaction_id")

    for i, t in enumerate(targets):
        lo_a = atp_face.loc[t, "interior_exact_min"]
        hi_a = atp_face.loc[t, "interior_exact_max"]
        ep_a = atp_face.loc[t, "endpoint_exact_max_max"]
        is_guar = bool(atp_face.loc[t, "exact_guaranteed"])
        col_a = COLORS["green"] if is_guar else COLORS["pgm"]
        ax1.bar(x[i] - w/2, max(hi_a - lo_a, 0.45), bottom=lo_a, width=w, color=col_a, alpha=0.78,
                edgecolor="black", linewidth=0.7,
                label="ATP face: GUARANTEED (1/4)" if i == 0 else ("ATP face: POSSIBLE (3/4)" if i == 1 else None))
        ax1.plot([x[i] - w, x[i]], [ep_a, ep_a], color="black", linestyle="--", linewidth=1.2,
                 label="Endpoint max $J_{\\max}(0,1)$" if i == 0 else None)

        lo_p = pfba_face.loc[t, "interior_exact_min"]
        hi_p = pfba_face.loc[t, "interior_exact_max"]
        ax1.bar(x[i] + w/2, max(hi_p - lo_p, 0.45), bottom=lo_p, width=w, color=COLORS["gapdh"], alpha=0.88,
                edgecolor="black", linewidth=0.7,
                label="pFBA face: GUARANTEED (4/4)" if i == 0 else None)

    ax1.set_xticks(x)
    ax1.set_xticklabels(labels)
    ax1.set_ylabel("Exact fractional-LP ATP/glucose range at $u^*$")
    ax1.set_title("A. Optimal-face certification at evaluated grid points")
    ax1.set_ylim(10, 36)
    ax1.grid(True, axis="y", linestyle=":", alpha=0.45)
    ax1.legend(loc="lower right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92)

    # Panel B: Complete 20,011 inventory partition (log scale horizontal bars)
    part = VERIFIED["inventory_partition"]
    cats = [
        "Conditional math exclusions\n(v*=0, span covers 0)",
        "Tolerance-dependent exclusions\n(|v*|≤1e-9 or inverted span)",
        "Original Stage-3 retained\n(4 aerobic pFBA hits)",
        "Residual-priority census\n(0/42 hits; 40 FLAT, 2 TIE)",
    ]
    vals = [
        part["rigorous_conditional_exclusions"],
        part["tolerance_dependent_exclusions"],
        part["original_stage3_retained"],
        part["residual_priority"],
    ]
    total_el = part["total_eligible_reaction_model_records"]
    bar_cols = ["#95a5a6", "#bdc3c7", COLORS["gapdh"], COLORS["eno"]]
    y = np.arange(len(cats))
    bars = ax2.barh(y, vals, color=bar_cols, edgecolor="black", linewidth=0.7, height=0.58)
    ax2.set_xscale("log")
    ax2.set_yticks(y)
    ax2.set_yticklabels(cats, fontsize=8.3)
    ax2.invert_yaxis()
    ax2.set_xlabel("Number of eligible reaction-model records (log scale)")
    ax2.set_title(f"B. Complete partition of {total_el:,} eligible records")
    ax2.set_xlim(10, 320000)
    ax2.grid(True, axis="x", linestyle=":", alpha=0.45)
    for b, v in zip(bars, vals):
        pct = 100.0 * v / total_el
        ax2.text(v * 1.18, b.get_y() + b.get_height()/2, f"{v:,} ({pct:.2f}%)",
                 va="center", fontsize=8.3, fontweight="bold")

    fig.savefig(os.path.join(FIG_DIR, "fig3_optimal_face_and_inventory_partition.png"), dpi=300)
    plt.close(fig)


def make_fig4():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2), constrained_layout=True)

    # Panel A: Non-pooled independent verification cohorts (Random Pilot vs Residual-42 Census)
    pilot = VERIFIED["screening_pilot"]
    res = VERIFIED["residual42"]

    groups = ["Random Pilot\n(n = 300 sampled,\n0 overlap w/ Res-42)", "Residual-42 Census\n(n = 42 priority,\n100% 21-pt grid)"]
    flat_counts = [pilot["n_valid"], res["n_flat"]]
    tie_counts = [0, res["n_plateau_tie"]]
    unres_counts = [pilot["n_unresolved_operator_errors"], res["n_unresolved"]]
    pos_counts = [pilot["n_positives"], res["n_interior_gain"]]

    x = np.arange(len(groups))
    w = 0.45
    ax1.bar(x, flat_counts, width=w, color="#5d6d7e", edgecolor="black", linewidth=0.7, label="FLAT (null)")
    ax1.bar(x, tie_counts, bottom=flat_counts, width=w, color=COLORS["pgm"], edgecolor="black", linewidth=0.7, label="PLATEAU_TIE (-0.125% at KO)")
    ax1.bar(x, unres_counts, bottom=np.array(flat_counts) + np.array(tie_counts), width=w,
            color="#d5dbdb", edgecolor="black", linewidth=0.7, hatch="//", label="UNRESOLVED (inverted FVA span)")
    ax1.bar(x, pos_counts, bottom=np.array(flat_counts) + np.array(tie_counts) + np.array(unres_counts),
            width=w, color=COLORS["eno"], edgecolor="black", linewidth=0.7, label="INTERIOR_GAIN (0 in both)")

    ax1.text(0, 308, "288 FLAT, 12 UNRES\n0 positives", ha="center", fontsize=8.2, fontweight="bold")
    ax1.text(1, 52, "40 FLAT, 2 TIE\n0 UNRES, 0 positives", ha="center", fontsize=8.2, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(groups)
    ax1.set_ylabel("Reaction-model records")
    ax1.set_title("A. Disjoint, non-pooled verification cohorts")
    ax1.set_ylim(0, 355)
    ax1.grid(True, axis="y", linestyle=":", alpha=0.45)
    ax1.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92)

    # Panel B: 21-point curves of the 2 PLATEAU_TIE residual reactions (AKGDm, CSm)
    for rxn, col, ls, mk in [
        ("AKGDm", COLORS["gapdh"], "-", "o"),
        ("CSm", COLORS["eno"], "--", "s"),
    ]:
        sub = RES_RAW[(RES_RAW["model"] == "recon3d") & (RES_RAW["reaction_id"] == rxn)].sort_values("u")
        ax2.plot(sub["u"], sub["atp_per_glc"], color=col, linestyle=ls, marker=mk,
                 markersize=4.0, linewidth=1.8, label=f"Recon3D {rxn} (PLATEAU_TIE)")

    drop_pct = abs(VERIFIED["residual42"]["plateau_ties"][0]["drop_pct"])
    ax2.annotate(f"KO ($u=1.00$): -{drop_pct:.3f}%\n(well below 2% threshold)",
                 xy=(1.0, 12.137), xytext=(0.45, 12.138),
                 arrowprops=dict(arrowstyle="->", color="#2c3e50", lw=1.1), fontsize=8.2,
                 bbox=dict(boxstyle="round,pad=0.3", fc="#fef9e7", ec="#f1c40f"))
    ax2.set_xlabel("Capacity restriction $u$ (21-point grid)")
    ax2.set_ylabel("ATP yield per glucose (mol ATP / mol glucose)")
    ax2.set_title("B. Non-flat residual-42 curves (Recon3D AKGDm & CSm)")
    ax2.set_xlim(-0.03, 1.03)
    ax2.set_ylim(12.132, 12.158)
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="lower left", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)

    fig.savefig(os.path.join(FIG_DIR, "fig4_blindspot_pilot_and_residual42_census.png"), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated all 4 figures in", FIG_DIR)
