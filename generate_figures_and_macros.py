import os
import shutil
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from scipy import stats
from scipy.io import loadmat
from itertools import product

# =========================================================================
# 0. PATHS & SPRINGER NATURE Q1 STYLING (DOUBLE-COLUMN MAX WIDTH = 6.9 in)
# =========================================================================
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
E1_DIR     = os.path.join(SCRIPT_DIR, "results_E1")
E2_DIR     = os.path.join(SCRIPT_DIR, "results_E2")
E4_DIR     = os.path.join(SCRIPT_DIR, "results_E4")
MAT_E1     = os.path.join(os.path.dirname(SCRIPT_DIR), "SGCFLA_Q1_checkpoint.mat")

OUT_DIR    = os.path.join(SCRIPT_DIR, "figures_output")
os.makedirs(OUT_DIR, exist_ok=True)

MANUSCRIPT_DIR = r"C:\Fabricio\Word\ARTICULOS\ley de flick\version final\SGCFLA_Manuscript"

mpl.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.2,
    "axes.labelsize": 8.6,
    "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6,
    "legend.fontsize": 7.6,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# High-contrast, colorblind-safe palette (Okabe-Ito + crisp print contrast)
ALGS_ORDER = ["SGCFLA", "FLA_Drift", "PSO", "GWO", "FLA_Tent", "FLA_Orig"]
PALETTE = {
    "SGCFLA":    ("#0072B2", "-",  "o"),  # Strong blue
    "FLA_Drift": ("#009E73", "--", "s"),  # Strong teal/green
    "PSO":       ("#D55E00", "-.", "^"),  # Strong vermilion
    "GWO":       ("#AA3377", ":",  "D"),  # Deep magenta-purple (crisp on white)
    "FLA_Tent":  ("#E69F00", "--", "v"),  # Strong amber-orange
    "FLA_Orig":  ("#4D4D4D", ":",  "x"),  # Dark charcoal baseline (crisp on white)
}

LEGEND_BOX = dict(
    frameon=True,
    facecolor="white",
    edgecolor="#BDBDBD",
    framealpha=0.96,
    fancybox=False,
    borderpad=0.35,
    handlelength=2.6,
    columnspacing=1.0,
)

def panel_tag(ax, s):
    ax.text(0.02, 0.965, s, transform=ax.transAxes, fontweight="bold",
            fontsize=9.2, va="top", ha="left")

def save_fig(fig, basename):
    pdf_path = os.path.join(OUT_DIR, f"{basename}.pdf")
    png_path = os.path.join(OUT_DIR, f"{basename}.png")
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.08)
    fig.savefig(png_path, dpi=600, bbox_inches="tight", pad_inches=0.08)
    if os.path.isdir(MANUSCRIPT_DIR):
        shutil.copy2(pdf_path, os.path.join(MANUSCRIPT_DIR, f"{basename}.pdf"))
    plt.close(fig)
    print(f"  [OK] Saved {basename}.pdf + .png (600 DPI)")

def hl_ci(diff, alpha=0.05):
    n = len(diff)
    walsh = np.sort([(diff[i] + diff[j]) / 2.0 for i in range(n) for j in range(i, n)])
    hl = float(np.median(walsh))
    if n <= 15:
        ranks = np.arange(1, n + 1)
        sums = np.array([np.sum(ranks[np.array(bits) == 1]) for bits in product([0, 1], repeat=n)])
        c = 0
        for cand in range(len(walsh)):
            if 2 * np.mean(sums <= cand) <= alpha:
                c = cand
            else:
                break
        return hl, float(walsh[c]), float(walsh[len(walsh) - 1 - c])
    else:
        mu = n * (n + 1) / 4.0
        sd = np.sqrt(n * (n + 1) * (2 * n + 1) / 24.0)
        c = max(0, int(np.floor(mu - stats.norm.ppf(1 - alpha / 2.0) * sd)))
        return hl, float(walsh[c]), float(walsh[len(walsh) - 1 - c])

print("Generating final publication-ready figures (Figs. 2-6) and LaTeX macros...")

# =========================================================================
# 1. FIGURE 2 (MERGED): PHYSICAL VALIDATION OF BEST SGCFLA DISPATCH (E1)
#    Panel (a): Thermal loading of 41 branches | Panel (b): 24 PQ voltages
# =========================================================================
df_lines = pd.read_csv(os.path.join(E1_DIR, "best_lineflows.csv"))
df_volt  = pd.read_csv(os.path.join(E1_DIR, "best_voltages.csv"))

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6.8, 5.15), gridspec_kw={"hspace": 0.42})

# Panel (a): Apparent-power thermal loading of 41 branches
colors = ["#D55E00" if pct >= 95.0 else "#0072B2" for pct in df_lines["loading_pct"]]
ax1.bar(df_lines["line"], df_lines["loading_pct"], color=colors, edgecolor="black",
        linewidth=0.38, width=0.75, zorder=2)
ax1.axhline(100.0, color="#D55E00", linestyle="--", linewidth=1.15, zorder=3,
            label="Thermal rating limit (100%)")

max_row = df_lines.loc[df_lines["loading_pct"].idxmax()]
ax1.annotate(
    f"Branch {int(max_row['line'])}: {max_row['loading_pct']:.2f}% (0 overloads)",
    xy=(max_row["line"] + 0.35, 100.8),
    xytext=(max_row["line"] + 6.2, 111.5),
    arrowprops=dict(arrowstyle="-|>", color="#222222", lw=1.0,
                    connectionstyle="arc3,rad=0.12"),
    fontsize=7.8, fontweight="bold", color="#B84A00", va="center", zorder=4
)
ax1.set_xlim(0, 42)
ax1.set_ylim(0, 123)
ax1.set_xlabel("Transmission branch index")
ax1.set_ylabel("Apparent-power loading\n(% of RATE_A)")
ax1.grid(axis="y", linestyle=":", alpha=0.45, zorder=0)
ax1.legend(loc="upper right", **LEGEND_BOX)
ax1.text(0.015, 0.96, "(a)", transform=ax1.transAxes, fontweight="bold",
         fontsize=9.2, va="top", ha="left")

# Panel (b): Discrete voltage magnitudes across 24 PQ load buses
x_pos = np.arange(len(df_volt))
ax2.axhspan(0.95, 1.05, color="#009E73", alpha=0.18, zorder=1)
ax2.axhline(0.95, color="#D55E00", linestyle="--", linewidth=1.1, zorder=2)
ax2.axhline(1.05, color="#D55E00", linestyle="--", linewidth=1.1, zorder=2)
ax2.plot(x_pos, df_volt["V_pu"], linestyle="none", marker="o", color="#0072B2",
         markeredgecolor="black", markeredgewidth=0.5, markersize=5.0, zorder=3)

h_env = Patch(facecolor="#009E73", alpha=0.25, edgecolor="#D55E00",
              linestyle="--", linewidth=1.1, label="Permissible envelope [0.95, 1.05] p.u.")
h_pts = Line2D([0], [0], linestyle="none", marker="o", color="#0072B2",
               markeredgecolor="black", markeredgewidth=0.5, markersize=5.2,
               label="Best SGCFLA dispatch")

ax2.set_xticks(x_pos)
ax2.set_xticklabels(df_volt["bus"].astype(int), rotation=45, ha="right")
ax2.set_ylim(0.938, 1.076)
ax2.set_xlabel("PQ load bus number")
ax2.set_ylabel("Voltage magnitude (p.u.)")
ax2.grid(True, linestyle=":", alpha=0.38, zorder=0)
ax2.legend(handles=[h_env, h_pts], loc="upper right", ncol=2, **LEGEND_BOX)
ax2.text(0.015, 0.96, "(b)", transform=ax2.transAxes, fontweight="bold",
         fontsize=9.2, va="top", ha="left")

fig.subplots_adjust(left=0.13, right=0.98, top=0.97, bottom=0.13, hspace=0.46)
save_fig(fig, "fig2_dispatch_validation")

# =========================================================================
# 3. FIGURE 4: NEAR-FEASIBILITY PROXY RATE PER ITERATION (E1, 6 ALGORITHMS)
# =========================================================================
algs_mat_order = ["SGCFLA", "FLA_Orig", "FLA_Tent", "FLA_Drift", "PSO", "GWO"]
if os.path.exists(MAT_E1):
    mat_data = loadmat(MAT_E1)
    curves_e1 = mat_data["benchmark_curves"]  # (30, 400, 6)
    iters = np.arange(1, curves_e1.shape[1] + 1)

    fig, ax = plt.subplots(figsize=(6.8, 3.45))
    fig.subplots_adjust(top=0.82)
    handles_f4 = []
    for k_idx, alg in enumerate(ALGS_ORDER):
        m_idx = algs_mat_order.index(alg)
        col, ls, mk = PALETTE[alg]
        mew = 1.35 if mk == "x" else 0.5
        frac_near_feas = 100.0 * np.mean(curves_e1[:, :, m_idx] < 1000.0, axis=0)
        h, = ax.plot(iters, frac_near_feas, color=col, linestyle=ls, linewidth=1.65,
                     marker=mk, markevery=(18 + 12 * k_idx, 55), markersize=4.6,
                     markeredgewidth=mew, label=alg)
        handles_f4.append(h)

    ax.axvline(192, color="#222222", linestyle="--", linewidth=1.0, alpha=0.8)
    ax.text(185, 50, "TF = 0.5 switch\n(t ≈ 192)", ha="right", va="center",
            fontsize=7.8, bbox=dict(boxstyle="round,pad=0.2", facecolor="white",
                                    edgecolor="none", alpha=0.85))
    ax.set_xlim(-10, 408)
    ax.set_xticks([1, 50, 100, 150, 200, 250, 300, 350, 400])
    ax.set_ylim(-4, 106)
    ax.set_xlabel("Iteration (t)")
    ax.set_ylabel(r"Runs with $F_{\mathrm{fit}} < 1000$ \$/h (%)")
    ax.grid(True, linestyle=":", alpha=0.4)
    fig.legend(handles=handles_f4, labels=ALGS_ORDER, loc="upper center",
               bbox_to_anchor=(0.52, 0.985), ncol=6, **LEGEND_BOX)
    save_fig(fig, "fig4_feasibility_rate")
else:
    print(f"  [WARN] {MAT_E1} not found; skipping Fig. 4.")

# =========================================================================
# 4. FIGURE 5: E4 (IEEE 57-BUS) TWO-PANEL COMPARISON
# =========================================================================
df_e4 = pd.read_csv(os.path.join(E4_DIR, "E4_summary.csv"))
df_e4_conv = pd.read_csv(os.path.join(E4_DIR, "E4_convergence.csv"))
algs_e4_box = ["SGCFLA", "FLA_Drift", "PSO"]
algs_e4_all = ["SGCFLA", "FLA_Drift", "PSO", "FLA_Orig"]
opf_e4 = 41737.7867

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.9, 3.25), gridspec_kw={"wspace": 0.30})

# Panel (a): Cropped feasible-only boxplots for 3 feasible algs + note for FLA_Orig (n=2)
data_e4 = []
labels_e4 = []
for alg in algs_e4_box:
    sub = df_e4[df_e4["algorithm"] == alg]
    vals = sub[sub["feasible"] == 1]["fuel_cost"].values
    data_e4.append(vals)
    labels_e4.append(f"{alg}\n({len(vals)}/10)")

# Draw MIPS ref line behind boxes/points so PSO dots sit cleanly on top
ax1.axhline(opf_e4, color="#555555", linestyle="--", linewidth=1.0, zorder=1,
            label="MIPS ref. (41,737.79 $/h)")

bp = ax1.boxplot(data_e4, patch_artist=True, widths=0.45, showfliers=False,
                 medianprops=dict(color="black", linewidth=1.3), zorder=2)
for i, (patch, alg) in enumerate(zip(bp["boxes"], algs_e4_box)):
    col, _, _ = PALETTE[alg]
    patch.set_facecolor(col)
    patch.set_alpha(0.32)
    y_pts = data_e4[i]
    x_pts = np.random.default_rng(42 + i).normal(i + 1, 0.055, size=len(y_pts))
    ax1.scatter(x_pts, y_pts, color=col, edgecolor="black", linewidth=0.35,
                s=16, alpha=0.88, zorder=3)

ax1.set_xticks(range(1, len(algs_e4_box) + 1))
ax1.set_xticklabels(labels_e4)
ax1.set_ylim(41620, 42880)
ax1.set_ylabel("Feasible fuel cost ($/h)")
ax1.grid(axis="y", linestyle=":", alpha=0.4, zorder=0)
ax1.legend(loc="upper right", fontsize=7.1, **LEGEND_BOX)
ax1.text(0.50, 0.77, "FLA_Orig (2/10 feasible):\n42,362 & 49,248 $/h\n(n = 2, no box)",
         transform=ax1.transAxes, ha="center", va="top", fontsize=7.0,
         bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#BDBDBD", alpha=0.95))
panel_tag(ax1, "(a)")

# Panel (b): Median + subtle IQR convergence (log Y-axis) + left breathing room
t_e4 = df_e4_conv["iteration"].values
for k_idx, alg in enumerate(algs_e4_all):
    col, ls, mk = PALETTE[alg]
    mew = 1.35 if mk == "x" else 0.5
    med = df_e4_conv[f"{alg}_median"].values
    q25 = df_e4_conv[f"{alg}_q25"].values
    q75 = df_e4_conv[f"{alg}_q75"].values
    ax2.plot(t_e4, med, color=col, linestyle=ls, linewidth=1.6,
             marker=mk, markevery=(20 + 16 * k_idx, 65), markersize=4.4,
             markeredgewidth=mew, label=alg)
    alpha_band = 0.08 if alg == "FLA_Orig" else 0.13
    ax2.fill_between(t_e4, q25, q75, color=col, alpha=alpha_band, linewidth=0)

ax2.axvline(192, color="#222222", linestyle="--", linewidth=0.9, alpha=0.75)
ax2.text(184, 1.4e6, "TF = 0.5\n(t ≈ 192)", ha="right", va="center", fontsize=7.2,
         bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85))
ax2.set_yscale("log")
ax2.set_xlim(-12, 408)
ax2.set_xticks([1, 100, 200, 300, 400])
ax2.set_xlabel("Iteration (t)")
ax2.set_ylabel("Penalised fitness ($/h, log)")
ax2.grid(True, which="both", linestyle=":", alpha=0.35)
ax2.legend(loc="upper right", fontsize=7.2, **LEGEND_BOX)
panel_tag(ax2, "(b)")

save_fig(fig, "fig5_E4_IEEE57")

# =========================================================================
# 5. FIGURE 6: E1 (IEEE 30-BUS VPL) THREE-PANEL COMPARISON (R1-C17 & R2-C2)
# =========================================================================
df_e1 = pd.read_csv(os.path.join(E1_DIR, "benchmark_summary_Q1.csv"))
df_e1_conv = pd.read_csv(os.path.join(E1_DIR, "benchmark_convergence.csv"))

fig = plt.figure(figsize=(6.9, 5.75))
fig.subplots_adjust(top=0.90)
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.05, 0.88], width_ratios=[1.15, 1.0],
              hspace=0.44, wspace=0.28)
ax1 = fig.add_subplot(gs[0, 0])
ax2 = fig.add_subplot(gs[0, 1])
ax3 = fig.add_subplot(gs[1, :])

# Panel (a): Conditional feasible cost boxplots + rotated non-overlapping X labels
data_e1 = []
labels_e1 = []
for alg in ALGS_ORDER:
    sub = df_e1[df_e1["algorithm"] == alg]
    vals = sub[sub["feasible"] == 1]["fuel_cost"].values
    data_e1.append(vals)
    labels_e1.append(f"{alg} ({len(vals)}/30)")

bp = ax1.boxplot(data_e1, patch_artist=True, widths=0.48, showfliers=False,
                 medianprops=dict(color="black", linewidth=1.25), zorder=2)
for i, (patch, alg) in enumerate(zip(bp["boxes"], ALGS_ORDER)):
    col, _, _ = PALETTE[alg]
    patch.set_facecolor(col)
    patch.set_alpha(0.32)
    y_pts = data_e1[i]
    x_pts = np.random.default_rng(100 + i).normal(i + 1, 0.06, size=len(y_pts))
    ax1.scatter(x_pts, y_pts, color=col, edgecolor="black", linewidth=0.3,
                s=10, alpha=0.85, zorder=3)

ax1.set_xticks(range(1, len(ALGS_ORDER) + 1))
ax1.set_xticklabels(labels_e1, rotation=32, ha="right", fontsize=7.0)
ax1.set_ylim(832, 908)
ax1.set_ylabel("Feasible fuel cost ($/h)")
ax1.grid(axis="y", linestyle=":", alpha=0.4, zorder=0)
panel_tag(ax1, "(a)")

# Panel (b): Full log-scale convergence (t=1..400), left breathing room
t_e1 = df_e1_conv["iteration"].values
handles_leg = []
for k_idx, alg in enumerate(ALGS_ORDER):
    col, ls, mk = PALETTE[alg]
    mew = 1.35 if mk == "x" else 0.5
    med = df_e1_conv[f"{alg}_median"].values
    q25 = df_e1_conv[f"{alg}_q25"].values
    q75 = df_e1_conv[f"{alg}_q75"].values
    h, = ax2.plot(t_e1, med, color=col, linestyle=ls, linewidth=1.55,
                  marker=mk, markevery=(20 + 14 * k_idx, 65), markersize=4.2,
                  markeredgewidth=mew, label=alg)
    handles_leg.append(h)
    ax2.fill_between(t_e1, q25, q75, color=col, alpha=0.09, linewidth=0)

ax2.axvline(192, color="#222222", linestyle="--", linewidth=0.9, alpha=0.75)
ax2.text(184, 3.2e3, "TF = 0.5\n(t ≈ 192)", ha="right", va="center", fontsize=7.1,
         bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85))
ax2.set_yscale("log")
ax2.set_xlim(-12, 408)
ax2.set_xticks([1, 100, 200, 300, 400])
ax2.set_xlabel("Iteration (t)")
ax2.set_ylabel("Penalised fitness ($/h, log)")
ax2.grid(True, which="both", linestyle=":", alpha=0.35)
panel_tag(ax2, "(b)")

# Panel (c): Full-width linear zoom (t=100..400, 834..880 $/h)
mask = t_e1 >= 100
for k_idx, alg in enumerate(ALGS_ORDER):
    col, ls, mk = PALETTE[alg]
    mew = 1.35 if mk == "x" else 0.5
    med = df_e1_conv[f"{alg}_median"].values[mask]
    ax3.plot(t_e1[mask], med, color=col, linestyle=ls, linewidth=1.6,
             marker=mk, markevery=(10 + 10 * k_idx, 42), markersize=4.4,
             markeredgewidth=mew, label=alg)

ax3.axvline(192, color="#222222", linestyle="--", linewidth=0.9, alpha=0.7)
ax3.set_xlim(96, 404)
ax3.set_ylim(834, 880)
ax3.set_xlabel("Iteration (t)")
ax3.set_ylabel("Median fitness ($/h)")
ax3.grid(True, linestyle=":", alpha=0.4)
panel_tag(ax3, "(c)")

# Single shared framed legend cleanly inside top canvas (identical to Fig. 4)
fig.legend(handles=handles_leg, labels=ALGS_ORDER, loc="upper center",
           bbox_to_anchor=(0.51, 0.99), ncol=6, **LEGEND_BOX)

save_fig(fig, "fig6_E1_comparison")

# =========================================================================
# 6. AUTO-GENERATE results_macros.tex (ZERO TRANSCRIPTION ERRORS)
# =========================================================================
df_e2 = pd.read_csv(os.path.join(E2_DIR, "E2_summary.csv"))

p1 = df_e1.pivot(index="run", columns="algorithm", values="best_cost")
hl1, lo1, hi1 = hl_ci((p1["SGCFLA"] - p1["FLA_Drift"]).values)

p2 = df_e2.pivot(index="run", columns="algorithm", values="best_cost")
hl2, lo2, hi2 = hl_ci((p2["SGCFLA"] - p2["FLA_Drift"]).values)

p4 = df_e4.pivot(index="run", columns="algorithm", values="best_cost")
hl4, lo4, hi4 = hl_ci((p4["SGCFLA"] - p4["FLA_Drift"]).values)

cp10 = stats.beta.ppf(0.025, 10, 1) * 100
cp30 = stats.beta.ppf(0.025, 30, 1) * 100
cp50 = stats.beta.ppf(0.025, 50, 1) * 100

macros = [
    "% Auto-generated from frozen CSVs by generate_figures_and_macros.py",
    f"\\newcommand{{\\EoneSGCBest}}{{{df_e1[df_e1['algorithm']=='SGCFLA']['fuel_cost'].min():.2f}}}",
    f"\\newcommand{{\\EoneSGCMed}}{{{df_e1[df_e1['algorithm']=='SGCFLA']['fuel_cost'].median():.2f}}}",
    f"\\newcommand{{\\EoneDriftMed}}{{{df_e1[df_e1['algorithm']=='FLA_Drift']['fuel_cost'].median():.2f}}}",
    f"\\newcommand{{\\EonePSOMed}}{{{df_e1[df_e1['algorithm']=='PSO']['fuel_cost'].median():.2f}}}",
    f"\\newcommand{{\\EoneHLDrift}}{{{hl1:+.2f}}}",
    f"\\newcommand{{\\EoneHLDriftCI}}{{[{lo1:+.2f},\\; {hi1:+.2f}]}}",
    f"\\newcommand{{\\EtwoSGCMed}}{{{df_e2[df_e2['algorithm']=='SGCFLA']['fuel_cost'].median():.2f}}}",
    f"\\newcommand{{\\EtwoDriftMed}}{{{df_e2[df_e2['algorithm']=='FLA_Drift']['fuel_cost'].median():.2f}}}",
    f"\\newcommand{{\\EtwoPSOMed}}{{{df_e2[df_e2['algorithm']=='PSO']['fuel_cost'].median():.4f}}}",
    f"\\newcommand{{\\EtwoHLDrift}}{{{hl2:+.2f}}}",
    f"\\newcommand{{\\EtwoHLDriftCI}}{{[{lo2:+.2f},\\; {hi2:+.2f}]}}",
    f"\\newcommand{{\\EfourSGCMed}}{{{df_e4[df_e4['algorithm']=='SGCFLA']['fuel_cost'].median():.2f}}}",
    f"\\newcommand{{\\EfourDriftMed}}{{{df_e4[df_e4['algorithm']=='FLA_Drift']['fuel_cost'].median():.2f}}}",
    f"\\newcommand{{\\EfourPSOMed}}{{{df_e4[df_e4['algorithm']=='PSO']['fuel_cost'].median():.2f}}}",
    f"\\newcommand{{\\EfourHLDrift}}{{{hl4:+.2f}}}",
    f"\\newcommand{{\\EfourHLDriftCI}}{{[{lo4:+.2f},\\; {hi4:+.2f}]}}",
    f"\\newcommand{{\\CPTenLo}}{{{cp10:.1f}}}",
    f"\\newcommand{{\\CPThirtyLo}}{{{cp30:.1f}}}",
    f"\\newcommand{{\\CPFiftyLo}}{{{cp50:.1f}}}",
]

macro_path = os.path.join(OUT_DIR, "results_macros.tex")
with open(macro_path, "w", encoding="utf-8") as f:
    f.write("\n".join(macros) + "\n")
if os.path.isdir(MANUSCRIPT_DIR):
    shutil.copy2(macro_path, os.path.join(MANUSCRIPT_DIR, "results_macros.tex"))

print("  [OK] Saved results_macros.tex")
print("ALL DONE.")