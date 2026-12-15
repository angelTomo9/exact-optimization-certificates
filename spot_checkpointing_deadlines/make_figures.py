#!/usr/bin/env python3
"""Generate publication-quality figures for the Ronda 3 Spot Checkpointing scientific report."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 200,
})

# Figure 1: (a) Asymptotic ratio A_max / P_max vs S/c, (b) Phase transition for v > 1
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0))

ratios = np.arange(3, 151)
amax_vals, pmax_vals = [], []
for R in ratios:
    a_v = max(n * R - n * (n + 1) / 2.0 for n in range(1, R))
    p_v = max(n * R - (n * n - n + 1) for n in range(1, R) if R - n > 0)
    amax_vals.append(a_v)
    pmax_vals.append(p_v)
rel = np.array(amax_vals) / np.array(pmax_vals)

ax1.plot(ratios, rel, color="#1f4e79", lw=2.2, label=r"$A_{\max}(S,c)\,/\,P_{\max}(S,c)$")
ax1.axhline(2.0, color="#c0392b", ls="--", lw=1.4, label=r"Asymptote $= 2$")
ax1.scatter([5, 10, 50, 100], [rel[5-3], rel[10-3], rel[50-3], rel[100-3]], color="#1f4e79", s=28, zorder=5)
ax1.set_xlabel(r"Slack-to-checkpoint ratio $S/c$")
ax1.set_ylabel(r"Capacity ratio $A_{\max}/P_{\max}$")
ax1.set_title("(a) Worst-Case Spot Capacity Gain ($v=1$)")
ax1.set_ylim(0.95, 2.1)
ax1.grid(True, alpha=0.3)
ax1.legend(loc="lower right", frameon=True)

# Panel (b): Phase transition h_i for v=1.5, c=2, S_crit = 6
i_idx = np.arange(1, 8)
v, c = 1.5, 2.0
S_crit = v * c / (v - 1.0)
for S_val, col, lbl in [
    (S_crit - 0.8, "#c0392b", r"Subcritical $S = 5.2 < S_{\mathrm{crit}}$"),
    (S_crit,       "#2c3e50", r"Critical $S = S_{\mathrm{crit}} = 6.0$"),
    (S_crit + 0.8, "#1e8449", r"Supercritical $S = 6.8 > S_{\mathrm{crit}}$"),
]:
    h_vals = [c / (v - 1.0) + (S_val - S_crit) * (v ** (k - 1)) for k in i_idx]
    ax2.plot(i_idx, h_vals, marker="o", lw=2.0, color=col, label=lbl)
ax2.axhline(0, color="gray", lw=0.8, ls=":")
ax2.set_xlabel(r"Interval index $i$")
ax2.set_ylabel(r"Max safe interval $h_i$ (hours)")
ax2.set_title(r"(b) Phase Transition ($v=1.5, c=2, S_{\mathrm{crit}}=6$)")
ax2.grid(True, alpha=0.3)
ax2.legend(loc="upper left", frameon=True)

plt.tight_layout()
plt.savefig("spot_research/results/fig1_theory_capacity_phase.png", bbox_inches="tight")
plt.close()

# Figure 2: Real-trace benchmark (Regime B: SkySpot_UP vs Adaptive_Hybrid_UP vs Decreasing_1Fault vs Oracle_Multi)
rows = []
with open("spot_research/results/spot_benchmark_results.csv") as f:
    for r in csv.DictReader(f):
        rows.append(r)

scenarios_order = [
    ("S1_Tight_LargeCkpt_v1", "S1\nTight/0.25h"),
    ("S2_Std_MedCkpt_v1", "S2\nStd/0.15h"),
    ("S3_Tight_HeavyCkpt_v1", "S3\nHeavy/0.35h"),
    ("S4_PriceRatio50_v1", "S4\nRatio 0.50"),
    ("S5_Hetero_FastSpot_v15", "S5\nv=1.5"),
    ("S6_LongJob_v1", "S6\nLong 24h"),
]

fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3), sharey=True)
for ax, suite, title in [
    (axes[0], "Preemption_1n_V100", "Preemption Traces (AWS 1x V100, 4 zones)"),
    (axes[1], "Availability_1n_V100", "Availability Traces (AWS 1x V100, 9 zones)"),
]:
    pols = [
        ("Decreasing_1Fault", "Decreasing (1-Fault)", "#7f8c8d"),
        ("SkySpot_UP", "SkySpot UP (Free)", "#2980b9"),
        ("Adaptive_Hybrid_UP", "Adaptive Hybrid UP", "#27ae60"),
        ("Oracle_Multi", "Oracle (Multi-Retry)", "#d35400"),
    ]
    x = np.arange(len(scenarios_order))
    w = 0.20
    for idx_p, (pol_key, pol_lbl, col) in enumerate(pols):
        vals = []
        for s_key, _ in scenarios_order:
            match = [float(r["savings_vs_od_pct"]) for r in rows
                     if r["scenario"] == s_key and r["trace_suite"] == suite
                     and r["regime"] == "Regime_B_MultiRetry" and r["policy"] == pol_key]
            vals.append(match[0] if match else 0.0)
        ax.bar(x + (idx_p - 1.5) * w, vals, width=w, label=pol_lbl, color=col, edgecolor="white", lw=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in scenarios_order], fontsize=8.5)
    ax.set_title(title)
    ax.grid(True, axis="y", alpha=0.3)
    ax.axhline(0, color="black", lw=0.8)

axes[0].set_ylabel("Net Cost Savings vs Pure On-Demand (%)")
axes[1].legend(loc="upper right", frameon=True)
plt.tight_layout()
plt.savefig("spot_research/results/fig2_real_traces_benchmark.png", bbox_inches="tight")
plt.close()
print("Generated fig1 and fig2 successfully.")
