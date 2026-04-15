#!/usr/bin/env python3
"""
new_features_demo_plot.py — Visualize oblique waves + overtopping capabilities.

Produces a 6-panel figure:
  Row 1: Oblique waves — profile evolution, wave height, longshore transport
  Row 2: Overtopping — profile evolution, wave height + swash, wet probability
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUTDIR = HERE / "movie_output" / "new_features"

# ── Load all scenarios ───────────────────────────────────────────────────────
scenarios = {}
names_oblique = [
    ("normal_incidence_baseline", "Normal (0\u00b0)"),
    ("oblique_15_deg", "Oblique 15\u00b0"),
    ("oblique_30_deg", "Oblique 30\u00b0"),
]
names_overtop = [
    ("overtopping_low_dune___surge", "Low dune + surge"),
    ("overtopping_high_dune___surge", "High dune + surge"),
    ("oblique_20_deg___overtopping", "Oblique 20\u00b0 + overtop"),
]

colors_ob = ["#333333", "#2196F3", "#E91E63"]
colors_ot = ["#FF5722", "#4CAF50", "#9C27B0"]

for fname, label in names_oblique + names_overtop:
    fp = OUTDIR / f"{fname}.txt"
    if fp.exists():
        data = np.loadtxt(fp)
        scenarios[label] = {
            "x": data[:, 0], "z0": data[:, 1], "zf": data[:, 2],
            "hrms": data[:, 3], "qbx": data[:, 4], "qsx": data[:, 5],
            "qby": data[:, 6], "qsy": data[:, 7], "pwet": data[:, 8],
        }

if not scenarios:
    print("No data files found — run new_features_demo.jl first")
    exit(1)

# ============================================================================
# Figure: 3×2 panels
# ============================================================================
fig, axes = plt.subplots(2, 3, figsize=(18, 10))

# ── Row 1: Oblique waves ─────────────────────────────────────────────────────
ax = axes[0, 0]
ax.set_title("A. Profile Evolution — Oblique Waves", fontsize=11, fontweight="bold")
for (_, label), col in zip(names_oblique, colors_ob):
    if label in scenarios:
        d = scenarios[label]
        ax.plot(d["x"], d["z0"], "--", color="#aaa", lw=0.6, alpha=0.5)
        ax.plot(d["x"], d["zf"], color=col, lw=1.3, label=label)
ax.axhline(0, color="#39a", lw=0.4, ls=":")
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("Elevation (m)")
ax.set_ylim(-7, 4)
ax.legend(fontsize=8)
ax.grid(alpha=0.2)

ax = axes[0, 1]
ax.set_title("B. Wave Height (Hrms) — Oblique", fontsize=11, fontweight="bold")
for (_, label), col in zip(names_oblique, colors_ob):
    if label in scenarios:
        d = scenarios[label]
        ax.plot(d["x"], d["hrms"], color=col, lw=1.3, label=label)
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("Hrms (m)")
ax.set_ylim(0, 1.6)
ax.legend(fontsize=8)
ax.grid(alpha=0.2)

ax = axes[0, 2]
ax.set_title("C. Longshore Transport (QBY) — Oblique", fontsize=11, fontweight="bold")
for (_, label), col in zip(names_oblique, colors_ob):
    if label in scenarios:
        d = scenarios[label]
        ax.plot(d["x"], d["qby"] * 1e3, color=col, lw=1.3, label=label)
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("QBY (×10⁻³ m²/s)")
ax.legend(fontsize=8)
ax.grid(alpha=0.2)
ax.axhline(0, color="k", lw=0.3)

# ── Row 2: Overtopping ───────────────────────────────────────────────────────
ax = axes[1, 0]
ax.set_title("D. Profile Evolution — Overtopping", fontsize=11, fontweight="bold")
for (_, label), col in zip(names_overtop, colors_ot):
    if label in scenarios:
        d = scenarios[label]
        ax.plot(d["x"], d["z0"], "--", color="#aaa", lw=0.6, alpha=0.5)
        ax.plot(d["x"], d["zf"], color=col, lw=1.3, label=label)
ax.axhline(0, color="#39a", lw=0.4, ls=":")
# Show SWL levels
ax.axhline(1.5, color="#39a", lw=0.8, ls="--", alpha=0.5, label="SWL (surge)")
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("Elevation (m)")
ax.set_ylim(-7, 4)
ax.legend(fontsize=8)
ax.grid(alpha=0.2)

ax = axes[1, 1]
ax.set_title("E. Wave Height — Overtopping Scenarios", fontsize=11, fontweight="bold")
for (_, label), col in zip(names_overtop, colors_ot):
    if label in scenarios:
        d = scenarios[label]
        ax.plot(d["x"], d["hrms"], color=col, lw=1.3, label=label)
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("Hrms (m)")
ax.set_ylim(0, 1.6)
ax.legend(fontsize=8)
ax.grid(alpha=0.2)

ax = axes[1, 2]
ax.set_title("F. Wet Probability (PWET) — Swash Zone", fontsize=11, fontweight="bold")
for (_, label), col in zip(names_overtop, colors_ot):
    if label in scenarios:
        d = scenarios[label]
        ax.plot(d["x"], d["pwet"], color=col, lw=1.3, label=label)
# Also plot normal baseline for comparison
if "Normal (0\u00b0)" in scenarios:
    d = scenarios["Normal (0\u00b0)"]
    ax.plot(d["x"], d["pwet"], color="#333", lw=1.0, ls="--", alpha=0.5, label="Normal (no overtop)")
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("PWET")
ax.set_ylim(-0.05, 1.1)
ax.legend(fontsize=8)
ax.grid(alpha=0.2)

fig.suptitle(
    "CSHORE.jl — New Capabilities: Oblique Waves (IANGLE=1) + Wave Overtopping (IOVER=1)\n"
    "3-day storm, Hrms=1.2 m, Tp=9 s",
    fontsize=13, fontweight="bold", y=0.98
)
fig.tight_layout(rect=[0, 0, 1, 0.94])

out = OUTDIR / "new_features_demo.png"
fig.savefig(out, dpi=150, bbox_inches="tight")
print(f"wrote {out}")
plt.close(fig)

# ============================================================================
# Figure 2: Detailed overtopping comparison (dune zone zoom)
# ============================================================================
fig2, axes2 = plt.subplots(1, 3, figsize=(18, 5))

# Zoom into dune zone
zoom_lo, zoom_hi = 490, 570

ax = axes2[0]
ax.set_title("Dune Zone Profile — Overtopping Detail", fontsize=11, fontweight="bold")
for (_, label), col in zip(names_overtop, colors_ot):
    if label in scenarios:
        d = scenarios[label]
        mask = (d["x"] >= zoom_lo) & (d["x"] <= zoom_hi)
        ax.fill_between(d["x"][mask], -1, d["z0"][mask], color="#ddd", alpha=0.3)
        ax.plot(d["x"][mask], d["z0"][mask], "--", color="#aaa", lw=0.8)
        ax.plot(d["x"][mask], d["zf"][mask], color=col, lw=1.5, label=label)
ax.axhline(1.5, color="#39a", lw=0.8, ls="--", alpha=0.5, label="SWL")
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("Elevation (m)")
ax.set_xlim(zoom_lo, zoom_hi)
ax.set_ylim(-1, 4)
ax.legend(fontsize=8)
ax.grid(alpha=0.2)

ax = axes2[1]
ax.set_title("Cross-shore Transport (QBX+QSX)", fontsize=11, fontweight="bold")
for (_, label), col in zip(names_overtop, colors_ot):
    if label in scenarios:
        d = scenarios[label]
        qtotal = d["qbx"] + d["qsx"]
        mask = (d["x"] >= zoom_lo) & (d["x"] <= zoom_hi)
        ax.plot(d["x"][mask], qtotal[mask] * 1e3, color=col, lw=1.3, label=label)
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("Q_total (×10⁻³ m²/s)")
ax.set_xlim(zoom_lo, zoom_hi)
ax.axhline(0, color="k", lw=0.3)
ax.legend(fontsize=8)
ax.grid(alpha=0.2)

ax = axes2[2]
ax.set_title("Wet Probability — Dune Zone", fontsize=11, fontweight="bold")
for (_, label), col in zip(names_overtop, colors_ot):
    if label in scenarios:
        d = scenarios[label]
        mask = (d["x"] >= zoom_lo) & (d["x"] <= zoom_hi)
        ax.fill_between(d["x"][mask], 0, d["pwet"][mask], color=col, alpha=0.2)
        ax.plot(d["x"][mask], d["pwet"][mask], color=col, lw=1.5, label=label)
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("PWET")
ax.set_xlim(zoom_lo, zoom_hi)
ax.set_ylim(-0.05, 1.1)
ax.legend(fontsize=8)
ax.grid(alpha=0.2)

fig2.suptitle("Overtopping Detail — Dune Crest Zone", fontsize=12, fontweight="bold")
fig2.tight_layout(rect=[0, 0, 1, 0.93])

out2 = OUTDIR / "overtopping_detail.png"
fig2.savefig(out2, dpi=150, bbox_inches="tight")
print(f"\nwrote {out2}")
plt.close(fig2)
