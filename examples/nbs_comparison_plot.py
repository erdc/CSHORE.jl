#!/usr/bin/env python3
"""
nbs_comparison_plot.py — 4-panel NbS effectiveness + profile comparison figure.

Reads output from nbs_comparison.jl and produces:
  1. Horizontal bar chart: erosion by scenario (sorted)
  2. Profile overlay: all final profiles vs initial
  3. Bluff detail: zoomed view of bluff retreat
  4. Wave attenuation: Hrms profiles for each scenario

Run:
    python examples/nbs_comparison_plot.py
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

HERE = Path(__file__).resolve().parent
OUTDIR = HERE / "movie_output" / "nbs_comparison"
TAG = "nbs_comparison"

# ── Category definitions ─────────────────────────────────────────────────────
CATEGORIES = {
    "Baseline":                 ("baseline",    "#e04040"),
    "Beach nourishment":        ("sediment",    "#38d96b"),
    "Cobble nourishment":       ("sediment",    "#38d96b"),
    "Shoreface nourishment":    ("sediment",    "#38d96b"),
    "Breakwater":               ("hard",        "#4da6fa"),
    "Submerged reef":           ("structural",  "#ff7314"),
    "Toe revetment":            ("hard",        "#4da6fa"),
    "Beach vegetation":         ("vegetation",  "#c76bf2"),
    "Dune + vegetation":        ("vegetation",  "#c76bf2"),
    "Log jam (LWD)":            ("structural",  "#ff7314"),
    "Nourishment + LWD":        ("hybrid",      "#f7a62e"),
    "Eelgrass meadow":          ("inwater",     "#19a0d9"),
    "Kelp canopy":              ("inwater",     "#19a0d9"),
    "Thermal baseline":         ("thermal",     "#14e0fa"),
    "Nourish+eelgrass+thermal": ("hybrid",      "#f7a62e"),
}

CAT_LABELS = {
    "baseline":    "Baseline",
    "sediment":    "Sediment-based",
    "hard":        "Hard engineering",
    "structural":  "Structural NbS",
    "vegetation":  "Vegetation",
    "hybrid":      "Hybrid",
    "inwater":     "In-water vegetation",
    "thermal":     "Thermal NbS",
}

# ── Load data ────────────────────────────────────────────────────────────────
bluff_erosion = {}
retreat_dist = {}
with open(OUTDIR / "nbs_summary.txt") as f:
    for line in f:
        parts = line.strip().split("\t")
        if len(parts) >= 3:
            bluff_erosion[parts[0]] = float(parts[1])
            retreat_dist[parts[0]] = float(parts[2])
        elif len(parts) == 2:
            bluff_erosion[parts[0]] = float(parts[1])
            retreat_dist[parts[0]] = 0.0

names = list(bluff_erosion.keys())
erosions = np.array([bluff_erosion[n] for n in names])
retreats = np.array([retreat_dist[n] for n in names])

# Load profiles
profiles = {}
for name in names:
    fname = name.lower().replace(" ", "_").replace("+", "_").replace("(", "").replace(")", "")
    pfile = OUTDIR / f"profile_{fname}.txt"
    if pfile.exists():
        data = np.loadtxt(pfile)
        profiles[name] = {
            "x": data[:, 0],
            "z0": data[:, 1],
            "zf": data[:, 2],
            "hrms": data[:, 3],
        }

# Sort by erosion (ascending) for the bar chart
idx_sorted = np.argsort(erosions)
names_sorted = [names[i] for i in idx_sorted]
erosions_sorted = erosions[idx_sorted]

baseline_erosion = bluff_erosion.get("Baseline", erosions.max())

# ============================================================================
# Figure 1: 4-panel comprehensive comparison
# ============================================================================
fig = plt.figure(figsize=(18, 14))
gs = fig.add_gridspec(2, 2, height_ratios=[1.2, 1.0], hspace=0.30, wspace=0.28)

# ── Panel A: Erosion bar chart (sorted) ──────────────────────────────────────
ax1 = fig.add_subplot(gs[0, 0])

colors_sorted = []
for n in names_sorted:
    cat, col = CATEGORIES.get(n, ("baseline", "#888888"))
    colors_sorted.append(col)

bars = ax1.barh(range(len(names_sorted)), erosions_sorted, color=colors_sorted,
                edgecolor="white", linewidth=0.5, height=0.7)

# Baseline reference line
ax1.axvline(baseline_erosion, color="#e04040", ls="--", lw=1.5, alpha=0.7, label="Baseline")

# Labels
for i, (n, e) in enumerate(zip(names_sorted, erosions_sorted)):
    pct = round((e - baseline_erosion) / baseline_erosion * 100) if baseline_erosion > 0 else 0
    sign = "+" if pct > 0 else ""
    label = f"{e:.1f} ({sign}{pct:d}%)"
    ax1.text(e + 0.3, i, label, va="center", fontsize=7.5, color="#333")

ax1.set_yticks(range(len(names_sorted)))
ax1.set_yticklabels(names_sorted, fontsize=8.5)
ax1.set_xlabel("Bluff erosion volume (m²/m)", fontsize=10)
ax1.set_title("A. Bluff Erosion by NbS Intervention (3-day storm)", fontsize=11, fontweight="bold")
ax1.set_xlim(0, max(erosions_sorted) * 1.35)
ax1.grid(axis="x", alpha=0.2)

# Category legend
handles = []
seen = set()
for n in names_sorted:
    cat, col = CATEGORIES.get(n, ("baseline", "#888"))
    if cat not in seen:
        seen.add(cat)
        handles.append(mpatches.Patch(color=col, label=CAT_LABELS.get(cat, cat)))
ax1.legend(handles=handles, loc="lower right", fontsize=7, ncol=2,
           framealpha=0.8, title="Category", title_fontsize=8)

# ── Panel B: Profile overlay ─────────────────────────────────────────────────
ax2 = fig.add_subplot(gs[0, 1])

# Plot initial profile (thick black dashed)
if "Baseline" in profiles:
    p = profiles["Baseline"]
    ax2.plot(p["x"], p["z0"], "k--", lw=1.5, alpha=0.5, label="Initial profile")

# Plot each scenario's final profile
cmap = plt.cm.tab20
for i, name in enumerate(names_sorted):
    if name in profiles:
        p = profiles[name]
        cat, col = CATEGORIES.get(name, ("baseline", "#888"))
        ax2.plot(p["x"], p["zf"], color=col, lw=1.0, alpha=0.7, label=name)

ax2.axhline(0, color="#39a", lw=0.4, ls=":")
ax2.set_xlabel("Cross-shore distance (m)", fontsize=10)
ax2.set_ylabel("Elevation (m)", fontsize=10)
ax2.set_title("B. Final Profiles — All Scenarios", fontsize=11, fontweight="bold")
ax2.set_ylim(-9, 7)
ax2.grid(alpha=0.2)
ax2.legend(fontsize=6, ncol=2, loc="upper left")

# ── Panel C: Bluff zone detail ──────────────────────────────────────────────
ax3 = fig.add_subplot(gs[1, 0])

# Read domain info for bluff toe/crest
btoe = 630.0; bcrest = 646.0  # defaults
dinfo = OUTDIR / "domain_info.txt"
if dinfo.exists():
    with open(dinfo) as f:
        for line in f:
            if line.startswith("btoe="):
                btoe = float(line.split("=")[1])
            elif line.startswith("bcrest="):
                bcrest = float(line.split("=")[1])

zoom_lo = btoe - 80
zoom_hi = bcrest + 30

if "Baseline" in profiles:
    p = profiles["Baseline"]
    mask = (p["x"] >= zoom_lo) & (p["x"] <= zoom_hi)
    ax3.fill_between(p["x"][mask], -2, p["z0"][mask], color="#ddd", alpha=0.4, label="Initial")

for name in names_sorted:
    if name in profiles:
        p = profiles[name]
        cat, col = CATEGORIES.get(name, ("baseline", "#888"))
        mask = (p["x"] >= zoom_lo) & (p["x"] <= zoom_hi)
        if mask.any():
            ax3.plot(p["x"][mask], p["zf"][mask], color=col, lw=1.3, alpha=0.8, label=name)

ax3.axhline(0, color="#39a", lw=0.4, ls=":")
ax3.set_xlim(zoom_lo, zoom_hi)
ax3.set_ylim(-1, 7)
ax3.set_xlabel("Cross-shore distance (m)", fontsize=10)
ax3.set_ylabel("Elevation (m)", fontsize=10)
ax3.set_title("C. Bluff Zone Detail — Retreat Comparison", fontsize=11, fontweight="bold")
ax3.grid(alpha=0.2)
ax3.legend(fontsize=6, ncol=2, loc="upper left")

# ── Panel D: Wave attenuation (Hrms profiles) ───────────────────────────────
ax4 = fig.add_subplot(gs[1, 1])

for name in names_sorted:
    if name in profiles:
        p = profiles[name]
        cat, col = CATEGORIES.get(name, ("baseline", "#888"))
        ax4.plot(p["x"], p["hrms"], color=col, lw=0.9, alpha=0.7, label=name)

ax4.set_xlabel("Cross-shore distance (m)", fontsize=10)
ax4.set_ylabel("H$_{rms}$ (m)", fontsize=10)
ax4.set_title("D. Wave Height Profiles — Attenuation by NbS", fontsize=11, fontweight="bold")
ax4.set_ylim(0, 2.0)
ax4.grid(alpha=0.2)
ax4.legend(fontsize=6, ncol=2, loc="upper right")

fig.suptitle("CSHORE.jl — Nature-Based Solution Effectiveness Comparison\n"
             "Arctic Permafrost Bluff · 3-day Storm (Hrms=1.5 m, Tp=9 s)",
             fontsize=13, fontweight="bold", y=0.98)

out_png = OUTDIR / f"{TAG}_effectiveness.png"
fig.savefig(out_png, dpi=150, bbox_inches="tight")
print(f"wrote {out_png}")
plt.close(fig)

# ============================================================================
# Figure 2: Dark-theme effectiveness bar chart (publication style)
# ============================================================================
fig2, ax = plt.subplots(figsize=(12, 7))
fig2.patch.set_facecolor("#141820")
ax.set_facecolor("#141820")

# Sort by % reduction
pct_change = [round((e - baseline_erosion) / baseline_erosion * 100) if baseline_erosion > 0 else 0
              for e in erosions_sorted]

bars2 = ax.barh(range(len(names_sorted)), erosions_sorted, color=colors_sorted,
                edgecolor="#222", linewidth=0.5, height=0.72)

ax.axvline(baseline_erosion, color="#e04040", ls="--", lw=2.0, alpha=0.8)

for i, (n, e, pct) in enumerate(zip(names_sorted, erosions_sorted, pct_change)):
    sign = "+" if pct > 0 else ""
    label = f" {e:.1f} ({sign}{int(pct)}%)"
    ax.text(e + 0.2, i, label, va="center", fontsize=8, color="#e0e4ea", fontweight="bold")

ax.set_yticks(range(len(names_sorted)))
ax.set_yticklabels(names_sorted, fontsize=9, color="#e0e4ea")
ax.set_xlabel("Bluff Erosion Volume (m²/m)", fontsize=11, color="#e0e4ea")
ax.tick_params(colors="#888")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["bottom"].set_color("#444")
ax.spines["left"].set_color("#444")
ax.grid(axis="x", alpha=0.1, color="#666")
ax.set_xlim(0, max(erosions_sorted) * 1.3)

# Green zone for top performers
ax.axvspan(0, baseline_erosion * 0.5, color="#38d96b", alpha=0.06)

ax.set_title("Nature-Based Solution Effectiveness — CSHORE.jl\n"
             "Arctic Permafrost Bluff · 3-day Storm",
             fontsize=13, fontweight="bold", color="#e0e4ea", pad=12)

# Legend
handles2 = []
seen2 = set()
for n in names_sorted:
    cat, col = CATEGORIES.get(n, ("baseline", "#888"))
    if cat not in seen2:
        seen2.add(cat)
        handles2.append(mpatches.Patch(color=col, label=CAT_LABELS.get(cat, cat)))
ax.legend(handles=handles2, loc="lower right", fontsize=8, ncol=2,
          framealpha=0.3, facecolor="#1a1e28", edgecolor="#444",
          labelcolor="#ccc", title="Category", title_fontsize=9)

out_dark = OUTDIR / f"{TAG}_dark_barchart.png"
fig2.savefig(out_dark, dpi=150, bbox_inches="tight", facecolor="#141820")
print(f"wrote {out_dark}")
plt.close(fig2)
