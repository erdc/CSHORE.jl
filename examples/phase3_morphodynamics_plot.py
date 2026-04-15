#!/usr/bin/env python3
"""
phase3_morphodynamics_plot.py — turn the CSVs from phase3_morphodynamics.jl
into a multi-panel PNG summarizing the Phase 3 morphodynamic run.

Reads from examples/phase3_output/ and writes:
  - phase3_waves.png           6-panel wave transformation (1-hour fixed bed)
  - phase3_evolution.png       6-panel bed evolution (1, 7, 14, 30 days)

Usage (from the CSHORE.jl root):
    python examples/phase3_morphodynamics_plot.py
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT  = HERE / "phase3_output"

def load_csv(path):
    """Load a CSV with a single header row into a dict of numpy arrays."""
    with open(path) as f:
        reader = csv.DictReader(f)
        rows = list(reader)
    keys = rows[0].keys() if rows else []
    return {k: np.array([float(r[k]) for r in rows]) for k in keys}

# ----- Wave transformation figure ---------------------------------------
waves = load_csv(OUT / "waves_fixed.csv")

fig, axes = plt.subplots(3, 2, figsize=(11, 9), sharex=True)
fig.suptitle("CSHORE.jl Phase 2 wave transformation  "
             "(planar beach, $H_{rms,0}=1$ m, $T=8$ s, fixed bed)",
             fontsize=12, fontweight="bold")

ax = axes[0, 0]
ax.plot(waves["x"], waves["zb"], color="saddlebrown", lw=1.5, label="bed")
ax.plot(waves["x"], -waves["h"] + waves["zb"] + waves["h"], color="none")  # placeholder
ax.axhline(0, color="steelblue", lw=0.8, ls="--", label="SWL")
ax.fill_between(waves["x"], waves["zb"], 0, where=(waves["zb"] < 0),
                color="lightblue", alpha=0.4)
ax.set_ylabel("Elevation (m)")
ax.set_title("Bathymetry")
ax.legend(loc="upper left", fontsize=9)
ax.grid(alpha=0.3)

ax = axes[0, 1]
ax.plot(waves["x"], waves["hrms"], color="royalblue", lw=1.8)
ax.set_ylabel("$H_{rms}$ (m)")
ax.set_title("RMS wave height — shoaling + breaking")
ax.grid(alpha=0.3)

ax = axes[1, 0]
ax.plot(waves["x"], waves["wsetup"] * 100, color="darkorange", lw=1.8)
ax.axhline(0, color="k", lw=0.5)
ax.set_ylabel("Setup η̄ (cm)")
ax.set_title("Wave setup / setdown")
ax.grid(alpha=0.3)

ax = axes[1, 1]
ax.plot(waves["x"], waves["qbreak"], color="crimson", lw=1.8)
ax.set_ylabel("$Q_b$")
ax.set_title("Fraction of breaking waves")
ax.set_ylim(-0.02, 1.05)
ax.grid(alpha=0.3)

ax = axes[2, 0]
ax.plot(waves["x"], waves["umean"], color="purple", lw=1.8, label="$\\bar{U}$ (undertow)")
ax.plot(waves["x"], waves["ustd"], color="teal", lw=1.2, label="$\\sigma_U$ (orbital)")
ax.axhline(0, color="k", lw=0.5)
ax.set_ylabel("Velocity (m/s)")
ax.set_xlabel("Cross-shore x (m)")
ax.set_title("Cross-shore velocity moments")
ax.legend(fontsize=9)
ax.grid(alpha=0.3)

ax = axes[2, 1]
ax.semilogy(waves["x"], np.maximum(waves["dbsta"], 1e-12), color="red",
            lw=1.5, label="$D_b$ (breaking)")
ax.semilogy(waves["x"], np.maximum(waves["dfsta"], 1e-12), color="gray",
            lw=1.5, label="$D_f$ (friction)")
ax.set_ylabel("Dissipation rate")
ax.set_xlabel("Cross-shore x (m)")
ax.set_title("Wave energy dissipation")
ax.legend(fontsize=9)
ax.grid(alpha=0.3, which="both")

fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(OUT / "phase3_waves.png", dpi=140)
print(f"wrote {OUT / 'phase3_waves.png'}")

# ----- Bed evolution figure ---------------------------------------------
snaps = [("1d", "1 day"), ("7d", "7 days"), ("14d", "14 days"), ("30d", "30 days")]
data = {label: load_csv(OUT / f"morph_{key}.csv") for key, label in snaps}

fig, axes = plt.subplots(3, 2, figsize=(11, 9))
fig.suptitle("CSHORE.jl Phase 3 morphodynamic evolution  "
             "(planar beach, $d_{50}=0.3$ mm, $H_{rms,0}=1$ m, $T=8$ s)",
             fontsize=12, fontweight="bold")

colors = plt.cm.viridis(np.linspace(0.15, 0.85, len(snaps)))

# (1) Initial + final bed profiles — zoomed to the active surf-zone region
ax = axes[0, 0]
d30 = data["30 days"]
# Zoom to the region where the bar forms (x in [250, 420])
ax.plot(d30["x"], d30["zb0"], color="k", lw=1.8, ls="--", label="initial")
for (_, label), c in zip(snaps, colors):
    d = data[label]
    ax.plot(d["x"], d["zb"], color=c, lw=1.8, label=label)
ax.axhline(0, color="steelblue", lw=0.8, ls=":")
ax.set_xlim(250, 420)
ax.set_ylim(-2.0, 1.0)
ax.set_ylabel("Elevation $z_b$ (m)")
ax.set_title("Bed profiles — surf-zone zoom (bar formation)")
ax.legend(loc="upper left", fontsize=9)
ax.grid(alpha=0.3)

# (2) Bed change dzb
ax = axes[0, 1]
for (_, label), c in zip(snaps, colors):
    d = data[label]
    ax.plot(d["x"], d["dzb"] * 100, color=c, lw=1.5, label=label)
ax.axhline(0, color="k", lw=0.5)
ax.set_ylabel("$\\Delta z_b$ (cm)")
ax.set_title("Cumulative bed change (positive = accretion)")
ax.legend(loc="upper left", fontsize=9)
ax.grid(alpha=0.3)

# (3) Final Hrms profile — truncate at the landward march terminus
ax = axes[1, 0]
d = data["30 days"]
# Only plot where water depth is meaningful (h > 1 cm)
wet = d["h"] > 0.01
ax.plot(d["x"][wet], d["hrms"][wet], color="royalblue", lw=1.8)
ax.set_ylabel("$H_{rms}$ (m)")
ax.set_title("RMS wave height (30-day final)")
ax.grid(alpha=0.3)

# (4) Final Qbreak
ax = axes[1, 1]
ax.plot(d["x"][wet], d["qbreak"][wet], color="crimson", lw=1.8)
ax.set_ylabel("$Q_b$")
ax.set_title("Fraction of breaking waves (30-day final)")
ax.set_ylim(-0.02, 1.05)
ax.grid(alpha=0.3)

# (5) Cross-shore transport rates — only plot the wet region
ax = axes[2, 0]
qbx = np.maximum(np.abs(d["qbx"][wet]), 1e-12)
qsx = np.maximum(np.abs(d["qsx"][wet]), 1e-12)
ax.semilogy(d["x"][wet], qbx, color="darkgreen", lw=1.5, label="$|Q_{bx}|$ bedload")
ax.semilogy(d["x"][wet], qsx, color="darkorange", lw=1.5, label="$|Q_{sx}|$ suspended")
ax.set_ylabel("Transport rate (m²/s)")
ax.set_xlabel("Cross-shore x (m)")
ax.set_title("Sediment transport rates (30-day final)")
ax.legend(fontsize=9)
ax.grid(alpha=0.3, which="both")

# (6) Mass-drift time series (from the CSV snapshots)
ax = axes[2, 1]
days_arr = np.array([1, 7, 14, 30], dtype=float)
drifts = []
for key, _ in snaps:
    d = load_csv(OUT / f"morph_{key}.csv")
    vol0 = d["zb0"].sum()
    vol1 = d["zb"].sum()
    drifts.append(100 * (vol1 - vol0) / abs(vol0))
drifts = np.array(drifts)
ax.plot(days_arr, drifts, "o-", color="gray", lw=1.5, markersize=7)
ax.set_xlabel("Simulation time (days)")
ax.set_ylabel("Volume drift (%)")
ax.set_title("Mass conservation (Phase 3 baseline)")
ax.axhline(0, color="k", lw=0.4)
ax.grid(alpha=0.3)
for xi, yi in zip(days_arr, drifts):
    ax.annotate(f"{yi:+.2f}%", (xi, yi), textcoords="offset points",
                xytext=(6, 2), fontsize=8)

fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(OUT / "phase3_evolution.png", dpi=140)
print(f"wrote {OUT / 'phase3_evolution.png'}")
