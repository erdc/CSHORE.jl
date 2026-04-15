#!/usr/bin/env python3
"""
phase4_long_term_plot.py

Reads long_term_{baseline,long,extra_deep}.csv time series + final-profile
CSVs from phase4_long_term.jl and produces a multi-panel figure showing
the mass-conservation behavior of the three offshore-BC configurations
under a realistic variable wave climate over 10 years.

Outputs:
  - phase4_long_term.png
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT  = HERE / "phase4_output"

def load_csv(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    keys = rows[0].keys() if rows else []
    return {k: np.array([float(r[k]) for r in rows]) for k in keys}

cases = [
    ("baseline",   "Baseline (500 m, −5 m)",    "#e6550d"),
    ("long",       "Long (1600 m, −20 m)",      "#6baed6"),
    ("extra_deep", "Extra deep (2500 m, −25 m)","#3182bd"),
]

ts = {}
finals = {}
for name, label, color in cases:
    ts_path = OUT / f"long_term_{name}.csv"
    final_path = OUT / f"long_term_{name}_final.csv"
    if ts_path.exists():
        ts[name] = load_csv(ts_path)
    if final_path.exists():
        finals[name] = load_csv(final_path)

fig, axes = plt.subplots(3, 2, figsize=(12, 10))
fig.suptitle("CSHORE.jl Phase 4.4  —  10-year multifraction mass balance under variable waves\n"
             "$d_{50}$=[0.15, 0.25, 0.50] mm, stochastic climate: mean $H_{rms}$≈0.8 m with storm events",
             fontsize=12, fontweight="bold")

# (1) Mass drift time series
ax = axes[0, 0]
for name, label, color in cases:
    if name not in ts:
        continue
    d = ts[name]
    years = d["t_days"] / 365.25
    ax.plot(years, d["vol_drift_pct"], color=color, lw=1.6, label=label)
ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel("Time (years)")
ax.set_ylabel("Volume drift (%)")
ax.set_title("Mass drift over 10 years")
ax.legend(fontsize=8, loc="best")
ax.grid(alpha=0.3)

# (2) Recent mean Hrms (wave climate verification)
ax = axes[0, 1]
for name, label, color in cases:
    if name not in ts:
        continue
    d = ts[name]
    years = d["t_days"] / 365.25
    ax.plot(years, d["hrms_mean_recent"], color=color, lw=1.0, alpha=0.7, label=label)
ax.set_xlabel("Time (years)")
ax.set_ylabel("30-step mean $H_{rms}$ (m)")
ax.set_title("Wave climate (stormy variability)")
ax.grid(alpha=0.3)
ax.legend(fontsize=8, loc="best")

# (3) Max erosion / accretion time series
ax = axes[1, 0]
for name, label, color in cases:
    if name not in ts:
        continue
    d = ts[name]
    years = d["t_days"] / 365.25
    ax.plot(years, d["max_accretion_m"], color=color, lw=1.4, label=f"{label} (acc)")
    ax.plot(years, d["max_erosion_m"], color=color, lw=1.4, ls="--", label=f"{label} (ero)")
ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel("Time (years)")
ax.set_ylabel("$\\Delta z_b$ (m)")
ax.set_title("Max erosion (dashed) and accretion (solid)")
ax.grid(alpha=0.3)
ax.legend(fontsize=7, loc="best", ncol=2)

# (4) d50 range (sorting intensity) time series
ax = axes[1, 1]
for name, label, color in cases:
    if name not in ts:
        continue
    d = ts[name]
    years = d["t_days"] / 365.25
    ax.fill_between(years, d["d50_min_mm"], d["d50_max_mm"],
                    color=color, alpha=0.3, label=label)
ax.axhline(0.27, color="k", lw=0.5, ls=":", label="initial 0.27 mm")
ax.set_xlabel("Time (years)")
ax.set_ylabel("Surface $d_{50}$ range (mm)")
ax.set_title("Grain sorting intensity over time")
ax.set_ylim(0.14, 0.52)
ax.grid(alpha=0.3)
ax.legend(fontsize=8, loc="best")

# (5) Final bed profile (domain-independent view)
ax = axes[2, 0]
for name, label, color in cases:
    if name not in finals:
        continue
    d = finals[name]
    # Distance from shoreline
    try:
        idx0 = int(np.where(d["zb0"] >= 0)[0][0])
    except IndexError:
        idx0 = len(d["zb0"]) - 1
    x_norm = d["x"] - d["x"][idx0]
    ax.plot(x_norm, d["dzb"] * 100, color=color, lw=1.4, label=label)
ax.axhline(0, color="k", lw=0.5)
ax.axvline(0, color="steelblue", lw=0.5, ls=":", label="initial shoreline")
ax.set_xlabel("Distance from shoreline (m)")
ax.set_ylabel("$\\Delta z_b$ (cm)")
ax.set_title("10-year bed change profile (domain-independent)")
ax.set_xlim(-600, 100)
ax.legend(fontsize=8, loc="best")
ax.grid(alpha=0.3)

# (6) Final surface d50 profile
ax = axes[2, 1]
for name, label, color in cases:
    if name not in finals:
        continue
    d = finals[name]
    try:
        idx0 = int(np.where(d["zb0"] >= 0)[0][0])
    except IndexError:
        idx0 = len(d["zb0"]) - 1
    x_norm = d["x"] - d["x"][idx0]
    valid = d["d50"] > 1e-3
    ax.plot(x_norm[valid], d["d50"][valid], color=color, lw=1.4, label=label)
ax.axhline(0.27, color="k", lw=0.5, ls=":")
ax.axvline(0, color="steelblue", lw=0.5, ls=":")
ax.set_xlabel("Distance from shoreline (m)")
ax.set_ylabel("Surface $d_{50}$ (mm)")
ax.set_title("Final surface composition")
ax.set_xlim(-600, 100)
ax.set_ylim(0.14, 0.52)
ax.legend(fontsize=8, loc="best")
ax.grid(alpha=0.3)

fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(OUT / "phase4_long_term.png", dpi=140)
print(f"wrote {OUT / 'phase4_long_term.png'}")
