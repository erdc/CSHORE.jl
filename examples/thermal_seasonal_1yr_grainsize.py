#!/usr/bin/env python3
"""
thermal_seasonal_1yr_grainsize.py — Grain-size composition movie + static figure.

Reads the NetCDF output from thermal_seasonal_1yr.jl and produces:
  1. A static 4-panel figure (PNG) with:
     - d50 Hovmöller (cross-shore × time)
     - Stacked fraction composition at 3 representative cross-shore locations
     - Per-fraction transport-rate envelopes
  2. An animated MP4 showing the per-fraction spatial composition evolving
     with thermal/wave forcing.

Run:
    python examples/thermal_seasonal_1yr_grainsize.py
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import numpy as np

try:
    from netCDF4 import Dataset
except ImportError:
    import netCDF4
    Dataset = netCDF4.Dataset

HERE = Path(__file__).resolve().parent
OUT  = HERE / "movie_output"
TAG  = "thermal_seasonal_1yr"
NC   = OUT / f"{TAG}.nc"

# ── load NetCDF ──────────────────────────────────────────────────────────────
ds = Dataset(str(NC), "r")

x       = np.array(ds.variables["x"][:])              # (4001,)
t_sec   = np.array(ds.variables["time"][:])           # (731,)
frac_d  = np.array(ds.variables["fraction"][:])       # (3,) diameters in m
zb      = np.array(ds.variables["zb"][:, :])          # (731, 4001)  — (time, x)
d50_s   = np.array(ds.variables["d50_surface"][:, :]) # (731, 4001)
bed_mass = np.array(ds.variables["bed_mass"][:,:,:,:])# (731, 3frac, 3layer, 4001)

ds.close()

# Data is already (time, x) — no transpose needed
# bed_mass is (time, frac, layer, x) — rearrange to (time, x, layer, frac)
bed_mass = bed_mass.transpose(0, 3, 2, 1)   # (731, 4001, 3layer, 3frac)

days = t_sec / 86400.0
print(f"shapes: x={x.shape}, days={days.shape}, zb={zb.shape}, d50_s={d50_s.shape}, bed_mass={bed_mass.shape}")
nt   = len(days)
nx   = len(x)
nfrac = len(frac_d)

# Fraction labels and colours
frac_labels = [f"{d*1e3:.3g} mm" for d in frac_d]
frac_colors = ["#6baed6", "#fd8d3c", "#78c679"]   # blue=fine, orange=sand, green=gravel
frac_names  = ["Fine silt", "Medium sand", "Coarse gravel"]

# ── compute surface-layer composition fractions ──────────────────────────────
# Surface layer = layer index 0
surf_mass = bed_mass[:, :, 0, :]             # (nt, nx, nfrac)
surf_total = surf_mass.sum(axis=2, keepdims=True)
surf_total = np.where(surf_total > 0, surf_total, 1.0)
surf_frac  = surf_mass / surf_total          # (nt, nx, nfrac)

# ── representative cross-shore stations ──────────────────────────────────────
# Offshore shelf (~2000 m), beach face (~3800 m), bluff toe (~3860 m)
station_x  = [2000.0, 3800.0, 3860.0]
station_nm = ["Offshore shelf", "Beach face", "Bluff toe"]
station_ix = [int(np.argmin(np.abs(x - sx))) for sx in station_x]

# ============================================================================
# Static 4-panel figure
# ============================================================================
fig, axes = plt.subplots(2, 2, figsize=(14, 10))

# Panel 1: d50 Hovmöller (top-left)
ax = axes[0, 0]
im = ax.pcolormesh(x, days, d50_s * 1e3, shading="nearest",
                   cmap="RdYlBu_r", vmin=0, vmax=float(frac_d.max() * 1e3))
cb = fig.colorbar(im, ax=ax, pad=0.02)
cb.set_label("d$_{50}$ (mm)")
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("Day of year")
ax.set_title("Surface d$_{50}$ Hovmöller")

# Panel 2: stacked fraction at 3 stations (top-right)
ax = axes[0, 1]
for si, (ix, nm) in enumerate(zip(station_ix, station_nm)):
    bottom = np.zeros(nt)
    for k in range(nfrac):
        ax.fill_between(days, bottom + si * 1.15, bottom + surf_frac[:, ix, k] + si * 1.15,
                         color=frac_colors[k], alpha=0.7,
                         label=frac_names[k] if si == 0 else None)
        bottom += surf_frac[:, ix, k]
    ax.text(days[-1] + 5, si * 1.15 + 0.5, nm, fontsize=8, va="center")
ax.set_xlim(0, days[-1])
ax.set_ylim(0, len(station_ix) * 1.15)
ax.set_xlabel("Day of year")
ax.set_ylabel("Fraction (stacked per station)")
ax.set_title("Surface composition at representative stations")
ax.legend(loc="upper left", fontsize=7, ncol=3)

# Panel 3: spatial composition snapshots (bottom-left) — day 0, peak summer, day 365
ax = axes[1, 0]
snap_indices = [0, int(nt * 182 / 365), nt - 1]
snap_labels  = ["Day 0 (frozen)", f"Day {days[int(nt*182/365)]:.0f} (peak thaw)", f"Day {days[-1]:.0f} (refrozen)"]
snap_styles  = ["--", "-", "-."]
for si, (idx, lbl, ls) in enumerate(zip(snap_indices, snap_labels, snap_styles)):
    ax.plot(x, d50_s[idx] * 1e3, ls=ls, lw=1.4, label=lbl)
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("Surface d$_{50}$ (mm)")
ax.set_title("Cross-shore d$_{50}$ at key times")
ax.legend(fontsize=8)
ax.set_xlim(x[0], x[-1])
ax.set_ylim(0, float(frac_d.max() * 1e3) * 1.15)
ax.grid(alpha=0.3)

# Panel 4: stacked fraction spatial — peak summer snapshot (bottom-right)
ax = axes[1, 1]
idx_summer = int(nt * 182 / 365)
bottom = np.zeros(nx)
for k in range(nfrac):
    ax.fill_between(x, bottom, bottom + surf_frac[idx_summer, :, k],
                     color=frac_colors[k], alpha=0.7, label=frac_names[k])
    bottom += surf_frac[idx_summer, :, k]
ax.set_xlabel("Cross-shore x (m)")
ax.set_ylabel("Surface fraction")
ax.set_title(f"Stacked composition — Day {days[idx_summer]:.0f} (peak thaw)")
ax.set_xlim(x[0], x[-1])
ax.set_ylim(0, 1)
ax.legend(loc="center left", fontsize=8)
ax.grid(alpha=0.3)

fig.suptitle("Grain-size composition — 1-year thermal multifraction", fontsize=13, y=1.01)
fig.tight_layout()
out_png = OUT / f"{TAG}_grainsize.png"
fig.savefig(out_png, dpi=150, bbox_inches="tight")
print(f"wrote {out_png}")
plt.close(fig)

# ============================================================================
# MP4 animation — 4-panel grain-size evolution
# ============================================================================
fig2 = plt.figure(figsize=(14, 10))
gs = fig2.add_gridspec(3, 2, height_ratios=[1.0, 2.0, 1.5], hspace=0.35, wspace=0.3)

# Top-left: d50 time series at stations
axTs = fig2.add_subplot(gs[0, 0])
for ix, nm, c in zip(station_ix, station_nm, ["#1f77b4", "#ff7f0e", "#2ca02c"]):
    axTs.plot(days, d50_s[:, ix] * 1e3, lw=1.2, color=c, label=nm)
(cursor_d50,) = axTs.plot([0, 0], [0, float(frac_d.max() * 1e3) * 1.2], "k", lw=0.8)
axTs.set_xlim(0, days[-1])
axTs.set_ylim(0, float(frac_d.max() * 1e3) * 1.15)
axTs.set_ylabel("d$_{50}$ (mm)")
axTs.legend(fontsize=7, ncol=3)
axTs.grid(alpha=0.3)
axTs.set_title("Surface d$_{50}$ at stations")

# Top-right: temperature + ALT context
axCtx = fig2.add_subplot(gs[0, 1])
# Load the txt data for temperature context
Tair = np.loadtxt(OUT / f"{TAG}_Tair.txt")
ALT_txt = np.loadtxt(OUT / f"{TAG}_ALT.txt")
days_txt = np.loadtxt(OUT / f"{TAG}_days.txt")
alt_max_t = ALT_txt.max(axis=1)
axCtx.plot(days_txt, Tair, color="#c44", lw=1.2, label="T$_{air}$")
axCtx_r = axCtx.twinx()
axCtx_r.plot(days_txt, alt_max_t, color="#c72", lw=1.2, label="max ALT")
axCtx_r.set_ylabel("ALT (m)", color="#c72")
axCtx_r.set_ylim(0, max(0.01, alt_max_t.max() * 1.2))
(cursor_ctx,) = axCtx.plot([0, 0], [-25, 20], "k", lw=0.8)
axCtx.set_xlim(0, days_txt[-1])
axCtx.set_ylim(-22, 15)
axCtx.set_ylabel("T$_{air}$ (°C)", color="#c44")
axCtx.grid(alpha=0.3)
axCtx.set_title("Thermal forcing")

# Middle: stacked composition (full domain)
axStack = fig2.add_subplot(gs[1, :])
fills = []
bottom_arr = np.zeros(nx)
for k in range(nfrac):
    f = axStack.fill_between(x, bottom_arr, bottom_arr + surf_frac[0, :, k],
                              color=frac_colors[k], alpha=0.7, label=frac_names[k])
    fills.append(f)
    bottom_arr = bottom_arr + surf_frac[0, :, k]
axStack.set_xlim(x[0], x[-1])
axStack.set_ylim(0, 1)
axStack.set_ylabel("Surface fraction")
axStack.set_xlabel("Cross-shore x (m)")
axStack.legend(loc="upper left", fontsize=8, ncol=3)
axStack.grid(alpha=0.3)
title_stack = axStack.set_title("")

# Bottom: d50 cross-shore profile
axD50 = fig2.add_subplot(gs[2, :], sharex=axStack)
(line_d50,) = axD50.plot(x, d50_s[0] * 1e3, color="#333", lw=1.5)
(line_d50_init,) = axD50.plot(x, d50_s[0] * 1e3, "k--", lw=0.8, alpha=0.4, label="initial")
for k in range(nfrac):
    axD50.axhline(frac_d[k] * 1e3, color=frac_colors[k], lw=0.6, ls=":", alpha=0.6)
axD50.set_xlim(x[0], x[-1])
axD50.set_ylim(0, float(frac_d.max() * 1e3) * 1.15)
axD50.set_ylabel("d$_{50}$ (mm)")
axD50.set_xlabel("Cross-shore x (m)")
axD50.legend(fontsize=8)
axD50.grid(alpha=0.3)

# Map NetCDF time indices to .txt day indices for cursor
txt_day_ix = np.clip(np.searchsorted(days_txt, days, side="left"), 0, len(days_txt) - 1)


def update(i):
    global fills

    # Update stacked composition
    for f in fills:
        f.remove()
    fills = []
    bottom_arr = np.zeros(nx)
    for k in range(nfrac):
        f = axStack.fill_between(x, bottom_arr, bottom_arr + surf_frac[i, :, k],
                                  color=frac_colors[k], alpha=0.7)
        fills.append(f)
        bottom_arr = bottom_arr + surf_frac[i, :, k]

    # Update d50 profile
    line_d50.set_ydata(d50_s[i] * 1e3)

    # Update cursors
    cursor_d50.set_xdata([days[i], days[i]])
    cursor_ctx.set_xdata([days[i], days[i]])

    # Title
    ti = txt_day_ix[i]
    ta = Tair[ti] if ti < len(Tair) else 0
    alt_val = alt_max_t[ti] if ti < len(alt_max_t) else 0
    title_stack.set_text(
        f"Day {days[i]:5.1f}  |  T$_{{air}}$={ta:+5.1f}°C  |  "
        f"max ALT={alt_val:.2f} m  |  Surface composition"
    )

    return fills + [line_d50, cursor_d50, cursor_ctx, title_stack]


# Animate every 2nd frame for speed (still 365+ frames)
frame_indices = list(range(0, nt, 2))
ani = animation.FuncAnimation(fig2, update, frames=frame_indices,
                               interval=50, blit=False)
out_mp4 = OUT / f"{TAG}_grainsize.mp4"
ani.save(out_mp4, fps=20, dpi=130, writer="ffmpeg")
print(f"wrote {out_mp4}")
plt.close(fig2)
