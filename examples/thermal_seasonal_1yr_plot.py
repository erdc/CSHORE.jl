#!/usr/bin/env python3
"""
thermal_seasonal_1yr_plot.py — Static 5-panel figure + MP4 movie for the
1-year seasonal thermal demo. Reads the .txt snapshots written by
`thermal_seasonal_1yr.jl`.

Run:
    python examples/thermal_seasonal_1yr_plot.py
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import numpy as np

HERE = Path(__file__).resolve().parent
OUT  = HERE / "movie_output"
TAG  = "thermal_seasonal_1yr"

x       = np.loadtxt(OUT / f"{TAG}_x.txt")
zb      = np.loadtxt(OUT / f"{TAG}_zb.txt")
zbhard  = np.loadtxt(OUT / f"{TAG}_zbhard.txt")
ALT     = np.loadtxt(OUT / f"{TAG}_ALT.txt")
Tair    = np.loadtxt(OUT / f"{TAG}_Tair.txt")
Tw      = np.loadtxt(OUT / f"{TAG}_Twater.txt")
days    = np.loadtxt(OUT / f"{TAG}_days.txt")
vol     = np.loadtxt(OUT / f"{TAG}_vol.txt")
z0      = np.loadtxt(OUT / f"{TAG}_z0.txt")

nt, nx = zb.shape
vol_rel = vol - vol[0]

# Derived for shading
Y_BOT = float(min(z0.min() - 1.0, -16.0))
Y_TOP = float(max(z0.max() + 1.0, 7.0))

# ============================================================================
# Static 5-panel figure
# ============================================================================
fig, axes = plt.subplots(5, 1, figsize=(11, 13.5),
                         gridspec_kw={"height_ratios": [1.0, 0.9, 0.9, 2.7, 1.6]})

# Panel 1: air & water temperature time series + freezing band
ax = axes[0]
ax.fill_between(days, -25, 15, where=(Tair < 0), color="#cce", alpha=0.5,
                label="freezing air", step="mid")
ax.plot(days, Tair, color="#c44", lw=1.6, label="T$_{air}$")
ax.plot(days, Tw,   color="#48a", lw=1.3, label="T$_{water}$")
ax.axhline(0, color="k", lw=0.6, ls=":")
ax.set_ylabel("°C")
ax.set_xlim(0, days[-1])
ax.set_ylim(-22, 15)
ax.legend(loc="upper right", fontsize=8, ncol=3)
ax.grid(alpha=0.3)
ax.set_title("Seasonal permafrost bluff (1 year) — constant 2 m waves all year",
             fontsize=11)
ax.tick_params(axis="x", labelbottom=False)

# Panel 2: max ALT
ax = axes[1]
alt_max_t = ALT.max(axis=1)
ax.plot(days, alt_max_t, color="#c72", lw=1.8)
ax.fill_between(days, 0, alt_max_t, color="#e8c48c", alpha=0.5)
ax.set_ylabel("max ALT (m)")
ax.set_xlim(0, days[-1])
ax.set_ylim(0, max(0.01, alt_max_t.max()*1.1))
ax.grid(alpha=0.3)
ax.tick_params(axis="x", labelbottom=False)

# Panel 3: domain volume change
ax = axes[2]
ax.plot(days, vol_rel, color="#064", lw=1.8)
ax.axhline(0, color="k", lw=0.6, ls=":")
ax.set_ylabel("Δ volume (m²)")
ax.set_xlim(0, days[-1])
ax.set_xlabel("day of year")
ax.grid(alpha=0.3)

# Panel 4: profile snapshots
ax = axes[3]
isummer = int(nt * 182/365)
ax.plot(x, zb[0],       "k--", lw=1.2, label="day 0 (frozen)",         alpha=0.7)
ax.plot(x, zb[isummer], color="#c72", lw=1.5,
        label=f"day {days[isummer]:.0f} (peak thaw)")
ax.plot(x, zb[-1],      color="#0a6", lw=1.8,
        label=f"day {days[-1]:.0f} (refrozen)")
ax.plot(x, zbhard[isummer], color="#c22", lw=1.0, ls=":",
        label="thaw front @ peak summer")
ax.axhline(0, color="#39a", lw=0.5, ls=":")
ax.set_xlim(x[0], x[-1])
ax.set_ylim(Y_BOT, Y_TOP)
ax.set_ylabel("Elevation (m)")
ax.set_xlabel("Cross-shore x (m)")
ax.legend(loc="upper left", fontsize=9)
ax.grid(alpha=0.3)

# Panel 5: ALT Hovmöller
ax = axes[4]
im = ax.imshow(ALT, aspect="auto", origin="lower",
               extent=[x[0], x[-1], days[0], days[-1]],
               cmap="YlOrRd", vmin=0, vmax=max(0.01, ALT.max()))
cb = fig.colorbar(im, ax=ax, pad=0.01)
cb.set_label("ALT (m)")
ax.set_ylabel("day of year")
ax.set_xlabel("Cross-shore x (m)")
ax.set_title("Active-layer thickness Hovmöller — full seasonal cycle",
             fontsize=10)

fig.tight_layout()
out_png = OUT / f"{TAG}.png"
fig.savefig(out_png, dpi=140)
print(f"wrote {out_png}")

# ============================================================================
# MP4 animation
# ============================================================================
fig2 = plt.figure(figsize=(12, 8))
gs = fig2.add_gridspec(3, 1, height_ratios=[0.8, 2.8, 0.9])
axT = fig2.add_subplot(gs[0])
axP = fig2.add_subplot(gs[1])
axA = fig2.add_subplot(gs[2], sharex=axP)

# Temperature time-series with moving cursor
axT.plot(days, Tair, color="#c44", lw=1.2, label="T$_{air}$")
axT.plot(days, Tw,   color="#48a", lw=1.1, label="T$_{water}$")
axT.axhline(0, color="k", lw=0.5, ls=":")
(cursor_T,) = axT.plot([days[0], days[0]], [-25, 15], color="k", lw=1.0)
axT.set_xlim(0, days[-1])
axT.set_ylim(-22, 15)
axT.set_ylabel("°C")
axT.legend(loc="lower right", fontsize=8)
axT.grid(alpha=0.3)

# Profile axis
axP.plot(x, z0, "k--", lw=1.0, alpha=0.45, label="initial bed")
fill_frozen = axP.fill_between(x, Y_BOT, zbhard[0],
                                color="#b8d8e8", alpha=0.6,
                                label="frozen ground")
fill_active = axP.fill_between(x, zbhard[0], zb[0],
                                color="#d8b878", alpha=0.5,
                                label="active layer")
(line_bed,)  = axP.plot(x, zb[0], color="#0a6", lw=1.8, label="current bed")
(line_hard,) = axP.plot(x, zbhard[0], color="#c22", lw=1.1, ls=":",
                         label="thaw front")
axP.axhline(0, color="#39a", lw=0.5, ls=":")
axP.set_xlim(x[0], x[-1])
axP.set_ylim(Y_BOT, Y_TOP)
axP.set_ylabel("Elevation (m)")
axP.legend(loc="upper left", fontsize=8)
axP.grid(alpha=0.3)
title = axP.set_title("")

(line_alt,) = axA.plot(x, ALT[0], color="#c55", lw=1.6)
axA.set_xlim(x[0], x[-1])
axA.set_ylim(0, max(0.01, ALT.max()*1.1))
axA.set_ylabel("ALT (m)")
axA.set_xlabel("Cross-shore x (m)")
axA.grid(alpha=0.3)

def update(i):
    global fill_frozen, fill_active
    line_bed.set_ydata(zb[i])
    line_hard.set_ydata(zbhard[i])
    line_alt.set_ydata(ALT[i])
    cursor_T.set_xdata([days[i], days[i]])
    fill_frozen.remove()
    fill_active.remove()
    fill_frozen = axP.fill_between(x, Y_BOT, zbhard[i],
                                    color="#b8d8e8", alpha=0.6)
    fill_active = axP.fill_between(x, zbhard[i], zb[i],
                                    color="#d8b878", alpha=0.5)
    title.set_text(f"Day {days[i]:5.1f}  |  "
                   f"T$_{{air}}$={Tair[i]:+6.1f}°C  |  "
                   f"max ALT={ALT[i].max():4.2f} m  |  H$_{{rms}}$=2.0 m")
    return line_bed, line_hard, line_alt, cursor_T, title

ani = animation.FuncAnimation(fig2, update, frames=nt, interval=40, blit=False)
out_mp4 = OUT / f"{TAG}.mp4"
ani.save(out_mp4, fps=20, dpi=130, writer="ffmpeg")
print(f"wrote {out_mp4}")
