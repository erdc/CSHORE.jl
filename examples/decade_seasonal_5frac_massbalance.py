#!/usr/bin/env python3
"""
decade_seasonal_5frac_massbalance.py

Reads the NetCDF produced by `decade_seasonal_5frac.jl` and produces a
4-panel static figure showing mass-balance and sorting diagnostics over
the full 10 years:

  1. Per-fraction global mass time-series (all layers summed)
  2. Per-fraction mass drift vs time (relative to initial), one line per fraction
  3. Mass partitioned by LAYER (active vs subsurface) for each fraction
  4. Domain-average d50 (active + bulk) time-series, showing quasi-steady-state
     (or lack thereof)

Usage:
    python examples/decade_seasonal_5frac_massbalance.py
"""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

HERE = Path(__file__).resolve().parent
OUT  = HERE / "movie_output"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input",  default=str(OUT / "decade_seasonal_5frac.nc"))
    ap.add_argument("--output", default=str(OUT / "decade_seasonal_5frac_massbalance.png"))
    args = ap.parse_args()
    inpath = Path(args.input)
    if not inpath.exists():
        raise SystemExit(f"Input NetCDF not found: {inpath}")

    ds = Dataset(inpath, "r")
    x       = np.asarray(ds["x"][:])
    time_s  = np.asarray(ds["time"][:])
    if time_s.dtype == np.dtype("O"):
        t0 = time_s[0]
        time_days = np.array([(t - t0).total_seconds() for t in time_s]) / 86400.0
    else:
        time_days = (time_s - time_s[0]) / 86400.0
    time_years = time_days / 365.25

    bm = np.asarray(ds["bed_mass"][:])   # (time, fraction, layer, x) from Python
    grain_sizes_m = np.asarray(ds["fraction"][:])
    grain_sizes_mm = grain_sizes_m * 1000.0

    hrms = np.asarray(ds["hrms"][:])[:, 0]   # offshore Hrms

    ds.close()

    nt, nf, nlayers, nx = bm.shape
    dx = float(x[1] - x[0])

    # Global per-fraction mass over time (sum over layers AND x)
    mass_f = bm.sum(axis=(2, 3)) * dx       # (time, fraction)
    total_mass = mass_f.sum(axis=1)          # (time,)

    # Per-layer per-fraction mass
    mass_f_l = bm.sum(axis=3) * dx           # (time, fraction, layer)
    mass_layer = mass_f_l.sum(axis=1)        # (time, layer)

    # Domain-average d50 — active layer and bulk
    bm_active = bm[:, :, 0, :]               # (time, fraction, x)
    bm_bulk   = bm.sum(axis=2)               # (time, fraction, x) summed over layers
    # Compute total-mass-weighted mean d50
    # Active:
    tot_a = bm_active.sum(axis=1)            # (time, x)
    top_a = (bm_active * grain_sizes_mm[None, :, None]).sum(axis=1)
    d50_active_per_x = np.where(tot_a > 1e-12, top_a / tot_a, np.nan)
    # Bulk:
    tot_b = bm_bulk.sum(axis=1)              # (time, x)
    top_b = (bm_bulk * grain_sizes_mm[None, :, None]).sum(axis=1)
    d50_bulk_per_x = np.where(tot_b > 1e-12, top_b / tot_b, np.nan)
    # Domain-averaged (mass-weighted)
    def domain_mean_d50(d50_per_x, mass_per_x):
        w = mass_per_x
        return np.nansum(d50_per_x * w, axis=1) / np.clip(w.sum(axis=1), 1e-30, None)
    d50_active_mean = domain_mean_d50(d50_active_per_x, tot_a)
    d50_bulk_mean   = domain_mean_d50(d50_bulk_per_x,   tot_b)

    # -- Figure --
    fig, axes = plt.subplots(4, 1, figsize=(11, 13), dpi=130, sharex=True)
    fig.suptitle("CSHORE.jl 10-year 5-fraction seasonal run — mass-balance diagnostics",
                 fontsize=13, fontweight="bold", y=0.995)

    colors = ["#3182bd", "#6baed6", "#fdae6b", "#fd8d3c", "#e6550d"]
    if nf != 5:
        colors = [plt.cm.viridis(i / max(nf - 1, 1)) for i in range(nf)]
    labels = [f"{gs:.3f} mm" for gs in grain_sizes_mm]

    # (0) Wave forcing
    axes[0].plot(time_years, hrms, color="#2060a0", lw=0.6)
    axes[0].fill_between(time_years, 0, hrms, color="#2060a0", alpha=0.15)
    axes[0].set_ylabel("$H_{rms,0}$ (m)")
    axes[0].set_title("Offshore wave forcing", fontsize=10)
    axes[0].grid(alpha=0.3)
    axes[0].set_ylim(0, hrms.max() * 1.1)

    # (1) Per-fraction relative drift
    for k in range(nf):
        m0 = mass_f[0, k]
        drift = 100 * (mass_f[:, k] - m0) / m0
        axes[1].plot(time_years, drift, color=colors[k], lw=1.4, label=labels[k])
    # Total drift
    drift_total = 100 * (total_mass - total_mass[0]) / total_mass[0]
    axes[1].plot(time_years, drift_total, color="k", lw=1.8, ls="--", label="TOTAL")
    axes[1].axhline(0, color="gray", lw=0.5)
    axes[1].set_ylabel("mass drift (%)")
    axes[1].set_title("Per-fraction global mass drift (all layers)", fontsize=10)
    axes[1].legend(loc="upper left", fontsize=8, ncol=3)
    axes[1].grid(alpha=0.3)

    # (2) Mass partition by layer
    m0_layer = mass_layer[0, :]
    for il in range(nlayers):
        drift_l = 100 * (mass_layer[:, il] - m0_layer[il]) / m0_layer[il]
        ls = "-" if il == 0 else ("--" if il == 1 else ":")
        lw = 2.0 if il == 0 else 1.4
        axes[2].plot(time_years, drift_l, color="C{}".format(il),
                     lw=lw, ls=ls, label=f"layer {il+1}")
    axes[2].axhline(0, color="gray", lw=0.5)
    axes[2].set_ylabel("layer mass drift (%)")
    axes[2].set_title("Mass drift by bed layer (layer 1 = active surface, 2/3 = buried)",
                      fontsize=10)
    axes[2].legend(loc="upper left", fontsize=9)
    axes[2].grid(alpha=0.3)

    # (3) Domain-averaged d50: active vs bulk
    axes[3].plot(time_years, d50_active_mean, color="#663399", lw=1.5,
                 label="active layer (mass-weighted mean)")
    axes[3].plot(time_years, d50_bulk_mean, color="#888", lw=1.3, ls="--",
                 label="bulk (all layers)")
    axes[3].axhline(np.nansum(grain_sizes_mm * np.asarray([0.10, 0.20, 0.35, 0.25, 0.10])
                                if nf == 5 else grain_sizes_mm / nf),
                    color="k", lw=0.5, ls=":", label="initial")
    axes[3].set_xlabel("Time (years)")
    axes[3].set_ylabel("$d_{50}$ (mm)")
    axes[3].set_title("Domain-averaged $d_{50}$ (quasi-steady-state indicator)",
                      fontsize=10)
    axes[3].legend(loc="upper left", fontsize=9)
    axes[3].grid(alpha=0.3)

    fig.tight_layout(rect=[0, 0, 1, 0.985])
    outfile = Path(args.output)
    fig.savefig(outfile, dpi=130)
    print(f"wrote {outfile}")

    # Print a summary table to stdout
    print()
    print("=== Per-fraction mass drift (all layers) ===")
    print(f"{'fraction':>12}  {'initial (kg/m)':>18}  {'final (kg/m)':>18}  {'drift %':>10}")
    for k in range(nf):
        print(f"  {labels[k]:>10}  {mass_f[0, k]:18.1f}  {mass_f[-1, k]:18.1f}  "
              f"{100*(mass_f[-1,k]-mass_f[0,k])/mass_f[0,k]:+10.4f}")
    print(f"  {'TOTAL':>10}  {total_mass[0]:18.1f}  {total_mass[-1]:18.1f}  "
          f"{100*(total_mass[-1]-total_mass[0])/total_mass[0]:+10.4f}")

    print()
    print("=== Layer mass drift ===")
    for il in range(nlayers):
        d = 100 * (mass_layer[-1, il] - mass_layer[0, il]) / mass_layer[0, il]
        print(f"  layer {il+1}: {mass_layer[0, il]:14.1f} → {mass_layer[-1, il]:14.1f}  ({d:+.3f}%)")

    print()
    print("=== d50 domain averages ===")
    print(f"  active layer initial: {d50_active_mean[0]:.4f} mm")
    print(f"  active layer final:   {d50_active_mean[-1]:.4f} mm")
    print(f"  bulk         initial: {d50_bulk_mean[0]:.4f} mm")
    print(f"  bulk         final:   {d50_bulk_mean[-1]:.4f} mm")


if __name__ == "__main__":
    main()
