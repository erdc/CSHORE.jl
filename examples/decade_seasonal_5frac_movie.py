#!/usr/bin/env python3
"""
decade_seasonal_5frac_movie.py

Renders a 6-panel animated mp4 of the 10-year, 5-fraction seasonal
simulation produced by `decade_seasonal_5frac.jl`.

Panels:
  1. Offshore wave forcing Hrms(t) with a moving time cursor
  2. Cross-shore bed profile (initial dashed, current solid)
  3. Surface d50 (active layer) vs cross-shore distance
  4. Stacked surface composition — 5 grain-size bands
  5. d50 Hovmöller — surface median grain diameter over the full 10 years
  6. Stratigraphy — buried-layer (layer 2 + 3) d50, showing what the
     system has recorded in the sedimentary column

Usage:
    python examples/decade_seasonal_5frac_movie.py
    python examples/decade_seasonal_5frac_movie.py --fps 20 --zoom-x0 1800 --zoom-x1 2450

Output:
    examples/movie_output/decade_seasonal_5frac.mp4
    examples/movie_output/decade_seasonal_5frac_preview.png
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.animation as animation
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

HERE = Path(__file__).resolve().parent
OUT = HERE / "movie_output"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=str(OUT / "seasonal_5frac_2y_z20.nc"))
    ap.add_argument("--output", default=str(OUT / "seasonal_5frac_2y_z20.mp4"))
    ap.add_argument("--fps", type=int, default=20)
    ap.add_argument("--dpi", type=int, default=120)
    ap.add_argument("--zoom-x0", type=float, default=0)
    ap.add_argument("--zoom-x1", type=float, default=2450)
    args = ap.parse_args()

    inpath = Path(args.input)
    if not inpath.exists():
        raise SystemExit(f"Input NetCDF not found: {inpath}")

    ds = Dataset(inpath, "r")
    x = np.asarray(ds["x"][:])
    time_s = np.asarray(ds["time"][:])
    if hasattr(time_s, "to_pydatetime") or time_s.dtype == np.dtype("O"):
        t0 = time_s[0]
        time_days = np.array([(t - t0).total_seconds() for t in time_s]) / 86400.0
    else:
        time_days = (time_s - time_s[0]) / 86400.0
    time_years = time_days / 365.25

    zb = np.asarray(ds["zb"][:])  # (time, x)
    hrms = np.asarray(ds["hrms"][:])  # (time, x)
    d50_surf = np.asarray(ds["d50_surface"][:]) * 1000.0  # mm
    try:
        d50_bulk = np.asarray(ds["d50_bulk"][:]) * 1000.0
    except (KeyError, IndexError):
        d50_bulk = d50_surf.copy()
    bm_full = np.asarray(ds["bed_mass"][:])
    grain_sizes = np.asarray(ds["fraction"][:]) * 1000.0  # mm
    ds.close()

    print(f"Loaded: {inpath.name}")
    print(f"  x             shape: {x.shape}")
    print(f"  time          shape: {time_s.shape}  ({time_years[-1]:.2f} years)")
    print(f"  zb            shape: {zb.shape}")
    print(f"  bed_mass_full shape: {bm_full.shape}")
    print(f"  grain_sizes: {grain_sizes}")

    nt = zb.shape[0]
    nx = zb.shape[1]

    # netCDF4 returns Julia (x, layer, fraction, time) as Python (time, fraction, layer, x)
    if bm_full.ndim != 4:
        raise SystemExit(f"Expected 4D bed_mass, got {bm_full.ndim}D")
    _, nf, nlayers, _ = bm_full.shape

    # Active layer (index 0) and subsurface layers
    bm_active = bm_full[:, :, 0, :]  # (time, fraction, x)
    bm_sub = bm_full[:, :, 1:, :].sum(
        axis=2
    )  # (time, fraction, x) — sum over deeper layers

    tot_a = np.clip(bm_active.sum(axis=1), 1e-30, None)
    frac_a = bm_active / tot_a[:, None, :]  # (time, fraction, x)

    tot_s = np.clip(bm_sub.sum(axis=1), 1e-30, None)
    # d50 of the subsurface (buried) material
    d50_sub = np.einsum("tkx,k->tx", bm_sub, grain_sizes) / tot_s

    hrms_off = hrms[:, 0]
    zb_init = zb[0, :]

    # Colormap for 5 grain sizes: sequential (fine=blue, coarse=red)
    frac_colors = ["#3182bd", "#6baed6", "#fdae6b", "#fd8d3c", "#e6550d"]
    if nf != 5:
        # fall back to viridis for other counts
        frac_colors = [plt.cm.viridis(i / max(nf - 1, 1)) for i in range(nf)]
    frac_labels = [f"{gs:.3f} mm" for gs in grain_sizes]

    # ---------------- figure layout ----------------
    fig = plt.figure(figsize=(13, 11), dpi=args.dpi)
    gs = fig.add_gridspec(
        6,
        2,
        height_ratios=[0.9, 1.8, 1.2, 1.2, 1.6, 1.6],
        width_ratios=[1, 0.025],
        hspace=0.60,
        wspace=0.02,
    )

    # Panel 1: offshore forcing across full 10 years
    ax_hrms = fig.add_subplot(gs[0, 0])
    ax_hrms.plot(time_years, hrms_off, color="#2060a0", lw=0.6, alpha=0.9)
    ax_hrms.fill_between(time_years, 0, hrms_off, color="#2060a0", alpha=0.15)
    ax_hrms.set_xlim(0, time_years[-1])
    ax_hrms.set_ylim(0, max(hrms_off.max() * 1.1, 2.0))
    ax_hrms.set_ylabel("$H_{rms,0}$ (m)")
    ax_hrms.set_title("Offshore wave forcing", fontsize=11, pad=4)
    ax_hrms.grid(alpha=0.3)
    ax_hrms.set_xlabel("Time (years)", fontsize=9)
    cursor_hrms = ax_hrms.axvline(0, color="red", lw=1.5, zorder=10)

    # Panel 2: bed profile
    ax_prof = fig.add_subplot(gs[1, 0])
    (line_init,) = ax_prof.plot(x, zb_init, color="k", lw=1.2, ls="--", label="initial")
    (line_now,) = ax_prof.plot(
        x, zb_init.copy(), color="#e6550d", lw=2.0, label="current"
    )
    ax_prof.axhline(0, color="steelblue", lw=0.6, ls=":", label="SWL")
    ax_prof.fill_between(
        x, zb_init, 0, where=(zb_init < 0), color="lightblue", alpha=0.2
    )
    ax_prof.set_xlim(args.zoom_x0, args.zoom_x1)
    mask_zoom = (x >= args.zoom_x0) & (x <= args.zoom_x1)
    y_lo = zb_init[mask_zoom].min() - 1.5
    ax_prof.set_ylim(y_lo, 3.0)
    ax_prof.set_ylabel("$z_b$ (m)")
    ax_prof.set_title("Cross-shore bed profile", fontsize=11, pad=4)
    ax_prof.legend(loc="upper left", fontsize=9)
    ax_prof.grid(alpha=0.3)

    # Panel 3: surface d50 — active layer
    ax_d50 = fig.add_subplot(gs[2, 0])
    (line_d50,) = ax_d50.plot(
        x, d50_surf[0], color="#663399", lw=1.6, label="active layer"
    )
    (line_d50b,) = ax_d50.plot(
        x, d50_bulk[0], color="#888", lw=1.0, ls="--", label="bulk (all layers)"
    )
    ax_d50.axhline(0.25, color="k", lw=0.5, ls=":", label="initial 0.25 mm")
    ax_d50.set_xlim(args.zoom_x0, args.zoom_x1)
    ax_d50.set_ylim(0.0, 1.1)
    ax_d50.set_ylabel("$d_{50}$ (mm)")
    ax_d50.set_title("Surface median grain diameter", fontsize=11, pad=4)
    ax_d50.legend(loc="upper left", fontsize=8, ncol=3)
    ax_d50.grid(alpha=0.3, which="both")

    # Panel 4: stacked composition — active layer
    ax_stk = fig.add_subplot(gs[3, 0])
    cum = np.zeros(nx)
    stk_fills = []
    for k in range(nf):
        top = cum + frac_a[0, k, :]
        fill = ax_stk.fill_between(
            x, cum, top, color=frac_colors[k], label=frac_labels[k]
        )
        stk_fills.append(fill)
        cum = top
    ax_stk.set_xlim(args.zoom_x0, args.zoom_x1)
    ax_stk.set_ylim(0, 1.01)
    ax_stk.set_ylabel("cumulative fraction")
    ax_stk.set_title("Active-layer bed composition (stacked)", fontsize=11, pad=4)
    ax_stk.legend(loc="lower center", fontsize=7, ncol=5)
    ax_stk.grid(alpha=0.3)

    # Panel 5: Hovmöller of d50_surface over time
    ax_hov = fig.add_subplot(gs[4, 0])
    cax_hov = fig.add_subplot(gs[4, 1])
    hov_extent = [args.zoom_x0, args.zoom_x1, 0, time_years[-1]]
    mask_hov = (x >= args.zoom_x0) & (x <= args.zoom_x1)
    hov_surf = ax_hov.imshow(
        d50_surf[:, mask_hov],
        aspect="auto",
        origin="lower",
        extent=hov_extent,
        cmap="viridis",
        vmin=0.08,
        vmax=1.0,
        interpolation="nearest",
    )
    ax_hov.set_ylabel("years")
    ax_hov.set_title("Hovmöller — active-layer $d_{50}$", fontsize=11, pad=4)
    cbar_h = fig.colorbar(hov_surf, cax=cax_hov)
    cbar_h.set_label("$d_{50}$ (mm)")
    cursor_hov = ax_hov.axhline(0, color="red", lw=1.5)

    # Panel 6: Hovmöller of buried-layer d50 — what's being recorded in stratigraphy
    ax_strat = fig.add_subplot(gs[5, 0])
    cax_strat = fig.add_subplot(gs[5, 1])
    strat_im = ax_strat.imshow(
        d50_sub[:, mask_hov],
        aspect="auto",
        origin="lower",
        extent=hov_extent,
        cmap="magma",
        vmin=0.08,
        vmax=1.0,
        interpolation="nearest",
    )
    ax_strat.set_xlabel("Cross-shore x (m)")
    ax_strat.set_ylabel("years")
    ax_strat.set_title(
        "Stratigraphic record — buried-layer $d_{50}$", fontsize=11, pad=4
    )
    cbar_s = fig.colorbar(strat_im, cax=cax_strat)
    cbar_s.set_label("$d_{50}$ (mm)")
    cursor_strat = ax_strat.axhline(0, color="red", lw=1.5)

    title_text = fig.suptitle(
        "CSHORE.jl seasonal simulation — year 0.00",
        fontsize=13,
        fontweight="bold",
        y=0.990,
    )

    # ---------------- animation update ----------------
    def update(frame):
        nonlocal stk_fills
        # Profile
        line_now.set_ydata(zb[frame, :])
        # d50
        line_d50.set_ydata(d50_surf[frame, :])
        line_d50b.set_ydata(d50_bulk[frame, :])
        # Stacked composition — remove old fills, draw new ones
        for f in stk_fills:
            f.remove()
        stk_fills = []
        cum = np.zeros(nx)
        for k in range(nf):
            top = cum + frac_a[frame, k, :]
            fill = ax_stk.fill_between(x, cum, top, color=frac_colors[k])
            stk_fills.append(fill)
            cum = top
        # Cursors
        ty = time_years[frame]
        cursor_hrms.set_xdata([ty, ty])
        cursor_hov.set_ydata([ty, ty])
        cursor_strat.set_ydata([ty, ty])
        # Title
        title_text.set_text(
            f"CSHORE.jl 5-fraction seasonal simulation — "
            f"year {ty:5.2f}   $H_{{rms,0}}$={hrms_off[frame]:.2f} m"
        )
        return (
            line_now,
            line_d50,
            line_d50b,
            *stk_fills,
            cursor_hrms,
            cursor_hov,
            cursor_strat,
            title_text,
        )

    # Preview at mid-simulation
    update(nt // 2)
    preview_path = OUT / "decade_seasonal_5frac_preview.png"
    fig.savefig(preview_path, dpi=args.dpi, bbox_inches="tight")
    print(f"wrote preview: {preview_path}")

    # Reset and render
    update(0)
    print(f"Rendering {nt} frames at {args.fps} fps (~{nt / args.fps:.1f} s movie)...")
    anim = animation.FuncAnimation(
        fig,
        update,
        frames=nt,
        interval=1000 // args.fps,
        blit=False,
    )
    try:
        writer = animation.FFMpegWriter(
            fps=args.fps,
            bitrate=4500,
            extra_args=["-pix_fmt", "yuv420p"],
        )
        anim.save(args.output, writer=writer, dpi=args.dpi)
        print(f"wrote movie: {args.output}")
    except Exception as e:
        print(f"ffmpeg failed ({e}); falling back to GIF")
        gif_path = Path(args.output).with_suffix(".gif")
        anim.save(str(gif_path), writer="pillow", fps=args.fps, dpi=args.dpi)
        print(f"wrote movie: {gif_path}")


if __name__ == "__main__":
    main()
