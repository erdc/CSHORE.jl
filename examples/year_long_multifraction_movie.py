#!/usr/bin/env python3
"""
year_long_multifraction_movie.py

Reads the NetCDF produced by `year_long_multifraction.jl` and renders a
5-panel animated mp4 showing:

  1. Offshore wave forcing Hrms(t) with a moving time cursor
  2. Cross-shore bed profile (initial dashed + current solid, active-zone zoom)
  3. Surface d50 vs cross-shore distance
  4. Stacked surface composition (fine / medium / coarse fraction bands)
  5. Hovmöller diagram of d50(t, x) through the year, with a cursor line

Usage:
    python examples/year_long_multifraction_movie.py
    # Or with custom FPS:
    python examples/year_long_multifraction_movie.py --fps 12

Output:
    examples/movie_output/year_long_multifraction.mp4
    examples/movie_output/year_long_multifraction_preview.png   (frame at day 180)
"""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import numpy as np
from netCDF4 import Dataset

HERE = Path(__file__).resolve().parent
OUT  = HERE / "movie_output"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input",  default=str(OUT / "year_long_multifraction.nc"))
    ap.add_argument("--output", default=str(OUT / "year_long_multifraction.mp4"))
    ap.add_argument("--fps",    type=int, default=15)
    ap.add_argument("--dpi",    type=int, default=120)
    ap.add_argument("--zoom-x0", type=float, default=1800,
                    help="Lower x limit for bed-profile zoom (m)")
    ap.add_argument("--zoom-x1", type=float, default=2450,
                    help="Upper x limit for bed-profile zoom (m)")
    args = ap.parse_args()

    inpath = Path(args.input)
    if not inpath.exists():
        raise SystemExit(f"Input NetCDF not found: {inpath}")

    # ---- Load data ----
    ds = Dataset(inpath, "r")
    x        = ds["x"][:].filled() if hasattr(ds["x"][:], "filled") else np.asarray(ds["x"][:])
    time_s   = np.asarray(ds["time"][:])
    # netCDF4 auto-decodes CF time if it can; convert to days-from-start
    if hasattr(time_s, "to_pydatetime"):
        # cftime DateTime array
        t0 = time_s[0]
        time_days = np.array([(t - t0).total_seconds() for t in time_s]) / 86400.0
    else:
        time_days = (time_s - time_s[0]) / 86400.0

    zb       = np.asarray(ds["zb"][:])            # (time, x)
    hrms     = np.asarray(ds["hrms"][:])          # (time, x)
    d50_surf = np.asarray(ds["d50_surface"][:]) * 1000.0   # m → mm (active)
    try:
        d50_bulk = np.asarray(ds["d50_bulk"][:]) * 1000.0  # m → mm (all layers)
    except (KeyError, IndexError):
        d50_bulk = d50_surf.copy()
    # bed_mass shape in netCDF4: (time, fraction, layer, x) — CF/Python
    # convention puts time leftmost. nlayers=3 typically.
    bed_mass_full = np.asarray(ds["bed_mass"][:])
    grain_sizes = np.asarray(ds["fraction"][:]) * 1000.0   # m → mm

    # Shape sanity
    print(f"Loaded: {inpath.name}")
    print(f"  x             shape: {x.shape}")
    print(f"  time          shape: {time_s.shape}  ({time_days[-1]:.1f} days)")
    print(f"  zb            shape: {zb.shape}")
    print(f"  bed_mass_full shape: {bed_mass_full.shape}")
    print(f"  grain_sizes: {grain_sizes}")

    nt, nx = zb.shape
    if bed_mass_full.ndim == 4:
        # New layout: (time, fraction, layer, x) or (time, layer, fraction, x).
        # We wrote it with Julia dims (x, layer, fraction, time), which in
        # netCDF4 Python order becomes (time, fraction, layer, x).
        _, nf, nlayers, _ = bed_mass_full.shape
        # Active layer is index 0
        bed_mass = bed_mass_full[:, :, 0, :]    # (time, fraction, x)
    else:
        # Legacy 3D layout (time, fraction, x) from older runs
        _, nf, _ = bed_mass_full.shape
        nlayers = 1
        bed_mass = bed_mass_full

    d50 = d50_surf   # alias so the rest of the script keeps working

    # Surface composition fractions from the active layer
    tot = np.clip(bed_mass.sum(axis=1), 1e-30, None)   # (time, x)
    frac = bed_mass / tot[:, None, :]                  # (time, fraction, x)

    # Offshore Hrms (at node 1)
    hrms_off = hrms[:, 0]

    # Initial bed for dashed overlay
    zb_init = zb[0, :]

    ds.close()

    # ---- Figure layout ----
    fig = plt.figure(figsize=(13, 9.5), dpi=args.dpi)
    gs = fig.add_gridspec(
        5, 2, height_ratios=[1.0, 2.0, 1.4, 1.4, 1.8],
        width_ratios=[1, 0.02], hspace=0.55, wspace=0.02,
    )

    # Panel 1: offshore forcing
    ax_hrms = fig.add_subplot(gs[0, 0])
    ax_hrms.plot(time_days, hrms_off, color="#2060a0", lw=0.8, alpha=0.8)
    ax_hrms.fill_between(time_days, 0, hrms_off, color="#2060a0", alpha=0.15)
    ax_hrms.set_xlim(0, time_days[-1])
    ax_hrms.set_ylim(0, max(hrms_off.max() * 1.1, 2.5))
    ax_hrms.set_ylabel("$H_{rms,0}$ (m)")
    ax_hrms.set_title("Offshore wave forcing (with storms)",
                      fontsize=11, pad=4)
    ax_hrms.grid(alpha=0.3)
    # Vertical cursor for current time
    cursor_hrms = ax_hrms.axvline(0, color="red", lw=1.5, zorder=10)

    # Panel 2: cross-shore bed profile (active-zone zoom)
    ax_prof = fig.add_subplot(gs[1, 0])
    (line_init,) = ax_prof.plot(x, zb_init, color="k", lw=1.2, ls="--",
                                label="initial")
    (line_now,)  = ax_prof.plot(x, zb_init.copy(), color="#e6550d", lw=2.0,
                                label="current")
    ax_prof.axhline(0, color="steelblue", lw=0.6, ls=":", label="SWL")
    ax_prof.fill_between(x, zb_init, 0, where=(zb_init < 0),
                         color="lightblue", alpha=0.2)
    ax_prof.set_xlim(args.zoom_x0, args.zoom_x1)
    # Dynamic y-axis: include initial + expected ±2 m envelope
    yl, yh = zb_init[np.searchsorted(x, args.zoom_x0):
                      np.searchsorted(x, args.zoom_x1)].min() - 1.0, 3.0
    ax_prof.set_ylim(yl, yh)
    ax_prof.set_ylabel("Bed elevation $z_b$ (m)")
    ax_prof.set_title("Cross-shore bed profile (active-zone zoom)",
                      fontsize=11, pad=4)
    ax_prof.legend(loc="upper left", fontsize=9)
    ax_prof.grid(alpha=0.3)

    # Panel 3: surface d50 vs x
    ax_d50 = fig.add_subplot(gs[2, 0])
    (line_d50,) = ax_d50.plot(x, d50[0], color="#663399", lw=1.6)
    ax_d50.axhline(0.27, color="k", lw=0.5, ls=":", label="initial 0.27 mm")
    ax_d50.set_xlim(args.zoom_x0, args.zoom_x1)
    ax_d50.set_ylim(0.10, 0.55)
    ax_d50.set_ylabel("surface $d_{50}$ (mm)")
    ax_d50.set_title("Grain sorting — surface median grain diameter",
                     fontsize=11, pad=4)
    ax_d50.legend(loc="upper left", fontsize=9)
    ax_d50.grid(alpha=0.3)

    # Panel 4: stacked surface composition (fine / medium / coarse)
    ax_stk = fig.add_subplot(gs[3, 0])
    f0 = frac[0, 0, :]   # fine
    f1 = frac[0, 1, :]   # medium
    f2 = frac[0, 2, :]   # coarse
    fill_fine   = ax_stk.fill_between(x, 0, f0,          color="#6baed6",
                                      label=f"{grain_sizes[0]:.2f} mm (fine)")
    fill_medium = ax_stk.fill_between(x, f0, f0 + f1,    color="#fdae6b",
                                      label=f"{grain_sizes[1]:.2f} mm (medium)")
    fill_coarse = ax_stk.fill_between(x, f0 + f1, f0 + f1 + f2, color="#e6550d",
                                      label=f"{grain_sizes[2]:.2f} mm (coarse)")
    ax_stk.set_xlim(args.zoom_x0, args.zoom_x1)
    ax_stk.set_ylim(0, 1.01)
    ax_stk.set_ylabel("cumulative fraction")
    ax_stk.set_title("Surface bed composition (stacked)",
                     fontsize=11, pad=4)
    ax_stk.legend(loc="lower center", fontsize=8, ncol=3)
    ax_stk.grid(alpha=0.3)

    # Panel 5: Hovmöller of d50(t, x) over the full year
    ax_hov = fig.add_subplot(gs[4, 0])
    cax    = fig.add_subplot(gs[4, 1])
    # d50 shape: (time, x) — use pcolormesh with time as y-axis (days)
    # Show the active zone in x
    ixm = (x >= args.zoom_x0) & (x <= args.zoom_x1)
    hov_extent = [x[ixm][0], x[ixm][-1], 0, time_days[-1]]
    hov_im = ax_hov.imshow(
        d50[:, ixm], aspect="auto", origin="lower",
        extent=hov_extent, cmap="viridis",
        vmin=0.14, vmax=0.50,
        interpolation="nearest",
    )
    ax_hov.set_xlabel("Cross-shore x (m)")
    ax_hov.set_ylabel("Time (days)")
    ax_hov.set_title(
        "Hovmöller diagram — surface $d_{50}$ evolution over 1 year",
        fontsize=11, pad=4,
    )
    cbar = fig.colorbar(hov_im, cax=cax)
    cbar.set_label("$d_{50}$ (mm)")
    # Current-time cursor on Hovmöller
    cursor_hov = ax_hov.axhline(0, color="red", lw=1.5)

    # Master title with date stamp
    title_text = fig.suptitle(
        "CSHORE.jl 1-year multifraction simulation — day 0",
        fontsize=13, fontweight="bold", y=0.985,
    )

    # ---- Animation update function ----
    def init():
        return (line_init, line_now, line_d50,
                fill_fine, fill_medium, fill_coarse,
                cursor_hrms, cursor_hov, title_text)

    def update(frame):
        # Bed profile
        line_now.set_ydata(zb[frame, :])

        # d50 line
        line_d50.set_ydata(d50[frame, :])

        # Stacked composition — matplotlib fill_between returns a PolyCollection
        # that we replace with a new fill via set_paths. Easier: remove + redraw.
        nonlocal fill_fine, fill_medium, fill_coarse
        fill_fine.remove()
        fill_medium.remove()
        fill_coarse.remove()
        f0 = frac[frame, 0, :]
        f1 = frac[frame, 1, :]
        f2 = frac[frame, 2, :]
        fill_fine   = ax_stk.fill_between(x, 0, f0,          color="#6baed6")
        fill_medium = ax_stk.fill_between(x, f0, f0 + f1,    color="#fdae6b")
        fill_coarse = ax_stk.fill_between(x, f0 + f1, f0 + f1 + f2, color="#e6550d")

        # Cursor lines
        tday = time_days[frame]
        cursor_hrms.set_xdata([tday, tday])
        cursor_hov.set_ydata([tday, tday])

        # Title
        current_hrms = hrms_off[frame]
        title_text.set_text(
            f"CSHORE.jl 1-year multifraction simulation — "
            f"day {tday:5.1f}   $H_{{rms,0}}$={current_hrms:.2f} m"
        )

        return (line_init, line_now, line_d50,
                fill_fine, fill_medium, fill_coarse,
                cursor_hrms, cursor_hov, title_text)

    # Preview frame at mid-year
    mid_frame = nt // 2
    update(mid_frame)
    preview_path = OUT / "year_long_multifraction_preview.png"
    fig.savefig(preview_path, dpi=args.dpi, bbox_inches="tight")
    print(f"wrote preview: {preview_path}")

    # Reset to frame 0 and build the animation
    update(0)

    print(f"Rendering {nt} frames at {args.fps} fps "
          f"(~{nt/args.fps:.1f} s movie)...")
    anim = animation.FuncAnimation(
        fig, update, frames=nt, init_func=init,
        interval=1000 // args.fps, blit=False,
    )

    # Try ffmpeg, fall back to Pillow GIF if ffmpeg not installed
    try:
        writer = animation.FFMpegWriter(
            fps=args.fps, bitrate=3500,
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
