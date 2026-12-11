# %% 00 Setup
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import matplotlib

HERE = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
sys.path.insert(0, str(HERE))
if os.environ.get("CSHORE_EXAMPLES_NOSHOW"):
    matplotlib.use("Agg")
import matplotlib.pyplot as plt

import cshore_py as cp

CASES = HERE / "cases"
FIGS = HERE / "figures"
CASES.mkdir(exist_ok=True)
FIGS.mkdir(exist_ok=True)
SHOW = matplotlib.get_backend().lower() != "agg"
VERBOSE = not os.environ.get("CSHORE_EXAMPLES_QUIET")
RESULTS = {}
HOUR = 3600.0
DAY = 86400.0

SETUP = cp.check_setup()


def sandy_profile(depth_offshore=9.0, dune_crest=6.0, berm=1.6, length=420.0, spacing=2.0,
                  foreshore_slope=1 / 12, dune_slope=1 / 2.5, berm_width=18.0, crest_width=14.0):
    """A sandy beach: shoreface, foreshore, berm, dune. Returns x (m, increasing landward) and z (m, positive up)."""
    x_dune_end = length
    x_crest = x_dune_end - crest_width
    x_toe = x_crest - (dune_crest - berm) / dune_slope
    x_berm = x_toe - berm_width
    x_shore = x_berm - berm / foreshore_slope
    x_low = x_shore - 1.0 / foreshore_slope
    x = np.arange(0.0, length + 0.5 * spacing, spacing)
    a = (depth_offshore - 1.0) / x_low ** (2 / 3)
    z = np.where(x < x_low, -1.0 - a * np.abs(x_low - x) ** (2 / 3), 0.0)
    z = np.where((x >= x_low) & (x < x_berm), (x - x_shore) * foreshore_slope, z)
    z = np.where((x >= x_berm) & (x < x_toe), berm + 0.2 * (x - x_berm) / berm_width, z)
    z = np.where((x >= x_toe) & (x < x_crest), berm + 0.2 + (x - x_toe) * (dune_crest - berm - 0.2) / (x_crest - x_toe), z)
    z = np.where(x >= x_crest, dune_crest, z)
    k = np.ones(5) / 5.0
    zs = np.convolve(np.pad(z, 2, mode="edge"), k, mode="valid")
    zs[0] = z[0]
    return x, zs


def storm(hours=18.0, step_h=1.0, hrms_calm=0.7, hrms_peak=2.1, tp_calm=7.0, tp_peak=10.0,
          swl_calm=0.3, surge_peak=1.5, tide_amp=0.0, tide_period_h=12.42):
    """A storm that builds and decays as sin^2: returns time (s), hrms, tp, swl."""
    t = np.arange(0.0, hours + 0.5 * step_h, step_h) * HOUR
    s = np.sin(np.pi * t / t[-1]) ** 2
    hrms = hrms_calm + (hrms_peak - hrms_calm) * s
    tp = tp_calm + (tp_peak - tp_calm) * s
    swl = swl_calm + surge_peak * s + tide_amp * np.sin(2 * np.pi * t / (tide_period_h * HOUR))
    return t, hrms, tp, swl


def finish(fig, name):
    """Save a figure under figures/ and show it (Spyder) or close it (batch)."""
    path = FIGS / name
    fig.savefig(path, dpi=130)
    if SHOW:
        plt.show()
    else:
        plt.close(fig)
    print(f"  figure: {path}")
    return path


def report(number, title, mode, run, res, figure):
    """Print the key numbers of one example and keep them for the summary table."""
    s = cp.summary(res)
    RESULTS[number] = {"title": title, "mode": mode, "run": run, "res": res, "summary": s, "figure": str(figure)}
    print(f"  [{number}] {title}: mode {mode}, {s['nodes']} nodes, {run['wall_s']:.1f} s model time, "
          f"max erosion {s['max_erosion']:.2f} m at x = {s['x_max_erosion']:.0f} m, "
          f"max deposition {s['max_accretion']:.2f} m at x = {s['x_max_accretion']:.0f} m")
    return s


# %% 01 Sand beach and dune in a storm
x, z = sandy_profile()
t, hrms, tp, swl = storm(hours=18.0)

case01 = cp.new_case(
    x, z, t, hrms, tp, swl,
    friction=0.015,
    sediment=dict(d50=0.3e-3),
    hardbottom_z=-15.0,
    dx=1.0,
    title="01 sand beach and dune in a storm, default mode (cshore.f)")
folder = CASES / "01_default_storm"
cp.write_case(case01, folder)
run01 = cp.run(folder, verbose=VERBOSE)
res01 = cp.read_results(folder)
cp.export_csv(res01, folder)

fig = cp.plot_overview(res01, "01 Default mode (cshore.f): sand beach and dune, 18 h storm")
report("01", "sand beach + dune, storm", "cshore_f", run01, res01, finish(fig, "01_default_storm.png"))


# %% 02 Roller, oblique waves, tide, vegetation
x, z = sandy_profile()
t = np.arange(0.0, 24.01, 1.0) * HOUR
tide = 0.2 + 0.8 * np.sin(2 * np.pi * t / (12.42 * HOUR))
common = dict(hrms=1.3, tp=8.0, swl=tide, wangle=20.0,
              friction=0.015, sediment=dict(d50=0.3e-3), hardbottom_z=-15.0, dx=1.0,
              options=dict(iroll=1))
xv = np.array([170.0, 200.0, 270.0, 300.0])
meadow = dict(iveg=1, x=xv,
              vegn=np.array([0.0, 150.0, 150.0, 0.0]),
              vegb=np.full(4, 0.008),
              vegd=np.full(4, 0.4),
              vegcd=1.0,
              uproot=False)
case02a = cp.new_case(x, z, t, **common, title="02 roller + oblique waves + tide")
case02b = cp.new_case(x, z, t, **common, vegetation=meadow, title="02 roller + oblique waves + tide + vegetation")
folders = [CASES / "02_options_bare", CASES / "02_options_vegetation"]
for c, f in zip((case02a, case02b), folders):
    cp.write_case(c, f)
runs = cp.run_many(folders, workers=2)
for r in runs:
    if not r["ok"]:
        raise cp.CshoreError(r["error"])
bare, veg = cp.read_results(folders[0]), cp.read_results(folders[1])

fig, ax = plt.subplots(4, 1, figsize=(9, 10), sharex=True, constrained_layout=True)
it = int(np.nanargmax(bare["swl"]))
for r, lab, c in ((bare, "bare bed", "C0"), (veg, "with vegetation", "C2")):
    ax[0].plot(r["x"], r["hrms"][it], color=c, label=lab)
    ax[1].plot(r["x"], r["setup"][it], color=c, label=lab)
    ax[2].plot(r["x"], r["vmean"][it], color=c, label=lab)
    ax[3].plot(r["x"], r["dz"][-1], color=c, label=lab)
ax[0].axvspan(170, 300, color="C2", alpha=0.12, label="vegetation stand")
ax[0].set_ylabel("Hrms (m)")
ax[1].set_ylabel("wave setup (m)")
ax[2].set_ylabel("alongshore current (m/s)")
ax[3].set_ylabel("bed change after 24 h (m)")
ax[3].set_xlabel("cross-shore distance x (m)")
ax[0].set_title(f"02 Default mode with cshore.f options: roller, 20 deg waves, tide; transects at t = "
                f"{bare['time'][it] / HOUR:.0f} h (high tide)", fontsize=10)
for a in ax:
    a.grid(alpha=0.3)
    a.legend(fontsize=8)
figure = finish(fig, "02_default_options.png")
report("02", "roller, oblique, tide, vegetation", "cshore_f", runs[1], veg, figure)
RESULTS["02"]["extra"] = {"hrms_reduction_at_shoreface": float(np.nanmax(bare["hrms"][it] - veg["hrms"][it])),
                          "max_alongshore_current": float(np.nanmax(np.abs(bare["vmean"][it])))}


# %% 03 Original cshore.f infile
repo = Path(SETUP["repo"])
folder = CASES / "03_original_infile"
folder.mkdir(parents=True, exist_ok=True)
source = repo / "examples" / "benchmarks" / "erdc_usace" / "cases"
shutil.copyfile(source / "lstf.infile", folder / "infile")
shutil.copyfile(source / "lstf_ref_OBPROF.txt", folder / "fortran_final_profile.txt")

run03 = cp.run(folder / "infile", outfile=folder / "output.nc", verbose=VERBOSE)
res03 = cp.read_results(folder / "output.nc")

converted = cp.infile_to_cshore(folder / "infile", name="lstf")
print("  the equivalent .cshore file:", converted)
run03c = cp.run(converted, outfile=folder / "converted_output.nc", verbose=False)
res03c = cp.read_results(folder / "converted_output.nc")
difference = float(np.nanmax(np.abs(np.interp(res03["x"], res03c["x"], res03c["zb"][-1]) - res03["zb"][-1])))
print(f"  largest difference of the final bed, infile vs converted .cshore: {difference:.2e} m")
fortran = np.loadtxt(folder / "fortran_final_profile.txt", skiprows=1)
vs_fortran = float(np.nanmax(np.abs(np.interp(fortran[:, 0], res03["x"], res03["zb"][-1]) - fortran[:, 1])))
print(f"  largest difference of the final bed, this run vs the FORTRAN program: {vs_fortran:.2e} m "
      f"(the bed moved by up to {np.nanmax(np.abs(res03['dz'][-1])):.3f} m)")

fig, ax = plt.subplots(3, 1, figsize=(9, 8.5), sharex=True, constrained_layout=True)
it = -1
ax[0].plot(res03["x"], res03["hrms"][it], label="Hrms")
ax[0].set_ylabel("Hrms (m)")
ax[1].plot(res03["x"], res03["vmean"][it], color="C1", label="alongshore current")
ax[1].set_ylabel("alongshore current (m/s)")
ax[2].plot(res03["x"], res03["zb"][0], color="0.35", label="initial bed")
ax[2].plot(res03["x"], res03["zb"][-1], color="C3", label="final bed (infile)")
ax[2].plot(res03c["x"], res03c["zb"][-1], color="k", ls=":", label="final bed (converted .cshore)")
ax[2].plot(fortran[:, 0], fortran[:, 1], "o", ms=3, mfc="none", color="C2", label="final bed (FORTRAN cshore.f)")
ax[2].plot(res03["x"], res03["eta"][it], color="C0", lw=0.8, label="mean water level")
ax[2].set_ylabel("elevation (m)")
ax[2].set_xlabel("cross-shore distance x (m)")
ax[0].set_title("03 An original cshore.f infile (LSTF laboratory case), run unchanged", fontsize=10)
for a in ax:
    a.grid(alpha=0.3)
    a.legend(fontsize=8)
figure = finish(fig, "03_original_infile.png")
report("03", "original cshore.f infile (LSTF)", "cshore_f", run03, res03, figure)
RESULTS["03"]["extra"] = {"infile_vs_converted_max_dz": difference, "vs_fortran_max_dz": vs_fortran}


# %% 04 Extended mode beside the default
x, z = sandy_profile()
t, hrms, tp, swl = storm(hours=18.0)
base = dict(friction=0.015, sediment=dict(d50=0.3e-3), hardbottom_z=-15.0, dx=1.0)
case04f = cp.new_case(x, z, t, hrms, tp, swl, **base, title="04 default mode")
case04e = cp.new_case(x, z, t, hrms, tp, swl, **base, mode="extended", title="04 extended mode, extended defaults")
folders = [CASES / "04_compare_default", CASES / "04_compare_extended"]
for c, f in zip((case04f, case04e), folders):
    cp.write_case(c, f)
runs = cp.run_many(folders, workers=2)
for r in runs:
    if not r["ok"]:
        raise cp.CshoreError(r["error"])
res04f, res04e = cp.read_results(folders[0]), cp.read_results(folders[1])
print(f"  default : {res04f['x'].size} nodes, sediment budget residual {runs[0]['residual']:.1e} m3/m")
print(f"  extended: {res04e['x'].size} nodes, sediment budget residual {runs[1]['residual']:.1e} m3/m")

fig = cp.plot_compare([res04f, res04e], ["default mode (cshore.f), 1 m grid",
                                         "extended mode (0.1 m face band, slope failure)"],
                      title="04 The same storm in the two modes")
figure = finish(fig, "04_default_vs_extended.png")
report("04", "same beach, extended defaults", "extended", runs[1], res04e, figure)
RESULTS["04"]["extra"] = {"default_max_erosion": cp.summary(res04f)["max_erosion"],
                          "default_residual": runs[0]["residual"]}


# %% 05 Several grain sizes
x, z = sandy_profile()
t, hrms, tp, swl = storm(hours=18.0)
case05 = cp.new_case(
    x, z, t, hrms, tp, swl, mode="extended",
    friction=0.015, sediment=dict(d50=0.3e-3), hardbottom_z=-15.0, dx=1.0,
    grid=dict(dx_fine=0.0),
    multifraction=dict(
        grain_sizes=[0.15e-3, 0.30e-3, 0.60e-3],
        initial_fractions=[0.3, 0.4, 0.3],
        transport_formula="size_adaptive",
        nlayers=3, layer_thickness=0.10,
        n_face_flux_smooth=3),
    title="05 three sand sizes, extended mode")
folder = CASES / "05_multigrain"
cp.write_case(case05, folder)
run05 = cp.run(folder, verbose=VERBOSE)
res05 = cp.read_results(folder)
fig = cp.plot_composition(res05, "05 Extended: three sand sizes -- the surface sorts during the storm")
figure = finish(fig, "05_multigrain.png")
finish(cp.plot_bed_change(res05, title="05 bed change in space and time (several grain sizes)"), "05_multigrain_bed_change.png")
report("05", "three sand sizes (sorting)", "extended", run05, res05, figure)
active = np.abs(res05["dz"][-1]) > 0.05
RESULTS["05"]["extra"] = {"d50_surface_min_mm": float(np.nanmin(res05["d50_surface"][-1][active]) * 1e3),
                          "d50_surface_max_mm": float(np.nanmax(res05["d50_surface"][-1][active]) * 1e3)}


# %% 06 Permafrost bluff
x = np.arange(0.0, 360.1, 2.0)
z = np.interp(x, [0, 120, 240, 292, 304, 309, 360], [-8.0, -4.0, -1.0, 0.6, 1.0, 5.0, 5.3])
t = np.arange(0.0, 40.01, 0.25) * DAY
days = t / DAY


def pulse(day0, length_days):
    return np.where((days > day0) & (days < day0 + length_days),
                    np.sin(np.pi * (days - day0) / length_days) ** 2, 0.0)


storms = pulse(16.0, 2.5) + pulse(31.0, 3.0)
hrms = 0.25 + 1.05 * storms
tp = 5.0 + 3.0 * storms
swl = 0.1 + 1.1 * storms
T_air = 2.0 + 9.0 * np.sin(np.pi * days / 40.0) + 2.5 * np.sin(2 * np.pi * days)
T_water = 1.0 + 5.0 * np.sin(np.pi * days / 40.0)

case06 = cp.new_case(
    x, z, t, hrms, tp, swl, mode="extended",
    friction=0.03,
    sediment=dict(d50=0.2e-3),
    dx=1.0,
    slopes=dict(tanphi_dry=1.2),
    thermal=dict(
        time=t, T_air=T_air, T_water=T_water,
        T_init=-6.0, T_lower=-6.0,
        nz=30, dz=0.1,
        moisture=0.40,
        k_frozen=2.0, k_thawed=1.2),
    title="06 permafrost bluff, thermal model")
folder = CASES / "06_permafrost_bluff"
cp.write_case(case06, folder)
run06 = cp.run(folder, verbose=VERBOSE, snapshots=80)
res06 = cp.read_results(folder)

fig = cp.plot_thaw(res06, at_x=[330.0, 300.0],
                   title="06 Extended: permafrost bluff -- thaw depth through a 40-day open-water season "
                         "(storms on days 16-18 and 31-34)")
fig.axes[0].set_xlim(200, 360)
finish(fig, "06_permafrost_thaw.png")
fig = cp.plot_profile(res06, title="06 Permafrost bluff after two storms: erosion is limited to the thawed layer")
fig.axes[0].set_xlim(270, 330)
fig.axes[0].set_ylim(-1.0, 6.0)
figure = finish(fig, "06_permafrost_bluff.png")
report("06", "permafrost bluff, thermal model", "extended", run06, res06, figure)
j = int(np.argmin(np.abs(res06["x"] - 330.0)))
RESULTS["06"]["extra"] = {"thaw_depth_tundra_start": float(res06["thaw_depth"][0, j]),
                          "thaw_depth_tundra_max": float(np.nanmax(res06["thaw_depth"][:, j]))}


# %% 07 Gravel beach
x = np.arange(0.0, 260.1, 1.0)
z = np.interp(x, [0, 150, 190, 222, 230, 260], [-10.0, -3.0, 0.0, 4.0, 4.5, 4.6])
t, hrms, tp, swl = storm(hours=24.0, hrms_calm=0.6, hrms_peak=1.6, tp_calm=7.0, tp_peak=9.0,
                         swl_calm=0.2, surge_peak=0.9)
gravel = dict(mode="extended", friction=0.10,
              sediment=dict(d50=0.012, blp=1e-3, effb=0.003, efff=0.006),
              hardbottom_z=-12.0, dx=1.0,
              slopes=dict(tanphi_dry=0.7),
              grid=dict(dx_fine=0.0),
              multifraction=dict(grain_sizes=[0.006, 0.02], initial_fractions=[0.6, 0.4],
                                 transport_formula="size_adaptive", n_face_flux_smooth=3))
case07a = cp.new_case(x, z, t, hrms, tp, swl, **gravel, title="07 gravel beach, no wave skewness")
case07b = cp.new_case(x, z, t, hrms, tp, swl, **gravel,
                      wave_nonlinearity=dict(skewness=1.0, asymmetry=0.0),
                      title="07 gravel beach, wave skewness on")
folders = [CASES / "07_gravel_no_skewness", CASES / "07_gravel_skewness"]
for c, f in zip((case07a, case07b), folders):
    cp.write_case(c, f)
runs = cp.run_many(folders, workers=2)
for r in runs:
    if not r["ok"]:
        raise cp.CshoreError(r["error"])
res07a, res07b = cp.read_results(folders[0]), cp.read_results(folders[1])
fig = cp.plot_compare([res07a, res07b], ["no wave skewness", "wave skewness = 1.0"],
                      title="07 Extended: gravel beach (6 and 20 mm) in a 24 h storm: gravel moves onshore into a berm")
fig.axes[0].set_xlim(140, 240)
fig.axes[0].set_ylim(-4, 5)
figure = finish(fig, "07_gravel_beach.png")
finish(cp.plot_composition(res07b, "07 gravel beach: surface composition with skewness"), "07_gravel_composition.png")
report("07", "gravel beach, skewness", "extended", runs[1], res07b, figure)
RESULTS["07"]["extra"] = {"berm_no_skewness": cp.summary(res07a)["max_accretion"],
                          "berm_skewness": cp.summary(res07b)["max_accretion"]}


# %% 08 Fine grid band and dry-slope failure
x = np.arange(0.0, 300.1, 1.0)
z = np.interp(x, [0, 200, 240, 258, 259.5, 300], [-7.0, -1.5, 0.8, 1.6, 5.5, 5.8])
t, hrms, tp, swl = storm(hours=12.0, hrms_calm=0.6, hrms_peak=1.3, swl_calm=0.3, surge_peak=0.9)
base = dict(mode="extended", friction=0.015, sediment=dict(d50=0.3e-3), hardbottom_z=-12.0, dx=1.0,
            grid=dict(dx_fine=0.1, refine_z0=0.0, refine_z1=5.0, refine_margin_landward=12.0,
                      transition_length=5.0))
case08a = cp.new_case(x, z, t, hrms, tp, swl, **base, slopes=dict(tanphi_dry=0.6),
                      title="08 scarp, dry failure at tanphi_dry = 0.6")
case08b = cp.new_case(x, z, t, hrms, tp, swl, **base, slopes=dict(tanphi_dry=2.0),
                      title="08 scarp, dry failure at tanphi_dry = 2.0")
folders = [CASES / "08_scarp_tanphi_dry_0.6", CASES / "08_scarp_tanphi_dry_2.0"]
for c, f in zip((case08a, case08b), folders):
    cp.write_case(c, f)
runs = cp.run_many(folders, workers=2)
for r in runs:
    if not r["ok"]:
        raise cp.CshoreError(r["error"])
res08a, res08b = cp.read_results(folders[0]), cp.read_results(folders[1])
spacing = np.diff(res08a["x"])
print(f"  grid: {res08a['x'].size} nodes, spacing {spacing.max():.2f} m offshore to {spacing.min():.2f} m on the face")

fig = cp.plot_compare([res08a, res08b], ["tanphi_dry = 0.6 (loose dry sand)", "tanphi_dry = 2.0 (a face that stands)"],
                      title="08 Extended: a scarped dune on a 0.1 m face band; the dry failure angle sets how the scarp retreats")
fig.axes[0].set_xlim(235, 285)
fig.axes[0].set_ylim(0, 6.5)
figure = finish(fig, "08_scarp_fine_band.png")
report("08", "fine band + dry slope failure", "extended", runs[0], res08a, figure)
RESULTS["08"]["extra"] = {"min_spacing": float(spacing.min()), "max_spacing": float(spacing.max()),
                          "crest_retreat_0.6": cp.summary(res08a, z_ref=4.5)["contour_retreat"],
                          "crest_retreat_2.0": cp.summary(res08b, z_ref=4.5)["contour_retreat"]}


# %% 09 What a refusal looks like
x, z = sandy_profile()
t, hrms, tp, swl = storm(hours=6.0)
refusals = []

print("(a) caught in Python, before Julia starts:")
try:
    cp.new_case(x, z, t, hrms, tp, swl, friction=0.015, sediment=dict(d50=0.3e-3), hardbottom_z=-15.0,
                slopes=dict(tanphi_dry=0.8),
                multifraction=dict(grain_sizes=[0.2e-3, 0.5e-3], initial_fractions=[0.5, 0.5]))
except cp.CshoreRefusal as err:
    refusals.append(str(err))
    print("    " + str(err).replace("\n", "\n    "))

print("(b) refused by the model: an extended file whose `mode` line was deleted")
ok = cp.new_case(x, z, t, hrms, tp, swl, mode="extended", friction=0.015, sediment=dict(d50=0.3e-3),
                 hardbottom_z=-15.0, slopes=dict(tanphi_dry=0.8))
folder = CASES / "09_refusal"
path = cp.write_case(ok, folder)
text = path.read_text().replace('mode = "extended"', '# mode = "extended"   <- commented out for this example')
path.write_text(text)
try:
    cp.run(folder, verbose=False)
except cp.CshoreRefusal as err:
    refusals.append(str(err))
    print("    " + str(err).replace("\n", "\n    "))

print("(c) a misspelt setting is caught too, with a suggestion:")
try:
    cp.new_case(x, z, t, hrms, tp, swl, friction=0.015, sediment=dict(d50=0.3e-3, efb=0.01), hardbottom_z=-15.0)
except ValueError as err:
    refusals.append(str(err))
    print("    " + str(err))
print("(d) and a movable bed without an erosion bound:")
try:
    cp.new_case(x, z, t, hrms, tp, swl, friction=0.015, sediment=dict(d50=0.3e-3))
except ValueError as err:
    refusals.append(str(err))
    print("    " + str(err).replace("\n", "\n    "))

fig, ax = plt.subplots(figsize=(9, 5.2), constrained_layout=True)
ax.axis("off")
ax.set_title("09 What a refusal looks like (the script goes on)", fontsize=10, loc="left")
ax.text(0.0, 1.0, "(a) from cshore_py, before Julia starts:\n" + refusals[0] +
        "\n\n(b) from the model, reading a file without the mode key:\n" + refusals[1],
        family="monospace", fontsize=6.5, va="top", ha="left", wrap=True, transform=ax.transAxes)
figure = finish(fig, "09_refusal.png")
RESULTS["09"] = {"title": "refusal of an extended-only setting", "mode": "cshore_f", "refusals": refusals,
                 "figure": str(figure)}


# %% 10 Parameter sweep
x, z = sandy_profile()
t, hrms, tp, swl = storm(hours=18.0)
case10 = cp.new_case(x, z, t, hrms, tp, swl, friction=0.015, sediment=dict(d50=0.3e-3), hardbottom_z=-15.0,
                     dx=1.0, title="10 sweep of sediment.effb")
values = [0.002, 0.005, 0.010]
runs10 = cp.sweep(case10, "sediment.effb", values, CASES / "10_sweep_effb", workers=3)
for r in runs10:
    if not r["run"]["ok"]:
        raise cp.CshoreError(r["run"]["error"])
    s = cp.summary(r["results"])
    print(f"  effb = {r['value']:<6g} max erosion {s['max_erosion']:.2f} m, eroded volume {s['eroded_volume']:.1f} m3/m, "
          f"model time {r['run']['wall_s']:.1f} s")
fig = cp.plot_compare([r["results"] for r in runs10], [f"effb = {v:g}" for v in values],
                      title="10 Parameter sweep in parallel: breaking efficiency effb (default mode)")
figure = finish(fig, "10_sweep_effb.png")
report("10", "sweep of effb, 3 parallel runs", "cshore_f", runs10[-1]["run"], runs10[-1]["results"], figure)
RESULTS["10"]["extra"] = {"eroded_volume": [cp.summary(r["results"])["eroded_volume"] for r in runs10]}


# %% 11 Wind-blown sand
x, z = sandy_profile(dune_crest=5.0, berm=1.8, berm_width=40.0, length=420.0)
t = np.arange(0.0, 48.01, 1.0) * HOUR
tide = 0.5 * np.sin(2 * np.pi * t / (12.42 * HOUR))
w10 = 9.0 + 9.0 * np.sin(np.pi * t / t[-1]) ** 2
calm = dict(hrms=0.25, tp=5.0, swl=tide, mode="extended", friction=0.015, sediment=dict(d50=0.25e-3),
            hardbottom_z=-15.0, dx=1.0)
case11a = cp.new_case(x, z, t, **calm, title="11 low waves and tide, no wind")
case11b = cp.new_case(
    x, z, t, **calm,
    wind=dict(time=t, w10=w10, wangle=0.0, windcd=0.0),
    aeolian=dict(z_contour=2.2,
                 dune_decay_length=6.0,
                 deposition_shape="exponential"),
    title="11 low waves and tide, onshore wind: aeolian transport")
folders = [CASES / "11_no_wind", CASES / "11_aeolian"]
for c, f in zip((case11a, case11b), folders):
    cp.write_case(c, f)
runs = cp.run_many(folders, workers=2)
for r in runs:
    if not r["ok"]:
        raise cp.CshoreError(r["error"])
res11a, res11b = cp.read_results(folders[0]), cp.read_results(folders[1])
fig = cp.plot_compare([res11a, res11b], ["waves and tide only", "with 48 h of onshore wind, 9-18 m/s"],
                      title="11 Extended: wind-blown sand leaves the beach and settles at the vegetation line (z = 2.2 m)")
fig.axes[0].set_xlim(300, 420)
fig.axes[0].set_ylim(-1.5, 6)
figure = finish(fig, "11_aeolian.png")
report("11", "aeolian transport", "extended", runs[1], res11b, figure)
dune = res11b["x"] > 392.0
RESULTS["11"]["extra"] = {
    "dune_gain_wind": float(np.sum(res11b["dz"][-1][dune] * np.gradient(res11b["x"])[dune])),
    "dune_gain_no_wind": float(np.sum(res11a["dz"][-1][dune] * np.gradient(res11a["x"])[dune]))}
print(f"  sand gained by the dune: {RESULTS['11']['extra']['dune_gain_wind']:.2f} m3/m with wind, "
      f"{RESULTS['11']['extra']['dune_gain_no_wind']:.2f} m3/m without")


# %% 12 Hard bottom and porous layer
x, z = sandy_profile()
t, hrms, tp, swl = storm(hours=18.0)
revetment = np.full(x.size, -np.inf)
inside = (x >= 384.0) & (x <= 410.0)
revetment[inside] = z[inside] - 0.2
sand = dict(friction=0.015, sediment=dict(d50=0.3e-3, effb=0.01), hardbottom_z=-15.0, dx=1.0)
case12a = cp.new_case(x, z, t, hrms, tp, swl, **sand, title="12 dune without the revetment")
case12b = cp.new_case(x, z, t, hrms, tp, swl, **sand, hardbottom=revetment,
                      title="12 dune with a buried revetment (hard bottom)")
t2, hrms2, tp2, swl2 = storm(hours=18.0, hrms_peak=1.5, surge_peak=1.0)
stone = (x >= 340.0) & (x <= 404.0)
z_bottom = np.where(stone, z - 1.0, z)
case12c = cp.new_case(x, z, t2, hrms2, tp2, swl2, friction=0.015, sediment=None, dx=1.0,
                      porous=dict(x=x, z_bottom=z_bottom, porosity=0.4, stone_diameter=0.2),
                      title="12 porous stone layer on a fixed bed")
case12d = cp.new_case(x, z, t2, hrms2, tp2, swl2, friction=0.015, sediment=None, dx=1.0,
                      title="12 the same fixed bed without stone")
folders = [CASES / "12_no_revetment", CASES / "12_revetment", CASES / "12_porous_layer", CASES / "12_fixed_bed"]
for c, f in zip((case12a, case12b, case12c, case12d), folders):
    cp.write_case(c, f)
runs = cp.run_many(folders, workers=4)
for r in runs:
    if not r["ok"]:
        raise cp.CshoreError(r["error"])
r12 = [cp.read_results(f) for f in folders]

fig, ax = plt.subplots(2, 1, figsize=(9, 8), constrained_layout=True)
ax[0].plot(x, z, color="0.35", label="initial")
ax[0].plot(r12[0]["x"], r12[0]["zb"][-1], color="C3", label="final, sand only")
ax[0].plot(r12[1]["x"], r12[1]["zb"][-1], color="C0", label="final, with the revetment")
ax[0].plot(x[inside], revetment[inside], color="k", lw=1.5, ls="--", label="revetment (hard bottom)")
ax[0].set_xlim(350, 420)
ax[0].set_ylim(0, 7)
ax[0].set_ylabel("elevation (m)")
ax[0].set_xlabel("cross-shore distance x (m)")
ax[0].set_title("12 Default mode: a buried revetment (hardbottom) holds the dune front; the sand in front of "
                "its toe scours", fontsize=10)
tt = r12[2]["time"] / HOUR
ax[1].plot(tt, r12[3]["twl_R2"], color="C3", label="2 % total water level, no stone")
ax[1].plot(tt, r12[2]["twl_R2"], color="C0", label="2 % total water level, porous stone layer")
ax[1].plot(tt, r12[3]["runup_z"], color="C3", lw=0.8, ls="--", label="swash limit (thin film), no stone")
ax[1].plot(tt, r12[2]["runup_z"], color="C0", lw=0.8, ls="--", label="swash limit (thin film), stone layer")
ax[1].plot(tt, r12[2]["swl"], color="0.4", ls=":", label="still-water level")
ax[1].set_xlabel("time (hours)")
ax[1].set_ylabel("elevation (m)")
ax[1].set_title("a porous stone layer (IPERM) on a fixed bed lowers the run-up", fontsize=10)
for a in ax:
    a.grid(alpha=0.3)
    a.legend(fontsize=8)
figure = finish(fig, "12_structures.png")
report("12", "hard bottom + porous layer", "cshore_f", runs[1], r12[1], figure)
front = (r12[0]["x"] >= 390.0) & (r12[0]["x"] <= 408.0)
RESULTS["12"]["extra"] = {"dune_front_erosion_no_revetment": float(-np.nanmin(r12[0]["dz"][-1][front])),
                          "dune_front_erosion_revetment": float(-np.nanmin(r12[1]["dz"][-1][front])),
                          "max_R2_no_stone": float(np.nanmax(r12[3]["R2"])),
                          "max_R2_stone": float(np.nanmax(r12[2]["R2"]))}
print("  " + ", ".join(f"{k} = {v:.2f} m" for k, v in RESULTS["12"]["extra"].items()))


# %% 13 Beach water table
x, z = sandy_profile(dune_crest=5.0, berm=1.8, berm_width=40.0, length=420.0)
t = np.arange(0.0, 144.01, 1.0) * HOUR
tide = 1.0 * np.sin(2 * np.pi * t / (12.42 * HOUR))
base = dict(hrms=0.4, tp=7.0, swl=tide, mode="extended", friction=0.015, sediment=dict(d50=0.25e-3),
            options=dict(iprofl=0), dx=1.0, grid=dict(dx_fine=0.0))
aquifer = dict(K=5e-4, ne=0.3, D=5.0)
case13a = cp.new_case(x, z, t, **base, groundwater=aquifer, title="13 water table, closed landward edge")
case13b = cp.new_case(x, z, t, **base, groundwater=dict(aquifer, gw_eta_landward=1.5),
                      title="13 water table, inland level 1.5 m")
folders = [CASES / "13_gw_closed", CASES / "13_gw_inland"]
for c, f in zip((case13a, case13b), folders):
    cp.write_case(c, f)
runs = cp.run_many(folders, workers=2)
for r in runs:
    if not r["ok"]:
        raise cp.CshoreError(r["error"])
r13 = [cp.read_results(f) for f in folders]
last = r13[0]["time"] > t[-1] - 12.42 * HOUR
swl_t = np.interp(r13[0]["time"], t, tide)
fig, axes = plt.subplots(2, 1, figsize=(9, 7), constrained_layout=True)
ax = axes[0]
ax.plot(x, z, "k", lw=1.5, label="bed")
for res, color, label in zip(r13, ("C0", "C2"), ("closed landward edge", "inland level 1.5 m")):
    wt = np.minimum(res["water_table"], res["zb"])
    ax.fill_between(res["x"], wt[last].min(axis=0), wt[last].max(axis=0), color=color, alpha=0.35,
                    label=f"water table over the last tide, {label}")
ax.axhline(1.0, color="0.5", ls=":", lw=0.8)
ax.axhline(-1.0, color="0.5", ls=":", lw=0.8)
ax.text(302, 1.05, "high tide", fontsize=8, color="0.4")
ax.text(302, -0.95, "low tide", fontsize=8, color="0.4")
ax.set_xlim(300, 420)
ax.set_ylim(-2, 6)
ax.set_xlabel("cross-shore distance (m)")
ax.set_ylabel("elevation (m)")
ax.legend(loc="upper left", fontsize=8)
ax.set_title("13 Extended: beach water table under a 1 m tide")
ax = axes[1]
ax.plot(r13[0]["time"] / HOUR, swl_t, "0.6", lw=1, label="tide")
ix = int(np.argmin(np.abs(r13[0]["x"] - 385.0)))
for res, color, label in zip(r13, ("C0", "C2"), ("closed", "inland level 1.5 m")):
    ax.plot(res["time"] / HOUR, res["water_table"][:, ix], color, label=f"water table at x = 385 m, {label}")
ax.set_xlabel("time (h)")
ax.set_ylabel("elevation (m)")
ax.legend(loc="lower right", fontsize=8)
figure = finish(fig, "13_groundwater.png")
report("13", "beach water table", "extended", runs[1], r13[1], figure)
RESULTS["13"]["extra"] = {
    "berm_table_closed": float(np.mean(r13[0]["water_table"][last, ix])),
    "berm_table_inland": float(np.mean(r13[1]["water_table"][last, ix])),
    "berm_table_range": float(np.ptp(r13[0]["water_table"][last, ix]))}
print("  " + ", ".join(f"{k} = {v:.2f} m" for k, v in RESULTS["13"]["extra"].items()))


# %% 99 Summary
print("\nExamples run in this session:")
for key in sorted(RESULTS):
    e = RESULTS[key]
    if "summary" in e:
        s = e["summary"]
        print(f"  {key}  {e['title']:<36s} {e['mode']:<9s} model {e['run']['wall_s']:6.1f} s  {s['nodes']:5d} nodes  "
              f"erosion {s['max_erosion']:.2f} m  deposition {s['max_accretion']:.2f} m")
    else:
        print(f"  {key}  {e['title']}")
