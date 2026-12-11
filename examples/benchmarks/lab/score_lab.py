import sys, csv, numpy as np, scipy.io as sio, netCDF4
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import os
TB = os.environ.get("CSHORE_TESTBED") or sys.exit("set CSHORE_TESTBED to the folder of the cshore.f lab testbed")
OUT, FIG = sys.argv[1], sys.argv[2]
import os
MODES = [("main_default", "main (before today)", "0.4", "-"), ("branch_extended", "branch mode = extended", "#1f77b4", "-"),
         ("branch_dzb01", "branch, max_dzb 0.1", "#2ca02c", "--"), ("branch_cshore_f", "branch mode = cshore_f (default)", "#ff7f0e", ":"),
         ("branch_mech", "+ dry failure 0.5", "#9467bd", "-"), ("branch_mechfine", "+ dry failure + 0.1 m band", "#e377c2", "-")]
if os.environ.get("MODES"): MODES = [m for m in MODES if m[0] in os.environ["MODES"].split(",")]
L = lambda p: sio.loadmat(p, squeeze_me=True, struct_as_record=False)

def run(case, mode):
    try:
        rows = list(csv.DictReader(open(f"{OUT}/{case}_{mode}.csv")))
    except FileNotFoundError:
        return None
    d = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
    d["info"] = open(f"{OUT}/{case}_{mode}.txt").read().strip()
    return d

def bss(xs, z, meas, init):
    return 1 - np.mean((z - meas) ** 2) / np.mean((init - meas) ** 2), np.sqrt(np.mean((z - meas) ** 2))

rows = []
fig, axs = plt.subplots(6, 1, figsize=(11, 22))
for ax, case in zip(axs[:3], ("supertank_p5a", "supertank_p6a", "dette")):
    sb = L(f"{TB}/{case}/data/sb_dat.mat")["sbeach_dat"]
    x0, z0 = np.atleast_1d(sb.x).astype(float), np.atleast_1d(sb.z).astype(float)
    xf, zf = np.atleast_1d(sb.x_final).astype(float), np.atleast_1d(sb.z_final).astype(float)
    X0, XF = x0.max() - x0, x0.max() - xf
    o = np.argsort(X0); X0, z0 = X0[o], z0[o]; o = np.argsort(XF); XF, zf = XF[o], zf[o]
    rf = L(f"{TB}/{case}/results.mat")["results"]; mF = np.atleast_1d(rf.morpho)[-1]
    lo, hi = max(XF.min(), X0.min()), min(XF.max(), X0.max())
    xs = np.linspace(lo, hi, 400); meas = np.interp(xs, XF, zf); init = np.interp(xs, X0, z0)
    ax.plot(xs, init, "k--", lw=1, label="measured initial"); ax.plot(xs, meas, "k", lw=2.2, label="measured final")
    zF = np.interp(xs, np.asarray(mF.x, float), np.asarray(mF.zb, float)); bF, eF = bss(xs, zF, meas, init)
    ax.plot(xs, zF, color="#d62728", lw=1.2, label=f"cshore.f shipped (BSS {bF:.2f})")
    rows.append((case, "cshore.f shipped", bF, eF, ""))
    for mode, lab, col, ls in MODES:
        d = run(case, mode)
        if d is None: rows.append((case, lab, np.nan, np.nan, "missing")); continue
        z = np.interp(xs, d["x"], d["zb"]); b, e = bss(xs, z, meas, init)
        rows.append((case, lab, b, e, d["info"])); ax.plot(xs, z, color=col, ls=ls, lw=1.4, label=f"{lab} (BSS {b:.2f})")
    ax.set_title(f"{case}: final profile"); ax.set_ylabel("z (m)"); ax.legend(fontsize=7); ax.grid(alpha=.3)
ax = axs[3]; case = "gee"
prof = L(f"{TB}/gee/data/profile.mat")["profile"]; X0G, ZOFF = 38.162, 0.3048 * 13
init = prof[0]; xi = np.asarray(init.x, float) - X0G; zi = np.asarray(init.z, float) - ZOFF
fin = prof[-1]; xm = np.asarray(fin.x, float) - X0G; zm = np.asarray(fin.z, float) - ZOFF
xs = np.linspace(max(xi.min(), xm.min()), min(xi.max(), xm.max()), 300)
meas = np.interp(xs, xm, zm); i0 = np.interp(xs, xi, zi)
ax.plot(xs, i0, "k--", lw=1, label="measured t=0"); ax.plot(xs, meas, "k", lw=2.2, label=f"measured t={fin.time_under_wave_attack/60:.0f} h")
rf = L(f"{TB}/gee/results.mat")["results"]; mF = np.atleast_1d(rf.morpho)[-1]
zF = np.interp(xs, np.asarray(mF.x, float), np.asarray(mF.zb, float)); bF, eF = bss(xs, zF, meas, i0)
ax.plot(xs, zF, color="#d62728", lw=1.2, label=f"cshore.f shipped (BSS {bF:.2f})"); rows.append((case, "cshore.f shipped", bF, eF, ""))
for mode, lab, col, ls in MODES:
    d = run(case, mode)
    if d is None: rows.append((case, lab, np.nan, np.nan, "missing")); continue
    with netCDF4.Dataset(f"{OUT}/{case}_{mode}.nc") as nc:
        xn = np.asarray(nc["x"][:]); zbt = np.asarray(nc["zb"][:]); tt = np.asarray(nc["time"][:], float); tt -= tt[0]
    bl = []
    for p in prof[1:]:
        tmin = float(p.time_under_wave_attack); k = int(np.argmin(abs(tt - tmin * 60)))
        if abs(tt[k] - tmin * 60) > 900: continue
        xp = np.asarray(p.x, float) - X0G; zp = np.asarray(p.z, float) - ZOFF
        mm = np.interp(xs, xp, zp); zz = np.interp(xs, xn, zbt[k] if zbt.ndim == 2 else zbt[k, :, 0])
        if np.mean((i0 - mm) ** 2) > 1e-4: bl.append(1 - np.mean((zz - mm) ** 2) / np.mean((i0 - mm) ** 2))
    z = np.interp(xs, d["x"], d["zb"]); b, e = bss(xs, z, meas, i0)
    rows.append((case, lab, b, e, d["info"] + f" mean BSS over {len(bl)} surveys {np.mean(bl):.2f}"))
    ax.plot(xs, z, color=col, ls=ls, lw=1.4, label=f"{lab} (BSS {b:.2f})")
ax.set_title("GEE flume: profile after 36 h"); ax.set_ylabel("z (m)"); ax.legend(fontsize=7); ax.grid(alpha=.3)
ls_ = L(f"{TB}/lstf/data/lstf_data.mat")["lstf"]; g = L(f"{TB}/lstf/g_in.mat")["g"]; xo = float(g.x_offset)
xw = (xo - np.asarray(ls_.x_waves, float)).ravel(); hw = np.asarray(ls_.Hrms, float).ravel()
xc = (xo - np.asarray(ls_.x_currents, float)).ravel(); vc = (-np.asarray(ls_.V, float) / 100).ravel()
okw = np.isfinite(hw) & np.isfinite(xw); okc = np.isfinite(vc) & np.isfinite(xc)
axh, axv = axs[4], axs[5]
axh.plot(xw[okw], hw[okw], "ks", ms=4, label="measured"); axv.plot(xc[okc], vc[okc], "ks", ms=4, label="measured")
rf = L(f"{TB}/lstf/results.mat")["results"]; hF = np.atleast_1d(rf.hydro)[-1]
xF = np.asarray(hF.x, float); HF = np.asarray(hF.Hrms, float)
eF = np.sqrt(np.mean((np.interp(xw[okw], xF, HF) - hw[okw]) ** 2)); axh.plot(xF, HF, color="#d62728", lw=1.2, label=f"cshore.f shipped (rms {eF:.3f})")
rows.append(("lstf Hrms", "cshore.f shipped", np.nan, eF, ""))
if "vmean" in hF._fieldnames:
    VF = np.asarray(hF.vmean, float); eV = np.sqrt(np.mean((np.interp(xc[okc], xF, VF) - vc[okc]) ** 2))
    axv.plot(xF, VF, color="#d62728", lw=1.2, label=f"cshore.f shipped (rms {eV:.3f})"); rows.append(("lstf V", "cshore.f shipped", np.nan, eV, ""))
for mode, lab, col, ls in MODES:
    d = run("lstf", mode)
    if d is None: continue
    e = np.sqrt(np.mean((np.interp(xw[okw], d["x"], d["hrms"]) - hw[okw]) ** 2)); rows.append(("lstf Hrms", lab, np.nan, e, d["info"]))
    axh.plot(d["x"], d["hrms"], color=col, ls=ls, lw=1.4, label=f"{lab} (rms {e:.3f})")
    e = np.sqrt(np.mean((np.interp(xc[okc], d["x"], d["vmean"]) - vc[okc]) ** 2)); rows.append(("lstf V", lab, np.nan, e, ""))
    axv.plot(d["x"], d["vmean"], color=col, ls=ls, lw=1.4, label=f"{lab} (rms {e:.3f})")
axh.set_title("LSTF: Hrms"); axh.set_ylabel("Hrms (m)"); axh.legend(fontsize=7); axh.grid(alpha=.3)
axv.set_title("LSTF: longshore current"); axv.set_ylabel("V (m/s)"); axv.set_xlabel("model x (m)"); axv.legend(fontsize=7); axv.grid(alpha=.3)
fig.tight_layout(); fig.savefig(FIG, dpi=85)
print(f"{'case':16s} {'run':24s} {'BSS':>6s} {'RMS':>7s}  info")
for c, lab, b, e, info in rows:
    print(f"{c:16s} {lab:24s} {b:6.2f} {e:7.3f}  {info}")
print("fig ->", FIG)
