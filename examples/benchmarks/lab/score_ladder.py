import sys, os, csv, numpy as np, scipy.io as sio, netCDF4
TB = os.environ.get("CSHORE_TESTBED") or sys.exit("set CSHORE_TESTBED to the folder of the cshore.f lab testbed")
OUT = sys.argv[1]; MODES = sys.argv[2].split(",")
L = lambda p: sio.loadmat(p, squeeze_me=True, struct_as_record=False)
def load(c, m):
    try: rows = list(csv.DictReader(open(f"{OUT}/{c}_{m}.csv")))
    except FileNotFoundError: return None
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
REF = {}
for c in ("supertank_p5a", "supertank_p6a", "dette"):
    sb = L(f"{TB}/{c}/data/sb_dat.mat")["sbeach_dat"]
    x0, z0 = np.atleast_1d(sb.x).astype(float), np.atleast_1d(sb.z).astype(float); xf, zf = np.atleast_1d(sb.x_final).astype(float), np.atleast_1d(sb.z_final).astype(float)
    X0, XF = x0.max() - x0, x0.max() - xf; o = np.argsort(X0); X0, z0 = X0[o], z0[o]; o = np.argsort(XF); XF, zf = XF[o], zf[o]
    xs = np.linspace(max(XF.min(), X0.min()), min(XF.max(), X0.max()), 400); REF[c] = (xs, np.interp(xs, XF, zf), np.interp(xs, X0, z0))
prof = L(f"{TB}/gee/data/profile.mat")["profile"]; X0G, ZO = 38.162, 0.3048 * 13
xi = np.asarray(prof[0].x, float) - X0G; zi = np.asarray(prof[0].z, float) - ZO
xsg = np.linspace(xi.min(), xi.max(), 300); i0g = np.interp(xsg, xi, zi)
ls_ = L(f"{TB}/lstf/data/lstf_data.mat")["lstf"]; xo = float(L(f"{TB}/lstf/g_in.mat")["g"].x_offset)
xw = (xo - np.asarray(ls_.x_waves, float)).ravel(); hw = np.asarray(ls_.Hrms, float).ravel(); okw = np.isfinite(hw)
xc = (xo - np.asarray(ls_.x_currents, float)).ravel(); vc = (-np.asarray(ls_.V, float) / 100).ravel(); okc = np.isfinite(vc)
print(f"{'step':24s} {'P5a':>6s} {'P6a':>6s} {'Dette':>6s} {'GEEfin':>6s} {'GEEmean':>7s} {'LSTF_H':>7s} {'LSTF_V':>7s}")
for m in MODES:
    out = []
    for c in ("supertank_p5a", "supertank_p6a", "dette"):
        d = load(c, m); xs, meas, init = REF[c]
        out.append(np.nan if d is None else 1 - np.mean((np.interp(xs, d["x"], d["zb"]) - meas) ** 2) / np.mean((init - meas) ** 2))
    d = load("gee", m)
    if d is None: out += [np.nan, np.nan]
    else:
        with netCDF4.Dataset(f"{OUT}/gee_{m}.nc") as nc:
            xn = np.asarray(nc["x"][:]); zbt = np.asarray(nc["zb"][:]); tt = np.asarray(nc["time"][:], float); tt -= tt[0]
        bl = []
        for p in prof[1:]:
            k = int(np.argmin(abs(tt - float(p.time_under_wave_attack) * 60)))
            if abs(tt[k] - float(p.time_under_wave_attack) * 60) > 900: continue
            mm = np.interp(xsg, np.asarray(p.x, float) - X0G, np.asarray(p.z, float) - ZO)
            if np.mean((i0g - mm) ** 2) > 1e-4: bl.append(1 - np.mean((np.interp(xsg, xn, zbt[k]) - mm) ** 2) / np.mean((i0g - mm) ** 2))
        out += [bl[-1] if bl else np.nan, np.mean(bl) if bl else np.nan]
    d = load("lstf", m)
    out += [np.nan, np.nan] if d is None else [np.sqrt(np.mean((np.interp(xw[okw], d["x"], d["hrms"]) - hw[okw]) ** 2)), np.sqrt(np.mean((np.interp(xc[okc], d["x"], d["vmean"]) - vc[okc]) ** 2))]
    print(f"{m:24s} " + " ".join(f"{v:6.2f}" for v in out[:4]) + f" {out[4]:7.2f} {out[5]:7.3f} {out[6]:7.3f}")
