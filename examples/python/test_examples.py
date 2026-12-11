import os
import re
import sys
import time
import traceback
from pathlib import Path

os.environ["CSHORE_EXAMPLES_NOSHOW"] = "1"
os.environ.setdefault("CSHORE_EXAMPLES_QUIET", "1")
import matplotlib
matplotlib.use("Agg")
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cshore_py as cp

BUDGET_TOL = 1e-6


def split_cells(path):
    """[(number or None, title, source)] for each '# %%' cell; line numbers are kept for tracebacks."""
    lines = Path(path).read_text().splitlines()
    starts = [i for i, ln in enumerate(lines) if ln.startswith("# %%")]
    cells = []
    for a, b in zip(starts, starts[1:] + [len(lines)]):
        head = lines[a][4:].strip().rstrip("-").strip()
        m = re.match(r"(\d\d)\s+(.*)", head)
        src = "\n" * a + "\n".join(lines[a:b])
        cells.append((m.group(1) if m else None, m.group(2) if m else head, src))
    return cells


def check_output(res, run, mode, problems, allow_no_change=False, max_change=6.0):
    """Generic checks on one run's results; appends messages to `problems`."""
    if not np.all(np.isfinite(res["zb"])):
        problems.append("the bed holds NaN or infinite values")
    for k in ("hrms", "eta"):
        a = res[k][1:]
        if not np.any(np.isfinite(a)):
            problems.append(f"{k} has no finite values")
        elif np.nanmax(np.abs(a)) > 50:
            problems.append(f"{k} is not plausible (max {np.nanmax(np.abs(a)):.1f})")
    if res["time"].size < 2:
        problems.append("only one time step was saved")
    change = float(np.nanmax(np.abs(res["dz"][-1])))
    if run.get("morphodynamic", True):
        if change < 1e-3 and not allow_no_change:
            problems.append("the bed did not move")
        if change > max_change:
            problems.append(f"the bed moved by {change:.1f} m, more than is plausible here")
        resid = run.get("residual", float("nan"))
        if mode == "extended":
            if not np.isfinite(resid) or abs(resid) > BUDGET_TOL:
                problems.append(f"the sediment budget does not close: residual {resid:.2e} m3/m")
    if run.get("mode") != mode:
        problems.append(f"the run reports mode {run.get('mode')!r}, expected {mode!r}")


def specific_checks(key, ns, problems):
    """Expectations that belong to one example."""
    R = ns["RESULTS"].get(key, {})
    ex = R.get("extra", {})
    if key == "01":
        s = R["summary"]
        if not (355 < s["x_max_erosion"] < 400):
            problems.append(f"the largest erosion is at x = {s['x_max_erosion']:.0f} m, not on the dune front")
        if not s["x_max_accretion"] < s["x_max_erosion"]:
            problems.append("the deposit is not seaward of the erosion")
        if not (ns["folder"].parent / "01_default_storm" / "final_profile.csv").is_file():
            problems.append("export_csv wrote no final_profile.csv")
    if key == "02":
        if not ex["hrms_reduction_at_shoreface"] > 0.05:
            problems.append("the vegetation did not damp the waves")
        if not ex["max_alongshore_current"] > 0.1:
            problems.append("oblique waves drove no alongshore current")
    if key == "03":
        if not ex["infile_vs_converted_max_dz"] < 5e-4:
            problems.append(f"the converted .cshore differs from the infile by {ex['infile_vs_converted_max_dz']:.2e} m")
        if not ex["vs_fortran_max_dz"] < 1e-3:
            problems.append(f"the run differs from the FORTRAN result by {ex['vs_fortran_max_dz']:.2e} m")
    if key == "04":
        if R["res"]["x"].size <= ns["res04f"]["x"].size:
            problems.append("extended mode did not refine the grid at the face")
    if key == "05":
        if "fractions" not in R["res"]:
            problems.append("no composition in the output")
        elif not ex["d50_surface_max_mm"] - ex["d50_surface_min_mm"] > 0.02:
            problems.append("the surface did not sort")
        else:
            tot = np.nansum(R["res"]["fractions"][-1], axis=1)
            if np.nanmax(np.abs(tot[np.isfinite(tot) & (tot > 0)] - 1.0)) > 1e-6:
                problems.append("surface fractions do not sum to 1")
    if key == "06":
        if "thaw_depth" not in R["res"]:
            problems.append("no thaw depth in the output")
        else:
            if not ex["thaw_depth_tundra_max"] > ex["thaw_depth_tundra_start"] + 0.2:
                problems.append("the thaw depth did not grow through the summer")
            if not ex["thaw_depth_tundra_max"] < 2.5:
                problems.append("the thaw depth is implausibly large")
    if key == "07":
        if not ex["berm_skewness"] > ex["berm_no_skewness"] > 0.05:
            problems.append("wave skewness did not add to the onshore gravel transport")
    if key == "08":
        if not ex["min_spacing"] < 0.11:
            problems.append("no 0.1 m band in the grid")
        if not ex["crest_retreat_0.6"] > ex["crest_retreat_2.0"]:
            problems.append("a weaker dry face did not retreat further")
    if key == "09":
        r = R.get("refusals", [])
        if len(r) != 4:
            problems.append(f"expected 4 caught refusals, got {len(r)}")
        elif not ("tanphi_dry" in r[0] and "extended" in r[0] and "tanphi_dry" in r[1] and "mode" in r[1]):
            problems.append("the refusal messages do not name the setting and the mode")
    if key == "10":
        v = ex["eroded_volume"]
        if not (v[0] < v[1] < v[2]):
            problems.append(f"eroded volume does not grow with effb: {v}")
    if key == "11":
        if not (ex["dune_gain_wind"] > 0.3 and abs(ex["dune_gain_no_wind"]) < 0.05):
            problems.append("the wind did not move sand to the dune")
    if key == "12":
        if not ex["dune_front_erosion_revetment"] < min(0.25, ex["dune_front_erosion_no_revetment"] - 0.1):
            problems.append("the revetment did not limit the erosion to its sand cover")
        if not ex["max_R2_stone"] < ex["max_R2_no_stone"] - 0.2:
            problems.append("the porous layer did not lower the run-up")
    if key == "13":
        if "water_table" not in R["res"]:
            problems.append("no water table in the output")
        else:
            if not 0.0 < ex["berm_table_closed"] < 1.0:
                problems.append(f"the water table under the berm ({ex['berm_table_closed']:.2f} m) is not perched "
                                "between mean sea level and high tide")
            if not ex["berm_table_inland"] > ex["berm_table_closed"] + 0.1:
                problems.append("an inland water level did not raise the water table")
            if not ex["berm_table_range"] < 2.0:
                problems.append("the water table under the berm swings as much as the tide")

def run_examples(select):
    cells = split_cells(HERE / "examples.py")
    ns = {"__name__": "__examples__", "__file__": str(HERE / "examples.py")}
    rows = []
    for number, title, src in cells:
        if number not in (None, "00", "99") and select and number not in select:
            continue
        if number == "99":
            continue
        t0 = time.time()
        problems = []
        print(f"\n===== {number or '--'} {title} " + "=" * max(0, 70 - len(title)), flush=True)
        try:
            exec(compile(src, str(HERE / "examples.py"), "exec"), ns)
        except Exception:  # noqa: BLE001
            problems.append("the cell raised:\n" + traceback.format_exc(limit=4))
        elapsed = time.time() - t0
        if number in (None, "00"):
            if problems:
                print("\n".join(problems))
                print("The setup cell failed; nothing else can run.")
                return [("00", "setup", "-", elapsed, float("nan"), 0, float("nan"), float("nan"), float("nan"), problems)]
            continue
        R = ns.get("RESULTS", {}).get(number)
        if R is None and not problems:
            problems.append("the example recorded no result")
        row = [number, title[:44], "-", elapsed, float("nan"), 0, float("nan"), float("nan"), float("nan")]
        if R is not None:
            fig = R.get("figure")
            if not fig or not Path(fig).is_file() or Path(fig).stat().st_size < 5000:
                problems.append("no figure was saved")
            row[2] = R.get("mode", "-")
            if "res" in R:
                check_output(R["res"], R["run"], R["mode"], problems)
                s = R["summary"]
                row[4:9] = [R["run"]["wall_s"], s["nodes"], s["max_erosion"], s["max_accretion"], R["run"]["residual"]]
            if not problems:
                try:
                    specific_checks(number, ns, problems)
                except Exception:  # noqa: BLE001
                    problems.append("the checks raised:\n" + traceback.format_exc(limit=3))
        rows.append(tuple(row) + (problems,))
        print(f"  -> {'PASS' if not problems else 'FAIL'} ({elapsed:.0f} s)")
        for p in problems:
            print("     " + p.replace("\n", "\n     "))
    return rows


def run_inputs():
    """Run each input file of ../inputs/ and check its output."""
    import concurrent.futures
    rows = []
    folder = HERE.parent / "inputs"
    out = HERE / "cases" / "inputs"
    files = sorted(list(folder.glob("*.cshore")) + list(folder.glob("*.infile")))

    def one(f):
        try:
            return cp.run(f, outfile=out / (f.stem + ".nc"), verbose=False)
        except Exception as err:  # noqa: BLE001
            return err

    t0 = time.time()
    print(f"\n===== inputs: {len(files)} files, run side by side ", flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        done = list(pool.map(one, files))
    for f, run in zip(files, done):
        problems = []
        print(f"\n===== ../inputs/{f.name} ", flush=True)
        row = ["in", f.name[:44], "-", 0.0, float("nan"), 0, float("nan"), float("nan"), float("nan")]
        try:
            if isinstance(run, Exception):
                raise run
            res = cp.read_results(run)
            mode = "extended" if re.search(r'^mode\s*=\s*"extended"', f.read_text(), re.M) else "cshore_f"
            check_output(res, run, mode, problems)
            s = cp.summary(res)
            row[2] = run["mode"]
            row[4:9] = [run["wall_s"], s["nodes"], s["max_erosion"], s["max_accretion"], run["residual"]]
            if run["warnings"]:
                problems.append("the model warned: " + "; ".join(run["warnings"]))
        except Exception:  # noqa: BLE001
            problems.append("failed:\n" + traceback.format_exc(limit=3))
        row[3] = run["total_s"] if isinstance(run, dict) else time.time() - t0
        rows.append(tuple(row) + (problems,))
        print(f"  -> {'PASS' if not problems else 'FAIL'} ({row[3]:.0f} s)")
        for p in problems:
            print("     " + p.replace("\n", "\n     "))
    if not files:
        rows.append(("in", "inputs", "-", 0.0, float("nan"), 0, float("nan"), float("nan"), float("nan"),
                     ["no input files found in ../inputs/"]))
    return rows


def check_sweep_names():
    """sweep() names its folders for text, switch and number values (the runs themselves are not started), and
    new_case's docstring lists only blocks it accepts."""
    import tempfile
    problems = []
    x = np.linspace(0.0, 300.0, 31)
    case = cp.new_case(x, -5.0 + x / 50.0, [0.0, 3600.0], [1.0, 1.0], [8.0, 8.0], [0.0, 0.0], friction=0.015,
                       sediment=dict(d50=0.3e-3), hardbottom_z=-15.0)
    real = cp.run_many
    cp.run_many = lambda subs, **kw: [{"ok": False} for _ in subs]
    try:
        with tempfile.TemporaryDirectory() as d:
            for setting, values, want in (("mode", ["cshore_f", "extended"], ["mode_cshore_f", "mode_extended"]),
                                          ("sediment.effb", [0.002, 0.01], ["effb_0.002", "effb_0.01"])):
                got = [Path(r["folder"]).name for r in cp.sweep(case, setting, values, d)]
                if got != want:
                    problems.append(f"sweep folders for {setting}: {got}, expected {want}")
            try:
                cp.sweep(case, "sediment.effb", [0.002, 0.0020000001], d)
                problems.append("sweep accepted two values with the same folder name")
            except ValueError:
                pass
    except Exception:  # noqa: BLE001
        problems.append("failed:\n" + traceback.format_exc(limit=3))
    finally:
        cp.run_many = real
    import inspect
    listed = set(re.findall(r"\b([a-z_]+)=\.\.\.", re.sub(r"\([^()]*\)", "", cp.new_case.__doc__)))
    unknown = sorted(listed - set(cp.SECTION_KEYS) - set(inspect.signature(cp.new_case).parameters))
    if unknown:
        problems.append(f"new_case's docstring lists blocks it rejects: {', '.join(unknown)}")
    print(f"\n===== sweep folder names  -> {'PASS' if not problems else 'FAIL'}")
    for p in problems:
        print("     " + p.replace("\n", "\n     "))
    return [("sw", "sweep folder names", "-", 0.0, float("nan"), 0, float("nan"), float("nan"), float("nan"),
             problems)]


def main(argv):
    only_inputs = "--inputs" in argv
    select = [a for a in argv if re.fullmatch(r"\d\d", a)]
    t0 = time.time()
    rows = check_sweep_names()
    rows += [] if only_inputs else run_examples(select)
    if only_inputs or not select:
        rows += run_inputs()
    print("\n" + "=" * 118)
    print(f"{'ex':<3s} {'example':<45s} {'mode':<9s} {'total s':>7s} {'model s':>7s} {'nodes':>6s} "
          f"{'max ero m':>9s} {'max dep m':>9s} {'budget m3/m':>11s}  result")
    print("-" * 118)
    failed = 0
    for num, title, mode, total, wall, nodes, ero, dep, resid, problems in rows:
        failed += bool(problems)
        f = lambda v, w, p: (f"{v:{w}.{p}f}" if np.isfinite(v) else " " * (w - 1) + "-")
        rs = f"{resid:11.1e}" if np.isfinite(resid) else " " * 10 + "-"
        print(f"{num:<3s} {title:<45s} {mode:<9s} {total:7.0f} {f(wall, 7, 1)} {nodes:6d} {f(ero, 9, 2)} "
              f"{f(dep, 9, 2)} {rs}  {'PASS' if not problems else 'FAIL'}")
    print("-" * 118)
    print(f"{len(rows) - failed} of {len(rows)} passed in {time.time() - t0:.0f} s. "
          "budget = sediment budget residual (asserted in mode extended only).")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
