#!/usr/bin/env python3
"""
cshore_gui.py — Cross-platform Tk GUI for the cshore-julia binary.

Runs on Windows, macOS, and Linux with no extra dependencies beyond a
standard Python 3 install (tkinter is bundled with the official Python
distributions on all three platforms).

Lets a non-technical user pick a bathymetry preset, dial in a few wave
and sediment parameters, and run a simulation without writing a `.cshore`
TOML config by hand. The GUI writes a temporary config + bathy.csv +
waves.csv into a per-case work directory, invokes the bundled
cshore-julia binary, and streams stdout/stderr live into a status pane.

Layout it expects:
    <anywhere>/gui/cshore_gui.py             (this file)
    <anywhere>/gui/run_gui.{bat,command,sh}  (one-click launchers)
    <anywhere>/cshore-julia-<os>-<arch>/bin/cshore-julia[.exe]

It auto-detects the binary in any sibling cshore-julia-* directory; if
it's elsewhere, use the "Browse for binary..." button.
"""

from __future__ import annotations

import math
import os
import platform
import shutil
import subprocess
import sys
import threading
from datetime import datetime
from pathlib import Path

import tkinter as tk
from tkinter import filedialog, messagebox, ttk


# ---------------------------------------------------------------------------
# Paths / binary discovery
# ---------------------------------------------------------------------------

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_DIR = SCRIPT_DIR.parent
BIN_NAME = "cshore-julia.exe" if platform.system() == "Windows" else "cshore-julia"


def find_cshore_exe() -> Path | None:
    """Look for cshore-julia[.exe] in the usual sibling locations."""
    candidates: list[Path] = []
    for parent in (REPO_DIR, REPO_DIR / "compile" / "build"):
        if not parent.is_dir():
            continue
        for d in parent.iterdir():
            if d.is_dir() and d.name.startswith("cshore-julia-"):
                candidates.append(d / "bin" / BIN_NAME)
    candidates.append(SCRIPT_DIR / BIN_NAME)
    for p in candidates:
        if p.is_file() and os.access(p, os.X_OK if platform.system() != "Windows" else os.F_OK):
            return p
    return None


# ---------------------------------------------------------------------------
# CSV / TOML writers
# ---------------------------------------------------------------------------


def write_planar_beach(path: Path, length: float, slope: float,
                       depth: float, dx: float) -> None:
    """Planar beach: bed rises shoreward at given slope from offshore depth."""
    n = int(length / dx) + 1
    with path.open("w", encoding="utf-8") as f:
        f.write("x,z\n")
        for i in range(n):
            x = i * dx
            z = -depth + slope * x
            f.write(f"{x},{z}\n")


def write_beach_dune(path: Path, length: float, slope: float,
                     depth: float, dune_height: float, dx: float) -> None:
    """Planar beach + Gaussian dune crest landward of where bed crosses SWL."""
    n = int(length / dx) + 1
    beach_end_x = depth / slope if slope > 0 else 0.0
    dune_center_x = beach_end_x + 30.0
    dune_sigma = 15.0
    with path.open("w", encoding="utf-8") as f:
        f.write("x,z\n")
        for i in range(n):
            x = i * dx
            z = -depth + slope * x
            bump = dune_height * math.exp(
                -((x - dune_center_x) ** 2) / (2 * dune_sigma * dune_sigma)
            )
            f.write(f"{x},{z + bump}\n")


def write_constant_waves(path: Path, hrms: float, tp: float, swl: float,
                         duration_hours: float) -> None:
    """Constant wave forcing — two rows at t=0 and t=duration."""
    t_end = duration_hours * 3600.0
    with path.open("w", encoding="utf-8") as f:
        f.write("time,hrms,tp,swl\n")
        f.write(f"0,{hrms},{tp},{swl}\n")
        f.write(f"{t_end},{hrms},{tp},{swl}\n")


def write_cshore_toml(path: Path, dx: float, d50_m: float,
                      bathy_file: str, waves_file: str) -> None:
    """Minimal `.cshore` TOML pointing at the two CSVs in the same directory."""
    path.write_text(
        f"""[grid]
dx = {dx}

[bathymetry]
file = "{bathy_file}"

[boundary]
bc_file = "{waves_file}"

[sediment]
d50 = {d50_m}
""",
        encoding="utf-8",
    )


# ---------------------------------------------------------------------------
# GUI
# ---------------------------------------------------------------------------


class CshoreGui:
    PROFILES = ("Planar beach", "Beach + dune", "Custom CSV")

    def __init__(self, root: tk.Tk) -> None:
        self.root = root
        root.title("CSHORE.jl — Quick Run")
        root.geometry("680x720")
        root.resizable(False, False)

        self.exe_path: Path | None = find_cshore_exe()
        self.custom_bathy: Path | None = None
        self.proc: subprocess.Popen | None = None

        self._build_ui()

    # -- layout helpers -----------------------------------------------------
    def _row(self, parent: tk.Widget, label: str, default: str,
             width: int = 28) -> tk.StringVar:
        frame = ttk.Frame(parent)
        frame.pack(fill="x", pady=2)
        ttk.Label(frame, text=label, width=30, anchor="w").pack(side="left")
        var = tk.StringVar(value=default)
        ttk.Entry(frame, textvariable=var, width=width).pack(side="left")
        return var

    def _build_ui(self) -> None:
        pad = {"padx": 10, "pady": 4}

        # --- Case + profile section ---
        case_frame = ttk.LabelFrame(self.root, text="Case", padding=8)
        case_frame.pack(fill="x", **pad)
        self.var_case = self._row(case_frame, "Case name", "quickrun")

        # Profile dropdown
        prof_row = ttk.Frame(case_frame)
        prof_row.pack(fill="x", pady=2)
        ttk.Label(prof_row, text="Bathymetry profile", width=30,
                  anchor="w").pack(side="left")
        self.var_profile = tk.StringVar(value=self.PROFILES[0])
        cb = ttk.Combobox(prof_row, textvariable=self.var_profile,
                          values=self.PROFILES, state="readonly", width=26)
        cb.pack(side="left")
        cb.bind("<<ComboboxSelected>>", self._on_profile_change)

        # Custom-CSV browse row
        browse_row = ttk.Frame(case_frame)
        browse_row.pack(fill="x", pady=2)
        self.lbl_bathy = ttk.Label(browse_row,
                                    text="(custom CSV — not selected)",
                                    width=30, anchor="w")
        self.lbl_bathy.pack(side="left")
        self.btn_browse_bathy = ttk.Button(browse_row,
                                            text="Browse bathy CSV…",
                                            command=self._on_browse_bathy,
                                            state="disabled")
        self.btn_browse_bathy.pack(side="left")

        # --- Geometry ---
        geom_frame = ttk.LabelFrame(self.root, text="Geometry", padding=8)
        geom_frame.pack(fill="x", **pad)
        self.var_dx           = self._row(geom_frame, "Grid spacing dx (m)",          "1.0")
        self.var_length       = self._row(geom_frame, "Profile length (m)",           "300")
        self.var_slope        = self._row(geom_frame, "Beach slope (rise/run)",       "0.05")
        self.var_depth        = self._row(geom_frame, "Offshore depth (m)",           "8.0")
        self.var_dune         = self._row(geom_frame, "Dune height (m, beach+dune)",  "4.0")

        # --- Forcing ---
        force_frame = ttk.LabelFrame(self.root, text="Wave forcing", padding=8)
        force_frame.pack(fill="x", **pad)
        self.var_hrms = self._row(force_frame, "Wave Hrms (m)",             "1.0")
        self.var_tp   = self._row(force_frame, "Wave period Tp (s)",        "8.0")
        self.var_swl  = self._row(force_frame, "Still water level SWL (m)", "0.5")
        self.var_dur  = self._row(force_frame, "Duration (hours)",          "12")

        # --- Sediment ---
        sed_frame = ttk.LabelFrame(self.root, text="Sediment", padding=8)
        sed_frame.pack(fill="x", **pad)
        self.var_d50 = self._row(sed_frame, "Median grain size d50 (mm)", "0.30")

        # --- Output + binary ---
        out_frame = ttk.LabelFrame(self.root, text="Output / binary", padding=8)
        out_frame.pack(fill="x", **pad)
        out_row = ttk.Frame(out_frame)
        out_row.pack(fill="x", pady=2)
        ttk.Label(out_row, text="Output directory", width=30,
                  anchor="w").pack(side="left")
        self.var_outdir = tk.StringVar(value=str(REPO_DIR / "runs"))
        ttk.Entry(out_row, textvariable=self.var_outdir, width=40).pack(
            side="left", fill="x", expand=True)
        ttk.Button(out_row, text="…", width=3,
                   command=self._on_browse_outdir).pack(side="left", padx=4)

        exe_row = ttk.Frame(out_frame)
        exe_row.pack(fill="x", pady=2)
        ttk.Label(exe_row, text="cshore-julia binary", width=30,
                  anchor="w").pack(side="left")
        self.var_exe = tk.StringVar(
            value=str(self.exe_path) if self.exe_path else "(not found — browse)")
        ttk.Entry(exe_row, textvariable=self.var_exe, width=40,
                  state="readonly").pack(side="left", fill="x", expand=True)
        ttk.Button(exe_row, text="Browse…",
                   command=self._on_browse_exe).pack(side="left", padx=4)

        # --- Run button + status ---
        run_frame = ttk.Frame(self.root)
        run_frame.pack(fill="x", **pad)
        self.btn_run = ttk.Button(run_frame, text="Run simulation",
                                   command=self._on_run)
        self.btn_run.pack(side="left")
        self.btn_stop = ttk.Button(run_frame, text="Stop",
                                    command=self._on_stop, state="disabled")
        self.btn_stop.pack(side="left", padx=8)

        status_frame = ttk.LabelFrame(self.root, text="Status", padding=4)
        status_frame.pack(fill="both", expand=True, **pad)
        self.txt_status = tk.Text(status_frame, height=10, wrap="word",
                                   font=("Consolas", 9) if platform.system() == "Windows"
                                                          else ("Menlo", 10))
        self.txt_status.pack(side="left", fill="both", expand=True)
        sb = ttk.Scrollbar(status_frame, command=self.txt_status.yview)
        sb.pack(side="right", fill="y")
        self.txt_status.config(yscrollcommand=sb.set, state="disabled")

    # -- event handlers ----------------------------------------------------
    def _on_profile_change(self, _evt=None) -> None:
        is_custom = self.var_profile.get() == "Custom CSV"
        self.btn_browse_bathy.config(state="normal" if is_custom else "disabled")

    def _on_browse_bathy(self) -> None:
        path = filedialog.askopenfilename(
            title="Select bathymetry CSV (columns: x, z)",
            filetypes=[("CSV", "*.csv"), ("All files", "*.*")])
        if path:
            self.custom_bathy = Path(path)
            self.lbl_bathy.config(text=self.custom_bathy.name)

    def _on_browse_outdir(self) -> None:
        path = filedialog.askdirectory(
            title="Output directory",
            initialdir=self.var_outdir.get() or str(REPO_DIR))
        if path:
            self.var_outdir.set(path)

    def _on_browse_exe(self) -> None:
        path = filedialog.askopenfilename(
            title="Locate cshore-julia binary",
            filetypes=[("cshore-julia", BIN_NAME), ("All files", "*.*")])
        if path:
            self.exe_path = Path(path)
            self.var_exe.set(str(self.exe_path))

    # -- status pane helpers -----------------------------------------------
    def _append_status(self, msg: str) -> None:
        self.txt_status.config(state="normal")
        self.txt_status.insert("end", msg + "\n")
        self.txt_status.see("end")
        self.txt_status.config(state="disabled")

    def _append_status_threadsafe(self, msg: str) -> None:
        # Tk widgets are not thread-safe; marshal back to the main loop.
        self.root.after(0, self._append_status, msg)

    # -- input parsing ------------------------------------------------------
    @staticmethod
    def _try_float(s: str) -> float | None:
        try:
            return float(s.strip())
        except ValueError:
            return None

    # -- run handler --------------------------------------------------------
    def _on_run(self) -> None:
        if not self.exe_path or not self.exe_path.is_file():
            messagebox.showwarning(
                "Missing binary",
                "cshore-julia binary not located. Use the Browse… button.")
            return

        # Parse + validate
        case = (self.var_case.get() or "quickrun").strip()
        try_float = self._try_float
        nums = {
            "dx": try_float(self.var_dx.get()),
            "length": try_float(self.var_length.get()),
            "slope": try_float(self.var_slope.get()),
            "depth": try_float(self.var_depth.get()),
            "dune": try_float(self.var_dune.get()),
            "hrms": try_float(self.var_hrms.get()),
            "tp": try_float(self.var_tp.get()),
            "swl": try_float(self.var_swl.get()),
            "dur": try_float(self.var_dur.get()),
            "d50_mm": try_float(self.var_d50.get()),
        }
        bad = [k for k, v in nums.items() if v is None]
        if bad:
            messagebox.showwarning(
                "Bad input",
                f"Could not parse numeric field(s): {', '.join(bad)}")
            return
        if nums["dx"] <= 0 or nums["dur"] <= 0 or nums["d50_mm"] <= 0:
            messagebox.showwarning("Bad input",
                                    "dx, duration, and d50 must be positive.")
            return

        outdir = Path(self.var_outdir.get() or str(REPO_DIR / "runs"))
        outdir.mkdir(parents=True, exist_ok=True)
        stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        workdir = outdir / f"{case}_{stamp}"
        workdir.mkdir(parents=True, exist_ok=True)

        bathy_csv = workdir / "bathy.csv"
        waves_csv = workdir / "waves.csv"
        toml_path = workdir / f"{case}.cshore"
        nc_out = f"{case}.nc"

        self._append_status(f"[Stage] Writing config + CSVs to: {workdir}")

        # Bathymetry
        try:
            profile = self.var_profile.get()
            if profile == "Planar beach":
                write_planar_beach(bathy_csv, nums["length"], nums["slope"],
                                   nums["depth"], nums["dx"])
            elif profile == "Beach + dune":
                write_beach_dune(bathy_csv, nums["length"], nums["slope"],
                                  nums["depth"], nums["dune"], nums["dx"])
            else:  # Custom CSV
                if not self.custom_bathy or not self.custom_bathy.is_file():
                    self._append_status("[Error] No custom bathymetry CSV selected.")
                    return
                shutil.copyfile(self.custom_bathy, bathy_csv)
        except Exception as e:
            self._append_status(f"[Error] Bathymetry write failed: {e}")
            return

        # Waves + TOML
        write_constant_waves(waves_csv, nums["hrms"], nums["tp"],
                             nums["swl"], nums["dur"])
        d50_m = nums["d50_mm"] * 1e-3
        write_cshore_toml(toml_path, nums["dx"], d50_m,
                          "bathy.csv", "waves.csv")

        # Build args
        interval = max(60.0, nums["dur"] * 3600.0 / 24.0)
        args = [
            str(self.exe_path),
            str(toml_path),
            "--outdir", str(workdir),
            "--outfile", nc_out,
            "--interval", str(interval),
        ]
        self._append_status("[Run] " + " ".join(args))

        # Disable Run, enable Stop
        self.btn_run.config(state="disabled", text="Running…")
        self.btn_stop.config(state="normal")

        # Spawn worker thread that streams subprocess output
        threading.Thread(target=self._run_subprocess, args=(args, workdir, nc_out),
                          daemon=True).start()

    def _run_subprocess(self, args: list[str], workdir: Path,
                        nc_out: str) -> None:
        try:
            self.proc = subprocess.Popen(
                args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                bufsize=1, text=True,
            )
            assert self.proc.stdout is not None
            for line in self.proc.stdout:
                self._append_status_threadsafe(line.rstrip())
            rc = self.proc.wait()
            if rc == 0:
                self._append_status_threadsafe("")
                self._append_status_threadsafe(
                    f"[Done] Output: {workdir / nc_out}")
            else:
                self._append_status_threadsafe(
                    f"[Error] Exit code: {rc}")
        except FileNotFoundError as e:
            self._append_status_threadsafe(
                f"[Error] Could not launch binary: {e}")
        except Exception as e:
            self._append_status_threadsafe(f"[Error] {e}")
        finally:
            self.proc = None
            self.root.after(0, lambda: (
                self.btn_run.config(state="normal", text="Run simulation"),
                self.btn_stop.config(state="disabled"),
            ))

    def _on_stop(self) -> None:
        if self.proc and self.proc.poll() is None:
            self._append_status("[Stop] Terminating subprocess…")
            try:
                self.proc.terminate()
            except Exception as e:
                self._append_status(f"[Stop] terminate() failed: {e}")


def main() -> None:
    root = tk.Tk()
    try:
        # Better default styling on macOS / modern Windows
        ttk.Style().theme_use(
            "aqua" if platform.system() == "Darwin"
            else "vista" if platform.system() == "Windows"
            else "clam"
        )
    except tk.TclError:
        pass
    CshoreGui(root)
    root.mainloop()


if __name__ == "__main__":
    main()
