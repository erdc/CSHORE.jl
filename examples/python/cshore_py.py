import concurrent.futures
import copy
import csv
import difflib
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time as _time
import warnings
from pathlib import Path

import numpy as np

__all__ = [
    "CshoreError", "CshoreRefusal", "find_julia", "find_repo", "check_setup",
    "new_case", "set_option", "check_case", "write_case",
    "run", "run_many", "sweep", "infile_to_cshore",
    "read_results", "summary", "export_csv",
    "plot_profile", "plot_bed_change", "plot_waves", "plot_runup", "plot_composition", "plot_thaw",
    "plot_compare", "plot_overview",
]

HERE = Path(__file__).resolve().parent
RUNNER = HERE / "run_case.jl"


class CshoreError(RuntimeError):
    """A CSHORE run or its set-up failed. `log_tail` holds the end of the Julia log."""

    def __init__(self, message, log_tail="", log_file=None):
        super().__init__(message)
        self.log_tail = log_tail
        self.log_file = log_file


class CshoreRefusal(CshoreError, ValueError):
    """The default mode (cshore.f) was asked for an extended-only setting."""


MODES = ("cshore_f", "extended")

OPTION_FLAGS = {
    "iprofl": (0, 1), "iroll": (0, 1), "iwcint": (0, 1), "iangle": (0, 1), "iover": (0, 1),
    "iveg": (0, 1, 2, 3), "iperm": (0, 1), "iwind": (0, 1), "itide": (0, 1), "isedav": (-1, 0, 1),
    "ismooth": (0, 1), "ilab": (0, 1), "iwtran": (0, 1), "infilt": (0, 1), "ipond": (0, 1),
    "ivwall": (0, 1), "idiss": (0, 1, 2, 3), "ifv": (0, 1, 2, 3), "iqydy": (0, 1),
    "iaeolian": (0, 1), "iwindshear": (0, 1), "icurrent": (0, 1), "ithermal": (0, 1), "iasym": (0, 1),
    "igroundwater": (0, 1),
    "iface_reflect": (0, 1), "icreep": (0, 1), "iv_transport": (0, 1), "iwcint_along": (0, 1),
    "inl_dispersion": (0, 1), "ifriction_spatial": (0, 1), "iveg_dynamics": (0,),
    "iwave_aeolian_coupling": (0, 1), "iwind_threshold_extras": (0, 1),
}
EXTENDED_FLAGS = ("iaeolian", "iwindshear", "icurrent", "ithermal", "igroundwater", "iasym", "iface_reflect", "icreep",
                  "iv_transport", "iwcint_along", "inl_dispersion", "ifriction_spatial", "iveg_dynamics",
                  "iwave_aeolian_coupling", "iwind_threshold_extras")

SECTION_KEYS = {
    "grid": ("dx", "dx_fine", "refine_x0", "refine_x1", "refine_z0", "refine_z1", "transition_length",
             "refine_margin_landward"),
    "bathymetry": ("friction_model", "ks_factor", "fw_max"),
    "sediment": ("d50", "sg", "porosity", "shield", "blp", "tanphi", "effb", "efff", "bedlm", "slp", "slpot",
                 "wf", "washload_d"),
    "breaking": ("gamma", "method", "a", "b", "min", "max", "sr_slope", "delay"),
    "multifraction": ("grain_sizes", "initial_fractions", "fractions", "nlayers", "layer_thickness", "porosity",
                      "transport_formula", "use_size_dependent_shields", "use_hiding_exposure", "hiding_method",
                      "tadapt_multiplier", "facDOD", "n_face_flux_smooth", "n_composition_smooth",
                      "face_flux_smoothing_length", "composition_smoothing_length", "svr_scale",
                      "svr_wave_scale", "svr_current_scale"),
    "thermal": ("time", "T_air", "T_water", "snow_depth", "nz", "dz", "k_frozen", "k_thawed", "C_frozen",
                "C_thawed", "L", "moisture", "T_init", "T_lower", "alt_lateral_max", "cfl_safety", "z_bottom"),
    "wind": ("time", "w10", "wangle", "windcd"),
    "aeolian": ("z_contour", "decay_length", "Ck", "z_meas", "karman", "z0_factor", "rho_air", "moisture",
                "dry_time", "moisture_dry", "iuth_sheltering", "iuth_bedslope", "sheltering_msigma",
                "fetch_critical_a", "fetch_critical_b", "runup_buffer", "saturation_length",
                "dune_decay_length", "deposition_shape", "gaussian_smooth_sigma", "veg_deposition_center",
                "dt_aeolian_max"),
    "windshear": None,
    "groundwater": ("K", "ne", "D", "vg_alpha", "vg_n", "theta_res", "theta_sat", "infiltration_rate",
                    "rainfall_rate", "rainfall_wet_theta", "gw_eta_landward", "dt_gw"),
    "porous": ("x", "z_bottom", "z_porous", "porosity", "stone_diameter", "cstabn"),
    "vegetation": ("iveg", "x", "vegn", "vegb", "vegd", "vegh", "x_start", "x_end", "vegcd", "vegcdm",
                   "vegrd", "vegrh", "uproot", "root_binding"),
    "wave_nonlinearity": ("closure", "skewness", "asymmetry"),
    "face_reflect": ("kr_max", "slope_thresh", "n_influence", "coef"),
    "slopes": ("tanphi_dry", "wet_face_repose", "min_thaw", "underwater", "creep"),
    "tidal": ("time", "detady", "dswldt"),
    "current": ("time", "vbc"),
    "overtopping": ("rcrest", "rwh"),
    "limiters": ("dzb", "dzb_mode", "min_substep_s", "max_substep_s", "sorting_cfl", "seaward_sediment",
                 "landward_sediment"),
    "numerics": None, "solver": None, "transport": None, "hydrodynamics": None,
}

EXTENDED_SECTIONS = {
    "thermal": "the permafrost thermal model",
    "aeolian": "wind-blown (aeolian) sand transport",
    "groundwater": "the beach water-table and surface-moisture model",
    "windshear": "topographic wind shear for the aeolian transport",
    "wave_nonlinearity": "wave skewness / asymmetry in the bedload",
    "face_reflect": "wave reflection at a steep face",
    "current": "an imposed alongshore current",
}

REMOVED = {
    "infragravity": "the infragravity module was removed",
    "ig": "the infragravity module was removed",
    "phase_lag": "the phase-lag option was removed",
    "bailard": "the Bailard transport formula was removed",
    "undertow_amplification": "undertow amplification was removed",
    "turbulence_pickup": "the turbulence pickup option was removed",
    "van_rijn": "the van Rijn suspension option was removed",
    "mud": "cohesive mud was removed",
    "cohesive": "cohesive mud was removed",
    "gravel_model": "the gravel model choice was removed: gravel classes (>= 2 mm) of "
                    "transport_formula = \"size_adaptive\" always use cshore.f's stone/gravel bedload (Kobayashi)",
    "swash_patch": "the swash patch was removed",
}


def _suggest(name, known):
    close = difflib.get_close_matches(name, list(known), n=3, cutoff=0.6)
    return (" Did you mean " + " or ".join(repr(c) for c in close) + "?") if close else ""


def find_julia(julia=None):
    """Return the path of the julia executable: the argument, CSHORE_JULIA, the PATH, the usual install places."""
    for label, choice in (("julia=", julia), ("CSHORE_JULIA", os.environ.get("CSHORE_JULIA"))):
        if choice:
            found = shutil.which(str(choice)) or (str(choice) if Path(choice).is_file() else None)
            if not found:
                raise CshoreError(f"{label} {choice!r}: no such executable. Give the full path of the julia "
                                  "program (in a terminal: `which julia`, on Windows `where julia`).")
            return found
    found = shutil.which("julia")
    if found:
        return found
    home = Path.home()
    local = os.environ.get("LOCALAPPDATA", "")
    candidates = [home / ".juliaup" / "bin" / "julia", home / ".juliaup" / "bin" / "julia.exe",
                  Path("/opt/homebrew/bin/julia"), Path("/usr/local/bin/julia"), Path("/usr/bin/julia")]
    candidates += [Path(p) for p in sorted(glob.glob("/Applications/Julia-*.app/Contents/Resources/julia/bin/julia"),
                                           reverse=True)]
    if local:
        candidates += [Path(local) / "Microsoft" / "WindowsApps" / "julia.exe"]
        candidates += [Path(p) for p in sorted(glob.glob(str(Path(local) / "Programs" / "Julia*" / "bin" / "julia.exe")),
                                               reverse=True)]
    for c in candidates:
        if c.is_file():
            return str(c)
    raise CshoreError(
        "Julia was not found. Install Julia 1.10 or newer (https://julialang.org/downloads, the juliaup "
        "installer is the easiest), then either restart Python/Spyder so the PATH is picked up, set the "
        "environment variable CSHORE_JULIA to the full path of the julia executable, or pass julia=\"...\".")


def find_repo(repo=None):
    """Return the folder of the CSHORE Julia package: the argument, CSHORE_REPO, two folders above this file."""
    tried = []
    for label, choice in (("repo=", repo), ("CSHORE_REPO", os.environ.get("CSHORE_REPO")),
                          ("default", HERE.parent.parent)):
        if not choice:
            continue
        p = Path(choice).expanduser().resolve()
        tried.append(f"{label} {p}")
        toml = p / "Project.toml"
        if toml.is_file() and re.search(r'^name\s*=\s*"CSHORE"', toml.read_text(errors="replace"), re.M):
            return p
        if label != "default":
            raise CshoreError(f"{label} {p} is not the CSHORE repository (no Project.toml naming CSHORE there).")
    raise CshoreError("The CSHORE repository was not found (" + "; ".join(tried) + "). Set the environment "
                      "variable CSHORE_REPO to the folder that holds the model's Project.toml, or pass repo=\"...\".")


_SETUP_OK = {}


def check_setup(julia=None, repo=None, instantiate=False, verbose=True):
    """Check that Julia starts and CSHORE loads; return a dict (julia, repo, cshore_version, julia_version).
    instantiate=True first runs `Pkg.instantiate()`."""
    jl, rp = find_julia(julia), find_repo(repo)
    key = (jl, str(rp))
    if key in _SETUP_OK and not instantiate:
        return _SETUP_OK[key]
    if instantiate:
        if verbose:
            print("Installing the model's Julia dependencies (once; a few minutes) ...")
        p = subprocess.run([jl, f"--project={rp}", "-e", "using Pkg; Pkg.instantiate()"],
                           capture_output=True, text=True)
        if p.returncode != 0:
            raise CshoreError("Pkg.instantiate() failed:\n" + _tail(p.stdout + p.stderr, 25))
    if verbose:
        print("Checking Julia and CSHORE (the first time precompiles: one to a few minutes) ...", flush=True)
    code = 'using CSHORE; print("CSHORE_OK ", pkgversion(CSHORE), " julia ", VERSION)'
    try:
        p = subprocess.run([jl, f"--project={rp}", "--startup-file=no", "-e", code],
                           capture_output=True, text=True, timeout=1800)
    except OSError as err:
        raise CshoreError(f"Julia could not be started ({jl}): {err}") from err
    out = p.stdout + p.stderr
    m = re.search(r"CSHORE_OK (\S+) julia (\S+)", out)
    if p.returncode != 0 or not m:
        raise CshoreError(_setup_hint(out, jl, rp) or
                          f"Julia started but the CSHORE package did not load:\n{_tail(out, 25)}",
                          log_tail=_tail(out, 40))
    info = {"julia": jl, "repo": str(rp), "cshore_version": m.group(1), "julia_version": m.group(2)}
    _SETUP_OK[key] = info
    if verbose:
        print(f"  Julia {info['julia_version']} at {jl}\n  CSHORE {info['cshore_version']} at {rp}")
    return info


def _setup_hint(log, jl, rp):
    """A plain-language explanation of the usual installation problems, or ''."""
    if re.search(r"is required but does not seem to be installed|Package \w+ not found|"
                 r"not installed properly|Pkg\.instantiate\(\)", log):
        return ("The model's Julia dependencies are not installed yet. Run this once in a terminal "
                f"(a few minutes), then try again:\n    {jl} --project={rp} -e 'using Pkg; Pkg.instantiate()'\n"
                "or call cshore_py.check_setup(instantiate=True).")
    return ""


def _tail(text, n=30):
    lines = [ln for ln in text.splitlines() if ln.strip()]
    return "\n".join(lines[-n:])


def _vector(name, v, n=None, finite=True):
    """Convert to a 1-D float array."""
    try:
        a = np.atleast_1d(np.asarray(v, dtype=float))
    except (TypeError, ValueError) as err:
        raise ValueError(f"{name}: expected numbers, got {type(v).__name__} ({err})") from None
    if a.ndim != 1:
        raise ValueError(f"{name}: expected a 1-D array, got shape {a.shape}")
    if n is not None:
        if a.size == 1 and n > 1:
            a = np.full(n, float(a[0]))
        elif a.size != n:
            raise ValueError(f"{name}: has {a.size} values but {n} are needed (one per "
                             f"{'profile point' if name.startswith(('z', 'friction', 'hardbottom')) else 'time'})")
    if finite and not np.all(np.isfinite(a)):
        bad = np.flatnonzero(~np.isfinite(a))
        raise ValueError(f"{name}: contains NaN or infinite values (first at index {bad[0]}, {bad.size} in all). "
                         "Fill or remove the gaps before running.")
    return a


def _increasing(name, a, what):
    d = np.diff(a)
    if np.any(d <= 0):
        i = int(np.flatnonzero(d <= 0)[0])
        raise ValueError(f"{name} must increase strictly ({what}); it does not at index {i + 1}: "
                         f"{name}[{i}] = {a[i]:g}, {name}[{i + 1}] = {a[i + 1]:g}")


def new_case(x, z, time, hrms, tp, swl=0.0, wangle=0.0, *, mode="cshore_f", dx=1.0, friction=None,
             sediment=None, hardbottom_z=None, hardbottom=None, allow_unbounded=False, options=None,
             breaking=None, wsetup=None, t_end=None, title="", **blocks):
    """Describe one CSHORE run. Returns a plain dict; nothing is written.

    x, z        initial profile (m); x increases landward, z positive up; the first point is the offshore boundary.
    time        edges of the forcing windows (s), starting at 0; N times = N-1 windows.
    hrms, tp    wave height (m) and peak period (s) at the offshore boundary, per time or one number.
    swl         still-water level (m), per time or one number.
    wangle      wave angle (degrees from shore-normal); non-zero sets options iangle = 1.
    mode        "cshore_f" (default: reproduces cshore.f) or "extended".
    dx          grid spacing (m); mode "extended" refines the beach face to 0.1 m unless grid=dict(dx_fine=0.0).
    friction    required: bed friction factor, one number or one per profile point.
    sediment    dict with at least d50 (m); None = fixed bed. Keys: d50 sg porosity shield blp tanphi effb efff bedlm slp slpot wf.
    hardbottom_z  level (m) the bed never erodes below.
    hardbottom    one elevation per profile point (-inf or NaN = no floor); with hardbottom_z the higher applies.
    allow_unbounded  True = movable bed with no erosion bound (else hardbottom_z, hardbottom or thermal is needed).
    options     dict of [options] flags, e.g. dict(iroll=1, iover=1); the feature blocks set their own flags.
    breaking    dict(gamma=0.78); method / delay need mode "extended".
    wsetup      imposed wave setup at the boundary (m), per time; default: computed.
    t_end       end of the last window, laboratory input (options ilab = 1) only.

    Feature blocks (keyword = dict); (E) = needs mode="extended"
    grid=dict(dx_fine=0.1, refine_z0=-1.0, refine_z1=4.0, refine_margin_landward=10.0)   (E) fine band
    slopes=dict(tanphi_dry=1.0, wet_face_repose=True, creep=dict(D_base=0.01))            (E) slope failure
    multifraction=dict(grain_sizes=[...], initial_fractions=[...], transport_formula="size_adaptive",
                       fractions=<npoints x nclasses array>)                              (E) several sizes
    wave_nonlinearity=dict(skewness=1.0, asymmetry=0.0)                                   (E) wave shape
    face_reflect=dict(kr_max=0.95, slope_thresh=0.5)                                      (E)
    thermal=dict(time=..., T_air=..., T_water=..., snow_depth=..., T_init=-5.0, moisture=0.35, ...)   (E)
    wind=dict(time=..., w10=..., wangle=..., windcd=...)       surf-zone wind stress (cshore.f IWIND)
    aeolian=dict(z_contour=2.5, ...)                                                      (E) needs wind
    groundwater=dict(K=5e-4, ne=0.3, D=5.0, gw_eta_landward=2.6)                          (E) beach water table
    porous=dict(x=..., z_bottom=..., porosity=0.4, stone_diameter=0.05)   stone / porous layer (IPERM)
    vegetation=dict(iveg=1, x_start=.., x_end=.., vegn=.., vegb=.., vegd=.., vegcd=1.0)   vegetation drag
    tidal=dict(time=..., detady=..., dswldt=...)               alongshore water-level gradient (ITIDE)
    current=dict(time=..., vbc=...)                                                       (E)
    overtopping=dict(rcrest=..., rwh=0.02) ; limiters=..., numerics=..., solver=...,
    transport=..., hydrodynamics=..., windshear=...   further model settings by name.

    Raises ValueError, or CshoreRefusal for an extended-only setting in the default mode.
    """
    x = _vector("x", x)
    if x.size < 3:
        raise ValueError(f"x: a profile needs at least 3 points, got {x.size}")
    _increasing("x", x, "cross-shore distance, offshore to onshore")
    z = _vector("z", z, x.size)
    time = _vector("time", time)
    if time.size < 2:
        raise ValueError("time: at least 2 values are needed (the edges of one forcing window)")
    _increasing("time", time, "seconds from the start of the run")
    n = time.size
    case = {
        "title": str(title), "mode": mode, "allow_unbounded": bool(allow_unbounded),
        "x": x, "z": z, "time": time,
        "hrms": _vector("hrms", hrms, n), "tp": _vector("tp", tp, n),
        "swl": _vector("swl", swl, n), "wangle": _vector("wangle", wangle, n),
        "wsetup": None if wsetup is None else _vector("wsetup", wsetup, n),
        "t_end": None if t_end is None else float(t_end),
        "friction": None if friction is None else (
            float(friction) if np.ndim(friction) == 0 else _vector("friction", friction, x.size)),
        "hardbottom_z": None if hardbottom_z is None else float(hardbottom_z),
        "hardbottom": None if hardbottom is None else _vector("hardbottom", hardbottom, x.size, finite=False),
        "options": dict(options or {}),
        "grid": {"dx": float(dx)},
        "sediment": None if sediment is None else dict(sediment),
        "breaking": dict(breaking or {}),
    }
    for name, block in blocks.items():
        if name == "grid":
            case["grid"].update(block or {})
            continue
        if name not in SECTION_KEYS:
            low = name.lower()
            if low in REMOVED:
                raise ValueError(f"new_case: {name!r} is not available: {REMOVED[low]}.")
            raise ValueError(f"new_case: unknown feature block {name!r}." + _suggest(name, SECTION_KEYS) +
                             " Blocks: " + ", ".join(sorted(SECTION_KEYS)) + ".")
        if block is None:
            continue
        if not isinstance(block, dict):
            raise ValueError(f"new_case: {name}= must be a dict of settings, got {type(block).__name__}")
        case[name] = dict(block)
    check_case(case)
    return case


def set_option(case, dotted, value):
    """Return a checked copy of `case` with one setting changed: set_option(case, "sediment.effb", 0.01).
    Top-level keys have no dot ("mode"); "bathymetry.friction" / "bathymetry.hardbottom_z" are accepted."""
    new = copy.deepcopy(case)
    if "." not in dotted:
        top = ("mode", "allow_unbounded", "hardbottom_z", "friction", "t_end", "title")
        if dotted not in top:
            raise ValueError(f"set_option: {dotted!r} is not a top-level setting ({', '.join(top)}); "
                             "other settings are written \"section.key\".")
        new[dotted] = value
    else:
        section, key = dotted.split(".", 1)
        if section == "bathymetry" and key in ("friction", "hardbottom_z"):
            new[key] = value
        elif section == "slopes" and key.startswith("creep."):
            new.setdefault("slopes", {}).setdefault("creep", {})[key[6:]] = value
        elif section in ("options", "grid", "sediment", "breaking") or section in SECTION_KEYS:
            if new.get(section) is None:
                new[section] = {}
            new[section][key] = value
        else:
            raise ValueError(f"set_option: unknown section {section!r}." +
                             _suggest(section, ["options", "sediment", "breaking"] + list(SECTION_KEYS)))
    check_case(new)
    return new


def _check_keys(section, block, known):
    for key in block:
        if key in known:
            continue
        low = key.lower()
        if low in REMOVED:
            raise ValueError(f"[{section}] {key}: {REMOVED[low]}.")
        raise ValueError(f"[{section}] has no setting {key!r}." + _suggest(key, known) +
                         f" Settings of [{section}]: {', '.join(known)}.")


def _extended_requests(case):
    """Settings in `case` that cshore.f does not have (the model re-checks)."""
    bad = []
    opts = case.get("options", {})
    for flag in EXTENDED_FLAGS:
        if int(opts.get(flag, 0)) != 0:
            bad.append(f"options {flag} = {opts[flag]}")
    grid = case.get("grid", {})
    if float(grid.get("dx_fine", 0.0) or 0.0) > 0:
        bad.append(f"grid dx_fine = {grid['dx_fine']} (a fine grid band; cshore.f has a uniform grid)")
    for k in ("refine_x0", "refine_x1", "refine_z0", "refine_z1"):
        if k in grid:
            bad.append(f"grid {k} (a fine grid band; cshore.f has a uniform grid)")
    mf = case.get("multifraction")
    if mf:
        ng = len(np.atleast_1d(mf.get("grain_sizes", [0])))
        if ng > 1:
            bad.append(f"multifraction grain_sizes ({ng} grain sizes; cshore.f transports one)")
        if mf.get("transport_formula", "original") != "original":
            bad.append(f"multifraction transport_formula = \"{mf['transport_formula']}\" (cshore.f: \"original\")")
        if mf.get("use_hiding_exposure", False):
            bad.append("multifraction use_hiding_exposure = true")
        if mf.get("use_size_dependent_shields", False):
            bad.append("multifraction use_size_dependent_shields = true (cshore.f: one constant Shields number)")
        if int(mf.get("n_face_flux_smooth", 0)) != 0:
            bad.append("multifraction n_face_flux_smooth (cshore.f: 0)")
    for name, what in EXTENDED_SECTIONS.items():
        if case.get(name) is not None:
            bad.append(f"{name} ({what})")
    sl = case.get("slopes") or {}
    if float(sl.get("tanphi_dry", 0.0)) != 0.0:
        bad.append(f"slopes tanphi_dry = {sl['tanphi_dry']} (dry slope failure; cshore.f has none)")
    for k in ("wet_face_repose", "underwater"):
        if sl.get(k, False):
            bad.append(f"slopes {k} = true (slope failure / avalanching; cshore.f has none)")
    if sl.get("creep"):
        bad.append("slopes creep (hillslope creep)")
    br = case.get("breaking") or {}
    if br.get("method", "constant") != "constant":
        bad.append(f"breaking method = \"{br['method']}\" (cshore.f: a constant breaker ratio gamma)")
    if float(br.get("delay", 0.0)) != 0.0:
        bad.append("breaking delay")
    sed = case.get("sediment") or {}
    if float(sed.get("washload_d", 0.0)) != 0.0:
        bad.append("sediment washload_d")
    lim = case.get("limiters") or {}
    if "dzb" in lim and np.isfinite(float(lim["dzb"])):
        bad.append(f"limiters dzb = {lim['dzb']} (cshore.f: no bed-change limit)")
    if lim.get("dzb_mode", "clip") != "clip":
        bad.append("limiters dzb_mode = \"dt\"")
    for k, f in (("min_substep_s", 0.0), ("max_substep_s", float("inf"))):
        if k in lim and float(lim[k]) != f:
            bad.append(f"limiters {k} = {lim[k]}")
    if lim.get("seaward_sediment", "open") != "open":
        bad.append(f"limiters seaward_sediment = \"{lim['seaward_sediment']}\" (cshore.f: \"open\")")
    if lim.get("landward_sediment", "closed") != "closed":
        bad.append("limiters landward_sediment = \"open\"")
    if (case.get("bathymetry") or {}).get("friction_model", "constant") != "constant":
        bad.append("bathymetry friction_model (cshore.f: a constant friction factor)")
    if (case.get("vegetation") or {}).get("root_binding", False):
        bad.append("vegetation root_binding = true")
    ws = case.get("wsetup")
    if ws is not None and np.any(np.asarray(ws) != 0) and int(opts.get("ilab", 0)) != 1:
        bad.append("wsetup (an imposed setup; cshore.f computes it in a field run)")
    if "windcd" in (case.get("wind") or {}):
        bad.append("wind windcd (cshore.f computes the drag coefficient)")
    return bad


def check_case(case):
    """Check a case dict; raise ValueError / CshoreRefusal."""
    mode = case.get("mode", "cshore_f")
    if mode not in MODES:
        hint = _suggest(str(mode), MODES)
        raise ValueError(f"mode = {mode!r}: must be \"cshore_f\" (default; reproduces cshore.f) or "
                         f"\"extended\" (the Julia extensions).{hint}")
    x, z, t = case["x"], case["z"], case["time"]
    opts = case.get("options", {})

    for flag, val in opts.items():
        if flag not in OPTION_FLAGS:
            low = flag.lower()
            if low in REMOVED:
                raise ValueError(f"options {flag}: {REMOVED[low]}.")
            raise ValueError(f"options has no flag {flag!r}." + _suggest(flag, OPTION_FLAGS))
        try:
            ok = float(val) == int(val) and int(val) in OPTION_FLAGS[flag]
        except (TypeError, ValueError):
            ok = False
        if not ok:
            extra = ""
            if flag == "iasym" and val == 2:
                extra = " (the Stokes wave shape was removed; iasym = 1 is Ruessink et al. 2012)"
            if flag == "iprofl" and val == 2:
                extra = " (dike erosion needs a cshore.f infile)"
            raise ValueError(f"options {flag} = {val!r} is not allowed; allowed: "
                             f"{', '.join(str(v) for v in OPTION_FLAGS[flag])}{extra}")

    if t[0] != 0.0:
        raise ValueError(f"time must start at 0 (seconds from the start of the run); it starts at {t[0]:g}. "
                         "Subtract the first value: time = time - time[0].")
    if np.any(case["hrms"] < 0):
        raise ValueError("hrms: wave heights cannot be negative")
    if np.any(case["tp"] <= 0):
        raise ValueError("tp: wave periods must be > 0 s (also in calm windows; use hrms = 0 for no waves)")
    if np.any(case["tp"] > 30) or np.any(case["hrms"] > 15):
        warnings.warn("hrms above 15 m or tp above 30 s: check the units (metres, seconds).", stacklevel=3)
    if np.any(np.abs(case["wangle"]) >= 90):
        raise ValueError("wangle: wave angles are degrees from shore-normal and must be within -90..90")
    if np.any(case["wangle"] != 0) and int(opts.get("iangle", 1)) == 0:
        raise ValueError("wangle is not zero but options iangle = 0 switches oblique waves off. "
                         "Remove iangle from options (it is then set to 1) or set the angles to 0.")
    if case.get("t_end") is not None and int(opts.get("ilab", 0)) != 1:
        raise ValueError("t_end is for laboratory input (options ilab = 1) only. In a field run the last time "
                         "in `time` is the end of the run.")

    depth0 = case["swl"] - z[0]
    if np.any(depth0 <= 0):
        raise ValueError(f"The offshore end of the profile (z[0] = {z[0]:g} m) is above the water level "
                         f"(lowest swl = {case['swl'].min():g} m). x must increase LANDWARD and the first point "
                         "must be under water: reverse the profile (x = x.max() - x[::-1]; z = z[::-1]) or "
                         "check the datum.")
    if np.any(case["hrms"] > 0.8 * depth0):
        i = int(np.argmax(case["hrms"] / depth0))
        warnings.warn(f"The waves break at the offshore boundary (hrms {case['hrms'][i]:.2f} m in "
                      f"{depth0[i]:.2f} m of water). Start the profile in deeper water (depth > ~3 Hrms) "
                      "or the boundary affects the result.", stacklevel=3)
    if z.max() <= case["swl"].max():
        warnings.warn("The whole profile is under water at the highest water level; the model then treats "
                      "the landward end as overtopped.", stacklevel=3)
    dx = float(case["grid"].get("dx", 0.0))
    if not dx > 0:
        raise ValueError(f"dx = {dx!r}: the grid spacing must be > 0 m")
    if mode == "cshore_f" and (x[-1] - x[0]) / dx > 20000:
        raise ValueError(f"dx = {dx:g} m over a {x[-1] - x[0]:g} m profile gives more than 20000 nodes. "
                         "Use a larger dx (extended mode refines the beach face by itself).")
    _check_keys("grid", case["grid"], SECTION_KEYS["grid"])

    fr = case.get("friction")
    if fr is None:
        raise ValueError("friction is required (the model does not guess it): friction=0.002 is cshore.f's "
                         "smooth-bed value, 0.015 a common sandy-beach value, about 0.1 a gravel beach.")
    if np.any(np.asarray(fr) <= 0) or np.any(np.asarray(fr) > 1):
        raise ValueError("friction must be a friction factor between 0 and 1 (typically 0.002 to 0.15)")
    sed = case.get("sediment")
    morph = sed is not None and int(opts.get("iprofl", 1)) != 0
    if sed is not None:
        _check_keys("sediment", sed, SECTION_KEYS["sediment"])
        if "d50" not in sed:
            raise ValueError("sediment needs d50 (median grain size in METRES, e.g. d50=0.3e-3 for 0.3 mm)")
        if not 1e-6 < float(sed["d50"]) <= 0.1:
            raise ValueError(f"sediment d50 = {sed['d50']!r} m is not a grain size the model takes "
                             "(1e-6 to 0.1 m). d50 is in METRES: 0.3 mm sand is 0.3e-3.")
        for k in ("effb", "efff", "slp", "blp", "tanphi"):
            if k in sed and not float(sed[k]) > 0:
                raise ValueError(f"sediment {k} = {sed[k]!r} must be > 0")
    elif int(opts.get("iprofl", 0)) != 0:
        raise ValueError("options iprofl = 1 (movable bed) needs sediment=dict(d50=...). "
                         "Leave sediment out for a fixed bed.")
    hb = case.get("hardbottom")
    if hb is not None and np.any(hb[np.isfinite(hb)] > z[np.isfinite(hb)] + 1e-9):
        i = int(np.flatnonzero(np.isfinite(hb) & (hb > z + 1e-9))[0])
        raise ValueError(f"hardbottom is above the bed at x = {x[i]:g} m ({hb[i]:g} > {z[i]:g}). The hard "
                         "bottom is the surface the bed cannot erode below; where a structure is exposed "
                         "give it the bed elevation itself.")
    if case.get("hardbottom_z") is not None and case["hardbottom_z"] >= z.max():
        raise ValueError(f"hardbottom_z = {case['hardbottom_z']:g} m is above the whole profile; "
                         "it is the level the bed never erodes below (a number below the bed).")
    bounded = (case.get("hardbottom_z") is not None or hb is not None or case.get("thermal") is not None
               or case.get("porous") is not None)
    if morph and not bounded and not case.get("allow_unbounded", False):
        raise ValueError(
            "A movable bed needs an erosion bound. Give one of:\n"
            "    hardbottom_z=<level in m>   a level the bed never erodes below (e.g. a few metres under the "
            "deepest point: nothing changes unless the bed gets there)\n"
            "    hardbottom=<array>          a structure or rock surface, one elevation per profile point\n"
            "    thermal=dict(...)           frozen ground is the bound (mode \"extended\")\n"
            "    allow_unbounded=True        no bound at all, as the original cshore.f runs")

    _check_keys("breaking", case.get("breaking", {}), SECTION_KEYS["breaking"])
    gam = float(case.get("breaking", {}).get("gamma", 0.78))
    if not 0.2 <= gam <= 1.5:
        raise ValueError(f"breaking gamma = {gam:g}: the breaker ratio is normally 0.5 to 1.0")

    for name, known in SECTION_KEYS.items():
        block = case.get(name)
        if block is None or name == "grid" or known is None:
            continue
        _check_keys(name, block, known)

    mf = case.get("multifraction")
    if mf:
        if "grain_sizes" not in mf:
            raise ValueError("multifraction needs grain_sizes (metres), e.g. [0.2e-3, 0.5e-3, 2e-3]")
        gs = _vector("multifraction grain_sizes", mf["grain_sizes"])
        if np.any(gs <= 1e-6) or np.any(gs > 0.5):
            raise ValueError("multifraction grain_sizes are in METRES (0.2 mm = 0.2e-3)")
        fr0 = _vector("multifraction initial_fractions", mf.get("initial_fractions", np.full(gs.size, 1 / gs.size)))
        if fr0.size != gs.size:
            raise ValueError(f"multifraction initial_fractions has {fr0.size} values for {gs.size} grain sizes")
        if abs(fr0.sum() - 1.0) > 1e-6 or np.any(fr0 < 0):
            raise ValueError(f"multifraction initial_fractions must be >= 0 and sum to 1 (they sum to {fr0.sum():g})")
        if mf.get("transport_formula", "original") not in ("original", "size_adaptive", "soulsby_vanrijn"):
            raise ValueError(f"multifraction transport_formula = {mf['transport_formula']!r}: choose "
                             "\"original\", \"size_adaptive\" or \"soulsby_vanrijn\"")
        if "fractions" in mf:
            fa = np.asarray(mf["fractions"], dtype=float)
            if fa.shape != (x.size, gs.size):
                raise ValueError(f"multifraction fractions must have shape (profile points, grain sizes) = "
                                 f"({x.size}, {gs.size}); got {fa.shape}")
            if not np.all(np.isfinite(fa)) or np.any(np.abs(fa.sum(axis=1) - 1) > 1e-6):
                raise ValueError("multifraction fractions: every row must be finite and sum to 1")
        if np.any(gs >= 2e-3) and mf.get("transport_formula", "original") == "original" and gs.size > 1:
            warnings.warn("grain sizes of 2 mm and more with transport_formula = \"original\": gravel classes "
                          "use cshore.f's stone/gravel bedload only under transport_formula = \"size_adaptive\".",
                          stacklevel=3)

    th = case.get("thermal")
    if th is not None:
        for k in ("time", "T_air", "T_water"):
            if k not in th:
                raise ValueError("thermal needs the series time (s), T_air and T_water (deg C); "
                                 f"{k!r} is missing")
        tt = _vector("thermal time", th["time"])
        _increasing("thermal time", tt, "seconds")
        for k in ("T_air", "T_water", "snow_depth"):
            if k in th:
                _vector(f"thermal {k}", th[k], tt.size)
        if tt[0] > t[0] or tt[-1] < t[-1]:
            raise ValueError(f"thermal time ({tt[0]:g}..{tt[-1]:g} s) must cover the run ({t[0]:g}..{t[-1]:g} s)")

    wind = case.get("wind")
    if wind is not None:
        for k in ("time", "w10"):
            if k not in wind:
                raise ValueError(f"wind needs time (s) and w10 (m/s); {k!r} is missing")
        wt = _vector("wind time", wind["time"])
        _increasing("wind time", wt, "seconds")
        for k in ("w10", "wangle", "windcd"):
            if k in wind:
                _vector(f"wind {k}", wind[k], wt.size)
    if case.get("aeolian") is not None and wind is None:
        raise ValueError("aeolian transport needs the wind: add wind=dict(time=..., w10=..., wangle=...)")
    if case.get("windshear") is not None and case.get("aeolian") is None:
        raise ValueError("windshear only modifies the aeolian transport: add aeolian=dict(...)")

    por = case.get("porous")
    if por is not None and "x" in por:
        px = _vector("porous x", por["x"])
        _increasing("porous x", px, "metres")
        if "z_bottom" not in por:
            raise ValueError("porous needs z_bottom (the bottom of the stone layer, m) with x")
        _vector("porous z_bottom", por["z_bottom"], px.size)

    veg = case.get("vegetation")
    if veg is not None:
        if "x" in veg:
            vx = _vector("vegetation x", veg["x"])
            _increasing("vegetation x", vx, "metres")
            for k in ("vegn", "vegb", "vegd"):
                if k not in veg:
                    raise ValueError(f"vegetation with x needs the columns vegn, vegb, vegd; {k!r} is missing")
                _vector(f"vegetation {k}", veg[k], vx.size)
        else:
            for k in ("x_start", "x_end", "vegn", "vegb", "vegd"):
                if k not in veg:
                    raise ValueError("vegetation needs either the arrays x, vegn, vegb, vegd or one stand: "
                                     f"x_start, x_end, vegn (stems/m2), vegb (stem width m), vegd (height m); "
                                     f"{k!r} is missing")
        if int(veg.get("iveg", 1)) not in (1, 2, 3):
            raise ValueError("vegetation iveg must be 1, 2 or 3")

    for name, cols in (("tidal", ("time", "detady")), ("current", ("time", "vbc"))):
        blk = case.get(name)
        if blk is not None:
            for k in cols:
                if k not in blk:
                    raise ValueError(f"{name} needs {' and '.join(cols)}; {k!r} is missing")
            bt = _vector(f"{name} time", blk["time"])
            for k in blk:
                if k != "time":
                    _vector(f"{name} {k}", blk[k], bt.size)

    wn = case.get("wave_nonlinearity")
    if wn is not None and wn.get("closure", "ruessink") != "ruessink":
        raise ValueError(f"wave_nonlinearity closure = {wn['closure']!r}: \"ruessink\" (Ruessink et al. 2012) "
                         "is the one wave-shape closure; the others were removed.")

    if mode == "cshore_f":
        bad = _extended_requests(case)
        if bad:
            raise CshoreRefusal(
                "The default mode (mode=\"cshore_f\") reproduces cshore.f, which does not have:\n    " +
                "\n    ".join(bad) +
                "\nTo use these, pass mode=\"extended\" (the Julia extensions with their own defaults); "
                "to stay with cshore.f, remove them.")
    return True


def _toml(v):
    """One Python value as TOML text."""
    if isinstance(v, (bool, np.bool_)):
        return "true" if v else "false"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        f = float(v)
        if np.isnan(f):
            return "nan"
        if np.isinf(f):
            return "inf" if f > 0 else "-inf"
        return repr(f)
    if isinstance(v, str):
        return json.dumps(v)
    if isinstance(v, (list, tuple, np.ndarray)):
        return "[" + ", ".join(_toml(a) for a in np.asarray(v).tolist()) + "]"
    raise ValueError(f"cannot write a value of type {type(v).__name__} to a .cshore file: {v!r}")


def _write_csv(path, header, columns):
    cols = [np.asarray(c, dtype=float) for c in columns]
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        for row in zip(*cols):
            w.writerow([repr(float(a)) for a in row])


def _section(lines, name, block, comment=None, skip=()):
    lines.append("")
    if comment:
        lines.extend("# " + c for c in comment.split("\n"))
    lines.append(f"[{name}]")
    width = max([len(k) for k in block if k not in skip] + [1])
    for k, v in block.items():
        if k in skip or isinstance(v, dict):
            continue
        lines.append(f"{k:<{width}} = {_toml(v)}")


def write_case(case, folder, overwrite=True):
    """Write `case` (from new_case) into `folder`; return the path of case.cshore.

    Files: case.cshore (TOML), bathy.csv (x, z [, friction]), waves.csv (time, hrms, tp, swl, wangle [, wset]) and,
    when used, hardbottom.csv, fractions.csv, climate.csv, wind.csv, porous.csv, veg.csv, tide.csv, current.csv.
    """
    check_case(case)
    folder = Path(folder)
    if folder.exists() and not overwrite and any(folder.iterdir()):
        raise FileExistsError(f"{folder} exists and is not empty (overwrite=False)")
    folder.mkdir(parents=True, exist_ok=True)

    x, z, t = case["x"], case["z"], case["time"]
    opts = dict(case.get("options", {}))
    sed = case.get("sediment")
    mode = case.get("mode", "cshore_f")

    opts.setdefault("iprofl", 1 if sed is not None else 0)
    if np.any(case["wangle"] != 0):
        opts.setdefault("iangle", 1)
    present = {"ithermal": "thermal", "iaeolian": "aeolian", "igroundwater": "groundwater", "iwindshear": "windshear", "iperm": "porous",
               "iasym": "wave_nonlinearity", "iface_reflect": "face_reflect", "itide": "tidal",
               "icurrent": "current", "iwind": "wind"}
    for flag, name in present.items():
        if case.get(name) is not None:
            opts.setdefault(flag, 1)
    if case.get("vegetation") is not None:
        opts.setdefault("iveg", int(case["vegetation"].get("iveg", 1)))
    if (case.get("slopes") or {}).get("creep"):
        opts.setdefault("icreep", 1)
    if case.get("hardbottom") is not None:
        opts.setdefault("isedav", 1)

    L = []
    L.append(f"# CSHORE case{': ' + case['title'] if case.get('title') else ''}")
    L.append("# Written by cshore_py.write_case. Paths are relative to this file. Units: m, s, degrees.")
    L.append("# Run it:  python -c \"import cshore_py; cshore_py.run('.')\"   or, in Julia,")
    L.append("#          run_simulation!(read_cshorejl(\"case.cshore\"); outfile = \"output.nc\")")
    L.append("")
    L.append("# The mode: \"cshore_f\" reproduces the original cshore.f (only its own inputs are accepted);")
    L.append("# \"extended\" is the Julia model with its extensions. This key must stay above the first [section].")
    L.append(f"mode = {_toml(mode)}")
    if case.get("allow_unbounded"):
        L.append("allow_unbounded = true   # a movable bed with no erosion bound, as cshore.f runs")

    _section(L, "options", opts,
             "The switchboard: a flag turns a process on, its own section says how.\n"
             "iprofl 1 = movable bed, 0 = fixed bed; iroll roller; iangle oblique waves; iover swash zone.")

    _section(L, "grid", case["grid"],
             "dx = grid spacing (m)." + (" The extended model refines the beach face to 0.1 m unless dx_fine = 0."
                                         if mode == "extended" else " cshore.f runs on this uniform grid."))

    fr = case["friction"]
    bathy = {"file": "bathy.csv"}
    if np.ndim(fr) == 0:
        bathy["friction"] = float(fr)
        _write_csv(folder / "bathy.csv", ["x", "z"], [x, z])
    else:
        _write_csv(folder / "bathy.csv", ["x", "z", "friction"], [x, z, fr])
    if case.get("hardbottom_z") is not None:
        bathy["hardbottom_z"] = case["hardbottom_z"]
    if case.get("hardbottom") is not None:
        hb = np.where(np.isfinite(case["hardbottom"]), case["hardbottom"], -1.0e4)
        np.savetxt(folder / "hardbottom.csv", hb, fmt="%.6f")
        bathy["hardbottom_file"] = "hardbottom.csv"
    for k in ("friction_model", "ks_factor", "fw_max"):
        if k in (case.get("bathymetry") or {}):
            bathy[k] = case["bathymetry"][k]
    _section(L, "bathymetry", bathy,
             "bathy.csv: x (m, increasing landward), z (m, positive up)" +
             ("" if np.ndim(fr) == 0 else ", friction factor per point") +
             ".\nhardbottom_z / hardbottom_file: the erosion bound (the bed never erodes below it).")

    if sed is not None:
        _section(L, "sediment", sed,
                 "d50 in metres. effb / efff: suspension efficiencies of breaking and friction; slp: suspended-load\n"
                 "parameter; blp: bedload parameter; tanphi: tangent of the friction angle. Unset = cshore.f values.")
    if case.get("breaking"):
        _section(L, "breaking", case["breaking"], "gamma = breaker ratio")

    header = ["time", "hrms", "tp", "swl", "wangle"]
    cols = [t, case["hrms"], case["tp"], case["swl"], case["wangle"]]
    if case.get("wsetup") is not None:
        header.append("wset")
        cols.append(case["wsetup"])
    _write_csv(folder / "waves.csv", header, cols)
    bnd = {"bc_file": "waves.csv"}
    if case.get("t_end") is not None:
        bnd["t_end"] = case["t_end"]
    wind = case.get("wind")
    if wind is not None:
        wt = np.asarray(wind["time"], dtype=float)
        wh, wc = ["time", "w10", "wangle"], [wt, _vector("w10", wind["w10"], wt.size),
                                              _vector("wangle", wind.get("wangle", 0.0), wt.size)]
        if "windcd" in wind:
            wh.append("windcd")
            wc.append(_vector("windcd", wind["windcd"], wt.size))
        _write_csv(folder / "wind.csv", wh, wc)
        bnd["wind_file"] = "wind.csv"
    _section(L, "boundary", bnd,
             "waves.csv: time (s), hrms (m), tp (s), swl (m), wangle (deg from shore-normal). The rows are the\n"
             "edges of the forcing windows." +
             ("\nwind.csv: time (s), w10 (m/s), wangle (deg, direction blown TO, 0 = onshore)" if wind is not None else ""))

    mf = case.get("multifraction")
    if mf:
        blk = {k: v for k, v in mf.items() if k != "fractions"}
        blk.setdefault("initial_fractions", list(np.full(len(mf["grain_sizes"]), 1.0 / len(mf["grain_sizes"]))))
        if "fractions" in mf:
            fa = np.asarray(mf["fractions"], dtype=float)
            _write_csv(folder / "fractions.csv", [f"f{k + 1}" for k in range(fa.shape[1])], list(fa.T))
            blk["fractions_file"] = "fractions.csv"
        _section(L, "multifraction", blk,
                 "Several grain sizes (m) and their initial mass fractions. transport_formula \"size_adaptive\"\n"
                 "moves sand classes as suspended + bedload and classes >= 2 mm as gravel bedload.")

    th = case.get("thermal")
    if th is not None:
        tt = np.asarray(th["time"], dtype=float)
        hdr, cl = ["time", "T_air", "T_water"], [tt, _vector("T_air", th["T_air"], tt.size),
                                                  _vector("T_water", th["T_water"], tt.size)]
        if "snow_depth" in th:
            hdr.append("snow_depth")
            cl.append(_vector("snow_depth", th["snow_depth"], tt.size))
        _write_csv(folder / "climate.csv", hdr, cl)
        blk = {k: v for k, v in th.items() if k not in ("time", "T_air", "T_water", "snow_depth")}
        blk["thermal_bc_file"] = "climate.csv"
        _section(L, "thermal", blk,
                 "Permafrost: each node has a ground column of nz cells of dz (m). Dry ground feels T_air, ground\n"
                 "under water feels T_water. Only thawed ground can erode: the thaw front is the erosion bound.\n"
                 "climate.csv: time (s), T_air (deg C), T_water (deg C) [, snow_depth (m)]")

    por = case.get("porous")
    if por is not None:
        blk = {k: v for k, v in por.items() if k not in ("x", "z_bottom")}
        if "x" in por:
            _write_csv(folder / "porous.csv", ["x", "z_bottom"], [por["x"], por["z_bottom"]])
            blk["porous_file"] = "porous.csv"
        _section(L, "porous", blk,
                 "A porous (stone / gravel) layer between the bed and z_bottom (cshore.f IPERM = 1).\n"
                 "porous.csv: x (m), z_bottom (m)")

    veg = case.get("vegetation")
    if veg is not None:
        blk = {k: v for k, v in veg.items() if k not in ("iveg", "x", "vegn", "vegb", "vegd", "vegh")}
        if "x" in veg:
            vx = np.asarray(veg["x"], dtype=float)
            hdr, cl = ["x", "vegn", "vegb", "vegd"], [vx] + [_vector(k, veg[k], vx.size) for k in ("vegn", "vegb", "vegd")]
            if "vegh" in veg:
                hdr.append("vegh")
                cl.append(_vector("vegh", veg["vegh"], vx.size))
            _write_csv(folder / "veg.csv", hdr, cl)
            blk["veg_file"] = "veg.csv"
        else:
            for k in ("vegn", "vegb", "vegd", "vegh"):
                if k in veg:
                    blk[k] = veg[k]
        _section(L, "vegetation", blk,
                 "Vegetation drag (cshore.f IVEG): vegn stems/m2, vegb stem width (m), vegd stem height (m),\n"
                 "vegcd drag coefficient; the stand lies between x_start and x_end (or is given per x in veg.csv).")

    for name, fname, cols_, comment in (
            ("tidal", "tide.csv", ("time", "detady", "dswldt"),
             "tide.csv: time (s), detady (alongshore water-surface slope) [, dswldt (m/s)] (cshore.f ITIDE)"),
            ("current", "current.csv", ("time", "vbc"), "current.csv: time (s), vbc (m/s) imposed alongshore current")):
        blk = case.get(name)
        if blk is not None:
            have = [c for c in cols_ if c in blk]
            _write_csv(folder / fname, have, [blk[c] for c in have])
            _section(L, name, {"file": fname}, comment)

    simple = (("wave_nonlinearity", "Wave shape (Ruessink et al. 2012): skewness / asymmetry coefficients of the bedload"),
              ("face_reflect", "Wave reflection at a steep face"),
              ("aeolian", "Wind-blown sand (needs the wind in [boundary])"),
              ("windshear", "Topographic wind shear on the aeolian transport"),
              ("groundwater", "Beach water table and surface moisture: K hydraulic conductivity (m/s), ne drainable\n"
                              "porosity, D aquifer thickness below datum (m), gw_eta_landward fixed inland level (m;\n"
                              "left out = closed landward edge)"),
              ("overtopping", None), ("limiters", None), ("hydrodynamics", None),
              ("transport", None), ("numerics", None), ("solver", None))
    for name, comment in simple:
        if case.get(name):
            _section(L, name, case[name], comment)
    sl = case.get("slopes")
    if sl:
        _section(L, "slopes", sl,
                 "Slope failure: a dry face steeper than tanphi_dry fails at once; faces the waves wash over fail\n"
                 "at min(tanphi, tanphi_dry) when wet_face_repose is true.", skip=("creep",))
        if sl.get("creep"):
            _section(L, "slopes.creep", sl["creep"], "Slow downslope creep (hillslope diffusion)")

    path = folder / "case.cshore"
    path.write_text("\n".join(L) + "\n")
    return path


def _resolve_input(target):
    """A case folder, a .cshore file or a cshore.f infile -> (input file, folder)."""
    p = Path(target).expanduser()
    if p.is_dir():
        f = p / "case.cshore"
        if not f.is_file():
            others = sorted(p.glob("*.cshore"))
            if len(others) == 1:
                f = others[0]
            elif (p / "infile").is_file():
                f = p / "infile"
            else:
                raise CshoreError(f"{p} holds no case.cshore (and not exactly one other .cshore file or an "
                                  "`infile`). Give the input file itself.")
        return f.resolve(), p.resolve()
    if not p.is_file():
        raise CshoreError(f"Input not found: {p}")
    return p.resolve(), p.resolve().parent


def _parse_result(log):
    m = None
    for m in re.finditer(r"^RESULT (.*)$", log, re.M):
        pass
    if m is None:
        return None
    out = {}
    for item in m.group(1).split():
        k, _, v = item.partition("=")
        if k == "out":
            v = m.group(1).split("out=", 1)[1]
        try:
            out[k] = int(v) if re.fullmatch(r"-?\d+", v) else float(v)
        except ValueError:
            out[k] = v
        if k == "out":
            break
    return out


def _julia_error(log):
    m = re.search(r"CSHORE_ERROR_BEGIN\n(.*?)\nCSHORE_ERROR_END", log, re.S)
    return m.group(1).strip() if m else ""


def _julia_warnings(log):
    """The text of Julia `@warn` blocks in a log."""
    out = []
    for m in re.finditer(r"^┌ Warning: (.*?)(?:\n[│└].*?)*$", log, re.M):
        out.append(m.group(1).strip())
    return out


def run(target, *, julia=None, repo=None, mode=None, interval_s=None, snapshots=60, outfile=None,
        composition=True, transport=False, temperature_profile=False, timeout=None, verbose=True,
        threads=1, check_only=False):
    """Run a case through Julia and return a dict describing the run.

    target      a case folder (holding case.cshore), a `.cshore` file, or a cshore.f `infile` (any other file).
    mode        None = what the input says; "extended" / "cshore_f" override it.
    interval_s  seconds between saved profiles; None = about `snapshots` profiles over the run; 0 = every forcing window.
    outfile     NetCDF file to write; default `output.nc` in the input's folder.
    composition, transport, temperature_profile
                optional output: grain-size composition, per-class transport rates, ground-temperature field.
    timeout     seconds; then the Julia process is stopped and CshoreError raised.
    verbose     True = echo the Julia log (always kept in `run.log` beside the output).
    threads     Julia threads (leave at 1).
    check_only  True = only read and validate the input.

    Returns a dict: ok, mode, wall_s (model call), total_s (with Julia's start-up), nsub (morphological sub-steps),
    nodes, nwindows, residual / tol / gross (sediment budget, m3/m; a diagnostic in mode "cshore_f"), outfile, log,
    warnings. Raises CshoreRefusal for an extended-only setting in the default mode, else CshoreError (.log_tail).
    """
    if isinstance(target, dict):
        raise CshoreError("run() takes a folder or a file. Write the case first: "
                          "folder = 'cases/my_case'; write_case(case, folder); run(folder)")
    if mode is not None and mode not in MODES:
        raise ValueError(f"mode = {mode!r}: must be None, \"cshore_f\" or \"extended\"")
    infile, folder = _resolve_input(target)
    jl, rp = find_julia(julia), find_repo(repo)
    if not RUNNER.is_file():
        raise CshoreError(f"The Julia runner is missing: {RUNNER} (it ships beside cshore_py.py)")
    out = Path(outfile).expanduser().resolve() if outfile else folder / "output.nc"
    log_path = out.with_name("run.log") if out.name == "output.nc" else out.with_suffix(".log")
    out.parent.mkdir(parents=True, exist_ok=True)

    cmd = [jl, f"--project={rp}", "--startup-file=no", f"--threads={int(threads)}", str(RUNNER), str(infile),
           "--out", str(out), "--mode", mode or "file",
           "--interval", "auto" if interval_s is None else repr(float(interval_s)),
           "--snapshots", str(int(snapshots)),
           "--composition", "1" if composition else "0", "--transport", "1" if transport else "0",
           "--tprofile", "1" if temperature_profile else "0"]
    if check_only:
        cmd.append("--check")
    if verbose:
        print(f"CSHORE: running {infile}", flush=True)

    t0 = _time.time()
    env = dict(os.environ, JULIA_NUM_THREADS=str(int(threads)))
    with open(log_path, "w") as logf:
        try:
            proc = subprocess.Popen(cmd, stdout=logf, stderr=subprocess.STDOUT, cwd=str(folder), env=env)
        except OSError as err:
            raise CshoreError(f"Julia could not be started ({jl}): {err}") from err
        shown = 0
        try:
            while True:
                done = proc.poll() is not None
                if verbose:
                    with open(log_path, "r", errors="replace") as rf:
                        rf.seek(shown)
                        new = rf.read()
                        shown = rf.tell()
                    new = "\n".join(ln for ln in new.splitlines() if not ln.startswith("RESULT "))
                    if new.strip():
                        print(new, flush=True)
                if done:
                    break
                if timeout is not None and _time.time() - t0 > timeout:
                    proc.kill()
                    proc.wait()
                    raise CshoreError(f"The run was stopped after the timeout of {timeout:g} s ({infile}). "
                                      "Raise timeout=, shorten the run, or use a coarser dx.",
                                      log_tail=_tail(log_path.read_text(errors="replace")), log_file=str(log_path))
                _time.sleep(0.2)
        except KeyboardInterrupt:
            proc.kill()
            proc.wait()
            raise
    total = _time.time() - t0
    log = log_path.read_text(errors="replace")
    res = _parse_result(log)

    if proc.returncode != 0 or res is None:
        msg = _julia_error(log)
        hint = _setup_hint(log, jl, rp)
        tail = _tail(log, 30)
        if hint:
            raise CshoreError(hint, log_tail=tail, log_file=str(log_path))
        if "does not have" in msg and "mode" in msg and "cshore.f" in msg:
            raise CshoreRefusal("The model refused the input:\n" + msg, log_tail=tail, log_file=str(log_path))
        if msg:
            notes = "".join(f"\nmodel warning: {w}" for w in _julia_warnings(log))
            if infile.suffix.lower() not in (".cshore", ".toml"):
                notes += ("\nnote: the file was read as an original cshore.f infile, because its name does not "
                          "end in .cshore")
            raise CshoreError(f"CSHORE stopped with an error ({infile}):\n{msg}{notes}\n(full log: {log_path})",
                              log_tail=tail, log_file=str(log_path))
        raise CshoreError(f"Julia exited with code {proc.returncode} ({infile}). End of the log:\n{tail}\n"
                          f"(full log: {log_path})", log_tail=tail, log_file=str(log_path))

    result = {"ok": True, "input": str(infile), "folder": str(folder), "outfile": str(out), "log": str(log_path),
              "mode": res.get("mode"), "kind": res.get("kind"), "morphodynamic": bool(res.get("morphodynamic", 0)),
              "wall_s": res.get("wall_s", float("nan")), "total_s": round(total, 2), "nsub": res.get("nsub"),
              "nodes": res.get("nodes"), "nwindows": res.get("nwindows"),
              "residual": res.get("residual", float("nan")), "tol": res.get("tol", float("nan")),
              "gross": res.get("gross", float("nan")), "warnings": _julia_warnings(log)}
    if check_only:
        result["outfile"] = None
        return result
    with open(out.with_name(out.stem + "_run.json"), "w") as f:
        json.dump(result, f, indent=1)
    if verbose:
        for w in result["warnings"]:
            print("  model warning:", w)
        bud = ""
        if result["morphodynamic"] and np.isfinite(result["residual"]):
            bud = f", sediment budget residual {result['residual']:.1e} m3/m of {result['gross']:.1f} moved"
        print(f"CSHORE: done, mode {result['mode']}, {result['nodes']} nodes, model {result['wall_s']:.1f} s "
              f"(with Julia start-up {total:.1f} s){bud}\n        output: {out}", flush=True)
    return result


def run_many(targets, workers=3, **run_kwargs):
    """Run several case folders / files, `workers` at a time, each in its own Julia process.
    Returns the result dicts in order; a failed run gives {"ok": False, "error": <message>, "folder": ...}."""
    run_kwargs.setdefault("verbose", False)
    targets = list(targets)

    def one(tg):
        try:
            return run(tg, **run_kwargs)
        except CshoreError as err:
            return {"ok": False, "error": str(err), "folder": str(tg), "input": str(tg)}

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, int(workers))) as pool:
        return list(pool.map(one, targets))


def _sweep_label(v):
    """Folder-name part for one sweep value: numbers as %g (minus as m), text and switches as written."""
    if isinstance(v, (bool, np.bool_)):
        return "true" if v else "false"
    if isinstance(v, (int, float, np.integer, np.floating)):
        return f"{v:g}".replace("-", "m").replace("+", "")
    if isinstance(v, (list, tuple, np.ndarray)):
        return "_".join(_sweep_label(u) for u in v)
    return re.sub(r"[^A-Za-z0-9_.]+", "_", str(v)).strip("_") or "value"


def sweep(case, setting, values, folder, workers=3, **run_kwargs):
    """Run `case` once per value of `setting` ("section.key" as in set_option), in parallel processes.
    Each run gets a sub-folder of `folder` named after the value. Returns a list of dicts
    {"value", "folder", "run" (the run result), "results" (read_results, or None)}."""
    folder = Path(folder)
    key = setting.split(".")[-1]
    names = [f"{key}_{_sweep_label(v)}" for v in values]
    dup = sorted({n for n in names if names.count(n) > 1})
    if dup:
        raise ValueError(f"sweep: values {', '.join(repr(v) for v, n in zip(values, names) if n in dup)} "
                         f"give the same folder name ({', '.join(dup)}); give distinct values")
    subs = []
    for v, name in zip(values, names):
        sub = folder / name
        write_case(set_option(case, setting, v), sub)
        subs.append(sub)
    runs = run_many(subs, workers=workers, **run_kwargs)
    out = []
    for v, sub, r in zip(values, subs, runs):
        out.append({"value": v, "folder": str(sub), "run": r,
                    "results": read_results(sub) if r.get("ok") else None})
    return out


def infile_to_cshore(infile, folder=None, name=None, julia=None, repo=None):
    """Convert a cshore.f infile to `.cshore` with examples/benchmarks/erdc_usace/infile_to_cshore.jl; return its path.
    Writes <name>.cshore, <name>_bathy.csv and <name>_waves.csv in `folder` (default: the infile's folder). Plain cases only;
    otherwise CshoreError says what cannot be expressed."""
    infile = Path(infile).resolve()
    folder = Path(folder).resolve() if folder else infile.parent
    name = name or folder.name
    jl, rp = find_julia(julia), find_repo(repo)
    conv = rp / "examples" / "benchmarks" / "erdc_usace" / "infile_to_cshore.jl"
    if not conv.is_file():
        raise CshoreError(f"The repository has no converter at {conv}")
    if infile.name != "infile" or infile.parent != folder:
        folder.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(infile, folder / "infile")
    code = ("include(ARGS[1]); try; println(\"CONVERTED \", infile_to_cshore(ARGS[2]; dir = ARGS[3])); "
            "catch e; println(\"CSHORE_ERROR_BEGIN\"); println(sprint(showerror, e)); "
            "println(\"CSHORE_ERROR_END\"); exit(1); end")
    p = subprocess.run([jl, f"--project={rp}", "--startup-file=no", "-e", code, str(conv), name, str(folder)],
                       capture_output=True, text=True)
    log = p.stdout + p.stderr
    m = re.search(r"^CONVERTED (.*)$", log, re.M)
    if p.returncode != 0 or not m:
        raise CshoreError("The infile could not be converted: " + (_julia_error(log) or _tail(log, 15)),
                          log_tail=_tail(log))
    return Path(m.group(1).strip())


def _load_netcdf(path):
    """Read a NetCDF-4 (HDF5) file with netCDF4, xarray or h5py -> (arrays, dimension names) per variable."""
    path = str(path)
    errors = []
    try:
        import netCDF4
        with netCDF4.Dataset(path) as ds:
            ds.set_auto_mask(False)
            data = {k: np.array(v[:]) for k, v in ds.variables.items()}
            dims = {k: tuple(v.dimensions) for k, v in ds.variables.items()}
        return data, dims
    except ImportError as err:
        errors.append(f"netCDF4: {err}")
    try:
        import xarray as xr
        with xr.open_dataset(path, decode_times=False, mask_and_scale=False) as ds:
            data = {k: np.array(ds[k].values) for k in ds.variables}
            dims = {k: tuple(ds[k].dims) for k in ds.variables}
        return data, dims
    except ImportError as err:
        errors.append(f"xarray: {err}")
    except ValueError as err:
        errors.append(f"xarray: {err}")
    try:
        import h5py
        data, dims = {}, {}
        with h5py.File(path, "r") as f:
            for k, v in f.items():
                if not isinstance(v, h5py.Dataset):
                    continue
                data[k] = np.array(v[()])
                names = []
                for d in v.dims:
                    names.append(d[0].name.strip("/") if len(d) > 0 else k)
                dims[k] = tuple(names)
        return data, dims
    except ImportError as err:
        errors.append(f"h5py: {err}")
    raise CshoreError("No NetCDF reader is installed. Install one of them, e.g.\n"
                      "    conda install netcdf4      (or: pip install netCDF4)\n"
                      "xarray (with netCDF4 or h5netcdf) and h5py work too. scipy.io.netcdf cannot read "
                      "the model's NetCDF-4 output.\n  " + "\n  ".join(errors))


def _find_output(target):
    p = Path(target).expanduser()
    if p.is_dir():
        f = p / "output.nc"
        if not f.is_file():
            ncs = sorted(p.glob("*.nc"))
            if len(ncs) != 1:
                raise CshoreError(f"No output.nc in {p}. Run the case first: cshore_py.run({str(p)!r})")
            f = ncs[0]
        return f
    if p.suffix != ".nc":
        f = p.parent / "output.nc"
        if f.is_file():
            return f
    if not p.is_file():
        raise CshoreError(f"Output file not found: {p}")
    return p


def read_results(target):
    """Read a run's output (a case folder, an output `.nc` file, or the dict returned by run()) into numpy arrays.
    Space-time arrays have shape (ntime, nx); dry nodes hold NaN in the wave fields.

    Always present
        x          (nx,)        cross-shore position (m)
        time       (ntime,)     model time (s)
        zb         (ntime, nx)  bed elevation (m)
        dz         (ntime, nx)  bed change since the start, zb - zb[0] (m; negative = erosion)
        hrms       (ntime, nx)  root-mean-square wave height (m)
        depth      (ntime, nx)  mean water depth (m)
        setup      (ntime, nx)  wave setup above the still-water level (m)
        eta        (ntime, nx)  mean water surface, zb + depth (m)
        swl        (ntime,)     still-water level the model used (m)
        umean      (ntime, nx)  mean cross-shore current, the undertow (m/s, negative = offshore)
        vmean      (ntime, nx)  mean alongshore current (m/s)
        runup_z    (ntime,)     elevation of the landward swash limit (m)
        runup_x    (ntime,)     its position (m)
        R2         (ntime,)     2 % run-up height above the still-water level (m)
        twl_R2     (ntime,)     total water level of the 2 % run-up, swl + R2 (m)
        overtopping (ntime,)    overtopping rate at the crest (m2/s)
    With several grain sizes
        grain_sizes (nf,)             the size classes (m)
        fractions   (ntime, nx, nf)   mass fraction of each class in the surface layer
        d50_surface (ntime, nx)       mean grain size of the surface layer (m)
    With the thermal model
        thaw_depth   (ntime, nx)   thickness of the thawed layer (m)
        frozen_table (ntime, nx)   elevation of the frozen ground (m)
        T_surface    (ntime, nx)   ground surface temperature (deg C)
    With the groundwater model
        water_table  (ntime, nx)   beach water-table elevation (m)
        moisture     (ntime, nx)   surface volumetric moisture (-)
    Also
        info       the dict saved by run() (mode, wall time, sediment budget), if present
        file       the path read
    """
    if isinstance(target, dict):
        target = target.get("outfile") or target.get("folder")
    path = _find_output(target)
    data, dims = _load_netcdf(path)
    for need in ("x", "time", "zb"):
        if need not in data:
            raise CshoreError(f"{path} is not a CSHORE output file (no variable {need!r})")
    nx, nt = data["x"].size, data["time"].size
    if nt < 1:
        raise CshoreError(f"{path} holds no time steps: the run did not finish. See run.log beside it.")

    def field(name):
        """A (ntime, nx) array whatever order the reader returned the axes in."""
        a = np.array(data[name], dtype=float)
        d = dims.get(name, ())
        if a.ndim == 2 and len(d) == 2 and d[0] == "x":
            a = a.T
        elif a.ndim == 2 and a.shape == (nx, nt) and nx != nt:
            a = a.T
        a[np.abs(a) > 1e30] = np.nan
        return a

    def series(name):
        a = np.array(data[name], dtype=float).ravel()
        a[np.abs(a) > 1e30] = np.nan
        return a

    r = {"file": str(path), "x": np.array(data["x"], dtype=float), "time": np.array(data["time"], dtype=float)}
    r["zb"] = field("zb")
    r["dz"] = r["zb"] - r["zb"][0]
    depth = field("h")
    wet = depth > 1e-6
    r["depth"] = np.where(wet, depth, np.nan)
    r["hrms"] = np.where(wet, field("hrms"), np.nan)
    r["setup"] = np.where(wet, field("wsetup"), np.nan)
    r["eta"] = np.where(wet, r["zb"] + depth, np.nan)
    r["swl"] = r["zb"][:, 0] + depth[:, 0] - field("wsetup")[:, 0]
    r["swl"][0] = np.nan if not wet[0, 0] else r["swl"][0]
    for out, name in (("umean", "umean"), ("vmean", "vmean")):
        if name in data:
            r[out] = np.where(wet, field(name), np.nan)
    for out, name in (("runup_z", "runup_z"), ("runup_x", "runup_x"), ("R2", "runup_R2p"),
                      ("twl_R2", "twl_R2p"), ("overtopping", "overtopping_flux")):
        if name in data:
            r[out] = series(name)
    for k in ("R2", "twl_R2"):
        if k in r:
            r[k][0] = np.nan

    if "bed_mass" in data and "fraction" in data:
        gs = np.array(data["fraction"], dtype=float)
        bm = np.array(data["bed_mass"], dtype=float)
        d = dims.get("bed_mass", ())
        if len(d) == 4:
            bm = np.transpose(bm, [d.index(k) for k in ("time", "x", "layer", "fraction")])
        top = np.clip(bm[:, :, 0, :], 0.0, None)
        tot = top.sum(axis=2, keepdims=True)
        r["grain_sizes"] = gs
        r["fractions"] = np.where(tot > 0, top / np.where(tot > 0, tot, 1.0), np.nan)
        if "d50_surface" in data:
            r["d50_surface"] = field("d50_surface")
    if "ALT" in data:
        r["thaw_depth"] = field("ALT")
        r["frozen_table"] = field("zb_hard")
        r["T_surface"] = field("T_surface")
    if "gw_eta" in data and np.any(np.abs(np.array(data["gw_eta"], dtype=float)) > 0):
        r["water_table"] = field("gw_eta")
        r["moisture"] = field("theta")
    info = Path(path).with_name(Path(path).stem + "_run.json")
    if info.is_file():
        try:
            r["info"] = json.loads(info.read_text())
        except ValueError:
            pass
    return r


def summary(res, z_ref=None):
    """Key numbers of a run (a dict), from read_results output: max erosion / accretion (m) and where, eroded and
    deposited volume (m3/m), largest run-up, retreat of the contour z_ref (default: the final still-water level;
    positive = landward)."""
    x, dz = res["x"], res["dz"][-1]
    ok = np.isfinite(dz)
    dxc = np.gradient(x)
    out = {
        "nodes": int(x.size), "ntime": int(res["time"].size), "hours": float(res["time"][-1] / 3600.0),
        "max_erosion": float(-np.nanmin(dz)), "x_max_erosion": float(x[np.nanargmin(dz)]),
        "max_accretion": float(np.nanmax(dz)), "x_max_accretion": float(x[np.nanargmax(dz)]),
        "eroded_volume": float(-np.sum(np.minimum(dz[ok], 0) * dxc[ok])),
        "deposited_volume": float(np.sum(np.maximum(dz[ok], 0) * dxc[ok])),
        "max_runup_z": float(np.nanmax(res["runup_z"])) if "runup_z" in res and np.any(np.isfinite(res["runup_z"])) else float("nan"),
        "finite": bool(np.all(np.isfinite(res["zb"]))),
    }
    if z_ref is None:
        s = res["swl"][np.isfinite(res["swl"])]
        z_ref = float(s[-1]) if s.size else 0.0
    out["z_ref"] = float(z_ref)
    out["contour_retreat"] = float(_contour_x(x, res["zb"][-1], z_ref) - _contour_x(x, res["zb"][0], z_ref))
    return out


def _contour_x(x, z, level):
    """Position of the most seaward up-crossing of `level` (NaN if there is none)."""
    above = z >= level
    idx = np.flatnonzero(~above[:-1] & above[1:])
    if idx.size == 0:
        return float("nan")
    i = int(idx[0])
    return float(x[i] + (level - z[i]) * (x[i + 1] - x[i]) / (z[i + 1] - z[i]))


def export_csv(res, folder, prefix=""):
    """Write the final profile and the time series as CSV; return the two paths.

    <prefix>final_profile.csv   x, z_initial, z_final, dz, hrms_max, [d50_surface_final,
                                fraction_<size>..., thaw_depth_final, thaw_depth_max]
    <prefix>timeseries.csv      time_s, time_h, swl, hrms_offshore, runup_z, R2, twl_R2,
                                overtopping, eroded_volume, max_erosion [, max_thaw_depth]
    """
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    x = res["x"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        hmax = np.nanmax(res["hrms"], axis=0)
    cols = {"x": x, "z_initial": res["zb"][0], "z_final": res["zb"][-1], "dz": res["dz"][-1], "hrms_max": hmax}
    if "d50_surface" in res:
        cols["d50_surface_final"] = res["d50_surface"][-1]
        for k, g in enumerate(res["grain_sizes"]):
            cols[f"fraction_{g * 1000:g}mm"] = res["fractions"][-1, :, k]
    if "thaw_depth" in res:
        cols["thaw_depth_final"] = res["thaw_depth"][-1]
        cols["thaw_depth_max"] = np.nanmax(res["thaw_depth"], axis=0)
    p1 = folder / f"{prefix}final_profile.csv"
    _write_table(p1, cols)

    dxc = np.gradient(x)
    t = res["time"]
    cols = {"time_s": t, "time_h": t / 3600.0, "swl": res["swl"], "hrms_offshore": res["hrms"][:, 0]}
    for k in ("runup_z", "R2", "twl_R2", "overtopping"):
        if k in res:
            cols[k] = res[k]
    cols["eroded_volume"] = -np.nansum(np.minimum(res["dz"], 0) * dxc, axis=1)
    cols["max_erosion"] = -np.nanmin(res["dz"], axis=1)
    if "thaw_depth" in res:
        cols["max_thaw_depth"] = np.nanmax(res["thaw_depth"], axis=1)
    p2 = folder / f"{prefix}timeseries.csv"
    _write_table(p2, cols)
    return p1, p2


def _write_table(path, cols):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols.keys())
        for row in zip(*cols.values()):
            w.writerow(["" if not np.isfinite(a) else f"{a:.6g}" for a in row])


def _plt():
    import matplotlib.pyplot as plt
    return plt


def _focus(res, pad=0.08):
    """x-limits that show the part of the profile that changed or got wet near the shore."""
    x = res["x"]
    active = np.nanmax(np.abs(res["dz"]), axis=0) > 0.02
    if not active.any():
        return x[0], x[-1]
    a, b = x[active][0], x[active][-1]
    w = max(b - a, 0.1 * (x[-1] - x[0]))
    return max(x[0], a - pad * w - 0.15 * w), min(x[-1], b + pad * w + 0.15 * w)


def plot_profile(res, ax=None, title=None, zoom=True, show_water=True, label="final", color="C3"):
    """Initial and final profile with the bed change below; zoom=True shows the part that changed."""
    plt = _plt()
    if ax is None:
        fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 6.2), sharex=True,
                                     gridspec_kw={"height_ratios": [2.2, 1]}, constrained_layout=True)
    else:
        a1, a2 = ax
        fig = a1.figure
    x = res["x"]
    a1.plot(x, res["zb"][0], color="0.35", lw=1.4, label="initial")
    a1.plot(x, res["zb"][-1], color=color, lw=1.6, label=label)
    if "frozen_table" in res:
        a1.plot(x, res["frozen_table"][-1], color="C0", lw=1.0, ls=":", label="frozen ground (final)")
    if show_water and np.any(np.isfinite(res["swl"])):
        swl = res["swl"]
        a1.axhline(np.nanmax(swl), color="C0", lw=0.8, ls="--", label=f"highest still water {np.nanmax(swl):.2f} m")
        if "runup_z" in res and np.any(np.isfinite(res["runup_z"])):
            a1.axhline(np.nanmax(res["runup_z"]), color="C0", lw=0.8, ls=":",
                       label=f"highest swash limit {np.nanmax(res['runup_z']):.2f} m")
    a1.set_ylabel("elevation (m)")
    a1.grid(alpha=0.3)
    a1.legend(fontsize=8, loc="upper left")
    dz = res["dz"][-1]
    a2.fill_between(x, dz, 0, where=dz < 0, color="C3", alpha=0.5, label="erosion")
    a2.fill_between(x, dz, 0, where=dz > 0, color="C0", alpha=0.5, label="deposition")
    a2.plot(x, dz, color="k", lw=0.8)
    a2.axhline(0, color="k", lw=0.5)
    a2.set_ylabel("bed change (m)")
    a2.set_xlabel("cross-shore distance x (m), landward to the right")
    a2.grid(alpha=0.3)
    a2.legend(fontsize=8, loc="best")
    if zoom:
        lo, hi = _focus(res)
        a1.set_xlim(lo, hi)
        inside = (x >= lo) & (x <= hi)
        zz = np.concatenate([res["zb"][0][inside], res["zb"][-1][inside]])
        a1.set_ylim(zz.min() - 0.3, zz.max() + 0.5)
    if title:
        a1.set_title(title, fontsize=10)
    return fig


def plot_bed_change(res, ax=None, title=None, zoom=True, vmax=None):
    """Space-time panel of the bed change (x across, time up). Returns the figure."""
    plt = _plt()
    fig = None
    if ax is None:
        fig, ax = plt.subplots(figsize=(9, 4.2), constrained_layout=True)
    x, hours = res["x"], res["time"] / 3600.0
    dz = res["dz"]
    if vmax is None:
        vmax = max(float(np.nanpercentile(np.abs(dz), 99.5)), 0.01)
    unit, tt = ("hours", hours) if hours[-1] <= 96 else ("days", hours / 24.0)
    pc = ax.pcolormesh(x, tt, dz, cmap="RdBu", vmin=-vmax, vmax=vmax, shading="nearest")
    cb = ax.figure.colorbar(pc, ax=ax, pad=0.01)
    cb.set_label("bed change (m): red erosion, blue deposition")
    if "runup_x" in res and np.any(np.isfinite(res["runup_x"])):
        ax.plot(res["runup_x"], tt, color="k", lw=0.8, label="swash limit")
        ax.legend(fontsize=8, loc="upper left")
    ax.set_xlabel("cross-shore distance x (m)")
    ax.set_ylabel(f"time ({unit})")
    if zoom:
        ax.set_xlim(*_focus(res))
    if title:
        ax.set_title(title, fontsize=10)
    return fig or ax.figure


def plot_waves(res, times=None, ax=None, title=None):
    """Cross-shore transects of wave height and mean water level at `times` (indices into res["time"];
    default: the saved time with the largest waves)."""
    plt = _plt()
    if ax is None:
        fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 6), sharex=True, constrained_layout=True)
    else:
        a1, a2 = ax
        fig = a1.figure
    x = res["x"]
    if times is None:
        h0 = np.where(np.isfinite(res["hrms"][:, 0]), res["hrms"][:, 0], -1)
        times = [int(np.argmax(h0))]
    for n, it in enumerate(np.atleast_1d(times)):
        c = f"C{n}"
        lab = f"t = {res['time'][it] / 3600:.1f} h"
        a1.plot(x, res["hrms"][it], color=c, label=lab)
        a2.plot(x, res["eta"][it], color=c, label="mean water level, " + lab)
        a2.plot(x, res["zb"][it], color=c, lw=0.9, ls="--")
        if np.isfinite(res["swl"][it]):
            a2.axhline(res["swl"][it], color=c, lw=0.6, ls=":")
    a1.set_ylabel("wave height Hrms (m)")
    a1.grid(alpha=0.3)
    a1.legend(fontsize=8)
    a2.set_ylabel("elevation (m)")
    a2.set_xlabel("cross-shore distance x (m)")
    a2.grid(alpha=0.3)
    a2.legend(fontsize=8, loc="upper left", title="dashed: bed, dotted: still water", title_fontsize=7)
    it = int(np.atleast_1d(times)[0])
    top = np.nanmax(res["eta"][np.atleast_1d(times)]) if np.any(np.isfinite(res["eta"][it])) else 1.0
    a2.set_ylim(max(np.nanmin(res["zb"][it]), top - 12.0), top + 1.5)
    if title:
        a1.set_title(title, fontsize=10)
    return fig


def plot_runup(res, ax=None, title=None):
    """Time series of still-water level, swash limit and 2 % total water level."""
    plt = _plt()
    fig = None
    if ax is None:
        fig, ax = plt.subplots(figsize=(9, 3.6), constrained_layout=True)
    h = res["time"] / 3600.0
    unit, tt = ("hours", h) if h[-1] <= 96 else ("days", h / 24.0)
    ax.plot(tt, res["swl"], color="C0", label="still-water level")
    if "runup_z" in res:
        ax.plot(tt, res["runup_z"], color="C3", label="swash limit (highest wetted bed)")
    if "twl_R2" in res:
        ax.plot(tt, res["twl_R2"], color="C1", ls="--", label="total water level, 2 % run-up")
    ax.axhline(np.nanmax(res["zb"][0]), color="0.4", lw=0.8, ls=":", label="initial crest")
    ax.set_xlabel(f"time ({unit})")
    ax.set_ylabel("elevation (m)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, ncol=2)
    if title:
        ax.set_title(title, fontsize=10)
    return fig or ax.figure


def plot_composition(res, title=None, zoom=True):
    """Surface grain size at the start and the end, and the final class fractions."""
    if "fractions" not in res:
        raise CshoreError("This run has one grain size: there is no composition to plot.")
    plt = _plt()
    fig, (a1, a2, a3) = plt.subplots(3, 1, figsize=(9, 8), sharex=True, constrained_layout=True)
    x = res["x"]
    a1.plot(x, res["zb"][0], color="0.35", label="initial")
    a1.plot(x, res["zb"][-1], color="C3", label="final")
    a1.set_ylabel("elevation (m)")
    a1.legend(fontsize=8)
    a1.grid(alpha=0.3)
    a2.semilogy(x, res["d50_surface"][0] * 1e3, color="0.35", label="initial")
    a2.semilogy(x, res["d50_surface"][-1] * 1e3, color="C3", label="final")
    a2.set_ylabel("surface mean grain size (mm)")
    a2.legend(fontsize=8)
    a2.grid(alpha=0.3, which="both")
    fr = np.nan_to_num(res["fractions"][-1])
    labels = [f"{g * 1e3:g} mm" for g in res["grain_sizes"]]
    a3.stackplot(x, fr.T, labels=labels, alpha=0.85)
    a3.set_ylim(0, 1)
    a3.set_ylabel("final surface fractions")
    a3.set_xlabel("cross-shore distance x (m)")
    a3.legend(fontsize=8, ncol=len(labels), loc="lower left")
    if zoom:
        lo, hi = _focus(res)
        a1.set_xlim(lo, hi)
        ins = (x >= lo) & (x <= hi)
        a1.set_ylim(min(res["zb"][0][ins].min(), res["zb"][-1][ins].min()) - 0.3, res["zb"][0][ins].max() + 0.5)
    if title:
        a1.set_title(title, fontsize=10)
    return fig


def plot_thaw(res, at_x=None, title=None, zoom=True):
    """Thaw depth: a space-time panel, and time series at chosen x (default: where it thaws deepest)."""
    if "thaw_depth" not in res:
        raise CshoreError("This run has no thermal model: there is no thaw depth to plot.")
    plt = _plt()
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 7), constrained_layout=True)
    x, h = res["x"], res["time"] / 3600.0
    unit, tt = ("hours", h) if h[-1] <= 96 else ("days", h / 24.0)
    alt = res["thaw_depth"]
    pc = a1.pcolormesh(x, tt, alt, cmap="YlOrRd", shading="nearest", vmin=0, vmax=max(np.nanmax(alt), 0.05))
    fig.colorbar(pc, ax=a1, pad=0.01).set_label("thaw depth (m)")
    a1.set_xlabel("cross-shore distance x (m)")
    a1.set_ylabel(f"time ({unit})")
    if zoom:
        lo, hi = _focus(res)
        a1.set_xlim(lo, x[-1])
    if at_x is None:
        dry = res["zb"][0] > np.nanmax(res["swl"][np.isfinite(res["swl"])]) + 0.5
        cand = np.where(dry, np.nanmax(alt, axis=0), -1)
        at_x = [x[int(np.argmax(cand))]]
    for n, xv in enumerate(np.atleast_1d(at_x)):
        j = int(np.argmin(np.abs(x - xv)))
        a2.plot(tt, alt[:, j], color=f"C{n}", label=f"thaw depth at x = {x[j]:.0f} m")
        a1.axvline(x[j], color=f"C{n}", lw=0.8, ls="--")
    a2.set_xlabel(f"time ({unit})")
    a2.set_ylabel("thaw depth (m)")
    a2.grid(alpha=0.3)
    a2.legend(fontsize=8)
    if title:
        a1.set_title(title, fontsize=10)
    return fig


def plot_compare(results, labels, title=None, zoom=True):
    """Final profiles and bed change of several runs (read_results dicts, possibly on different grids)."""
    plt = _plt()
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 6.2), sharex=True,
                                 gridspec_kw={"height_ratios": [2.2, 1]}, constrained_layout=True)
    a1.plot(results[0]["x"], results[0]["zb"][0], color="0.35", lw=1.4, label="initial")
    lo, hi = np.inf, -np.inf
    for n, (r, lab) in enumerate(zip(results, labels)):
        a1.plot(r["x"], r["zb"][-1], color=f"C{n}", lw=1.5, label=lab)
        a2.plot(r["x"], r["dz"][-1], color=f"C{n}", lw=1.3, label=lab)
        f0, f1 = _focus(r)
        lo, hi = min(lo, f0), max(hi, f1)
    a2.axhline(0, color="k", lw=0.5)
    a1.set_ylabel("elevation (m)")
    a2.set_ylabel("bed change (m)")
    a2.set_xlabel("cross-shore distance x (m), landward to the right")
    for a in (a1, a2):
        a.grid(alpha=0.3)
    a1.legend(fontsize=8, loc="upper left")
    if zoom and np.isfinite(lo):
        a1.set_xlim(lo, hi)
        r0 = results[0]
        ins = (r0["x"] >= lo) & (r0["x"] <= hi)
        zz = np.concatenate([r0["zb"][0][ins]] + [r["zb"][-1][(r["x"] >= lo) & (r["x"] <= hi)] for r in results])
        a1.set_ylim(zz.min() - 0.3, zz.max() + 0.5)
    if title:
        a1.set_title(title, fontsize=10)
    return fig


def plot_overview(res, title=None):
    """One page: profile and bed change, space-time bed change, wave transect, run-up."""
    plt = _plt()
    fig = plt.figure(figsize=(13, 8.5), constrained_layout=True)
    gs = fig.add_gridspec(4, 2, height_ratios=[2.0, 1.0, 1.4, 1.4])
    a1 = fig.add_subplot(gs[0, 0])
    a2 = fig.add_subplot(gs[1, 0], sharex=a1)
    plot_profile(res, ax=(a1, a2))
    plot_bed_change(res, ax=fig.add_subplot(gs[2:, 0]))
    b1 = fig.add_subplot(gs[0, 1])
    b2 = fig.add_subplot(gs[1:3, 1], sharex=b1)
    plot_waves(res, ax=(b1, b2))
    plot_runup(res, ax=fig.add_subplot(gs[3, 1]))
    if title:
        fig.suptitle(title, fontsize=11)
    return fig


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        info = check_setup()
        sys.exit(0)
    out = run(sys.argv[1])
    for k, v in summary(read_results(out)).items():
        print(f"  {k:18s} {v}")
