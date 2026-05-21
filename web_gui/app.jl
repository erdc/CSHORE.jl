#!/usr/bin/env julia
# =============================================================================
# web_gui/app.jl — Genie + Stipple browser GUI for CSHORE.jl
#
# Scaffold. Mirrors the QML GUI's structure at a much smaller scope:
#   - reactive @in/@out fields ≈ JuliaPropertyMap in qml_gui
#   - form fields for case / waves / NBS-type
#   - Run button → background simulation → plot + status updates
#
# To run locally:
#   julia --project=web_gui --threads=auto web_gui/app.jl
#   then open http://localhost:8000 in a browser.
#
# To deploy on JuliaHub:
#   1. Push this repo to GitHub.
#   2. JuliaHub → Applications → New → pick the repo, project=web_gui,
#      entry-point=web_gui/app.jl.
#   3. JuliaHub provides HTTPS, a public URL, and auto-restart. No
#      Dockerfile needed.
# =============================================================================

using Pkg

const SCRIPT_DIR = @__DIR__
const REPO_DIR   = dirname(SCRIPT_DIR)

Pkg.activate(SCRIPT_DIR)

# Dev-install CSHORE from the parent repo on first launch; idempotent.
try
    Pkg.develop(path=REPO_DIR)
catch e
    @warn "web_gui: Pkg.develop raised — continuing" exception=e
end
try
    Pkg.instantiate()
catch e
    @warn "web_gui: Pkg.instantiate() failed; retrying after resolve" exception=e
    Pkg.resolve(); Pkg.instantiate()
end

# Default to production environment — disables Genie's file-system watcher
# and code-autoreload. With the watcher on, Genie scans the ENTIRE repo
# tree on every iteration (src/, runs/, .julia/dev/CSHORE, …), which on
# a repo this size locks up the server for many minutes at a time and is
# essentially never what a user wants. Setting GENIE_ENV BEFORE the
# @genietools macro runs prevents `autoreload(pwd())` from being launched.
# If you actually want autoreload while iterating on app.jl, set
# GENIE_ENV=dev before launching:  GENIE_ENV=dev bash web_gui/run_web.sh
get!(ENV, "GENIE_ENV", "prod")

using GenieFramework
using Stipple, StippleUI
using Dates
using Base64
using CSHORE
using CairoMakie
using NCDatasets

# Disable Genie's CDN-asset path before @genietools runs. The macro's
# prod-mode branch references its own `PLUGINS_WITH_ASSETS` constant
# without module-qualification, so it raises an UndefVarError when
# expanded in Main. The error is caught + logged but it's ugly; the
# simplest dodge is to flip cdn_enabled off (we serve assets locally
# anyway, which is fine for a self-hosted GUI).
Genie.config.cdn_enabled = false

# Seed Genie's secret token so the cookie/session subsystem doesn't print
# its "No secret token is defined" warning on every boot. We don't use
# cookies or sessions in this GUI, but the warning is loud enough that
# users think something is broken. A per-process random token is fine
# because nothing we persist depends on it; for a multi-user deploy you'd
# want a stable token in a config file outside the repo.
using Random
# Persisted hex secret in web_gui/.secret_token so cookies survive across
# restarts. Must be hex (64 chars) — Genie calls hex2bytes() downstream.
# Gitignored. Delete the file to rotate.
const _SECRET_FILE = joinpath(SCRIPT_DIR, ".secret_token")
function _load_or_create_secret()
    if isfile(_SECRET_FILE)
        tok = String(strip(read(_SECRET_FILE, String)))
        if length(tok) == 64 && all(c -> isdigit(c) || ('a' <= lowercase(c) <= 'f'), tok)
            return tok
        end
    end
    tok = bytes2hex(rand(UInt8, 32))
    try
        write(_SECRET_FILE, tok); chmod(_SECRET_FILE, 0o600)
    catch e
        @warn "web_gui: could not persist secret token" exception=e
    end
    return tok
end
Genie.Secrets.secret_token!(_load_or_create_secret())

@genietools

# ---------------------------------------------------------------------------
# Bathymetry preset helpers (lifted verbatim from cshore_qml.jl). When we
# do the full port these will move into a shared qml_gui/cshore_core.jl
# module that both web_gui/ and qml_gui/ depend on.
# ---------------------------------------------------------------------------
function _planar_beach(depth, slope, backshore_elev, dx)
    slope_eff = max(slope, 1e-6)
    L = (depth + backshore_elev) / slope_eff
    n = max(2, ceil(Int, L / dx) + 1)
    xs = [(i - 1) * dx for i in 1:n]
    zs = [-depth + slope_eff * x for x in xs]
    zs[end] = backshore_elev
    return xs, zs
end

function _beach_dune(depth, slope, backshore_elev, dune_height, dx)
    slope_eff = max(slope, 1e-6)
    sigma  = 15.0
    x_toe  = (depth + backshore_elev) / slope_eff
    x_crest = x_toe + 1.5 * sigma
    L      = x_toe + 4.0 * sigma
    n = max(2, ceil(Int, L / dx) + 1)
    xs = [(i - 1) * dx for i in 1:n]
    zs = Vector{Float64}(undef, n)
    @inbounds for (i, x) in enumerate(xs)
        z_trend = x <= x_toe ? -depth + slope_eff * x : backshore_elev
        z_bump  = dune_height * exp(-((x - x_crest)^2) / (2 * sigma^2))
        zs[i]   = z_trend + z_bump
    end
    return xs, zs
end

# Public dir for served-back files. Created next to app.jl.
const PUBLIC_DIR = joinpath(SCRIPT_DIR, "public")
isdir(PUBLIC_DIR) || mkpath(PUBLIC_DIR)
# Sub-dir for downloadable NetCDFs. Files written here are served via
# Genie's static-file handler at URL /downloads/<filename>.nc. We keep
# them short-lived: see _cleanup_old_downloads() below.
const DOWNLOAD_DIR = joinpath(PUBLIC_DIR, "downloads")
isdir(DOWNLOAD_DIR) || mkpath(DOWNLOAD_DIR)

# Point Genie's static-file root at our public/ so anything written
# under PUBLIC_DIR is auto-served. Without this Genie's default is
# "public" relative to CWD, which is the wrong directory when the
# launcher cd's to the repo root.
Genie.config.server_document_root = PUBLIC_DIR

# Storage hygiene: delete NetCDFs older than the configured TTL so the
# downloads dir doesn't grow without bound. Default 30 min — long
# enough for the user to actually download, short enough that an
# unattended deploy doesn't fill its disk.
const DOWNLOAD_TTL_S = 30 * 60     # 30 minutes
function _cleanup_old_downloads()
    isdir(DOWNLOAD_DIR) || return 0
    deleted = 0
    cutoff = time() - DOWNLOAD_TTL_S
    for name in readdir(DOWNLOAD_DIR)
        path = joinpath(DOWNLOAD_DIR, name)
        try
            if isfile(path) && stat(path).mtime < cutoff
                rm(path)
                deleted += 1
            end
        catch
        end
    end
    # Also delete old per-run workdirs under REPO_DIR/runs/.
    # These were created by the simulation pipeline as a working
    # directory; the NetCDF is what we copy to DOWNLOAD_DIR for
    # serving — the working copy + everything else in workdir is
    # disposable.
    runs_dir = joinpath(REPO_DIR, "runs")
    if isdir(runs_dir)
        for name in readdir(runs_dir)
            endswith(name, "_web") || continue
            path = joinpath(runs_dir, name)
            try
                if isdir(path) && stat(path).mtime < cutoff
                    rm(path; recursive=true)
                    deleted += 1
                end
            catch
            end
        end
    end
    return deleted
end

# ---------------------------------------------------------------------------
# Reactive app model.
#
#   @in    : two-way bound; browser writes back to Julia
#   @out   : Julia writes, browser reads (read-only in the UI)
#   @onbutton : run the body whenever the named @in goes true; auto-resets
#               it to false so the same button can fire again
# ---------------------------------------------------------------------------
@app begin
    # ---- Case --------------------------------------------------------
    @in case_name        = "webrun"
    @in profile          = "beach_dune"
    @in depth_m          = 8.0
    @in slope_rr         = 0.05
    @in backshore_elev_m = 2.0
    @in dune_m           = 4.0
    @in dx_m             = 1.0

    # ---- Environmental Conditions ------------------------------------
    # Mean wave forcing + optional sinusoidal tide overlay + optional
    # storm envelope on Hrms.
    @in hrms             = 1.0
    @in tp               = 8.0
    @in swl              = 0.5
    @in duration_h       = 12.0
    @in tide_on          = false
    @in tide_amp_m       = 0.5
    @in tide_period_h    = 12.42        # M2 semi-diurnal default
    # Periodic storms: when on, an additional ramp-peak-ramp envelope is
    # overlaid on Hrms at every `storm_period_days` interval (centered
    # within each period). `storm_ramp_h` is the half-width of each
    # storm (so a 24-h storm = 24 h ramp up + 24 h plateau-ish ramp down).
    @in storm_on            = false
    @in storm_period_days   = 30.0       # how often storms recur
    @in storm_hrms_peak     = 3.0        # peak Hrms during each storm
    @in storm_ramp_h        = 12.0       # ramp half-width in hours

    # ---- Multifraction sediment -------------------------------------
    # Comma-separated grain sizes (mm) and matching mass fractions.
    # nf > 1 enables the mixing plot.
    # 5-class default sand mixture (well-graded fine to coarse). Mass
    # fractions sum to 1.0 with a slight bias toward medium sand.
    @in grain_sizes_mm   = "0.10, 0.20, 0.35, 0.60, 1.00"
    @in grain_fractions  = "0.10, 0.25, 0.30, 0.25, 0.10"

    # ---- Thermal / permafrost ----------------------------------------
    @in thermal_on       = false
    @in T_air_C          = 5.0          # ambient air temperature (°C)
    @in T_water_C        = 0.0
    @in T_init_C         = -2.0         # initial soil/ground temperature

    # ---- Natural / Hybrid / Conventional Infrastructure --------------
    # Trimmed set: marsh, dune_grass, oyster_reef, breakwater.
    @in nbs_type   = "none"
    @in nbs_z_min  = -0.5
    @in nbs_z_max  =  1.0
    @in nbs_crest_z = -0.5
    @in nbs_density = 200.0
    @in nbs_height  = 0.3
    @in nbs_cd      = 1.0
    @in nbs_porosity = 0.4
    @in nbs_stone_d  = 0.05

    # ---- Free model parameters --------------------------------------
    @in effb    = 0.005
    @in efff    = 0.005
    @in blp     = 0.002
    @in slp     = 0.20
    @in tanphi  = 0.63

    # ---- Tabbed-form active section ---------------------------------
    # The form's six input groups are arranged as q-tab-panels driven by
    # this string; switching tabs is purely client-side (Vue).
    @in active_tab   = "case"

    # ---- Run trigger + status feedback -------------------------------
    @in run_clicked  = false
    @in export_clicked = false
    @out running     = false
    @out status      = "Ready. Configure parameters above and click Run."
    @out progress    = 0.0
    @out plot_url    = ""               # main bed-evolution plot
    @out mixing_url  = ""               # multifraction mixing panel
    @out volume_text = ""
    @out validation  = ""
    @out has_mixing  = false            # show/hide mixing card

    # ---- Run history --------------------------------------------------
    @out history          = "(no runs yet)"
    @out last_workdir     = ""          # absolute path to most-recent output dir
    @out last_ncpath      = ""
    @out download_filename = ""         # set after a run; used by /download/<filename>
    @out last_mp4path  = ""

    # ===================================================================
    # Validation: re-run any time an @in changes that we care about.
    # ===================================================================
    # When the user changes the structure type, pre-fill the crest
    # elevation with a sensible default for that feature. The user can
    # still override after.
    @onchange nbs_type begin
        if nbs_type == "breakwater"
            nbs_crest_z = 2.0           # crest stands above SWL
        elseif nbs_type == "oyster_reef"
            nbs_crest_z = -0.5          # submerged reef
        end
    end

    @onchange duration_h, dx_m, depth_m, nbs_type, nbs_z_min, nbs_z_max,
              grain_sizes_mm, grain_fractions begin
        msgs = String[]
        duration_h <= 0 && push!(msgs, "Duration must be > 0 h.")
        dx_m       <= 0 && push!(msgs, "Grid dx must be > 0 m.")
        depth_m    <= 0 && push!(msgs, "Depth must be > 0 m.")
        if nbs_type != "none" && nbs_z_min >= nbs_z_max
            push!(msgs, "NBS z_min must be < z_max.")
        end
        # Validate grain-size / fraction strings: same count, fractions ≈ 1
        try
            gs = [parse(Float64, strip(t)) for t in split(grain_sizes_mm, ",") if !isempty(strip(t))]
            gf = [parse(Float64, strip(t)) for t in split(grain_fractions, ",") if !isempty(strip(t))]
            if length(gs) != length(gf)
                push!(msgs, "Grain sizes ($(length(gs))) and fractions ($(length(gf))) must match in length.")
            elseif !isempty(gf) && !isapprox(sum(gf), 1.0; atol=0.05)
                push!(msgs, "Fractions sum to $(round(sum(gf); digits=3)) — should be ≈ 1.")
            end
        catch e
            push!(msgs, "Bad grain-size/fraction list: " * sprint(showerror, e))
        end
        validation = join(msgs, " · ")
    end

    # ===================================================================
    # Export trigger — opens the most-recent output dir in the OS file
    # browser so the user can grab PNG / NetCDF / MP4 manually. Genie's
    # static-file route is unreliable inside @app for reasons we
    # exhausted earlier; this side-channel is simple and works.
    # ===================================================================
    @onbutton export_clicked begin
        if isempty(last_workdir)
            status = "No output to export yet — run a simulation first."
        else
            try
                if Sys.isapple()
                    Base.run(`open $last_workdir`)
                elseif Sys.iswindows()
                    Base.run(`cmd /c start "" $last_workdir`)
                else
                    Base.run(`xdg-open $last_workdir`)
                end
                status = "Opened $last_workdir in file browser."
            catch e
                status = "Failed to open output folder: " *
                         sprint(showerror, e)
            end
        end
    end

    # ===================================================================
    # Run button handler. Launches the simulation on a worker thread so
    # the WebSocket event loop stays responsive — status/progress
    # updates stream to the browser as the run progresses.
    # ===================================================================
    @onbutton run_clicked begin
        if running
            status = "Already running — wait for the current run to finish."
            return
        end
        if !isempty(validation)
            status = "Cannot run — fix validation errors first."
            return
        end

        # Storage hygiene: every new run sweeps old NetCDFs and
        # workdirs from disk before generating new ones. Cheap and
        # keeps the deployed instance from filling its filesystem.
        try
            n = _cleanup_old_downloads()
            n > 0 && @info "web_gui: cleaned $n stale downloads / workdirs"
        catch e
            @warn "web_gui: cleanup pass raised — continuing" exception=e
        end

        running     = true
        progress    = 0.0
        status      = "Run started: $case_name ($profile)"
        plot_url    = ""
        mixing_url  = ""
        has_mixing  = false
        volume_text = ""

        # Snapshot every @in we read inside the worker — Threads.@spawn
        # captures by reference and we want a stable view.
        case_       = case_name
        profile_    = profile
        depth_      = depth_m
        slope_      = slope_rr
        bs_         = backshore_elev_m
        dune_       = dune_m
        dx_         = dx_m
        hrms_       = hrms
        tp_         = tp
        swl_        = swl
        dur_h_      = duration_h
        tide_on_    = tide_on
        tide_amp_   = tide_amp_m
        tide_per_   = tide_period_h
        storm_on_     = storm_on
        storm_period_ = storm_period_days
        storm_hrms_   = storm_hrms_peak
        storm_ramp_   = storm_ramp_h
        gs_str_     = grain_sizes_mm
        gf_str_     = grain_fractions
        thermal_on_ = thermal_on
        T_air_      = T_air_C
        T_water_    = T_water_C
        T_init_     = T_init_C
        nbs_kind    = nbs_type
        nbs_zmin_   = nbs_z_min
        nbs_zmax_   = nbs_z_max
        nbs_crest_  = nbs_crest_z
        nbs_dens_   = nbs_density
        nbs_h_      = nbs_height
        nbs_cd_     = nbs_cd
        nbs_por_    = nbs_porosity
        nbs_stone_  = nbs_stone_d
        effb_       = effb
        efff_       = efff
        blp_        = blp
        slp_        = slp
        tanphi_     = tanphi

        Threads.@spawn try
            stamp   = Dates.format(Dates.now(), "yyyymmdd_HHMMSS")
            workdir = joinpath(REPO_DIR, "runs", "$(case_)_$(stamp)_web")
            mkpath(workdir)
            status = "Work directory: $workdir"

            x, z = if profile_ == "planar_beach"
                _planar_beach(depth_, slope_, bs_, dx_)
            else
                _beach_dune(depth_, slope_, bs_, dune_, dx_)
            end
            status = "Profile: $(length(x)) nodes, " *
                     "x ∈ [$(round(x[1]; digits=1)), $(round(x[end]; digits=1))] m"

            # ---- NBS dispatch ---------------------------------------
            # Restricted set: marsh, dune_grass, oyster_reef, breakwater.
            veg_input        = nothing
            porous_z_vec     = nothing
            hardbottom_z_vec = nothing
            if nbs_kind != "none"
                mask = (z .>= nbs_zmin_) .& (z .<= nbs_zmax_)
                np   = length(x)
                n_in = count(mask)
                if n_in == 0
                    status = "NBS '$nbs_kind' band [$nbs_zmin_, $nbs_zmax_] m — no nodes; skipping."
                elseif nbs_kind in ("marsh", "dune_grass")
                    vn  = zeros(np); vb = fill(0.006, np); vd = fill(nbs_h_, np)
                    vh  = fill(nbs_h_, np); vrd = fill(0.10, np); vrh = fill(0.05, np)
                    vn[mask]  .= nbs_dens_
                    veg_input = VegetationInput(;
                        vegcd=nbs_cd_, vegcdm=nbs_cd_,
                        vegn=reshape(vn, np, 1), vegb=reshape(vb, np, 1),
                        vegd=reshape(vd, np, 1), vegh=reshape(vh, np, 1),
                        vegrd=reshape(vrd, np, 1), vegrh=reshape(vrh, np, 1))
                    status = "NBS $nbs_kind: $n_in nodes, density=$nbs_dens_ stems/m²."
                elseif nbs_kind == "oyster_reef"
                    z_orig = copy(z); z_new = copy(z)
                    porous_z_vec = copy(z) .- 1.0e3
                    for j in 1:np
                        if mask[j]
                            z_new[j] = max(z_orig[j], nbs_crest_)
                            porous_z_vec[j] = z_orig[j]
                        end
                    end
                    z = z_new
                    status = "NBS oyster_reef: $n_in nodes, crest z=$nbs_crest_ m, porosity=$nbs_por_."
                elseif nbs_kind == "breakwater"
                    hardbottom_z_vec = copy(z) .- 1.0e3
                    z_new = copy(z)
                    for j in 1:np
                        if mask[j]
                            z_new[j] = max(z[j], nbs_crest_)
                            hardbottom_z_vec[j] = nbs_crest_
                        end
                    end
                    z = z_new
                    status = "NBS breakwater: $n_in nodes, crest z=$nbs_crest_ m."
                end
            end

            # ---- Wave / tide / storm forcing ------------------------
            # Constant-waves baseline, then overlay tide + storm envelope.
            wf = constant_waves(; duration_days=dur_h_/24,
                                  hrms=hrms_, tp=tp_, swl=swl_,
                                  dt_hours=0.5)
            timebc = wf.timebc
            swlbc  = collect(wf.swlbc)
            hrmsbc = collect(wf.hrmsbc)
            if tide_on_ && tide_per_ > 0
                omega = 2π / (tide_per_ * 3600.0)
                swlbc .+= tide_amp_ .* sin.(omega .* timebc)
            end
            if storm_on_ && storm_period_ > 0 && storm_ramp_ > 0
                # Periodic storms. Storm centers are placed at t =
                # period_s/2, period_s + period_s/2, 2·period_s +
                # period_s/2, ... within the simulation window so the
                # very first storm doesn't truncate at t=0. Each storm
                # has a symmetric triangular ramp of half-width
                # `storm_ramp_h` hours; outside the ramp the baseline
                # Hrms is unchanged, at the center it reaches
                # `storm_hrms_peak`.
                total_s  = timebc[end] - timebc[1]
                period_s = storm_period_ * 86400.0
                ramp_s   = storm_ramp_ * 3600.0
                # Storm peak times (relative to the simulation start)
                centers = collect(period_s/2 : period_s : total_s)
                for (i, t) in enumerate(timebc)
                    rel = t - timebc[1]
                    # Find nearest storm center; contribution falls off
                    # linearly to zero at ±ramp_s.
                    env = 0.0
                    for c in centers
                        d = abs(rel - c)
                        d < ramp_s || continue
                        env = max(env, 1.0 - d / ramp_s)
                    end
                    hrmsbc[i] = hrms_ + (storm_hrms_ - hrms_) * env
                end
            end
            wf = merge(wf, (; swlbc=swlbc, hrmsbc=hrmsbc))

            # ---- Multifraction sediment -----------------------------
            gs_mm = [parse(Float64, strip(t)) for t in split(gs_str_, ",") if !isempty(strip(t))]
            gf    = [parse(Float64, strip(t)) for t in split(gf_str_, ",") if !isempty(strip(t))]
            if !isapprox(sum(gf), 1.0; atol=1e-3)
                gf = gf ./ sum(gf)
            end
            d50_m  = sum(gs_mm .* gf) * 1e-3
            sed = make_sediment(; d50=d50_m,
                                  effb=effb_, efff=efff_,
                                  blp=blp_, slp=slp_, tanphi=tanphi_)
            mf  = MultifractionConfig(grain_sizes=gs_mm .* 1e-3,
                                       initial_fractions=gf)
            nf  = length(gs_mm)
            has_mixing = nf > 1
            if nf > 1
                status = "Multifraction: $nf classes, d50=$(round(d50_m*1e3; digits=3)) mm"
            end

            # ---- Thermal (optional) ---------------------------------
            thermal_kwargs = NamedTuple()
            if thermal_on_
                # Build a ThermalConfig with the user's initial temp; pass
                # constant T_air / T_water time series across all BC windows.
                tcfg = ThermalConfig(T_init = T_init_)
                ntimes = length(wf.timebc)
                thermal_kwargs = (; thermal     = tcfg,
                                    T_air       = fill(T_air_,   ntimes),
                                    T_water     = fill(T_water_, ntimes))
                status = "Thermal model on: T_air=$(T_air_), T_water=$(T_water_), T_init=$(T_init_) °C"
            end

            # ---- Assemble OptionFlags + build_config ----------------
            isedav = (hardbottom_z_vec !== nothing || thermal_on_) ? 1 : 0
            iveg   = veg_input         !== nothing ? 1 : 0
            iperm  = porous_z_vec      !== nothing ? 1 : 0
            opts_kwargs = (; options=OptionFlags(isedav=isedav,
                                                  iveg=iveg, iperm=iperm))

            nbs_kwargs = NamedTuple()
            veg_input        !== nothing && (nbs_kwargs = merge(nbs_kwargs, (; vegetation=veg_input)))
            porous_z_vec     !== nothing && (nbs_kwargs = merge(nbs_kwargs, (; porous_z=porous_z_vec,
                                                                                 porosity=nbs_por_,
                                                                                 stone_diameter=nbs_stone_)))
            hardbottom_z_vec !== nothing && (nbs_kwargs = merge(nbs_kwargs, (; hardbottom_z=hardbottom_z_vec)))

            cfg = build_config(; bathymetry_x=x, bathymetry_z=z,
                                 multifraction=mf, sediment=sed,
                                 dx=dx_, wf...,
                                 opts_kwargs..., nbs_kwargs..., thermal_kwargs...)

            ncname = "$(case_).nc"
            ncpath = joinpath(workdir, ncname)
            total_s = wf.timebc[end] - wf.timebc[1]
            interval = max(60.0, total_s / 24)

            status = "Running simulation… $(length(wf.timebc)-1) BC window(s)"
            t0 = Base.time()
            run_simulation!(cfg; outdir=workdir, outfile=ncname,
                            output_interval_s=interval,
                            progress_callback=(itime, n_steps, _state) -> begin
                                progress = itime / n_steps
                                nothing
                            end)
            dt = round(Base.time() - t0; digits=1)

            # ---- Plot: bed evolution + Δz hovmöller -----------------
            # Multi-time snapshots colored by elapsed time, plus the
            # change-from-initial map.
            png_name = "result_$(case_)_$(stamp).png"
            png_path = joinpath(workdir, png_name)
            mix_name = "mixing_$(case_)_$(stamp).png"
            mix_path = joinpath(workdir, mix_name)
            NCDataset(ncpath, "r") do ds
                xs   = Array(ds["x"])
                zb   = Array(ds["zb"])
                nx, nt = size(zb)
                times_s = haskey(ds, "time") ? Array(ds["time"]) : Float64[0.0]
                time_h  = if eltype(times_s) <: Dates.AbstractDateTime
                    t0 = times_s[1]
                    [Dates.value(t - t0)/3.6e6 for t in times_s]
                else
                    Float64.(times_s) ./ 3600.0
                end

                fig = Figure(size=(1100, 620), fontsize=14)

                # --- (1) Bed snapshots -------------------------------
                ax1 = Axis(fig[1, 1:2];
                    xlabel="Cross-shore distance (m)",
                    ylabel="Elevation (m)",
                    title="Bed Elevation Change")
                idxs = nt == 1 ? [1] :
                       unique(round.(Int, range(1, nt; length=min(6, nt))))
                cmap = cgrad(:viridis, length(idxs); categorical=true)
                for (ci, ti) in enumerate(idxs)
                    label = ti == 1   ? "initial" :
                            ti == nt  ? "final ($(round(time_h[ti]; digits=1)) h)" :
                                        "t = $(round(time_h[ti]; digits=1)) h"
                    lines!(ax1, xs, Base.view(zb, :, ti);
                           color=cmap[ci], linewidth=1.8, label=label)
                end
                hlines!(ax1, [swl_]; color=:steelblue, linestyle=:dot,
                        label="SWL")
                axislegend(ax1; position=:rt, framevisible=false, labelsize=11)

                # --- (2) Δz Hovmöller (deposition=blue, erosion=red) -
                if nt > 1
                    ax2 = Axis(fig[2, 1];
                        xlabel="Cross-shore distance (m)",
                        ylabel="Time (h)",
                        title="Δz vs. initial bed")
                    dz_field = zb .- Base.view(zb, :, 1)
                    zlim = max(maximum(abs, dz_field), 1e-6)
                    hm = heatmap!(ax2, xs, time_h, dz_field;
                        colormap=Reverse(:balance),
                        colorrange=(-zlim, zlim))
                    Colorbar(fig[2, 2], hm; label="Δz (m)", width=14)
                end

                save(png_path, fig)

                # ---- Volume summary --------------------------------
                dz = Base.view(zb, :, nt) .- Base.view(zb, :, 1)
                v_tot = 0.0
                for k in 1:length(xs)-1
                    v_tot += 0.5 * (dz[k] + dz[k+1]) * (xs[k+1] - xs[k])
                end
                volume_text = "Net Δvol: $(round(v_tot; digits=2)) m³/m  ·  " *
                              "max ero: $(round(minimum(dz); digits=3)) m  ·  " *
                              "max dep: $(round(maximum(dz); digits=3)) m"

                # ---- Multifraction mixing plot ---------------------
                # nf > 1: stacked surface composition + pcolor of the
                # most-mobile fraction's evolution. Saved as a separate
                # image and exposed via mixing_url.
                if has_mixing && haskey(ds, "bed_mass") && haskey(ds, "fraction")
                    bm = Array(ds["bed_mass"])         # (nx, nlayers, nf, nt)
                    gs_m = Array(ds["fraction"])        # (nf,) grain sizes in m
                    nf_ = length(gs_m)
                    mixfig = Figure(size=(1100, 460), fontsize=14)
                    # Stacked area: per-fraction mass at the surface layer
                    bm_end = bm[:, 1, :, nt]            # (nx, nf)
                    tot    = sum(bm_end; dims=2); tot[tot .<= 0] .= 1.0
                    comp   = bm_end ./ tot
                    cum    = cumsum(comp; dims=2)
                    axA = Axis(mixfig[1, 1];
                        xlabel="Cross-shore distance (m)",
                        ylabel="Surface mass fraction",
                        title="Surface composition (final, $nf_ classes)")
                    class_cmap = cgrad(:plasma, max(nf_, 2); categorical=true)
                    below = zeros(nx)
                    for k in 1:nf_
                        above = Base.view(cum, :, k)
                        d_mm  = round(gs_m[k]*1e3; digits=3)
                        band!(axA, xs, below, above;
                              color=class_cmap[k], label="$(d_mm) mm")
                        below = collect(above)
                    end
                    ylims!(axA, 0.0, 1.0)
                    axislegend(axA; position=:rt, framevisible=false,
                               labelsize=11)

                    # pcolor of surface d50 (mass-weighted mean grain
                    # size at the surface layer) over time. More
                    # interpretable than a single fraction's mass —
                    # tracks armouring as the bed coarsens.
                    if nt > 1
                        axB = Axis(mixfig[1, 2];
                            xlabel="Cross-shore distance (m)",
                            ylabel="Time (h)",
                            title="Surface d50 vs. time (mm)")
                        bm_surf = bm[:, 1, :, :]           # (nx, nf, nt)
                        tot_t   = sum(bm_surf; dims=2)
                        tot_t[tot_t .<= 0] .= 1.0
                        # d50 in mm: Σ (mass_fraction_i · diameter_mm_i)
                        gs_mm_vec = gs_m .* 1e3
                        d50_surf = dropdims(
                            sum(bm_surf .* reshape(gs_mm_vec, 1, :, 1);
                                dims=2) ./ tot_t;
                            dims=2)                         # (nx, nt)
                        hm2 = heatmap!(axB, xs, time_h, d50_surf;
                            colormap=:plasma)
                        Colorbar(mixfig[1, 3], hm2;
                                 label="d50 (mm)", width=14)
                    end
                    save(mix_path, mixfig)
                    mixing_url = "data:image/png;base64," * base64encode(read(mix_path))
                end
            end

            # Inline the main result PNG as a base64 data URI.
            plot_url = "data:image/png;base64," * base64encode(read(png_path))
            last_workdir = workdir
            last_ncpath  = ncpath

            # Stage the NetCDF for browser-side download. We copy it
            # into PUBLIC_DIR/downloads/ (Genie's server_document_root)
            # so a GET to /downloads/<filename>.nc is auto-served by
            # Genie's static-file handler — no custom route needed.
            # The browser shows its native save-as dialog because of
            # the `download` attribute on the <a> tag.
            try
                dl_name = "$(case_)_$(stamp).nc"
                dl_path = joinpath(DOWNLOAD_DIR, dl_name)
                cp(ncpath, dl_path; force=true)
                download_filename = "/downloads/$dl_name"
            catch e
                @warn "web_gui: could not stage NetCDF for download" exception=e
                download_filename = ""
            end

            # ---- Best-effort MP4 of bed evolution -------------------
            # CairoMakie's record() shells out to ffmpeg. If ffmpeg
            # isn't on PATH the call throws; we just log and continue
            # so the run still counts as successful.
            mp4_path = joinpath(workdir, "bed_evolution.mp4")
            try
                NCDataset(ncpath, "r") do ds
                    xs = Array(ds["x"])
                    zb = Array(ds["zb"])
                    nt = size(zb, 2)
                    if nt > 1
                        figm = Figure(size=(900, 520), fontsize=14)
                        axm  = Axis(figm[1, 1]; xlabel="x (m)", ylabel="z (m)",
                                                title="Bed Elevation Change")
                        ylims!(axm, minimum(zb)-0.5, maximum(zb)+0.5)
                        # Initial-bed reference (dashed) + animated final
                        lines!(axm, xs, Base.view(zb, :, 1);
                               color=(:gray, 0.5), linestyle=:dash)
                        bed_obs = Observable(collect(Base.view(zb, :, 1)))
                        lines!(axm, xs, bed_obs;
                               color=:saddlebrown, linewidth=2)
                        title_obs = Observable("frame 1 / $nt")
                        axm.title = title_obs
                        record(figm, mp4_path, 1:nt; framerate=20) do ti
                            bed_obs[] = collect(Base.view(zb, :, ti))
                            title_obs[] = "Bed Elevation Change — frame $ti / $nt"
                        end
                    end
                end
                last_mp4path = mp4_path
            catch e
                last_mp4path = ""
                @info "web_gui: MP4 not generated (ffmpeg missing?)" exception=e
            end

            status = "Done in $(dt)s.  $(case_)  ·  workdir: $workdir"
            # Prepend new line; keep last 10.
            new_line = "$(Dates.format(Dates.now(), "HH:MM:SS")) OK $(dt)s  $(case_)"
            lines = split(history == "(no runs yet)" ? "" : history, "\n", keepempty=false)
            pushfirst!(lines, new_line)
            length(lines) > 10 && (lines = lines[1:10])
            history = join(lines, "\n")
        catch e
            status = "ERROR: " * first(sprint(showerror, e, catch_backtrace()), 600)
        finally
            running = false
            progress = 1.0
        end
    end
end

# ---------------------------------------------------------------------------
# UI template — built with Stipple's Julia helpers + the `R"..."` macro for
# Vue bindings. Avoids Genie's HTML-string parser entirely, which struggles
# with `@click` / `v-on:click` event handlers (the value gets tokenized so
# the literal word "true" becomes a stray attribute).
#
# Pattern recap:
#   - `R"foo"` in a kwarg slot renders as `:kwarg="foo"` (Vue binding)
#   - `@click(:run_clicked)` sets the field to `true` on click
#   - `@text(:field)` renders `{{ field }}`
#   - The Quasar component names are q__* with double underscores
# ---------------------------------------------------------------------------
function ui()
    # Compact section header — tighter than h6, less padding than h5.
    section(title) = Stipple.Html.div(title,
        class="text-subtitle1 text-weight-medium q-mb-xs",
        style="color:#1976d2;")
    # Single, reusable compact-card constructor (q-pa-sm = small padding,
    # q-mb-sm = small bottom margin between cards).
    compact_card(children) = card(class="q-pa-sm q-mb-sm", children)

    Stipple.Html.div(class="q-pa-sm",
                     style="max-width:1400px;margin:0 auto;", [

        Stipple.Html.h5("CSHORE.jl — Web GUI",
            class="q-mb-sm text-weight-bold",
            style="color:#0d47a1;"),

        row([
          # ============= LEFT: tabbed parameter form ====================
          # All input groups live inside q-tab-panels; the user clicks a
          # tab to reveal the corresponding fields. This collapses a
          # ~1200-px-tall scrolling form into ~400 px of vertical space.
          cell(class="col-lg-5 col-md-6 col-sm-12 q-pr-sm", [

            compact_card([
              # --- Tab bar --------------------------------------------
              q__tabs(var"v-model"="active_tab",
                      dense=true, align="left",
                      indicator__color="primary",
                      active__color="primary",
                      class="text-grey-8 q-mb-xs", [
                  q__tab(name="case",    label="Case",     dense=true, no__caps=true),
                  q__tab(name="env",     label="Env",      dense=true, no__caps=true),
                  q__tab(name="mfx",     label="Sediment", dense=true, no__caps=true),
                  q__tab(name="thermal", label="Thermal",  dense=true, no__caps=true),
                  q__tab(name="nbs",     label="Structures", dense=true, no__caps=true),
                  q__tab(name="params",  label="Params",   dense=true, no__caps=true),
              ]),
              Stipple.Html.hr(class="q-my-none",
                              style="border:0;border-top:1px solid #e0e0e0;"),

              # --- Tab panels -----------------------------------------
              q__tab__panels(var"v-model"="active_tab",
                             animated=true,
                             class="q-pa-none", [

                  q__tab__panel(name="case", class="q-pa-sm", [
                      textfield("Case name", :case_name, dense=true),
                      Stipple.select(:profile,
                          options=["planar_beach","beach_dune"],
                          label="Profile preset", dense=true,
                          emitvalue=true, mapoptions=true),
                      numberfield("Depth (m below SWL)",   :depth_m,          dense=true, step="0.1"),
                      numberfield("Slope (rise/run)",      :slope_rr,         dense=true, step="0.01"),
                      numberfield("Backshore elev. (m)",   :backshore_elev_m, dense=true, step="0.1"),
                      numberfield("Dune height (m)",       :dune_m,           dense=true, step="0.1"),
                      numberfield("Grid dx (m)",           :dx_m,             dense=true, step="0.1"),
                  ]),

                  q__tab__panel(name="env", class="q-pa-sm", [
                      numberfield("Hrms (m)",     :hrms,       dense=true, step="0.1"),
                      numberfield("Tp (s)",       :tp,         dense=true, step="0.5"),
                      numberfield("SWL (m)",      :swl,        dense=true, step="0.1"),
                      numberfield("Duration (h)", :duration_h, dense=true, step="0.5"),
                      q__toggle(label="Sinusoidal tide overlay",
                                var"v-model"="tide_on", dense=true),
                      numberfield("Tide amplitude (m)",  :tide_amp_m,    dense=true, step="0.05"),
                      numberfield("Tide period (h)",     :tide_period_h, dense=true, step="0.01"),
                      q__toggle(label="Periodic storms",
                                var"v-model"="storm_on", dense=true),
                      numberfield("Storm frequency (days)", :storm_period_days, dense=true, step="1"),
                      numberfield("Peak Hrms (m)",          :storm_hrms_peak,   dense=true, step="0.1"),
                      numberfield("Storm half-width (h)",   :storm_ramp_h,      dense=true, step="0.5"),
                  ]),

                  q__tab__panel(name="mfx", class="q-pa-sm", [
                      textfield("Grain sizes (mm, comma-sep)",  :grain_sizes_mm,  dense=true),
                      textfield("Mass fractions (comma-sep)",   :grain_fractions, dense=true),
                      Stipple.Html.div(
                          "d50 = mass-weighted mean. Fractions " *
                          "auto-normalize to sum 1.",
                          class="text-caption text-grey-7 q-mt-xs"),
                  ]),

                  q__tab__panel(name="thermal", class="q-pa-sm", [
                      q__toggle(label="Enable thermal model",
                                var"v-model"="thermal_on", dense=true),
                      numberfield("Air temp (°C)",     :T_air_C,   dense=true, step="0.5"),
                      numberfield("Water temp (°C)",   :T_water_C, dense=true, step="0.5"),
                      numberfield("Initial T (°C)",    :T_init_C,  dense=true, step="0.5"),
                  ]),

                  q__tab__panel(name="nbs", class="q-pa-sm", [
                      Stipple.select(:nbs_type,
                          options=["none","marsh","dune_grass","oyster_reef","breakwater"],
                          label="Feature", dense=true,
                          emitvalue=true, mapoptions=true),
                      # Feature-specific fields: nested tab-panels keyed
                      # on nbs_type so only the relevant inputs appear.
                      # The same q-tab-panels mechanism the main form
                      # uses — no Vue v-show splat (which breaks
                      # Stipple's kwarg parser).
                      q__tab__panels(var"v-model"="nbs_type",
                                     animated=true, class="q-pa-none", [
                          q__tab__panel(name="none", class="q-pa-sm", [
                              Stipple.Html.div(
                                  "Select a feature above to configure it.",
                                  class="text-caption text-grey-7"),
                          ]),
                          q__tab__panel(name="marsh", class="q-pa-sm", [
                              numberfield("Band z_min (m rel SWL)", :nbs_z_min,   dense=true, step="0.1"),
                              numberfield("Band z_max (m rel SWL)", :nbs_z_max,   dense=true, step="0.1"),
                              numberfield("Density (stems/m²)",     :nbs_density, dense=true, step="10"),
                              numberfield("Height (m)",             :nbs_height,  dense=true, step="0.05"),
                              numberfield("Drag Cd",                :nbs_cd,      dense=true, step="0.1"),
                          ]),
                          q__tab__panel(name="dune_grass", class="q-pa-sm", [
                              numberfield("Band z_min (m rel SWL)", :nbs_z_min,   dense=true, step="0.1"),
                              numberfield("Band z_max (m rel SWL)", :nbs_z_max,   dense=true, step="0.1"),
                              numberfield("Density (stems/m²)",     :nbs_density, dense=true, step="10"),
                              numberfield("Height (m)",             :nbs_height,  dense=true, step="0.05"),
                              numberfield("Drag Cd",                :nbs_cd,      dense=true, step="0.1"),
                          ]),
                          q__tab__panel(name="oyster_reef", class="q-pa-sm", [
                              numberfield("Band z_min (m rel SWL)", :nbs_z_min,    dense=true, step="0.1"),
                              numberfield("Band z_max (m rel SWL)", :nbs_z_max,    dense=true, step="0.1"),
                              numberfield("Crest elev. (m)",        :nbs_crest_z,  dense=true, step="0.1"),
                              numberfield("Porosity",               :nbs_porosity, dense=true, step="0.05"),
                              numberfield("Stone Dn50 (m)",         :nbs_stone_d,  dense=true, step="0.01"),
                          ]),
                          q__tab__panel(name="breakwater", class="q-pa-sm", [
                              numberfield("Band z_min (m rel SWL)", :nbs_z_min,    dense=true, step="0.1"),
                              numberfield("Band z_max (m rel SWL)", :nbs_z_max,    dense=true, step="0.1"),
                              numberfield("Crest elev. (m)",        :nbs_crest_z,  dense=true, step="0.1"),
                          ]),
                      ]),
                  ]),

                  q__tab__panel(name="params", class="q-pa-sm", [
                      numberfield("effb (breaking diss. eff.)", :effb,   dense=true, step="0.001"),
                      numberfield("efff (friction diss. eff.)", :efff,   dense=true, step="0.001"),
                      numberfield("blp (bedload param)",        :blp,    dense=true, step="0.001"),
                      numberfield("slp (suspended param)",      :slp,    dense=true, step="0.05"),
                      numberfield("tanphi (friction angle)",    :tanphi, dense=true, step="0.05"),
                  ]),
              ]),

              # --- Validation banner (always visible) ----------------
              Stipple.Html.pre(@text(:validation),
                  class="q-pa-sm q-mt-xs bg-orange-1 text-orange-9 rounded-borders",
                  style="font-size:11px;margin:0;"),

              # --- Run button (always visible) -----------------------
              btn("Run simulation",
                  @click(:run_clicked),
                  color="primary", size="md", class="q-mt-sm full-width",
                  loading=R"running", disable=R"running"),
            ]),

          ]),

          # ============= RIGHT: status / plots / history ===============
          cell(class="col-lg-7 col-md-6 col-sm-12 q-pl-sm", [

            compact_card([
              section("Status"),
              Stipple.progress(class="q-mb-xs",
                               max="1", value=R"progress",
                               style="width:100%;height:8px;"),
              Stipple.Html.pre(@text(:status), class="text-mono",
                style="font-size:11px;white-space:pre-wrap;margin:0;"),
            ]),

            compact_card([
              section("Bed Elevation Change"),
              imageview(src = :plot_url,
                        style = "max-width:100%; border:1px solid #ddd;"),
              Stipple.Html.pre(@text(:volume_text),
                  class="text-mono q-mt-xs",
                  style="font-size:11px;margin:0;"),
            ]),

            # Mixing plot — only when multifraction run produced one.
            compact_card([
              section("Sediment mixing (multifraction)"),
              imageview(src = :mixing_url,
                        style = "max-width:100%; border:1px solid #ddd;"),
              Stipple.Html.div(
                  "(empty until a multifraction run completes)",
                  class="text-caption text-grey-7"),
            ]),

            compact_card([
              row([
                cell(class="col", [section("Recent runs")]),
                cell(class="col-auto", [
                  # Browser-side download. The <a> tag with `download`
                  # attr triggers the OS save-as dialog so the user
                  # chooses where the file lands. Hidden until a run
                  # has staged a downloadable NetCDF (v-show only).
                  Stipple.Html.a("⬇ Download NetCDF",
                      href=R"download_filename",
                      download="cshore_result.nc",
                      style="font-size:0.85rem;margin-right:0.6rem;",
                      class="q-px-sm q-py-xs",
                      NamedTuple{(Symbol("v-show"),)}(("download_filename.length > 0",))...),
                  # The local-OS "open output dir" button only works
                  # when running on the user's own machine — on a
                  # deployed Fly instance there's no desktop, so it'll
                  # print an error to status. Kept for local-dev mode.
                  btn("Open dir", @click(:export_clicked),
                      color="secondary", size="sm", dense=true,
                      disable=R"last_workdir.length === 0",
                      icon="folder_open"),
                ]),
              ]),
              Stipple.Html.pre(@text(:history),
                  class="text-mono",
                  style="font-size:11px;margin:0;max-height:180px;overflow:auto;"),
              # IMPORTANT: pass children as a Vector — Stipple.Html.div
              # treats positional args ambiguously and the second one was
              # being merged into the parent's attribute list, producing
              # malformed HTML that crashed Vue's mount and gave a blank
              # page in production browsers.
              Stipple.Html.div(class="text-caption q-mt-xs",
                  style="font-size:10px;word-break:break-all;", [
                  Stipple.Html.span("Output dir: ", class="text-grey-7"),
                  Stipple.Html.span(@text(:last_workdir), class="text-mono"),
              ]),
            ]),

          ]),
        ]),
    ])
end

# ---------------------------------------------------------------------------
# Custom layout — drop Stipple's default `v-if="isready"` gating so the
# form renders immediately even if the WebSocket subscription is slow to
# establish or temporarily broken. Without this, a stalled WS handshake
# in the browser shows up as an entirely blank page (Vue refuses to
# render the gated content until isready=true, which is set by a JS
# callback that only fires on successful WS subscription).
#
# Everything else mirrors Stipple's DEFAULT_LAYOUT — themes + asset
# links via @yield, sesstoken, the Genie footer template, etc.
const PAGE_LAYOUT = """<!DOCTYPE html>
<html>
  <head>
    <meta charset="utf-8">
    <% Stipple.sesstoken() %>
    <title>CSHORE.jl — Web GUI</title>
    <style>
      ._genie_logo {
        background:url('https://genieframework.com/logos/genie/logo-simple-with-padding.svg') no-repeat;
        background-size:40px;
        padding-top:22px;
        padding-right:10px;
        color:transparent !important;
        font-size:9pt;
      }
      ._genie .row .col-12 { width:50%; margin:auto; }
      [v-cloak] { display: none; }
    </style>
    <% join(Stipple.Layout.theme(; core_theme = true), "\\n    ") %>
  </head>
  <body>
    <div class='container-fluid'>
      <div class='row'>
        <div class='col-12'>
          <%  Stipple.page(model, partial = true, v__cloak = true,
                [Stipple.Genie.Renderer.Html.@yield],
                core_theme = true,
                include_themes = false,
                include_deps = true
              )
          %>
        </div>
      </div>
    </div>
    <footer class='_genie container'>
      <div class='row'>
        <div class='col-12'>
          <p class='text-muted credit' style='text-align:center;color:#8d99ae;'>Built with
            <a href='https://genieframework.com' target='_blank' class='_genie_logo' ref='nofollow'>Genie</a>
          </p>
        </div>
      </div>
    </footer>
  </body>
</html>
"""

@page("/", ui; layout = PAGE_LAYOUT)

# ---------------------------------------------------------------------------
# Warmup: run a tiny synthetic simulation before HTTP.serve listens. This
# forces JIT specialization of every method in the pipeline (build_config,
# run_simulation!, the NetCDF reader, the plot-data extractor). After this
# the first real user request hits already-compiled code — no multi-minute
# "the simulation just hangs" experience.
#
# Cost: ~30–90 s of additional container-startup time on cold boot. Fly's
# default health-check grace period (~60 s) may need to be extended (see
# fly.toml) so the proxy doesn't declare the machine dead while warmup is
# still running.
#
# Set ENV WEBGUI_SKIP_WARMUP=1 in local dev to skip this and start the
# server immediately — useful for "I'm just iterating on the UI" work.
# ---------------------------------------------------------------------------
function _warmup_pipeline()
    @info "web_gui: warming up the simulation pipeline (one-time JIT pass)…"
    t0 = Base.time()
    try
        # Tiny synthetic case — half-hour run, planar beach, default sand.
        # Single grain class so we ALSO hit the bed_mass / fraction loops
        # exactly once; multifraction is rare and not on the critical
        # path for first-request latency.
        x_w = collect(0.0:1.0:80.0)
        z_w = [-4.0 + 0.05 * xi for xi in x_w]
        wf_w = constant_waves(; duration_days=0.02, hrms=0.5, tp=6.0, swl=0.0, dt_hours=0.25)
        sed_w = make_sediment(; d50=3.0e-4, effb=0.005, efff=0.005, blp=0.002, slp=0.2, tanphi=0.63)
        mf_w  = MultifractionConfig(grain_sizes=[3.0e-4], initial_fractions=[1.0])
        cfg_w = build_config(; bathymetry_x=x_w, bathymetry_z=z_w,
                              multifraction=mf_w, sediment=sed_w, dx=1.0, wf_w...,
                              options=OptionFlags(isedav=0, iveg=0, iperm=0))
        warmdir = mktempdir()
        run_simulation!(cfg_w; outdir=warmdir, outfile="warmup.nc",
                        output_interval_s=300.0, progress_callback=nothing)
        # Round-trip through NCDatasets so its reader is also JIT'd
        NCDataset(joinpath(warmdir, "warmup.nc"), "r") do ds
            _ = Array(ds["x"])
            _ = Array(ds["zb"])
        end
        try rm(warmdir; recursive=true) catch end
        @info "web_gui: warmup complete in $(round(Base.time()-t0; digits=1)) s"
    catch e
        @warn "web_gui: warmup raised — server will start anyway; first user request may be slow" exception=e
    end
end

if get(ENV, "WEBGUI_SKIP_WARMUP", "") != "1"
    _warmup_pipeline()
end

# Genie.up() blocks; use port from $PORT env (Fly sets this) with 8000
# as the local default.
const PORT = parse(Int, get(ENV, "PORT", "8000"))
const HOST = get(ENV, "HOST", "127.0.0.1")
@info "web_gui: starting Genie on $HOST:$PORT (threads=$(Threads.nthreads()))"
Genie.up(PORT, HOST; async=false)
