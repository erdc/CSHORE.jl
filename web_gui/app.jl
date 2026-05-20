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

# Public dir for served-back PNGs. Created next to app.jl.
const PUBLIC_DIR = joinpath(SCRIPT_DIR, "public")
isdir(PUBLIC_DIR) || mkpath(PUBLIC_DIR)
# Point Genie's static-file root at our public/ so generated PNGs are
# auto-served. Default is "public" relative to CWD which is the wrong
# directory when the launcher cd's to the repo root.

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

    # ---- Waves --------------------------------------------------------
    @in hrms       = 1.0
    @in tp         = 8.0
    @in swl        = 0.5
    @in duration_h = 6.0

    # ---- NBS (one slot in the scaffold; second slot can be added the
    # same way the QML GUI does it). --------------------------------
    @in nbs_type   = "none"
    @in nbs_z_min  = -0.5
    @in nbs_z_max  =  1.0
    @in nbs_crest_z = -0.5
    @in nbs_density = 200.0
    @in nbs_height  = 0.3
    @in nbs_cd      = 1.0

    # ---- Run trigger + status feedback -------------------------------
    @in run_clicked  = false
    @out running     = false
    @out status      = "Ready. Configure parameters above and click Run."
    @out progress    = 0.0
    @out plot_url    = ""        # URL path under document_root (PUBLIC_DIR)
    @out volume_text = ""
    @out validation  = ""

    # ---- Run history --------------------------------------------------
    # One newline-joined string (most-recent first) so we can render it
    # as a <pre> block without v-for shenanigans.
    @out history = "(no runs yet)"

    # ===================================================================
    # Validation: re-run any time an @in changes that we care about.
    # `@onchange` listens to a comma-separated list of fields.
    # ===================================================================
    @onchange duration_h, dx_m, depth_m, nbs_type, nbs_z_min, nbs_z_max begin
        msgs = String[]
        duration_h <= 0 && push!(msgs, "Duration must be > 0 h.")
        dx_m       <= 0 && push!(msgs, "Grid dx must be > 0 m.")
        depth_m    <= 0 && push!(msgs, "Depth must be > 0 m.")
        if !(nbs_type in ("none", "snow")) && nbs_z_min >= nbs_z_max
            push!(msgs, "NBS z_min must be < z_max.")
        end
        validation = join(msgs, " · ")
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

        running     = true
        progress    = 0.0
        status      = "Run started: $case_name ($profile)"
        plot_url    = ""
        volume_text = ""

        # Snapshot the parameters we need into locals (Threads.@spawn
        # captures by reference; we want a stable view).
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
        nbs_kind    = nbs_type
        nbs_zmin_   = nbs_z_min
        nbs_zmax_   = nbs_z_max
        nbs_crest_  = nbs_crest_z
        nbs_dens_   = nbs_density
        nbs_h_      = nbs_height
        nbs_cd_     = nbs_cd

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

            # ---- NBS dispatch (single slot in the scaffold) ---------
            veg_input        = nothing
            porous_z_vec     = nothing
            hardbottom_z_vec = nothing
            if nbs_kind != "none"
                mask = (z .>= nbs_zmin_) .& (z .<= nbs_zmax_)
                np   = length(x)
                n_in = count(mask)
                if n_in == 0
                    status = "NBS '$nbs_kind' band [$nbs_zmin_, $nbs_zmax_] m — no nodes; skipping."
                elseif nbs_kind in ("marsh", "dune_grass", "kelp")
                    vn  = zeros(np); vb = fill(0.006, np); vd = fill(nbs_h_, np)
                    vh  = fill(nbs_h_, np); vrd = fill(0.10, np); vrh = fill(0.05, np)
                    vn[mask]  .= nbs_dens_
                    veg_input = VegetationInput(;
                        vegcd=nbs_cd_, vegcdm=nbs_cd_,
                        vegn=reshape(vn, np, 1), vegb=reshape(vb, np, 1),
                        vegd=reshape(vd, np, 1), vegh=reshape(vh, np, 1),
                        vegrd=reshape(vrd, np, 1), vegrh=reshape(vrh, np, 1))
                    status = "NBS $nbs_kind: $n_in nodes."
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
                    status = "NBS oyster_reef: $n_in nodes, crest z=$nbs_crest_ m."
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

            wf = constant_waves(; duration_days=dur_h_/24,
                                  hrms=hrms_, tp=tp_, swl=swl_,
                                  dt_hours=1.0)

            sed = make_sediment(; d50=3.0e-4)
            mf  = MultifractionConfig(grain_sizes=[3.0e-4],
                                       initial_fractions=[1.0])

            isedav = hardbottom_z_vec !== nothing ? 1 : 0
            iveg   = veg_input        !== nothing ? 1 : 0
            iperm  = porous_z_vec     !== nothing ? 1 : 0
            opts_kwargs = (; options=OptionFlags(isedav=isedav,
                                                  iveg=iveg, iperm=iperm))

            nbs_kwargs = NamedTuple()
            veg_input        !== nothing && (nbs_kwargs = merge(nbs_kwargs, (; vegetation=veg_input)))
            porous_z_vec     !== nothing && (nbs_kwargs = merge(nbs_kwargs, (; porous_z=porous_z_vec)))
            hardbottom_z_vec !== nothing && (nbs_kwargs = merge(nbs_kwargs, (; hardbottom_z=hardbottom_z_vec)))

            cfg = build_config(; bathymetry_x=x, bathymetry_z=z,
                                 multifraction=mf, sediment=sed,
                                 dx=dx_, wf...,
                                 opts_kwargs..., nbs_kwargs...)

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

            # ---- Plot --------------------------------------------------
            # Saved into PUBLIC_DIR (Genie's document_root) so it's auto-
            # served at /<png_name>. ?t=<ms> busts the browser image cache.
            png_name = "result_$(case_)_$(stamp).png"
            png_path = joinpath(PUBLIC_DIR, png_name)
            NCDataset(ncpath, "r") do ds
                xs  = Array(ds["x"])
                zb  = Array(ds["zb"])
                nt  = size(zb, 2)
                fig = Figure(size=(900, 480), fontsize=14)
                ax  = Axis(fig[1, 1]; xlabel="x (m)", ylabel="z (m)",
                                       title="Bed: initial → final")
                lines!(ax, xs, Base.view(zb, :, 1);
                       color=(:gray, 0.7), linestyle=:dash, label="initial")
                lines!(ax, xs, Base.view(zb, :, nt);
                       color=:saddlebrown, linewidth=2, label="final")
                hlines!(ax, [swl_]; color=:steelblue, linestyle=:dot, label="SWL")
                axislegend(ax; position=:rt)
                save(png_path, fig)

                # ---- Volume summary ---------------------------------
                dz = Base.view(zb, :, nt) .- Base.view(zb, :, 1)
                v_tot = 0.0
                for k in 1:length(xs)-1
                    v_tot += 0.5 * (dz[k] + dz[k+1]) * (xs[k+1] - xs[k])
                end
                volume_text = "Net Δvol: $(round(v_tot; digits=2)) m³/m  ·  " *
                              "max ero: $(round(minimum(dz); digits=3)) m  ·  " *
                              "max dep: $(round(maximum(dz); digits=3)) m"
            end

            # Inline the PNG as a base64 data URI in plot_url. Bypasses
            # Genie/Stipple routing entirely (which we couldn't get to
            # serve from server_document_root for unclear reasons in this
            # @app context). Browser receives a self-contained <img>;
            # works for any reasonable plot size (~ hundreds of KB).
            # DIAG: first try a tiny known-good test image (1x1 red pixel).
            # If THIS shows up but the real PNG doesn't, the issue is
            # data-URI size (Stipple/WS payload limit). If even this
            # doesn't show, the issue is reactive update propagation.
            plot_url = "data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mP8/5+hHgAHggJ/PchI7wAAAABJRU5ErkJggg=="
            println("[plot] TINY test image set; length(plot_url)=$(length(plot_url))")
            sleep(2)   # give the browser a chance to render the tiny one
            # Now try the real image
            real_url = "data:image/png;base64," * base64encode(read(png_path))
            plot_url = real_url
            println("[plot] REAL image: png_path=$png_path size=$(filesize(png_path))B  plot_url length=$(length(plot_url))")
            status   = "Done in $(dt)s. NetCDF: $ncpath"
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
    Stipple.Html.div(class="q-pa-md", [
        Stipple.Html.h4("CSHORE.jl — Web GUI (scaffold)", class="q-mb-md"),
        row([
          # ============= LEFT: form ====================================
          cell(class="col-md-6 col-sm-12", [

            card(class="q-pa-md q-mb-md", [
              Stipple.Html.div("Case", class="text-h6 q-mb-sm"),
              textfield("Case name",   :case_name,        dense=true),
              Stipple.select(:profile,
                  options=["planar_beach","beach_dune"],
                  label="Profile preset", dense=true, emitvalue=true, mapoptions=true),
              numberfield("Depth (m below SWL)",   :depth_m,          dense=true, step="0.1"),
              numberfield("Slope (rise/run)",      :slope_rr,         dense=true, step="0.01"),
              numberfield("Backshore elev. (m)",   :backshore_elev_m, dense=true, step="0.1"),
              numberfield("Dune height (m)",       :dune_m,           dense=true, step="0.1"),
              numberfield("Grid dx (m)",           :dx_m,             dense=true, step="0.1"),
            ]),

            card(class="q-pa-md q-mb-md", [
              Stipple.Html.div("Wave forcing", class="text-h6 q-mb-sm"),
              numberfield("Hrms (m)",     :hrms,       dense=true, step="0.1"),
              numberfield("Tp (s)",       :tp,         dense=true, step="0.5"),
              numberfield("SWL (m)",      :swl,        dense=true, step="0.1"),
              numberfield("Duration (h)", :duration_h, dense=true, step="0.5"),
            ]),

            card(class="q-pa-md q-mb-md", [
              Stipple.Html.div("Nature-Based Solution", class="text-h6 q-mb-sm"),
              Stipple.select(:nbs_type,
                  options=["none","marsh","dune_grass","kelp",
                           "oyster_reef","breakwater"],
                  label="NBS type", dense=true, emitvalue=true, mapoptions=true),
              numberfield("Band z_min (m rel SWL)",          :nbs_z_min,   dense=true, step="0.1"),
              numberfield("Band z_max (m rel SWL)",          :nbs_z_max,   dense=true, step="0.1"),
              numberfield("Crest elev. (m, reef / brkwtr)",  :nbs_crest_z, dense=true, step="0.1"),
              numberfield("Density (stems/m², veg)",         :nbs_density, dense=true, step="10"),
              numberfield("Height (m, veg)",                 :nbs_height,  dense=true, step="0.05"),
              numberfield("Drag Cd (veg)",                   :nbs_cd,      dense=true, step="0.1"),
            ]),

            # Validation banner — simple <pre> instead of v-show'd div to
            # avoid the hyphenated-attr kwarg splat that confuses Stipple.
            # Just renders empty when validation is "".
            Stipple.Html.pre(@text(:validation),
                class="q-pa-sm q-mb-sm text-orange-9", style="color:#a36;"),

            # Run button — `@click(:run_clicked)` sets the field to true on
            # click; @onbutton handler picks it up and runs the sim.
            btn("Run simulation",
                @click(:run_clicked),
                color="primary", size="lg", class="q-mt-md",
                loading=R"running", disable=R"running"),
          ]),

          # ============= RIGHT: status / plot / history ===============
          cell(class="col-md-6 col-sm-12", [

            card(class="q-pa-md q-mb-md", [
              Stipple.Html.div("Status", class="text-h6 q-mb-sm"),
              # q__linear__progress isn't pre-registered in StippleUI 0.24, so
              # use the plain HTML5 <progress> element via Stipple.progress.
              Stipple.progress(class="q-mb-sm",
                               max="1", value=R"progress",
                               style="width:100%;"),
              Stipple.Html.pre(@text(:status), class="text-mono"),
            ]),

            card(class="q-pa-md q-mb-md", [
              Stipple.Html.div("Result", class="text-h6 q-mb-sm"),
              # Always-mounted <img>; src bound to plot_url. Browser will
              # show a "broken image" silently until plot_url is set, which
              # is acceptable for the scaffold (and avoids the v-show kwarg
              # splat that confuses Stipple).
              Stipple.Html.img(src=R"plot_url",
                  style="max-width:100%; border:1px solid #ddd;"),
              Stipple.Html.pre(@text(:volume_text), class="text-mono q-mt-sm"),
            ]),

            card(class="q-pa-md", [
              Stipple.Html.div("Recent runs", class="text-h6 q-mb-sm"),
              Stipple.Html.pre(@text(:history), class="text-mono"),
            ]),
          ]),
        ]),
    ])
end

# ---------------------------------------------------------------------------
# Routes. `/public/*` is Genie's default static path — we save plot PNGs
# into web_gui/public/ so they're served back automatically.
# ---------------------------------------------------------------------------
@page("/", ui)

# Genie.up() blocks; use port from $PORT env (JuliaHub sets this) with
# 8000 as the local default.
const PORT = parse(Int, get(ENV, "PORT", "8000"))
const HOST = get(ENV, "HOST", "127.0.0.1")
@info "web_gui: starting Genie on $HOST:$PORT (threads=$(Threads.nthreads()))"
Genie.up(PORT, HOST; async=false)
