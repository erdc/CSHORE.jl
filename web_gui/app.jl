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

using GenieFramework
using Stipple, StippleUI
using Dates
using CSHORE
using CairoMakie
using NCDatasets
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
    @out plot_url    = ""        # served back as /public/<file>.png
    @out volume_text = ""
    @out validation  = ""

    # ---- Run history --------------------------------------------------
    # Stored as a flat array of strings so the q-list can iterate.
    @out history = String[]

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
            t0 = time()
            run_simulation!(cfg; outdir=workdir, outfile=ncname,
                            output_interval_s=interval,
                            progress_callback=(itime, n_steps, _state) -> begin
                                progress = itime / n_steps
                                nothing
                            end)
            dt = round(time() - t0; digits=1)

            # ---- Plot --------------------------------------------------
            # Saved into public/ so Genie's static-file middleware can
            # serve it back as /public/<file>.png.
            png_name = "result_$(case_)_$(stamp).png"
            png_path = joinpath(PUBLIC_DIR, png_name)
            NCDataset(ncpath, "r") do ds
                xs  = Array(ds["x"])
                zb  = Array(ds["zb"])
                nt  = size(zb, 2)
                fig = Figure(size=(900, 480), fontsize=14)
                ax  = Axis(fig[1, 1]; xlabel="x (m)", ylabel="z (m)",
                                       title="Bed: initial → final")
                lines!(ax, xs, view(zb, :, 1);
                       color=(:gray, 0.7), linestyle=:dash, label="initial")
                lines!(ax, xs, view(zb, :, nt);
                       color=:saddlebrown, linewidth=2, label="final")
                hlines!(ax, [swl_]; color=:steelblue, linestyle=:dot, label="SWL")
                axislegend(ax; position=:rt)
                save(png_path, fig)

                # ---- Volume summary ---------------------------------
                dz = view(zb, :, nt) .- view(zb, :, 1)
                v_tot = 0.0
                for k in 1:length(xs)-1
                    v_tot += 0.5 * (dz[k] + dz[k+1]) * (xs[k+1] - xs[k])
                end
                volume_text = "Net Δvol: $(round(v_tot; digits=2)) m³/m  ·  " *
                              "max ero: $(round(minimum(dz); digits=3)) m  ·  " *
                              "max dep: $(round(maximum(dz); digits=3)) m"
            end

            plot_url = "/public/$png_name?t=$(round(Int, time()*1000))"
            status   = "Done in $(dt)s. NetCDF: $ncpath"
            pushfirst!(history, "$(Dates.format(Dates.now(), "HH:MM:SS")) " *
                                "OK $(dt)s  $(case_)")
            length(history) > 10 && pop!(history)
        catch e
            status = "ERROR: " * first(sprint(showerror, e, catch_backtrace()), 600)
        finally
            running = false
            progress = 1.0
        end
    end
end

# ---------------------------------------------------------------------------
# UI template — written as raw HTML with Vue/Quasar tags. More portable
# across Stipple versions than the Julia-helper API (e.g. `progress_linear`,
# `list_item` aren't exposed in every release). The `{{ var }}` and
# `:value="var"` syntax reads from the reactive @in/@out fields directly.
# ---------------------------------------------------------------------------
function ui()
    """
    <div class="q-pa-md">
      <h4 class="q-mb-md">CSHORE.jl — Web GUI (scaffold)</h4>
      <div class="row q-col-gutter-md">

        <!-- ===================== LEFT: form ===================== -->
        <div class="col-md-6 col-sm-12">

          <q-card class="q-pa-md q-mb-md">
            <div class="text-h6 q-mb-sm">Case</div>
            <q-input v-model="case_name" label="Case name" dense />
            <q-select v-model="profile"
                      :options="['planar_beach','beach_dune']"
                      label="Profile preset" dense emit-value map-options />
            <q-input v-model.number="depth_m"          type="number" step="0.1"  label="Depth (m below SWL)" dense />
            <q-input v-model.number="slope_rr"         type="number" step="0.01" label="Slope (rise/run)" dense />
            <q-input v-model.number="backshore_elev_m" type="number" step="0.1"  label="Backshore elev. (m)" dense />
            <q-input v-model.number="dune_m"           type="number" step="0.1"  label="Dune height (m)" dense />
            <q-input v-model.number="dx_m"             type="number" step="0.1"  label="Grid dx (m)" dense />
          </q-card>

          <q-card class="q-pa-md q-mb-md">
            <div class="text-h6 q-mb-sm">Wave forcing</div>
            <q-input v-model.number="hrms"       type="number" step="0.1" label="Hrms (m)" dense />
            <q-input v-model.number="tp"         type="number" step="0.5" label="Tp (s)" dense />
            <q-input v-model.number="swl"        type="number" step="0.1" label="SWL (m)" dense />
            <q-input v-model.number="duration_h" type="number" step="0.5" label="Duration (h)" dense />
          </q-card>

          <q-card class="q-pa-md q-mb-md">
            <div class="text-h6 q-mb-sm">Nature-Based Solution</div>
            <q-select v-model="nbs_type"
                      :options="['none','marsh','dune_grass','kelp','oyster_reef','breakwater']"
                      label="NBS type" dense emit-value map-options />
            <q-input v-model.number="nbs_z_min"   type="number" step="0.1"  label="Band z_min (m rel SWL)" dense />
            <q-input v-model.number="nbs_z_max"   type="number" step="0.1"  label="Band z_max (m rel SWL)" dense />
            <q-input v-model.number="nbs_crest_z" type="number" step="0.1"  label="Crest elev. (m, reef / breakwater)" dense />
            <q-input v-model.number="nbs_density" type="number" step="10"   label="Density (stems/m², vegetation)" dense />
            <q-input v-model.number="nbs_height"  type="number" step="0.05" label="Height (m, vegetation)" dense />
            <q-input v-model.number="nbs_cd"      type="number" step="0.1"  label="Drag Cd (vegetation)" dense />
          </q-card>

          <!-- Validation banner — Vue v-show reads the reactive field -->
          <div class="q-pa-sm q-mb-sm bg-yellow-2 text-orange-9"
               style="border-radius:4px;"
               v-show="validation.length > 0">
            ⚠ {{ validation }}
          </div>

          <q-btn label="Run simulation"
                 color="primary" size="lg" class="q-mt-md"
                 :loading="running"
                 :disable="running"
                 @click="run_clicked = true" />
        </div>

        <!-- ===================== RIGHT: status / plot / history ===== -->
        <div class="col-md-6 col-sm-12">

          <q-card class="q-pa-md q-mb-md">
            <div class="text-h6 q-mb-sm">Status</div>
            <q-linear-progress :value="progress" color="primary" class="q-mb-sm" />
            <pre class="text-mono">{{ status }}</pre>
          </q-card>

          <q-card class="q-pa-md q-mb-md">
            <div class="text-h6 q-mb-sm">Result</div>
            <img :src="plot_url" v-show="plot_url.length > 0"
                 style="max-width:100%; border:1px solid #ddd;" />
            <pre class="text-mono q-mt-sm">{{ volume_text }}</pre>
          </q-card>

          <q-card class="q-pa-md">
            <div class="text-h6 q-mb-sm">Recent runs</div>
            <q-list dense>
              <q-item v-for="(h, i) in history" :key="i">
                <q-item-section>
                  <pre class="text-mono">{{ h }}</pre>
                </q-item-section>
              </q-item>
            </q-list>
          </q-card>

        </div>
      </div>
    </div>
    """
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
