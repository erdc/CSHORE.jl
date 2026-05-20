# CSHORE.jl Web GUI (scaffold)

Browser-based GUI for CSHORE.jl quick-runs, built with
[GenieFramework](https://genieframework.com) + [Stipple](https://github.com/GenieFramework/Stipple.jl).
Companion to `qml_gui/` — same physics, same `run_simulation!` call,
different front-end.

## Status: scaffold

A minimal but working starting point that demonstrates the architecture:

- Form for case / geometry / waves / one NBS slot
- Validation banner (live, on every field edit)
- Run button → background simulation on `Threads.@spawn`
- Status + progress bar stream to the browser over WebSocket
- Result plot served back as a static PNG
- Recent-runs list (in-memory)

**What's intentionally NOT here yet** (compared with `qml_gui/`):

- Second NBS slot, SLR, tide overlay
- Snow / permafrost UI
- CSV upload for bathy / waves / thermal
- MP4 movie generation
- Preset save/load + bundled preset library
- Click-to-enlarge plot
- Param-diff / runtime-estimate / per-run history JSON

These all map cleanly onto the same `@in`/`@out`/`@onbutton` pattern;
extend `app.jl` the same way the QML version does.

## Run locally

```bash
julia --project=web_gui --threads=auto web_gui/app.jl
```

Then open <http://localhost:8000>. First launch resolves the Genie/Stipple
dependency stack (~5 min download); subsequent launches are seconds.

## Deploy on JuliaHub

JuliaHub natively hosts Genie applications — no Dockerfile required.

1. Push this repo to GitHub (`web_gui/` directory must be on `main`).
2. JuliaHub → **Applications** → **New Application**.
3. Connect your GitHub repo.
4. Set:
   - **Project directory:** `web_gui`
   - **Entry-point file:** `web_gui/app.jl`
   - **Compute size:** at minimum 2 vCPU / 4 GB RAM (CairoMakie + CSHORE
     compile takes memory).
5. Hit **Deploy**. JuliaHub:
   - Resolves your `Project.toml` against the public Julia registry,
   - Precompiles everything once at build time,
   - Serves the app at `https://<your-app>.juliahub.app` with HTTPS,
   - Restarts on push to the tracked branch.

`Genie.up()` reads `$PORT` and `$HOST` from the environment — JuliaHub sets
these automatically.

## Architecture notes (for future development)

### Reactivity model

The `@app begin … end` block defines the reactive store:

- `@in field = default` — two-way binding; the browser writes back.
- `@out field = default` — Julia writes, browser reads.
- `@onbutton field begin … end` — fires when the named `@in` goes true.
- `@onchange a, b, c begin … end` — fires whenever any of these change.

This maps almost 1-to-1 onto the QML GUI's `JuliaPropertyMap` + Observable
pattern — porting `_do_run` / `_apply_slot!` / `_make_plot` from
`qml_gui/cshore_qml.jl` is mostly mechanical substitution.

### Threading

The simulation is launched on a `Threads.@spawn` worker so the WebSocket
event loop stays responsive. Status and progress updates are bare
assignments to `@out` fields; Stipple's diff engine pushes them to the
browser automatically.

If you launch with `--threads=auto` you get parallel runs; without it
the UI will freeze for the duration of each run. JuliaHub instances
default to multithreaded.

### Static-file serving

PNG plots and (future) MP4 movies are saved into `web_gui/public/`,
which Genie serves at `/public/<file>` by default. A cache-busting
`?t=<ms>` query is appended to `plot_url` so the browser always reloads.

### Shared logic with qml_gui/

Right now `_planar_beach` and `_beach_dune` are duplicated in this
scaffold. The right move before further development is to extract the
non-UI logic out of `qml_gui/cshore_qml.jl` (the `_do_run`, `_apply_slot!`,
`_make_plot`, CSV loaders, profile generators) into a shared
`cshore_core/` module that both `qml_gui/` and `web_gui/` import. That
prevents two divergent copies of the same physics-dispatch code.

## Resource limits to add before public deploy

The scaffold is fine for an internal/team deploy. Before exposing the
URL publicly:

1. **Server-side parameter caps.** Reject any request where
   `duration_h * 3600 / dx_m^2 > some_threshold` to prevent
   compute-bomb attacks.
2. **Auth or invite-only.** Even a single hard-coded API key in the
   header is enough for a small team.
3. **Output directory janitor.** Cron a cleanup job that deletes runs
   older than N days; otherwise the public/ + runs/ dirs grow forever.
4. **One-job-at-a-time queue.** Right now two concurrent users will both
   `Threads.@spawn` — fine if you have enough cores; otherwise wrap the
   `@onbutton` body in a `lock(simulation_mutex)` block.
