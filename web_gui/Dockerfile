# =============================================================================
# CSHORE.jl Web GUI — Fly.io deploy image
#
# Build from the REPO ROOT (one level above web_gui/) because the Stipple app
# Pkg.develop()s the parent CSHORE package, so the build needs both web_gui/
# and the top-level src/ in the same build context.
#
#   $ fly deploy        # uses the top-level fly.toml; it points here
#
# Image size: ~1.6 GB (Julia runtime + precompiled depot + ffmpeg).
# Build time: ~15–20 min on a fresh Fly remote builder.
# =============================================================================

# Julia version must match the resolved Manifest (web_gui/Manifest.toml).
FROM julia:1.12-bookworm

# System deps. Makie's "headless docker" stack — CairoMakie's
# Cairo/Pango precompile path needs all of these present on the host
# even though Julia bundles JLL versions, because Pango touches
# fontconfig at compile time and fontconfig requires system fonts +
# its own cache. Without these you'll see:
#
#   "Failed to precompile Makie / CairoMakie"
#
# with an underlying "Fontconfig error: Cannot load default config"
# or "could not load library libpango-1.0.so.0".
RUN apt-get update && apt-get install -y --no-install-recommends \
        ffmpeg \
        ca-certificates curl \
        libstdc++6 libgomp1 \
        # --- Cairo / Pango / Fontconfig stack required by CairoMakie ---
        libcairo2 libpango-1.0-0 libpangocairo-1.0-0 \
        libfreetype6 libharfbuzz0b libfontconfig1 \
        libgdk-pixbuf-2.0-0 \
        # X libs Cairo's surface backends link against
        libxcb-render0 libxext6 libxrender1 libx11-6 \
        # System fonts so fontconfig has something to enumerate
        fontconfig fonts-dejavu-core fonts-liberation \
    && fc-cache -fv \
    && rm -rf /var/lib/apt/lists/*

# Set up the project. Build context is the repo root (set in fly.toml's
# build.dockerfile section), so this COPY brings everything in.
WORKDIR /app
COPY . /app

# Sanity check the layout that follows. If any of these are missing the
# precompile step below will fail loudly, which is what we want.
RUN test -f /app/Project.toml \
 && test -f /app/web_gui/Project.toml \
 && test -f /app/web_gui/Manifest.toml \
 && test -f /app/web_gui/app.jl

# Make sure the depot lives somewhere persistent and discoverable.
ENV JULIA_DEPOT_PATH=/app/.julia
ENV JULIA_PROJECT=/app/web_gui

# Force Julia single-threaded during the build. We're typically running
# `fly deploy --local-only` from Apple Silicon, which means Docker is
# emulating linux/amd64 under QEMU. Julia's threaded Task scheduler and
# Pkg's parallel artifact downloads are known to segfault under that
# emulation (signal 11 in Pkg.Operations.download_artifacts). Pinning
# to 1 thread during the build sidesteps the entire class of crashes
# at the cost of slightly slower downloads. The runtime CMD below
# still uses --threads=auto, so the deployed server gets multi-thread.
ENV JULIA_NUM_THREADS=1

# Run Stipple / Genie in production mode by default (disables autoreload
# + cdn rewrite). Bind to 0.0.0.0 so Fly's proxy can reach the port.
ENV GENIE_ENV=prod
ENV HOST=0.0.0.0

# Pre-resolve + precompile the full dep tree at build time. This is the
# slow step (~10–15 min) but it means the first request after deploy
# doesn't have to wait for Julia to warm up.
# Bootstrap the project: dev-install CSHORE from its path, instantiate
# the manifest, then force-precompile the dep tree by `using` every
# top-level dep.
#
# About Pkg.develop: we wrap it in try/catch because on Fly's REMOTE
# builder (Julia stdlib pins disagree slightly with our manifest) it
# raises "could not find entry with uuid … (Crayons)" mid-resolve.
# Locally — where the docker image's Julia matches the one used to
# generate web_gui/Manifest.toml — Pkg.develop is harmless and is
# REQUIRED so that the CSHORE source at /app/src/CSHORE.jl gets
# properly registered for the extension precompile pass. Without it
# Julia errors out on:
#   ERROR: Precompiling: failed to find source of parent package CSHORE
# when CSHOREMakieExt / CSHOREDataExt try to precompile.
#
# This RUN step assumes you're using `fly deploy --local-only` (not
# Fly's remote builder). If you ever switch to the remote builder,
# swap to web_gui/Dockerfile.lazy-precompile or .chunked-precompile.
RUN julia --project=/app/web_gui -e ' \
        using Pkg; \
        try Pkg.develop(path="/app") catch e \
            @warn "Pkg.develop raised — continuing; check the manifest is consistent with the Julia stdlib pins" exception=e \
        end; \
        Pkg.instantiate(verbose=true); \
        @info "instantiated"; \
        using GenieFramework, Stipple, StippleUI, CSHORE, \
              CairoMakie, NCDatasets, JSON3, CSV, DataFrames, Dates; \
        @info "all GUI deps loaded — precompile cache primed"; \
    '

# The app binds to $PORT (default 8000); Fly will set this. EXPOSE is
# informational — the actual binding is in app.jl + ENV.
EXPOSE 8000

# Run the server. `exec` form so signals (SIGTERM from Fly) reach Julia.
CMD ["julia", "--threads=auto", "--project=/app/web_gui", "/app/web_gui/app.jl"]
