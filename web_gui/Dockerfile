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

# System deps:
#   - ffmpeg                     : CairoMakie record() for MP4 export
#   - libxcb-render0 / libxext6  : Cairo's optional X dependencies (some
#                                  Cairo JLLs link against these)
#   - ca-certificates / curl     : TLS for any HTTP fetches at runtime
#   - libstdc++6 / libgomp1      : OpenMP runtime for NCDatasets + HDF5
RUN apt-get update && apt-get install -y --no-install-recommends \
        ffmpeg \
        ca-certificates curl \
        libxcb-render0 libxext6 \
        libstdc++6 libgomp1 \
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

# Run Stipple / Genie in production mode by default (disables autoreload
# + cdn rewrite). Bind to 0.0.0.0 so Fly's proxy can reach the port.
ENV GENIE_ENV=prod
ENV HOST=0.0.0.0

# Pre-resolve + precompile the full dep tree at build time. This is the
# slow step (~10–15 min) but it means the first request after deploy
# doesn't have to wait for Julia to warm up.
RUN julia --project=/app/web_gui -e ' \
        using Pkg; \
        Pkg.develop(path="/app"); \
        Pkg.instantiate(); \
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
