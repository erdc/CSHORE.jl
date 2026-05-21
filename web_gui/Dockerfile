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

# Run Stipple / Genie in production mode by default (disables autoreload
# + cdn rewrite). Bind to 0.0.0.0 so Fly's proxy can reach the port.
ENV GENIE_ENV=prod
ENV HOST=0.0.0.0

# Pre-resolve + precompile the full dep tree at build time. This is the
# slow step (~10–15 min) but it means the first request after deploy
# doesn't have to wait for Julia to warm up.
# NOTE on Pkg.develop: do NOT call it here. The committed
# web_gui/Manifest.toml already has CSHORE pinned via `path = ".."`
# which resolves to /app inside the container. Calling
# Pkg.develop(path="/app") on top of that triggers a manifest
# re-resolve that fails with "could not find entry with uuid …"
# (Crayons / REPL transitive mismatch) when the running Julia's
# stdlib pins disagree with the manifest's. Pkg.instantiate() alone
# downloads packages without version negotiation.
RUN julia --project=/app/web_gui -e ' \
        using Pkg; \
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
