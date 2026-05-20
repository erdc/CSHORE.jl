#!/usr/bin/env bash
# Launcher for the Stipple/Genie web GUI. Mirrors qml_gui/run_qml.sh.
#
# 1. Kills any pre-existing julia processes that are running web_gui/app.jl —
#    these otherwise hold port 8000 and serve a stale model schema to the
#    browser, which manifests as "the interface doesn't load" (Stipple's
#    <div v-if="isready"> stays hidden because the JS can't reconcile the
#    cached old model with the new fields).
# 2. Runs Julia with --threads=auto so the simulation worker doesn't block
#    the WebSocket event loop.
set -euo pipefail
cd "$(dirname "$0")/.."

PORT="${PORT:-8000}"

# Identify any stale instances and terminate them. pkill is best-effort —
# we still continue if it finds nothing.
if pgrep -f "julia.*web_gui/app.jl" >/dev/null 2>&1; then
    echo "[run_web] found stale web_gui Julia process(es); terminating…"
    pkill -9 -f "julia.*web_gui/app.jl" || true
    sleep 1
fi

# If port is still occupied (something else holding it), warn loudly.
if lsof -nP -iTCP:"$PORT" -sTCP:LISTEN >/dev/null 2>&1; then
    echo "[run_web] WARNING: port $PORT still in use after pkill; the new"
    echo "[run_web]          process will fail to bind. Kill the holder:"
    lsof -nP -iTCP:"$PORT" -sTCP:LISTEN
fi

exec julia --threads=auto --project=web_gui web_gui/app.jl
