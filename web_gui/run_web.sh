#!/usr/bin/env bash
# Launcher for the Stipple/Genie web GUI. Mirrors qml_gui/run_qml.sh.
# Runs Julia with --threads=auto so the simulation worker doesn't block
# the WebSocket event loop.
set -euo pipefail
cd "$(dirname "$0")/.."
exec julia --threads=auto --project=web_gui web_gui/app.jl
