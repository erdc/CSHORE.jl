#!/usr/bin/env bash
# run_gui.sh -- Launcher for the CSHORE.jl GUI on Linux.
set -e
cd "$(dirname "$0")"

if command -v python3 >/dev/null 2>&1; then
    exec python3 cshore_gui.py
elif command -v python >/dev/null 2>&1; then
    exec python cshore_gui.py
else
    echo "Python 3 not found." >&2
    echo "Install via your package manager:" >&2
    echo "    sudo apt install python3 python3-tk      (Debian/Ubuntu)" >&2
    echo "    sudo dnf install python3 python3-tkinter (Fedora)" >&2
    exit 1
fi
