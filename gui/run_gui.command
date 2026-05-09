#!/usr/bin/env bash
# run_gui.command -- Double-click launcher for the CSHORE.jl GUI on macOS.
# (.command extension makes Finder treat the file as launchable.)
set -e
cd "$(dirname "$0")"

# Prefer python3 explicitly (macOS may not symlink `python`).
if command -v python3 >/dev/null 2>&1; then
    exec python3 cshore_gui.py
elif command -v python >/dev/null 2>&1; then
    exec python cshore_gui.py
else
    osascript -e 'display dialog "Python 3 not found.\n\nInstall from https://www.python.org/downloads/ or via Homebrew (brew install python), then re-run this file." buttons {"OK"} default button 1 with icon stop'
    exit 1
fi
