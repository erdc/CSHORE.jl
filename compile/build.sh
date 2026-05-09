#!/usr/bin/env bash
# build.sh — Build the CSHORE standalone binary on macOS or Linux.
#
# Prerequisites:
#   • Julia 1.10+ on PATH  (https://julialang.org/downloads/)
#   • A working C compiler (Xcode CLT on macOS; gcc/clang on Linux)
#
# Usage:
#   ./compile/build.sh [output_dir]
#
# The output directory defaults to compile/build/cshore-julia-<os>-<arch>.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

if ! command -v julia >/dev/null 2>&1; then
    echo "error: julia not found on PATH. Install from https://julialang.org/downloads/" >&2
    exit 1
fi

cd "$REPO_ROOT"
exec julia --project="$SCRIPT_DIR" "$SCRIPT_DIR/build.jl" "$@"
