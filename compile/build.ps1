# build.ps1 — Build the CSHORE standalone binary on Windows.
#
# Prerequisites:
#   * Julia 1.10+ on PATH  (https://julialang.org/downloads/)
#   * Visual Studio Build Tools (C compiler) — usually already present
#     if you installed Julia via the official installer.
#
# Usage (from a PowerShell prompt):
#   .\compile\build.ps1 [output_dir]
#
# The output directory defaults to compile\build\cshore-julia-windows-<arch>.

$ErrorActionPreference = "Stop"

$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$RepoRoot  = Resolve-Path (Join-Path $ScriptDir "..")

if (-not (Get-Command julia -ErrorAction SilentlyContinue)) {
    Write-Error "julia not found on PATH. Install from https://julialang.org/downloads/"
    exit 1
}

Set-Location $RepoRoot
& julia "--project=$ScriptDir" (Join-Path $ScriptDir "build.jl") @args
exit $LASTEXITCODE
