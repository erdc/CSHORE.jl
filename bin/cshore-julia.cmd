@echo off
REM cshore-julia.cmd — launcher for the CSHORE.jl simulation driver on Windows.
REM
REM Requires Julia 1.10+ on PATH (https://julialang.org/downloads/).
REM All arguments are forwarded to CSHORE.julia_main().
REM
REM Optional: if compile\build\cshore-julia-sysimage.dll exists (built by
REM   julia --project=compile compile\build_sysimage.jl
REM ), it is loaded automatically for ~10x faster startup.

setlocal

set "SCRIPT_DIR=%~dp0"
for %%I in ("%SCRIPT_DIR%..") do set "REPO_ROOT=%%~fI"

where julia >nul 2>nul
if errorlevel 1 (
    echo error: julia not found on PATH. Install Julia 1.10+ from 1>&2
    echo        https://julialang.org/downloads/ 1>&2
    exit /b 1
)

set "SYSIMAGE=%REPO_ROOT%\compile\build\cshore-julia-sysimage.dll"

if exist "%SYSIMAGE%" (
    julia --project="%REPO_ROOT%" --startup-file=no --color=yes --sysimage="%SYSIMAGE%" -e "using CSHORE; exit(CSHORE.julia_main())" -- %*
) else (
    julia --project="%REPO_ROOT%" --startup-file=no --color=yes -e "using CSHORE; exit(CSHORE.julia_main())" -- %*
)
exit /b %ERRORLEVEL%
