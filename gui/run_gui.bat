@echo off
REM run_gui.bat -- Launch the cross-platform CSHORE.jl GUI on Windows.
REM Tries `py -3` first (the Windows Python launcher), then falls back to
REM `python` on PATH.

cd /d "%~dp0"

where py >nul 2>nul
if %ERRORLEVEL%==0 (
    py -3 cshore_gui.py
    goto :end
)

where python >nul 2>nul
if %ERRORLEVEL%==0 (
    python cshore_gui.py
    goto :end
)

echo.
echo Python 3 not found on PATH.
echo Install from https://www.python.org/downloads/ and re-run this file.
echo (Make sure the "Add Python to PATH" box is checked during install.)
echo.
pause
:end
