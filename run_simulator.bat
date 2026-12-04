@echo off
REM Small Turbojet Thrust Simulator - launcher
REM 1. Runs the Python simulator and prints the results.
REM 2. Opens the browser interface (thrust_simulator.html).
REM The browser part needs no Python. The results part needs Python 3.

cd /d "%~dp0"

echo.
echo ============================================================
echo  Running the Python simulator...
echo ============================================================
where python >nul 2>nul
if %errorlevel%==0 (
    python thrust_simulator.py
) else (
    where py >nul 2>nul
    if %errorlevel%==0 (
        py thrust_simulator.py
    ) else (
        echo Python 3 was not found. Skipping the console results.
        echo Install Python 3 from https://www.python.org to see them.
    )
)

echo.
echo ============================================================
echo  Opening the interface in your browser...
echo ============================================================
start "" "%~dp0thrust_simulator.html"

echo.
pause
