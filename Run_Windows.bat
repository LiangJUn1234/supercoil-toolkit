@echo off
rem Double-click this file to start the program on Windows.
rem It looks for Python, then hands over to run.py.

cd /d "%~dp0"

where python >nul 2>nul
if %errorlevel%==0 (
    python run.py
    goto done
)

where py >nul 2>nul
if %errorlevel%==0 (
    py run.py
    goto done
)

echo.
echo  Python was not found on this computer.
echo.
echo  Install Python from https://www.python.org/downloads/
echo  During installation, tick "Add Python to PATH".
echo  Then double-click this file again.
echo.

:done
pause
