@echo off
rem Double-click this file to open the notebook on Windows.
rem It starts Jupyter in this folder, so the toolkit files are always found.

cd /d "%~dp0"

rem Refuse to run from inside a zip file, which is a common mistake: Windows
rem lets you browse a zip without extracting, but Python cannot import from it.
echo %~dp0 | find /i ".zip" >nul
if not errorlevel 1 (
    echo.
    echo  It looks like you are running this from inside a ZIP file.
    echo.
    echo  Right-click the ZIP, choose "Extract All", and run this file from
    echo  the extracted folder instead.
    echo.
    pause
    exit /b 1
)

where jupyter >nul 2>nul
if %errorlevel%==0 (
    echo Starting Jupyter Lab. Your browser should open in a moment.
    echo Close this black window when you are finished.
    jupyter lab Supercoil_Toolkit.ipynb
    goto done
)

where python >nul 2>nul
if %errorlevel%==0 (
    echo Jupyter not found, trying via Python...
    python -m jupyter lab Supercoil_Toolkit.ipynb
    if not errorlevel 1 goto done
    echo.
    echo  Jupyter is not installed. Install it with:
    echo.
    echo      python -m pip install jupyterlab
    echo.
    echo  Or install the Anaconda distribution, which includes it.
    goto done
)

echo.
echo  Python was not found on this computer.
echo.
echo  Install the Anaconda distribution from https://www.anaconda.com/download
echo  which includes Python and Jupyter, then run this file again.
echo.

:done
pause
