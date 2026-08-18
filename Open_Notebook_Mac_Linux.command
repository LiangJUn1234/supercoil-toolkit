#!/bin/bash
# Double-click this file to open the notebook on macOS, or run it in a terminal
# on Linux. It starts Jupyter in this folder, so the toolkit files are found.

cd "$(dirname "$0")" || exit 1

if command -v jupyter >/dev/null 2>&1; then
    echo "Starting Jupyter Lab. Your browser should open in a moment."
    echo "Close this terminal window when you are finished."
    jupyter lab Supercoil_Toolkit.ipynb
elif command -v python3 >/dev/null 2>&1 && python3 -c "import jupyterlab" 2>/dev/null; then
    python3 -m jupyter lab Supercoil_Toolkit.ipynb
else
    echo
    echo " Jupyter was not found."
    echo
    echo " Install it with:"
    echo "     python3 -m pip install jupyterlab"
    echo
    echo " Or install the Anaconda distribution, which includes it:"
    echo "     https://www.anaconda.com/download"
    echo
    read -r -p "Press Return to close. " _
fi
