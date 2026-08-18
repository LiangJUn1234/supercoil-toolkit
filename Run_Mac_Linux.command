#!/bin/bash
# Double-click this file to start the program on macOS, or run it in a terminal
# on Linux. It looks for Python 3, then hands over to run.py.

cd "$(dirname "$0")" || exit 1

if command -v python3 >/dev/null 2>&1; then
    python3 run.py
elif command -v python >/dev/null 2>&1; then
    python run.py
else
    echo
    echo " Python 3 was not found on this computer."
    echo
    echo " On macOS:  install it from https://www.python.org/downloads/"
    echo " On Linux:  sudo apt install python3 python3-tk    (Debian/Ubuntu)"
    echo "            sudo dnf install python3 python3-tkinter (Fedora)"
    echo
fi

echo
read -r -p "Press Return to close this window. " _
