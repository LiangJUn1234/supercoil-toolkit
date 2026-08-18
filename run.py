"""
Launcher. Run this file to open the program.

WHAT THIS FILE DOES AND WHY IT IS SEPARATE
------------------------------------------
This is the only file a user needs to run. Its job is to fail helpfully rather
than cryptically.

A missing package normally produces an ImportError traceback, which tells someone
who does not write Python nothing useful. So nothing scientific is imported at the
top of this file. Instead the launcher first checks the Python version, then checks
each required package one at a time, and only then hands over to the interface. If
anything is missing, the user gets a window naming the packages and giving the one
command that installs them, with the option to install them automatically.

tkinter is used for those messages because it ships with Python itself, so it is
available even when nothing else is. If tkinter is somehow absent too, the same
text is printed to the terminal.
"""

import subprocess
import sys

MIN_PYTHON = (3, 8)
REQUIRED = {
    'numpy': 'numpy',
    'scipy': 'scipy',
}
OPTIONAL = {
    'matplotlib': 'matplotlib (only needed to draw figures)',
    'pandas': 'pandas (only needed to read data files)',
    'openpyxl': 'openpyxl (only needed to read .xlsx files)',
}


def _dialog(title, message):
    """Show a message without depending on anything outside the standard library."""
    try:
        import tkinter as tk
        from tkinter import messagebox
        root = tk.Tk()
        root.withdraw()
        messagebox.showerror(title, message)
        root.destroy()
    except Exception:
        print(f'\n{title}\n{"-" * len(title)}\n{message}\n')


def _ask(title, message):
    try:
        import tkinter as tk
        from tkinter import messagebox
        root = tk.Tk()
        root.withdraw()
        answer = messagebox.askyesno(title, message)
        root.destroy()
        return answer
    except Exception:
        return input(f'{message}  [y/N] ').strip().lower().startswith('y')


def missing(packages):
    out = []
    for module in packages:
        try:
            __import__(module)
        except ImportError:
            out.append(module)
    return out


def main():
    if sys.version_info < MIN_PYTHON:
        _dialog('Python is too old',
                f'This program needs Python {MIN_PYTHON[0]}.{MIN_PYTHON[1]} or newer.\n'
                f'You are running {sys.version.split()[0]}.\n\n'
                f'Install a current Python from python.org, or use the Anaconda '
                f'distribution, and run this file again.')
        return 1

    absent = missing(REQUIRED)
    if absent:
        names = ' '.join(absent)
        message = ('This program needs a few standard scientific Python packages, '
                   'and the following are not installed:\n\n'
                   f'    {names}\n\n'
                   'Install them by running this command in a terminal:\n\n'
                   f'    {sys.executable} -m pip install {names}\n\n'
                   'Shall I try to install them now?')
        if _ask('Missing packages', message):
            try:
                subprocess.check_call([sys.executable, '-m', 'pip', 'install', *absent])
            except Exception as exc:
                _dialog('Installation failed',
                        f'pip could not install the packages:\n\n{exc}\n\n'
                        f'Install them manually with:\n'
                        f'    {sys.executable} -m pip install {names}')
                return 1
            absent = missing(REQUIRED)
        if absent:
            _dialog('Cannot start',
                    'The required packages are still missing, so the program '
                    'cannot start.\n\nInstall them with:\n'
                    f'    {sys.executable} -m pip install {" ".join(absent)}')
            return 1

    absent_optional = missing(OPTIONAL)
    if absent_optional:
        print('Note: these optional packages are absent, so some features will be '
              'unavailable until they are installed:')
        for module in absent_optional:
            print(f'    {OPTIONAL[module]}')
        print(f'\n    {sys.executable} -m pip install {" ".join(absent_optional)}\n')

    try:
        import tkinter  # noqa: F401
    except ImportError:
        _dialog('No graphical support',
                'Python was installed without tkinter, so the window cannot open.\n\n'
                'On Linux install the system package python3-tk. On Windows and macOS '
                'reinstall Python from python.org, which includes it.\n\n'
                'The command-line examples in the examples folder still work.')
        return 1

    from supercoil.gui import main as gui_main
    gui_main()
    return 0


if __name__ == '__main__':
    sys.exit(main())
