"""
Example 2: fit measured hat curves and recover P and the buckling point.

Usage:
    python examples/02_fit_hatcurve.py file1.xlsx [file2.txt ...]

Conditions are taken from config.py. Both estimators are reported; the
whole-curve fit is the one to use, and the local intersection is printed only so
the difference is visible.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from supercoil import io, fitting

if len(sys.argv) < 2:
    sys.exit('Usage: python examples/02_fit_hatcurve.py <data file> [...]')

for path in sys.argv[1:]:
    print('=' * 68)
    print(os.path.basename(path))
    print('=' * 68)
    for label, turns, z in io.read_hat_curve(path):
        usable, reason = io.quality_check(turns, z)
        if not usable:
            print(f'  [{label}] skipped: {reason}')
            continue
        g = fitting.fit_global(turns, z)
        if not g['success']:
            print(f'  [{label}] fit failed: {g["message"]}')
            continue
        print(f'  [{label}]  {len(turns)} points, peak at {g["t0"]:.1f} turns, '
              f'L_eff {g["L_eff"]:.2f} um, residual {g["rms"]:.3f} um')
        print(f'      whole-curve fit   P = {g["P"]:5.2f} nm   '
              f'buckling = {g["dLk_s"]:5.2f}   coexistence ends = {g["dLk_p"]:5.2f}   '
              f'torque = {g["torque"]:.2f} pN nm')
        s = fitting.fit_segmented(turns, z)
        if s['success']:
            print(f'      local intersection  buckling = {s["dLk_s"]:5.2f}   '
                  f'(biased low by 2-3 turns; do not use for quantitative work)')
