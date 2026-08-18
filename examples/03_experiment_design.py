"""
Example 3: how many tethers a planned comparison needs.

Two conclusions come out of this, both explained at length in supercoil/design.py.
Neither force nor DNA length changes the required sample size, because the
tether-to-tether scatter scales with the signal. Measuring both conditions on the
same tether does change it, by about a factor of ten.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import config
from supercoil import design

SALTS = [10, 25, 50, 100, 200]

print(f'{config.DNA_LENGTH_BP} bp at {config.FORCE_PN} pN')
print()
print('Predicted buckling point:')
for salt in SALTS:
    r = design.predict(salt)
    print(f'  {salt:>4} mM   P = {r["P_nm"]:5.2f} nm   '
          f'buckling = {r["dLk_s"]:5.2f}   coexistence ends = {r["dLk_p"]:5.2f}   '
          f'torque = {r["torque"]:.2f} pN nm')

print()
print('Tethers needed per condition:')
print(design.design_table(SALTS).to_string(index=False,
                                           float_format=lambda v: f'{v:8.2f}'))

print()
print('Does raising the force or using longer DNA help? (comparing 10 vs 200 mM)')
print(f'  {"condition":<20}{"shift":>9}{"unpaired":>11}{"paired":>9}')
for kb, force in [(6, 0.30), (6, 0.45), (6, 0.80), (11, 0.45), (20, 0.45)]:
    n_bp = kb * 1000
    shift = abs(design.predict(10, force, n_bp)['dLk_s']
                - design.predict(200, force, n_bp)['dLk_s'])
    print(f'  {f"{kb} kb, {force} pN":<20}{shift:>9.2f}'
          f'{design.n_required(10, 200, force, n_bp, False):>11.0f}'
          f'{design.n_required(10, 200, force, n_bp, True):>9.0f}')
print()
print('The unpaired column barely moves: signal and between-tether noise scale')
print('together. Pairing is the only effective lever.')
