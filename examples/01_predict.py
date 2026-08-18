"""
Example 1: predict what the model says for one set of conditions.

Edit DNA_LENGTH_BP, FORCE_PN and SALT_MM in config.py, then run this file. It
prints the buckling point, the end of the coexistence region, the torque carried
in between, and how the buckling point varies with salt.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import config
from supercoil import marko as m

print(f'{config.DNA_LENGTH_BP} bp at {config.FORCE_PN} pN in '
      f'{config.SALT_MM} mM monovalent salt')
print(f'A = {config.A_NM} nm, C = {config.C_NM} nm, '
      f'P = {m.P_of_salt():.2f} nm (derived from salt)')
print()
print(f'  {"relaxed linking number":<28}{m.lk0():>10.2f} turns')
print(f'  {"buckling transition":<28}{m.dLk_s():>10.2f} turns')
print(f'  {"coexistence ends":<28}{m.dLk_p():>10.2f} turns')
print(f'  {"torque in coexistence":<28}{m.torque_coexist():>10.3f} pN nm'
      f'   ({m.torque_coexist() / config.KT_PN_NM:.2f} kT)')
print()
print('Buckling point versus salt:')
for salt in (10, 25, 50, 100, 200, 500):
    P = m.P_of_salt(salt)
    print(f'  {salt:>4} mM   P = {P:5.2f} nm   '
          f'buckling = {m.dLk_s(P=P):5.2f}   coexistence ends = {m.dLk_p(P=P):5.2f}')
