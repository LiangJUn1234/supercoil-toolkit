"""
Validation suite.

WHAT THIS CHECKS AND WHY IT MATTERS
-----------------------------------
Run this after changing anything in config.py, and after changing anything in the
package itself. It is the fastest way to find out whether the model chain still
works, and it takes about half a minute.

There are three groups of checks.

The first group compares the code against numbers published in Marko (2007), which
are external to this implementation and so cannot be satisfied by a self-consistent
mistake. The strongest of these is the critical force at which a plectoneme starts
to be pulled out: Marko states it is about 0.5 pN for a supercoiling density of
0.05 with A = 50, C = 95 and P = 24 nm, and this is entirely independent of the
buckling point machinery. The other two verify that the closed-form torque of
Eq. (17) agrees with the torque implied by the double-tangent construction, and
that the construction itself really is a common tangent.

The second group is a round trip. Synthetic hat curves are generated from known
parameters, noise is added, and both estimators are asked to recover the buckling
point. Because the true answer is known, this measures bias rather than
consistency. It is how the systematic error of the local intersection method was
found, and it is why fit_global is the recommended estimator: the local method
drifts low as noise increases, and the whole-curve fit does not.

The third group is a set of physical sanity checks — the plectonemic stiffness must
fall as salt rises, the buckling point must rise with force, torque must be
positive and of the right order, extension must decrease monotonically. These would
catch a sign error or a units error that the first two groups could conceivably
survive.

A failure prints which check failed and returns a non-zero exit status.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from supercoil import marko as m, fitting as fit

FAILURES = []


def check(name, condition, detail=''):
    print(f"  [{'PASS' if condition else 'FAIL'}] {name}" + (f'   {detail}' if detail else ''))
    if not condition:
        FAILURES.append(name)


print('=' * 70)
print('1. External check points from Marko (2007)')
print('=' * 70)

fp = m.f_p(0.05, A=50, C=95, P=24)
check('Section II.D: f_p is about 0.5 pN', abs(fp - 0.5) < 0.1, f'got {fp:.4f} pN')

w0 = m.omega0()
torque_eq17 = m.torque_coexist(A=50, C=95, P=24, f=0.45)
torque_from_construction = (m.c_s_effective(95, 50, 0.45)
                            * m.sigma_s(A=50, C=95, P=24, f=0.45) / w0)
check('Eq. (17) agrees with the double-tangent torque',
      abs(torque_eq17 - torque_from_construction) < 1e-9,
      f'{torque_eq17:.6f} vs {torque_from_construction:.6f}')

A, C, P, f = 50.0, 95.0, 24.0, 0.45
cs = m.c_s_effective(C, A, f)
p = m.p_stiff(P)
g = m.g_stretch(f, A)
ss = m.sigma_s(A=A, C=C, P=P, f=f)
sp = m.sigma_p(A=A, C=C, P=P, f=f)
tangent_slope = (-g + 0.5 * cs * ss ** 2 - 0.5 * p * sp ** 2) / (ss - sp)
check('the two tangent points really share a tangent',
      abs(tangent_slope - cs * ss) < 1e-8,
      f'difference {abs(tangent_slope - cs * ss):.2e}')
check('buckling precedes the end of coexistence', ss < sp, f'{ss:.5f} < {sp:.5f}')

print()
print('=' * 70)
print('2. Round trip on synthetic data, where the answer is known')
print('=' * 70)

rng = np.random.default_rng(0)
truth = m.dLk_s(A=50, C=95, P=24, f=0.45, n_bp=6000)
turns = np.arange(-30, 31, dtype=float)

for noise in (0.02, 0.05, 0.10):
    global_estimates, local_estimates = [], []
    for _ in range(40):
        z = (1.9 * m.z_over_L(turns / m.lk0(6000), A=50, C=95, P=24, f=0.45)
             + rng.normal(0, noise, len(turns)))
        rg = fit.fit_global(turns, z, A=50, C=95, f=0.45, n_bp=6000)
        rs = fit.fit_segmented(turns, z)
        if rg['success']:
            global_estimates.append(rg['dLk_s'])
        if rs['success']:
            local_estimates.append(rs['dLk_s'])
    bias_global = np.mean(global_estimates) - truth
    bias_local = np.mean(local_estimates) - truth if local_estimates else np.nan
    check(f'whole-curve fit is unbiased at {noise:.2f} um noise',
          abs(bias_global) < 0.25, f'bias {bias_global:+.3f} (truth {truth:.3f})')
    print(f'         local intersection method, same data: bias {bias_local:+.3f}')

print()
print('=' * 70)
print('3. Physical sanity')
print('=' * 70)

check('P falls as salt rises', m.P_of_salt(10) > m.P_of_salt(200),
      f'{m.P_of_salt(10):.2f} -> {m.P_of_salt(200):.2f} nm')
check('buckling point rises with force', m.dLk_s(f=0.3) < m.dLk_s(f=0.8),
      f'{m.dLk_s(f=0.3):.2f} -> {m.dLk_s(f=0.8):.2f} turns')
check('coexistence torque is positive and of order 1-20 pN nm',
      1 < m.torque_coexist() < 20, f'{m.torque_coexist():.3f} pN nm')
extension = m.z_over_L(np.array([0.0, 0.005, 0.02, 0.06, 0.2]))
check('extension decreases monotonically and stays non-negative',
      np.all(np.diff(extension) <= 1e-12) and np.all(extension >= -1e-12),
      f'{np.round(extension, 4)}')

print()
print('=' * 70)
print('all checks passed' if not FAILURES
      else f'{len(FAILURES)} failed: ' + ', '.join(FAILURES))
print('=' * 70)
sys.exit(1 if FAILURES else 0)
