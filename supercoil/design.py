"""
Deciding how many tethers an experiment needs.

THE QUESTION THIS MODULE ANSWERS
--------------------------------
Suppose the plan is to measure the buckling point at two salt concentrations and
ask whether it moved. How many tethers must be measured at each concentration for
the answer to be statistically meaningful? The model supplies the expected size of
the effect, and measurements on real data supply the scatter, so the required
sample size follows from a standard two-sample power calculation.

The numbers this produces are sobering and useful in equal measure. They are also
the reason the module exists: this calculation is cheap, and doing it before the
experiment costs nothing compared with discovering afterwards that the design
could never have resolved the effect.

THE CENTRAL FINDING: FORCE AND DNA LENGTH ARE NOT LEVERS
--------------------------------------------------------
The instinct when an effect is too small is to make it bigger, and both force and
DNA length do make the buckling point move further in absolute turns. Comparing
10 to 200 mM salt, the shift grows from about one turn on a 6 kb construct at
0.45 pN to nearly four turns on a 20 kb construct.

It does not help. The tether-to-tether scatter in the buckling point is
proportional, not fixed: it originates in real variation of the plectonemic
stiffness between molecules, and so it scales with the buckling point in exactly
the way the signal does. Working through the arithmetic, the required sample size
comes out near thirty-four for every combination of force and length. The
signal-to-noise ratio is invariant.

THE LEVER THAT DOES WORK: PAIRING
---------------------------------
If the same tether is measured at both salt concentrations, exchanging buffer in
between, the between-tether variation cancels in the difference. What remains is
measurement noise alone, which is about four times smaller in relative terms. The
required sample size falls from roughly thirty-four to roughly three.

This is a change in the order of operations, not in the apparatus, which is why it
is worth pointing out: buffer exchange while holding a tether is routine in a flow
cell.

Two cautions belong with that number. First, the measurement-noise figure behind
it comes from synthetic data; the real repeatability of a buckling-point
measurement across a buffer exchange on one tether has not been measured, and it
is the largest untested assumption in this module. Second, the between-tether
scatter itself was estimated from sixteen curves, so all of these sample sizes
should be read as order-of-magnitude guidance rather than precise requirements.

A SECOND PRACTICAL POINT: SPACE THE CONDITIONS WIDELY
-----------------------------------------------------
Because the salt dependence is logarithmic and weak, neighbouring concentrations
are nearly indistinguishable. Going from 50 to 100 mM moves the buckling point by
about a quarter of a turn, which needs some six hundred tethers unpaired. Widely
spaced endpoints, 10 against 200 mM, need thirty-four. A dense ladder of
concentrations is a poor use of instrument time compared with two well-separated
points measured properly.
"""

import numpy as np
from scipy.stats import norm

import config as _cfg
from . import marko as _m
from .guard import check_all


def _z_sum():
    """Sum of the normal quantiles entering the sample-size formula."""
    return norm.ppf(1 - _cfg.ALPHA / 2) + norm.ppf(_cfg.POWER)


def predict(salt_mM=None, force_pN=None, n_bp=None):
    """Predicted buckling point, coexistence end and torque for one condition."""
    check_all(SALT_MM=salt_mM, FORCE_PN=force_pN, DNA_LENGTH_BP=n_bp)
    P = float(_m.P_of_salt(salt_mM))
    return dict(P_nm=P,
                dLk_s=float(_m.dLk_s(P=P, f=force_pN, n_bp=n_bp)),
                dLk_p=float(_m.dLk_p(P=P, f=force_pN, n_bp=n_bp)),
                torque=float(_m.torque_coexist(P=P, f=force_pN)))


def n_required(salt_a, salt_b, force_pN=None, n_bp=None, paired=False):
    """Tethers needed per condition to resolve two salt concentrations."""
    a = predict(salt_a, force_pN, n_bp)['dLk_s']
    b = predict(salt_b, force_pN, n_bp)['dLk_s']
    delta = abs(a - b)
    if delta == 0:
        return np.inf
    mean = (a + b) / 2
    if paired:
        sd = _cfg.CV_MEASURE * mean * np.sqrt(2)
        return (_z_sum() * sd / delta) ** 2
    sd = _cfg.CV_TETHER * mean
    return 2 * (_z_sum() * sd / delta) ** 2


def design_table(salts, force_pN=None, n_bp=None):
    """Pairwise sample-size table for a list of salt concentrations."""
    import pandas as pd
    rows = []
    for i, a in enumerate(salts):
        for b in salts[i + 1:]:
            pa = predict(a, force_pN, n_bp)
            pb = predict(b, force_pN, n_bp)
            rows.append(dict(salt_a=a, salt_b=b,
                             dLk_s_a=pa['dLk_s'], dLk_s_b=pb['dLk_s'],
                             delta=abs(pa['dLk_s'] - pb['dLk_s']),
                             n_unpaired=np.ceil(n_required(a, b, force_pN, n_bp, False)),
                             n_paired=np.ceil(n_required(a, b, force_pN, n_bp, True))))
    return pd.DataFrame(rows)
