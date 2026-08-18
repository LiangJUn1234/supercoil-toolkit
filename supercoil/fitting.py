"""
Recovering DNA elastic parameters from a measured hat curve.

WHAT A HAT CURVE IS AND WHAT WE WANT FROM IT
--------------------------------------------
Rotating the magnets while holding force constant traces out extension against
turns: a rounded plateau near zero linking number, then a straight descent on
either side as plectonemic DNA is extruded, reaching zero when the whole molecule
has collapsed. The shape is named after the hat it resembles. The two quantities
of interest are the turn at which the straight descent begins, sigma_s, and the
turn at which extension reaches zero, sigma_p. Given those two, the Marko model
determines the plectonemic stiffness P, and hence everything else.

TWO WAYS TO GET THERE, AND WHY THEY DISAGREE
--------------------------------------------
The obvious method is local: fit a parabola to the plateau, fit a straight line
to the descent, and take the intersection as sigma_s. This is what fit_segmented
does, and it is what most people do by eye. It has a defect that is easy to miss.
The plateau does not end at a corner; it rolls over smoothly into the descent.
The intersection is therefore fixed by only the dozen or so points nearest the
maximum, where the curvature is weakest and the signal-to-noise worst.

The alternative is global: fit the whole curve at once to the Marko expression for
extension, holding A and C fixed as population constants and letting P float.
This is fit_global. The descent, which is long and nearly straight and therefore
measured precisely, then constrains the same parameter that sets sigma_s.

The two methods do not merely differ in precision. On synthetic curves generated
from known parameters and corrupted with realistic noise, the local method is
biased low, and the bias grows with noise:

    noise 0.02 um    segmented -0.43 turns    global +0.00 turns
    noise 0.05 um    segmented -2.65 turns    global +0.06 turns
    noise 0.10 um    segmented -2.21 turns    global +0.07 turns

Root-mean-square error differs by a factor of ten to forty. Real hat curves in
this field carry noise in the upper half of that range, so a local estimate of the
buckling point can sit two to three turns below the truth. For context, the
biological effects these measurements are usually asked to resolve are themselves
about two turns.

The recommendation is therefore unambiguous: use fit_global for anything
quantitative. fit_segmented is retained so that existing analyses can be
reproduced and compared, and it is deliberately labelled in its own docstring as
biased so that nobody adopts it by accident.

WHY A AND C ARE HELD FIXED
--------------------------
Letting all three elastic constants float makes the fit unstable: A and C are
strongly degenerate in this data, and unconstrained fits wander to values of A
between 24 and 120 nm, which is not physical for double-stranded DNA. Fixing A
and C at literature values and fitting only P is both more stable and better
justified, since monovalent salt acts on P and leaves A and C essentially alone.
The values are set in the configuration file and, in the graphical interface, are
locked behind an explicit unlock.

WHAT THE SCATTER BETWEEN TETHERS MEANS
--------------------------------------
Repeating this fit across many tethers gives a spread in sigma_s of roughly
seventeen percent. That spread is not measurement error. Once A and C are fixed,
P and sigma_s are in one-to-one correspondence, and the fitted P values correlate
with sigma_s at unity. The spread is genuine tether-to-tether variation in the
plectonemic stiffness. This has a practical consequence developed in the design
module: because signal and this kind of noise both scale with sigma_s, changing
force or DNA length does not improve the signal-to-noise ratio.
"""

import numpy as np
from scipy.optimize import least_squares

import config as _cfg
from . import marko as _m
from .guard import check_all, ParameterError


def fit_global(turns, z_um, A=None, C=None, f=None, n_bp=None):
    """Fit the whole hat curve to the Marko model. Recommended estimator."""
    A = _cfg.A_NM if A is None else A
    C = _cfg.C_NM if C is None else C
    f = _cfg.FORCE_PN if f is None else f
    n_bp = _cfg.DNA_LENGTH_BP if n_bp is None else n_bp
    check_all(A_NM=A, C_NM=C, FORCE_PN=f, DNA_LENGTH_BP=n_bp)

    turns = np.asarray(turns, float)
    z_um = np.asarray(z_um, float)
    if turns.size < 20:
        return dict(success=False,
                    message=f'Only {turns.size} points; need at least 20 to fit.')
    LK0 = _m.lk0(n_bp)
    t0_init = turns[int(np.argmax(z_um))]

    def resid(par):
        P, t0, L = par
        model = _m.z_over_L((turns - t0) / LK0, A=A, C=C, P=P, f=f)
        if np.any(~np.isfinite(model)):
            return np.full_like(z_um, 1e3)
        return L * model - z_um

    best = None
    for P0 in (18.0, 22.0, 26.0, 30.0):
        try:
            r = least_squares(resid, [P0, t0_init, 1.9],
                              bounds=([8, t0_init - 12, 0.8],
                                      [45, t0_init + 12, 3.5]), max_nfev=3000)
        except Exception:
            continue
        if best is None or r.cost < best.cost:
            best = r
    if best is None:
        return dict(success=False,
                    message='The optimiser failed from every starting point. The '
                            'curve may not have a recognisable hat shape.')
    P, t0, L = best.x
    return dict(success=True, P=P, t0=t0, L_eff=L,
                rms=float(np.sqrt(np.mean(best.fun ** 2))),
                dLk_s=float(_m.dLk_s(A=A, C=C, P=P, f=f, n_bp=n_bp)),
                dLk_p=float(_m.dLk_p(A=A, C=C, P=P, f=f, n_bp=n_bp)),
                torque=float(_m.torque_coexist(A=A, C=C, P=P, f=f)),
                message='ok')


def fit_segmented(turns, z_um):
    """Local intersection estimator. Biased low by 2-3 turns; for comparison only."""
    turns = np.asarray(turns, float)
    z_um = np.asarray(z_um, float)
    k = int(np.argmax(z_um))
    lo, hi = max(0, k - 6), min(len(turns), k + 7)
    if hi - lo < 5:
        return dict(success=False, message='Too few points around the peak.')
    c2 = np.polyfit(turns[lo:hi], z_um[lo:hi], 2)
    if c2[0] >= 0:
        return dict(success=False, message='The peak region is not concave.')
    d = turns + c2[1] / (2 * c2[0])
    ss_list, sp_list = [], []
    for mask in (d < 0, d > 0):
        x = np.abs(d[mask])
        y = z_um[mask]
        order = np.argsort(x)
        x, y = x[order], y[order]
        plateau = x <= _cfg.SEG_PLATEAU_MAX
        linear = (x >= _cfg.SEG_LINEAR_MIN) & (x <= _cfg.SEG_LINEAR_MAX)
        if plateau.sum() < 3 or linear.sum() < 5:
            continue
        pp = np.polyfit(x[plateau], y[plateau], 2)
        pl = np.polyfit(x[linear], y[linear], 1)
        if pl[0] >= 0:
            continue
        roots = [v.real for v in np.roots([pp[0], pp[1] - pl[0], pp[2] - pl[1]])
                 if abs(v.imag) < 1e-9 and 0 < v.real < 30]
        if roots:
            ss_list.append(min(roots))
            sp_list.append(-pl[1] / pl[0])
    if not ss_list:
        return dict(success=False,
                    message='Could not locate an intersection on either side.')
    return dict(success=True, dLk_s=float(np.median(ss_list)),
                dLk_p=float(np.median(sp_list)),
                t0=float(-c2[1] / (2 * c2[0])), message='ok')
