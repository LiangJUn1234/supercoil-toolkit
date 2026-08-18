"""
The Marko (2007) coexistence model for stretched, supercoiled DNA.

WHAT THIS MODULE COMPUTES
-------------------------
A DNA molecule held at constant force and twisted responds in three successive
regimes. At small linking number every added turn goes into twist and the
molecule stays extended. Past a threshold the molecule buckles: a plectonemic
domain nucleates and grows, and from then on the molecule is a mixture of an
extended segment and a supercoiled one. Eventually the whole molecule is
plectonemic and the extension has fallen to zero. This module computes where
those two boundaries sit, how much torque the DNA carries in each regime, the
free energy as a function of linking number, and the extension-versus-turns
curve that a magnetic-tweezers experiment actually records.

The physical content is entirely from Marko, Phys Rev E 76, 021926 (2007). The
equation numbers quoted in the function names and error messages refer to that
paper. Nothing here is original except the packaging.

THE THREE REGIMES AND HOW THE BOUNDARIES ARE FOUND
--------------------------------------------------
Two pure states compete. The stretched state has free energy per length
S = -g + (c_s/2) sigma^2, where sigma is the linking number density, g is the
free energy of stretched nicked DNA, and c_s is an effective twist stiffness that
depends on force because chiral fluctuations absorb some of the linking number.
The plectonemic state has P = (p/2) sigma^2, with no force-dependent term at all,
because a plectoneme has collapsed to zero end-to-end length.

Because both branches are parabolas with different curvatures, they cross. Where
they cross, the lowest free energy is not either pure state but a mixture, and the
mixture's free energy is the common tangent to the two parabolas. Marko locates
the coexistence region by exactly this double-tangent construction, familiar from
liquid-gas phase equilibrium. The two tangent points, sigma_s on the stretched
branch and sigma_p on the plectonemic branch, satisfy the condition that the two
states carry equal torque.

Carrying out that construction analytically gives sigma_s = K / c_s with
K = sqrt(2 p g / (1 - p/c_s)), and sigma_p = (c_s/p) sigma_s. Both results are
verified numerically in the test suite: the analytic sigma_s agrees with a
numerical root of the common-tangent equation to machine precision, and the torque
implied by it reproduces Marko's closed-form Eq. (17) exactly.

One consequence is worth stating because it is often missed. Inside the
coexistence region the free energy is linear in sigma, so its derivative, the
torque, is constant. A molecule anywhere between sigma_s and sigma_p carries the
same torque. Torque therefore cannot distinguish two states inside that region.

WHICH PARAMETER CARRIES THE SALT DEPENDENCE
-------------------------------------------
Three elastic constants enter: the bending persistence length A, the twist
persistence length C, and the plectonemic twist stiffness P. Marko's discussion in
section II.A is explicit that monovalent salt acts almost entirely through the
effective diameter of the double helix, which changes how tightly a plectoneme can
wind, and therefore changes P. Salt has little effect on g or c_s, because
extended DNA barely interacts with itself. This package follows that reasoning: A
and C are treated as population constants set in the configuration file, and P is
derived from the salt concentration.

The interpolation rests on the two literature anchors Marko quotes, 28 nm at
10 mM sodium and 24 nm at 200 mM monovalent salt, joined logarithmically. This is
adequate for monovalent salt in roughly the 5 to 500 mM range and is not valid for
divalent cations, which compress the effective diameter far more strongly.

WHAT IS NOT INCLUDED
--------------------
Torque-induced denaturation, which Marko treats in his section IV, is absent. It
matters for negative supercoiling above roughly 1 pN, so at higher forces this
module describes positive supercoiling correctly and negative supercoiling
incorrectly. The guard module warns when the configured force enters that range.
Also absent are the higher-order terms in sigma that Marko notes are needed at
very low or very high salt, where the plectonemic free energy stops being
quadratic.

UNITS
-----
Lengths are nanometres, forces piconewtons, energies piconewton-nanometres, and
torques piconewton-nanometres. Free energies per unit length therefore come out in
piconewtons. Linking number is reported either as the dimensionless density sigma
or as a number of turns, written dLk, related by dLk = sigma * Lk0.
"""

import numpy as np

import config as _cfg
from .guard import check_model_domain

KT = _cfg.KT_PN_NM


def omega0(helix_repeat=None):
    """Rotation rate of the relaxed double helix along its contour, in rad/nm."""
    h = _cfg.HELIX_REPEAT if helix_repeat is None else helix_repeat
    return 2.0 * np.pi / h


def lk0(n_bp=None, helix_repeat=None, rise=None):
    """Linking number of the relaxed molecule, in turns."""
    n = _cfg.DNA_LENGTH_BP if n_bp is None else n_bp
    h = _cfg.HELIX_REPEAT if helix_repeat is None else helix_repeat
    r = _cfg.RISE_NM_PER_BP if rise is None else rise
    return (n * r) / h


def P_of_salt(salt_mM=None):
    """Plectonemic twist stiffness P in nm, interpolated from monovalent salt."""
    if _cfg.P_NM_OVERRIDE is not None:
        return float(_cfg.P_NM_OVERRIDE)
    c = _cfg.SALT_MM if salt_mM is None else salt_mM
    return 28.0 - 3.07 * np.log10(np.asarray(c, float) / 10.0)


def _resolve(A, C, P, f, n_bp, salt_mM):
    """Fill unspecified arguments from the configuration file."""
    A = _cfg.A_NM if A is None else A
    C = _cfg.C_NM if C is None else C
    P = float(P_of_salt(salt_mM)) if P is None else P
    f = _cfg.FORCE_PN if f is None else f
    n_bp = _cfg.DNA_LENGTH_BP if n_bp is None else n_bp
    return A, C, P, f, n_bp


def g_stretch(f=None, A=None):
    """Free energy per length of stretched, freely swivelling DNA, in pN."""
    A, _, _, f, _ = _resolve(A, None, 1.0, f, None, None)
    return f - np.sqrt(KT * f / A)


def c_stiff(C=None, w0=None):
    """Bare twist stiffness c = kT C omega0^2, in pN/nm. Marko Eq. (7)."""
    C = _cfg.C_NM if C is None else C
    w0 = omega0() if w0 is None else w0
    return KT * C * w0 ** 2


def p_stiff(P=None, w0=None, salt_mM=None):
    """Plectonemic twist stiffness p = kT P omega0^2, in pN/nm. Marko Eq. (8)."""
    P = float(P_of_salt(salt_mM)) if P is None else P
    w0 = omega0() if w0 is None else w0
    return KT * P * w0 ** 2


def c_s_effective(C=None, A=None, f=None, moroz_nelson=True, w0=None):
    """Force-dependent effective twist stiffness of extended DNA. Marko Eq. (10)."""
    A, C, _, f, _ = _resolve(A, C, 1.0, f, None, None)
    w0 = omega0() if w0 is None else w0
    c = c_stiff(C, w0)
    if not moroz_nelson:
        return c
    return c * (1.0 - (C / (4.0 * A)) * np.sqrt(KT / (A * f)))


def _K(A=None, C=None, P=None, f=None, salt_mM=None, w0=None, **kw):
    """Slope of the coexistence free energy, equal to omega0 times the torque."""
    A, C, P, f, _ = _resolve(A, C, P, f, None, salt_mM)
    w0 = omega0() if w0 is None else w0
    cs = c_s_effective(C, A, f, w0=w0, **kw)
    p = p_stiff(P, w0)
    g = g_stretch(f, A)
    check_model_domain(cs, p, g)
    return np.sqrt(2.0 * p * g / (1.0 - p / cs))


def sigma_s(A=None, C=None, P=None, f=None, salt_mM=None, w0=None, **kw):
    """Linking number density at the buckling transition."""
    A, C, P, f, _ = _resolve(A, C, P, f, None, salt_mM)
    w0 = omega0() if w0 is None else w0
    return _K(A, C, P, f, w0=w0, **kw) / c_s_effective(C, A, f, w0=w0, **kw)


def sigma_p(A=None, C=None, P=None, f=None, salt_mM=None, w0=None, **kw):
    """Linking number density where extension reaches zero."""
    A, C, P, f, _ = _resolve(A, C, P, f, None, salt_mM)
    w0 = omega0() if w0 is None else w0
    cs = c_s_effective(C, A, f, w0=w0, **kw)
    return (cs / p_stiff(P, w0)) * sigma_s(A, C, P, f, w0=w0, **kw)


def torque_coexist(A=None, C=None, P=None, f=None, salt_mM=None, **kw):
    """Torque in the coexistence region, in pN nm. Constant in sigma. Marko Eq. (17)."""
    w0 = omega0()
    return _K(A, C, P, f, salt_mM, w0=w0, **kw) / w0


def dLk_s(A=None, C=None, P=None, f=None, n_bp=None, salt_mM=None, **kw):
    """Buckling transition expressed in turns."""
    return sigma_s(A, C, P, f, salt_mM, **kw) * lk0(n_bp)


def dLk_p(A=None, C=None, P=None, f=None, n_bp=None, salt_mM=None, **kw):
    """End of the coexistence region expressed in turns."""
    return sigma_p(A, C, P, f, salt_mM, **kw) * lk0(n_bp)


def z_over_L(sigma, A=None, C=None, P=None, f=None, salt_mM=None):
    """Normalised extension as a function of linking number density. Marko Eq. (6)."""
    A, C, P, f, _ = _resolve(A, C, P, f, None, salt_mM)
    w0 = omega0()
    c = c_stiff(C, w0)
    k = (C / (4 * A)) * np.sqrt(KT / A)
    cs = c * (1 - k / np.sqrt(f))
    p = p_stiff(P, w0)
    g = g_stretch(f, A)
    if cs <= p or cs <= 0 or g <= 0:
        return np.full_like(np.asarray(sigma, float), np.nan)
    dg_df = 1 - 0.5 * np.sqrt(KT / (A * f))
    dcs_df = c * k * 0.5 * f ** -1.5
    ss = np.sqrt(2 * p * g / (1 - p / cs)) / cs
    sp = (cs / p) * ss
    s = np.abs(np.asarray(sigma, float))
    z_at_ss = dg_df - 0.5 * dcs_df * ss ** 2
    return np.where(s < ss,
                    dg_df - 0.5 * dcs_df * s ** 2,
                    np.where(s <= sp, (sp - s) / (sp - ss) * z_at_ss, 0.0))


def hat_curve(turns, lk0_turns=0.0, L_eff_um=1.9, n_bp=None, **kw):
    """Predicted extension in micrometres for an array of magnet turns."""
    sigma = (np.asarray(turns, float) - lk0_turns) / lk0(n_bp)
    return L_eff_um * z_over_L(sigma, **kw)


def f_p(sigma, A=None, C=None, P=None, salt_mM=None, bracket=(1e-3, 50.0)):
    """Force at which a plectoneme begins to be pulled out. Marko Eq. (18)."""
    from scipy.optimize import brentq
    A, C, P, _, _ = _resolve(A, C, P, 1.0, None, salt_mM)
    w0 = omega0()
    p = p_stiff(P, w0)
    s2 = float(sigma) ** 2

    def eq(f):
        return g_stretch(f, A) - 0.5 * p * (1 - p / c_s_effective(C, A, f, w0=w0)) * s2
    return brentq(eq, *bracket)


def free_energy(dLk, A=None, C=None, P=None, f=None, n_bp=None, salt_mM=None,
                per_length=False):
    """Free energy versus linking number, in pN nm, or per length if requested."""
    A, C, P, f, n_bp = _resolve(A, C, P, f, n_bp, salt_mM)
    w0 = omega0()
    L = n_bp * _cfg.RISE_NM_PER_BP
    sig = np.abs(np.asarray(dLk, float)) / lk0(n_bp)
    cs = c_s_effective(C, A, f, w0=w0)
    p = p_stiff(P, w0)
    g = g_stretch(f, A)
    check_model_domain(cs, p, g)
    ss = sigma_s(A, C, P, f, w0=w0)
    spv = sigma_p(A, C, P, f, w0=w0)
    S_at_s = -g + 0.5 * cs * ss ** 2
    slope = cs * ss
    dens = np.where(sig < ss, -g + 0.5 * cs * sig ** 2,
                    np.where(sig <= spv, S_at_s + slope * (sig - ss),
                             0.5 * p * sig ** 2))
    return dens if per_length else dens * L
