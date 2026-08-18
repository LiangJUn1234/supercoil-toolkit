"""
Experiment settings.

This is the only file you need to edit for a new experiment. Every other module
reads its numbers from here, so nothing else should be changed.

The file is divided into four parts. The first holds the three properties of your
experiment. The second holds the elastic constants of double-stranded DNA, which
are properties of the molecule rather than of your experiment and should normally
be left alone. The third holds physical constants and helical geometry, which have
no legitimate reason to change. The fourth holds settings for curve fitting and
for the sample-size calculation.

Values are checked when they are used. A number outside its physically sensible
range produces a readable message naming the acceptable range rather than a
traceback; see supercoil/guard.py for the limits and the reasoning behind them.
"""

# ---------------------------------------------------------------------------
# 1. Your experiment
# ---------------------------------------------------------------------------

DNA_LENGTH_BP = 6000        # construct length, base pairs
FORCE_PN      = 0.45        # applied force, piconewtons
SALT_MM       = 100.0       # monovalent salt (NaCl or KCl), millimolar

# ---------------------------------------------------------------------------
# 2. Elastic constants of double-stranded DNA
#
# Marko (2007) section II.A shows that monovalent salt acts almost entirely
# through the effective diameter of the helix, and therefore on P, leaving the
# stretching free energy and the effective twist stiffness nearly unchanged. A
# and C are consequently treated as population constants, and P is derived from
# SALT_MM rather than set here. Set P_NM_OVERRIDE to a number only if you want to
# bypass that and fix P by hand.
# ---------------------------------------------------------------------------

A_NM = 50.0                 # bending persistence length, nm  (Marko 2007)
C_NM = 95.0                 # twist persistence length, nm    (95 +/- 10 over 10-200 mM)

P_NM_OVERRIDE = None

# ---------------------------------------------------------------------------
# 3. Physical constants and geometry. Do not change.
# ---------------------------------------------------------------------------

KT_PN_NM       = 4.1        # thermal energy at 300 K, pN nm
HELIX_REPEAT   = 3.6        # one helical repeat, nm (10.5 bp) -- Marko 2007 section II
RISE_NM_PER_BP = 0.34       # rise per base pair, nm

# ---------------------------------------------------------------------------
# 4. Fitting and experiment planning
# ---------------------------------------------------------------------------

# Screening of measured hat curves. A record whose extension barely varies has no
# tether; one with large jumps between consecutive points was interrupted.
MIN_Z_SPAN_UM = 1.0         # minimum extension span, um
MAX_JUMP_UM   = 0.25        # largest acceptable step between adjacent points, um
MIN_JUMP_FRAC = 0.95        # fraction of steps that must be below that

# Ranges used by the local intersection estimator. That estimator is biased and is
# kept only for comparison, so these rarely need adjusting.
SEG_PLATEAU_MAX = 5.0       # plateau region extends to this many turns
SEG_LINEAR_MIN  = 10.0      # linear descent taken from this many turns
SEG_LINEAR_MAX  = 28.0      # to this many turns

# Scatter figures behind the sample-size calculation. CV_TETHER is the measured
# tether-to-tether spread in the buckling point, from 16 curves. CV_MEASURE is the
# residual measurement noise, calibrated on synthetic data, and is what remains
# when the same tether is measured twice.
CV_TETHER  = 0.171
CV_MEASURE = 0.042
ALPHA      = 0.05           # significance level
POWER      = 0.80           # statistical power
