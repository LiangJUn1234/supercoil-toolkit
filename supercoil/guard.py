"""
Parameter validation and guard rails.

WHAT THIS MODULE IS FOR
-----------------------
Every number that enters the model passes through here first. The purpose is to
make the package safe for someone who is not going to read the source: instead
of a NumPy warning, a NaN silently propagating into a plot, or a SciPy traceback
forty frames deep, the user gets one sentence in plain English telling them which
value is wrong and what range is acceptable.

There are three kinds of check, applied in this order.

RANGE CHECKS ask whether a value is physically sensible for a magnetic-tweezers
experiment on double-stranded DNA. These are deliberately generous: the bounds
reject typos and unit mistakes (a force entered in piconewtons when the field
wanted newtons, a DNA length entered in kilobases when the field wanted base
pairs) rather than enforcing any particular experimental style. A value outside
the range raises ParameterError.

WARNING BANDS are narrower than the hard range. A value inside the hard range but
outside the warning band is accepted and used, but the caller is told that the
result may be unreliable. The main case is force: the Marko coexistence model
implemented here ignores torque-induced denaturation, which becomes important for
negative supercoiling above roughly 1 pN, so forces above that are flagged.

DOMAIN CHECKS ask whether the combination of parameters keeps the model itself
valid, which is a different question from whether each number is individually
reasonable. The binding constraint is that the effective twist stiffness of the
stretched state must exceed that of the plectonemic state; when it does not, the
two free-energy branches never cross, there is no coexistence region, and the
buckling point is undefined. That failure is reported as a statement about the
parameter combination rather than as a square root of a negative number.

WHY A SEPARATE MODULE
---------------------
The graphical interface, the example scripts and the fitting routines all need
the same checks. Keeping them in one place means the bounds are defined once, and
the error text a user sees is identical no matter which entry point they used.
"""

import numpy as np


class ParameterError(ValueError):
    """Raised when a parameter is outside its physically sensible range."""


LIMITS = {
    'DNA_LENGTH_BP': (200, 200_000, 'bp', 'DNA length'),
    'FORCE_PN': (0.01, 20.0, 'pN', 'applied force'),
    'SALT_MM': (0.5, 2000.0, 'mM', 'monovalent salt concentration'),
    'A_NM': (10.0, 200.0, 'nm', 'bending persistence length A'),
    'C_NM': (20.0, 300.0, 'nm', 'twist persistence length C'),
    'P_NM': (5.0, 100.0, 'nm', 'plectonemic twist stiffness P'),
}

WARN_BANDS = {
    'FORCE_PN': (0.1, 1.0,
                 'Above about 1 pN, negative supercoiling denatures the duplex. '
                 'This model does not include denaturation, so results for '
                 'negative supercoiling will be wrong. Positive supercoiling is '
                 'still described correctly.'),
    'SALT_MM': (5.0, 500.0,
                'The salt dependence of P is interpolated between two literature '
                'anchors at 10 mM and 200 mM. Outside roughly 5-500 mM the '
                'extrapolation is not supported by data.'),
    'A_NM': (35.0, 60.0,
             'Published values for double-stranded DNA cluster near 43-50 nm.'),
    'C_NM': (75.0, 120.0,
             'Published values for double-stranded DNA cluster near 95-110 nm.'),
    'P_NM': (18.0, 32.0,
             'Published values cluster near 21-28 nm, decreasing with salt.'),
}


def check_value(name, value):
    """Validate one parameter. Returns a warning string, or None if clean."""
    if value is None:
        return None
    try:
        v = float(value)
    except (TypeError, ValueError):
        raise ParameterError(f'{name} must be a number, got {value!r}.')
    if not np.isfinite(v):
        raise ParameterError(f'{name} must be a finite number, got {value!r}.')

    if name in LIMITS:
        lo, hi, unit, label = LIMITS[name]
        if not (lo <= v <= hi):
            raise ParameterError(
                f'{label} ({name}) is {v:g} {unit}, which is outside the '
                f'accepted range {lo:g}-{hi:g} {unit}. '
                f'Check the units before changing this limit.')

    if name in WARN_BANDS:
        lo, hi, note = WARN_BANDS[name]
        if not (lo <= v <= hi):
            return f'{name} = {v:g} is outside the usual range {lo:g}-{hi:g}. {note}'
    return None


def check_all(**params):
    """Validate several parameters at once. Returns the list of warnings."""
    warnings = []
    for name, value in params.items():
        w = check_value(name, value)
        if w:
            warnings.append(w)
    return warnings


def check_model_domain(c_s, p, g):
    """Verify the parameter combination admits a coexistence region."""
    if g <= 0:
        raise ParameterError(
            'The stretching free energy g came out non-positive, which means the '
            'force is too low for the high-force expansion used here. Increase '
            'the force, or increase A.')
    if c_s <= 0:
        raise ParameterError(
            'The effective twist stiffness c_s came out non-positive. This '
            'happens when C is very large relative to A at low force. Reduce C '
            'or increase A.')
    if c_s <= p:
        raise ParameterError(
            f'No coexistence region exists for this parameter combination '
            f'(c_s = {c_s:.1f} is not greater than p = {p:.1f} pN/nm). The '
            f'stretched state must be torsionally stiffer than the plectonemic '
            f'state for buckling to occur. In practice this means P is too '
            f'large relative to C, or the force is too low.')


def describe_limits():
    """Human-readable table of accepted ranges, for the GUI and for --help."""
    lines = ['Accepted parameter ranges:', '']
    for name, (lo, hi, unit, label) in LIMITS.items():
        band = WARN_BANDS.get(name)
        usual = f'   usual: {band[0]:g}-{band[1]:g}' if band else ''
        lines.append(f'  {name:<16} {lo:>8g} - {hi:<8g} {unit:<4}{usual}')
    return '\n'.join(lines)
