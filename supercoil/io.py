"""
Reading hat curve files exported from the acquisition software.

THE FILE FORMAT THIS EXPECTS
----------------------------
Igor Pro exports a hat curve as a table in which each measured tether occupies two
columns, one holding magnet turns and one holding bead height, and the column
headers carry the bead colour as a suffix. A file with two tethers therefore looks
like this:

    turns - green | Z postion - green | turns - Orange | Z postion - Orange

The reader pairs columns by that suffix, so it does not matter how many tethers a
file contains, what order the columns appear in, or whether the headers are
capitalised consistently. Turns may be negative and need not start at zero; the
fitting routines locate the relaxed position themselves. Extension is assumed to
be in micrometres.

Excel workbooks, tab-separated text and comma-separated text are all accepted, and
the separator is detected rather than assumed.

WHY THERE IS A QUALITY CHECK
----------------------------
Real exports contain records that are not usable curves, and feeding them to a
fitting routine produces numbers rather than errors, which is worse than failing.
Two failure modes account for nearly all of them.

The first is a column pair with no tether at all, or one that detached: the
recorded height barely varies. In one published dataset the file name itself
recorded this, ending in o0 for an orange channel whose extension was zero, and
the corresponding columns were present and full of near-constant values. A span
threshold catches these.

The second is a curve interrupted partway through, where the bead was lost and
reacquired, leaving a discontinuity of a micrometre or more between adjacent
points. Such a curve looks plausible in outline but its peak is in the wrong
place. A jump threshold catches these.

Both thresholds live in the configuration file. quality_check returns a reason
string rather than a bare boolean, so whatever calls it can tell the user which
record was skipped and why.
"""

import re

import numpy as np
import pandas as pd

_TURNS = re.compile(r'turn', re.I)
_EXTENSION = re.compile(r'z\s*(pos|position)?|ext', re.I)


def read_hat_curve(path):
    """Read one file, returning a list of (label, turns, extension_um) tuples."""
    if str(path).lower().endswith(('.txt', '.csv')):
        df = pd.read_csv(path, sep=None, engine='python')
    else:
        df = pd.read_excel(path)
    columns = list(df.columns)
    curves = []
    for turn_col in [c for c in columns if _TURNS.search(str(c))]:
        label = re.sub(r'.*-\s*', '', str(turn_col)).strip().lower()
        matches = [c for c in columns
                   if _EXTENSION.search(str(c)) and label in str(c).lower()]
        if not matches:
            continue
        turns = pd.to_numeric(df[turn_col], errors='coerce').values
        z = pd.to_numeric(df[matches[0]], errors='coerce').values
        finite = np.isfinite(turns) & np.isfinite(z)
        if finite.sum() > 25:
            order = np.argsort(turns[finite])
            curves.append((label, turns[finite][order], z[finite][order]))
    return curves


def quality_check(turns, z, cfg=None):
    """Screen one curve. Returns (usable, reason)."""
    import config as default_cfg
    cfg = default_cfg if cfg is None else cfg
    span = np.ptp(z)
    if span < cfg.MIN_Z_SPAN_UM:
        return False, (f'extension spans only {span:.2f} um, below the '
                       f'{cfg.MIN_Z_SPAN_UM} um threshold, so this record '
                       f'probably has no tether')
    jumps = np.abs(np.diff(z))
    clean = (jumps < cfg.MAX_JUMP_UM).mean()
    if clean < cfg.MIN_JUMP_FRAC:
        return False, (f'only {100 * clean:.0f}% of consecutive points are '
                       f'continuous, so the trace is probably interrupted')
    return True, 'ok'
