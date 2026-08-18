# supercoil-toolkit

Predict where DNA buckles under twist, fit measured hat curves, and work out how
many tethers an experiment needs. Built on the coexistence model of Marko,
*Phys Rev E* **76**, 021926 (2007).

---

## Getting started

Three ways in, easiest first.

### A. Run it in your browser (nothing to install)

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/LiangJUn1234/supercoil-toolkit/blob/main/Supercoil_Toolkit.ipynb)
[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/LiangJUn1234/supercoil-toolkit/HEAD?labpath=Supercoil_Toolkit.ipynb)

Click a badge and start working. No Python installation, no downloads, no setup.

**Colab** opens in a few seconds and needs a Google account.
**Binder** needs no account at all but takes a minute or two to build the first time.

The notebook detects that it is running away from its own files and fetches them
itself, then installs whatever packages the session is missing. Everything works
from there.

One thing to know: changes you make in the browser are not saved to your computer.
Colab can save a copy to your Google Drive (*File → Save a copy in Drive*), and both
services let you download the notebook when you are done.

### B. On your own computer, if you already have Anaconda

1. Green **Code** button at the top of this page → **Download ZIP**
2. **Extract the ZIP properly.** On Windows, right-click it and choose
   *Extract All*. Browsing inside a ZIP without extracting looks like it works, but
   Python cannot load the toolkit from there. This is the most common way to get
   stuck.
3. Open the extracted folder, which will be called `supercoil-toolkit-main`, and
   double-click:
   - **`Open_Notebook_Windows.bat`** on Windows
   - **`Open_Notebook_Mac_Linux.command`** on macOS

   Either one starts Jupyter in the correct folder and opens the notebook. Leave
   the black terminal window open while you work; close it when finished.

If you prefer to start Jupyter yourself, launch Jupyter Lab, navigate to the
extracted folder in the file browser on the left, and open
`Supercoil_Toolkit.ipynb`. What matters is that Jupyter's working folder is the
extracted folder, so `supercoil/` and `config.py` sit beside the notebook.

**If you do not have Python yet**, install the
[Anaconda distribution](https://www.anaconda.com/download) rather than Python on
its own, because it bundles Python, Jupyter Lab and every package used here in one
installer. Afterwards, use **Anaconda Prompt** or **Anaconda Navigator** from the
Start menu. Anaconda deliberately does not modify your system PATH, so `python` and
`pip` will still not be found in an ordinary PowerShell window, which surprises
most people the first time.

Or skip all of that and use option A.

### C. On a JupyterHub or a computing cluster

Open a terminal inside Jupyter and run:

```bash
git clone https://github.com/LiangJUn1234/supercoil-toolkit.git
```

then open `supercoil-toolkit/Supercoil_Toolkit.ipynb` from the file browser.

---

## Using the notebook

Run the cells in order with `Shift`+`Enter`. The first cell installs any missing
packages and skips the ones you already have, so there is nothing to prepare.

The only cell you normally edit is marked **EDIT THIS**:

```python
DNA_LENGTH_BP = 6000      # your construct length, in base pairs
FORCE_PN      = 0.45      # applied force, in piconewtons
SALT_MM       = 100.0     # monovalent salt (NaCl or KCl), in millimolar
```

Everything after that cell reads from it: it predicts the buckling point, draws the
expected hat curve, shows the salt dependence, fits your data files, and gives the
required sample size.

### If you do not use Jupyter at all

Double-click **`Run_Windows.bat`** or **`Run_Mac_Linux.command`**. Those open a
small desktop window with the same three fields, plus tabs for fitting a file and
planning an experiment.

### If you write your own scripts

Edit `config.py` instead, then use the package directly:

```python
from supercoil import marko, fitting, design
marko.dLk_s()                     # buckling point, in turns
design.n_required(10, 200)        # tethers needed to compare 10 vs 200 mM
```

Four example scripts are in `examples/`. `python tests/test_validation.py`
re-checks the whole model chain and should report all PASS.

---

## Guard rails

Every number entering the model is validated first, so a mistake produces one
sentence rather than a traceback:

```
applied force (FORCE_PN) is 500 pN, which is outside the accepted
range 0.01-20 pN. Check the units before changing this limit.
```

Values that are legal but unusual are accepted and flagged instead of rejected:

```
FORCE_PN = 2 is outside the usual range 0.1-1. Above about 1 pN, negative
supercoiling denatures the duplex. This model does not include denaturation...
```

And a parameter combination for which the model has no solution says so in
physical terms, rather than producing a NaN that quietly spreads into a figure.

`A` and `C` are properties of double-stranded DNA rather than of an experiment, so
they are locked in the window and marked *leave as is* in the notebook. `P` is
derived from the salt concentration and is not set by hand.

---

## Two things worth knowing before you use it

### 1. Use the whole-curve fit, not the local intersection

Two estimators of the buckling point are provided. `fit_global` fits the entire
curve; `fit_segmented` intersects a parabola through the peak with the linear
descent, which is the usual by-eye method.

On synthetic curves with a **known** answer, at realistic noise:

| Noise | Local intersection | Whole-curve fit |
|---|---|---|
| 0.02 µm | −0.43 turns | **+0.00 turns** |
| 0.05 µm | −2.65 turns | **+0.06 turns** |
| 0.10 µm | −2.21 turns | **+0.07 turns** |

The local method is biased low and the bias grows with noise, because the plateau
rolls over smoothly rather than meeting the descent at a corner, so the
intersection is fixed by only the dozen points where the signal is weakest. The
whole-curve fit lets the long, precisely measured descent constrain the same
parameter. Reproduce with `tests/test_validation.py`.

### 2. Pair your measurements, force and DNA length will not help

Tether-to-tether scatter in the buckling point is *proportional*, not fixed: it
comes from genuine variation in the plectonemic stiffness `P` between molecules
(CV ≈ 0.17). Signal and noise therefore scale together:

| Condition | Shift, 10→200 mM | Tethers needed (unpaired) |
|---|---|---|
| 6 kb, 0.30 pN | 0.93 turns | 31 |
| 6 kb, 0.80 pN | 1.46 turns | 36 |
| 11 kb, 0.45 pN | 2.05 turns | 34 |
| 20 kb, 0.45 pN | 3.73 turns | 34 |

What works is measuring both conditions **on the same tether**, exchanging buffer
in between. That cancels the between-tether term and drops the requirement from
about 34 tethers to about 3.

Also: adjacent salt concentrations are nearly indistinguishable (50 → 100 mM moves
the buckling point by 0.26 turns, needing ~600 tethers unpaired). Compare widely
spaced endpoints instead of a dense ladder.

---

## What is in here

| | |
|---|---|
| `Supercoil_Toolkit.ipynb` | The notebook. Start here |
| `config.py` | Every experiment-specific number |
| `supercoil/guard.py` | Parameter validation and error messages |
| `supercoil/marko.py` | The model: free energy, buckling, torque, hat curve |
| `supercoil/fitting.py` | Recovering `P` and the buckling point from data |
| `supercoil/design.py` | Power analysis |
| `supercoil/io.py` | Reading hat curve exports |
| `supercoil/gui.py` | The window, for people not using Jupyter |
| `RESULTS.md` | Write-up of the two findings above, with figures |

Each module begins with a long comment explaining what it does and why it is
built that way. Read those before the code.

---

## Limitations

- **Monovalent salt only.** `P` is interpolated between the two literature anchors
  Marko quotes, 28 nm at 10 mM Na⁺ and 24 nm at 200 mM. **Mg²⁺ is not covered**
  and compresses the effective diameter far more strongly; adding it needs the
  Rybenkov et al. (1997) data.
- That interpolation rests on two points and has not been independently validated.
- The between-tether scatter (CV = 0.171) was estimated from 16 curves, so sample
  sizes are order-of-magnitude guidance.
- The paired-design noise figure (CV ≈ 0.042) comes from synthetic data. Real
  repeatability across a buffer exchange on one tether has not been measured -
  the largest untested assumption here.
- Torque-induced denaturation is not implemented. Above roughly 1 pN, negative
  supercoiling is described incorrectly; positive supercoiling is fine.

## References

- Marko JF, *Phys Rev E* **76**, 021926 (2007), the model; equation numbers in the
  code refer to this paper
- Gao X et al., *Phys Rev Lett* **127**, 028101 (2021), measured A, C, P
- Rybenkov VV et al., *Nucleic Acids Res* **25**, 1412 (1997), effective diameter
  versus salt, needed to add Mg²⁺
- Balthrop D et al., *PRX Life* **4**, 033002 (2026), application to
  *M. smegmatis* topoisomerase I

## License

MIT
