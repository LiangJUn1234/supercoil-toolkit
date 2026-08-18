# Estimating the buckling point from hat curves: two improvements

**Summary.** Two changes to how the buckling transition σ_s is extracted from
magnetic-tweezers hat curves. The first removes a systematic bias of 2–3 ΔLk;
the second cuts the number of tethers needed per condition by about tenfold.
Neither requires new instrumentation — one is a re-analysis of existing data,
the other is a change to the measurement order.

![Summary of results](figures/summary.png)

---

## 1. Fitting the whole curve removes a systematic bias

The buckling point is commonly located by intersecting a parabola through the
hat-curve peak with the linear coexistence branch. The peak of a hat curve is a
smooth rollover rather than a sharp corner, so this intersection is determined
by only the ~12 points nearest the maximum, and is poorly constrained.

Tested on synthetic curves with a **known** true value (panel c):

| Added noise | Segmented intersection | Whole-curve fit |
|---|---|---|
| 0.02 µm | −0.43 ΔLk | **+0.00 ΔLk** |
| 0.05 µm | −2.65 ΔLk | **+0.06 ΔLk** |
| 0.10 µm | −2.21 ΔLk | **+0.07 ΔLk** |

The intersection method **systematically underestimates** σ_s, and the bias
grows with noise. Fitting the entire curve to the Marko (2007) model — holding
A and C fixed as population constants and fitting P — is unbiased at every noise
level tested, with 10–40× lower RMSE.

The reason is straightforward: the coexistence branch is measured far more
precisely than the peak region (in real data, σ_p scatters by 7% while σ_s
scatters by 50%). A global fit lets that well-measured branch constrain the same
parameters that set σ_s.

## 2. Pairing is the only effective lever on sample size

The tether-to-tether scatter in σ_s is **relative**, not absolute: it originates
in genuine variation of P between tethers (measured CV ≈ 0.17; once A and C are
fixed, P and σ_s correlate at r = 1.00). Signal and noise therefore scale
together, and neither force nor construct length changes the signal-to-noise
ratio:

| Condition | Signal, 10→200 mM | Tethers needed (unpaired) |
|---|---|---|
| 6 kb, 0.30 pN | 0.93 ΔLk | 31 |
| 6 kb, 0.80 pN | 1.46 ΔLk | 36 |
| 11 kb, 0.45 pN | 2.05 ΔLk | 34 |
| 20 kb, 0.45 pN | 3.73 ΔLk | 34 |

What does work is a **paired design** — exchanging buffer on the *same* tether
rather than using different tethers for different salt concentrations. This
removes the between-tether term, leaving only measurement noise (CV ≈ 0.04), and
drops the requirement from ~34 to ~3 tethers per condition (panel a).

## 3. Consequences for a NaCl titration

Predicted salt dependence (panel d), 6 kb at 0.45 pN:

| NaCl | P | ΔLk_s | ΔLk_p |
|---|---|---|---|
| 10 mM | 28.00 nm | 10.13 | 27.41 |
| 50 mM | 25.85 nm | 9.53 | 27.91 |
| 100 mM | 24.93 nm | 9.27 | 28.16 |
| 200 mM | 24.01 nm | 9.01 | 28.44 |

Two practical points follow:

- **Adjacent concentrations are nearly indistinguishable.** 50 → 100 mM shifts
  σ_s by only 0.26 ΔLk, requiring ~600 tethers unpaired (37 paired). Comparing
  **far endpoints** (10 vs 200 mM) needs 34 unpaired, 3 paired.
- **The whole 10→500 mM range moves σ_s by ~1.2 ΔLk**, which is below the
  single-curve measurement scatter of the intersection method (2.6 ΔLk). With
  the whole-curve fit and a paired design, the same effect is comfortably
  resolvable.

---

## Using the code

Everything above is reproducible from this repository. A new experiment needs
only three lines edited in `config.py`:

```python
DNA_LENGTH_BP = 6000
FORCE_PN      = 0.45
SALT_MM       = 100.0
```

```bash
python tests/test_validation.py            # verify the model chain
python examples/01_predict.py              # predict sigma_s, sigma_p, torque
python examples/02_fit_hatcurve.py f.xlsx  # fit measured curves
python examples/03_experiment_design.py    # required sample size
```

The validation suite reproduces Marko's own check point (§II.D: f_p ≈ 0.5 pN for
σ = 0.05, A = 50, C = 95, P = 24 — the code gives 0.4474 pN), confirms Eq. (17)
torque self-consistency to 1e-9, and verifies the double-tangent construction to
1e-15.

## Limitations

- **Monovalent salt only.** P(c) interpolates between the two literature anchors
  in Marko 2007 §II.A (28 nm @ 10 mM Na⁺, 24 nm @ 200 mM). Mg²⁺ is not covered
  and compresses the effective diameter far more strongly; adding it requires
  the Rybenkov et al. (1997) data.
- The salt dependence rests on two literature points; the interpolation between
  them is not independently validated.
- CV = 0.171 was estimated from 16 curves — power figures are order-of-magnitude.
- The paired-design noise level (CV ≈ 0.042) comes from synthetic data. Real
  repeatability under buffer exchange has not been measured; this is the largest
  untested assumption here.
- Denaturation at negative supercoiling is not implemented (fine below ~1 pN).

## References

- Marko JF, *Phys Rev E* **76**, 021926 (2007)
- Gao X et al., *Phys Rev Lett* **127**, 028101 (2021)
- Rybenkov VV et al., *Nucleic Acids Res* **25**, 1412 (1997)
