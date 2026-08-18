"""
Example 4: build the summary figure used in RESULTS.md.

Four panels: required sample size paired against unpaired, the two estimators on a
real hat curve, the synthetic-data bias comparison, and the predicted salt
dependence with uncertainty bands. Writes figures/summary.png.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import glob
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import config
from supercoil import marko as m, fitting as fit, design as dz, io

C_GLOBAL, C_SEG, INK, MUTED = '#2a78d6', '#eb6834', '#1a1a19', '#8a8a85'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.linewidth': .8,
                     'xtick.color': MUTED, 'ytick.color': MUTED,
                     'axes.labelcolor': INK, 'text.color': INK,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'grid.color': '#e6e6e2', 'grid.linewidth': .7})
fig, ax = plt.subplots(2, 2, figsize=(9.6, 7.2))

# (a) sample size, paired against unpaired
a = ax[0, 0]
pairs = [(10, 200), (10, 100), (10, 50), (50, 200)]
lab = [f'{p[0]}\nvs {p[1]}' for p in pairs]
un = [dz.n_required(*p, paired=False) for p in pairs]
pa = [dz.n_required(*p, paired=True) for p in pairs]
x = np.arange(len(pairs)); w = .36
a.bar(x - w/2, un, w, color=C_SEG, label='Unpaired (different tethers)')
a.bar(x + w/2, pa, w, color=C_GLOBAL, label='Paired (same tether, buffer swap)')
for xi, v in zip(x - w/2, un): a.text(xi, v + 4, f'{v:.0f}', ha='center', fontsize=8, color=INK)
for xi, v in zip(x + w/2, pa): a.text(xi, v + 4, f'{v:.0f}', ha='center', fontsize=8, color=INK)
a.set_xticks(x); a.set_xticklabels(lab, fontsize=8)
a.set_xlabel('NaCl comparison (mM)'); a.set_ylabel('Tethers needed per condition')
a.set_title('(a)  Pairing cuts the required sample size ~10×', loc='left', fontsize=10, color=INK)
a.legend(frameon=False, fontsize=8); a.grid(axis='y', alpha=.6); a.set_axisbelow(True)

# (b) both estimators on one measured curve
# Put any hat curve export in data/ and it will be used here. With no file
# present, a synthetic curve stands in so the figure still builds.
b = ax[0, 1]
data_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'data')
found = sorted(glob.glob(os.path.join(data_dir, '*.xlsx'))
               + glob.glob(os.path.join(data_dir, '*.txt'))
               + glob.glob(os.path.join(data_dir, '*.csv')))
src = found[0] if found else None
if src:
    _, t, z = io.read_hat_curve(src)[0]
else:
    rng0 = np.random.default_rng(3)
    t = np.arange(-30, 31, dtype=float)
    z = (1.74 * m.z_over_L(t / m.lk0(6000), A=50, C=95, P=23, f=0.45)
         + rng0.normal(0, 0.05, t.size))
if True:
    g = fit.fit_global(t, z); s = fit.fit_segmented(t, z)
    b.plot(t - g['t0'], z, 'o', ms=3.2, color=MUTED,
           label='Measured' if src else 'Synthetic example', zorder=1)
    xs = np.linspace((t - g['t0']).min(), (t - g['t0']).max(), 400)
    b.plot(xs, g['L_eff'] * m.z_over_L(xs / m.lk0(), P=g['P']), '-', lw=2,
           color=C_GLOBAL, label=f"Global fit  (P={g['P']:.1f} nm)", zorder=3)
    b.axvline(g['dLk_s'], color=C_GLOBAL, ls='--', lw=1.4, zorder=2)
    b.axvline(s['dLk_s'], color=C_SEG, ls='--', lw=1.4, zorder=2)
    b.annotate(f"global  σs={g['dLk_s']:.1f}", xy=(g['dLk_s'], z.max()*.98),
               xytext=(g['dLk_s']+7, z.max()*1.02), fontsize=7.5, color=C_GLOBAL,
               ha='left', va='center',
               arrowprops=dict(arrowstyle='-', color=C_GLOBAL, lw=.8))
    b.annotate(f"segmented  σs={s['dLk_s']:.1f}", xy=(s['dLk_s'], z.max()*.55),
               xytext=(s['dLk_s']-8, z.max()*.42), fontsize=7.5, color=C_SEG,
               ha='right', va='center',
               arrowprops=dict(arrowstyle='-', color=C_SEG, lw=.8))
b.set_xlabel('ΔLk (turns from Lk₀)'); b.set_ylabel('Extension (µm)')
b.set_title('(b)  Global fit uses the whole curve', loc='left', fontsize=10, color=INK)
b.legend(frameon=False, fontsize=8, loc='upper left', bbox_to_anchor=(0.02,0.30)); b.grid(alpha=.6); b.set_axisbelow(True)

# (c) bias on synthetic data with known truth
c = ax[1, 0]
rng = np.random.default_rng(7)
truth = m.dLk_s(A=50, C=95, P=24, f=.45, n_bp=6000)
tt = np.arange(-30, 31, dtype=float)
noises = [.02, .05, .10]; G, S = [], []
for nz in noises:
    gg, ss = [], []
    for _ in range(60):
        zz = 1.9 * m.z_over_L(tt / m.lk0(6000), A=50, C=95, P=24, f=.45) + rng.normal(0, nz, len(tt))
        rg = fit.fit_global(tt, zz, A=50, C=95, f=.45, n_bp=6000)
        rs = fit.fit_segmented(tt, zz)
        if rg['success']: gg.append(rg['dLk_s'])
        if rs['success']: ss.append(rs['dLk_s'])
    G.append(gg); S.append(ss)
c.axhline(truth, color=INK, lw=1.4, ls='-', zorder=1)
c.text(2.46, truth + .45, 'true value', va='bottom', ha='right', fontsize=8, color=INK)
for i, nz in enumerate(noises):
    for arr, col, off in [(S[i], C_SEG, -.13), (G[i], C_GLOBAL, .13)]:
        arr = np.array(arr)
        c.plot(np.full(len(arr), i + off) + rng.normal(0, .028, len(arr)), arr, 'o',
               ms=2.6, color=col, alpha=.35, zorder=2)
        c.plot([i + off], [arr.mean()], 'o', ms=8, color=col, mec='white', mew=1.4, zorder=4)
        c.plot([i + off, i + off], [np.percentile(arr, 16), np.percentile(arr, 84)],
               '-', lw=2.2, color=col, zorder=3)
c.plot([], [], 'o', color=C_SEG, label='Segmented (intersection)')
c.plot([], [], 'o', color=C_GLOBAL, label='Global fit')
c.set_xticks(range(len(noises))); c.set_xticklabels([f'{n:.2f}' for n in noises])
c.set_xlabel('Added noise (µm)'); c.set_ylabel('Estimated ΔLk$_s$')
c.set_title('(c)  Synthetic data: only the global fit is unbiased', loc='left', fontsize=10, color=INK)
c.legend(frameon=False, fontsize=8, loc='lower left'); c.grid(axis='y', alpha=.6); c.set_axisbelow(True)

# (d) predicted salt dependence
d = ax[1, 1]
salts = np.logspace(np.log10(5), np.log10(500), 60)
ss = np.array([m.dLk_s(P=m.P_of_salt(s)) for s in salts])
d.plot(salts, ss, '-', lw=2, color=C_GLOBAL, label='Predicted ΔLk$_s$')
d.fill_between(salts, ss * (1 - config.CV_MEASURE * 1.96), ss * (1 + config.CV_MEASURE * 1.96),
               color=C_GLOBAL, alpha=.32, lw=0, label='95% CI, paired (n=1)')
d.fill_between(salts, ss * (1 - config.CV_TETHER * 1.96), ss * (1 + config.CV_TETHER * 1.96),
               color=C_GLOBAL, alpha=.13, lw=0, label='95% CI, unpaired (n=1)')
d.set_xscale('log'); d.set_xlabel('Monovalent salt (mM)'); d.set_ylabel('ΔLk$_s$')
d.set_title('(d)  Predicted salt dependence, %d bp @ %.2f pN' % (config.DNA_LENGTH_BP, config.FORCE_PN),
            loc='left', fontsize=10, color=INK)
d.legend(frameon=False, fontsize=8); d.grid(alpha=.6, which='both'); d.set_axisbelow(True)

plt.tight_layout()
out = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'figures', 'summary.png')
plt.savefig(out, dpi=190, facecolor='white', metadata={'Software': None})
print('saved', out)
