"""Figure 1 of P12: the best-fit curvature, neutrino mass and evolving-w preference against the one shift s.
Writes ../paper/P12_fig1.png beside the paper. Uses p12_checks.py's fits; no checks of its own.
"""
import os
import sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from p12_checks import fit, shifted, sig  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

S = np.arange(0, 4.26, .25)
ok, mn, wa = [], [], []
for s in S:
    m = shifted(s)
    f = fit(mu=m)[1]
    ok.append(fit(('Ok',), (.001,), mu=m)[0]['Ok'] * 1e3)
    mn.append(fit(('mnu',), (0.,), mu=m)[0]['mnu'])
    wa.append(sig(f - min(fit(('w0', 'wa'), x, mu=m)[1] for x in ((-.6, -1.), (-.9, -.2))), 2))
plt.rcParams.update({'font.family': 'DejaVu Serif', 'font.size': 9})
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.55))
for a, y, t in ((ax[0], ok, r'best-fit $10^3\,\Omega_k$'), (ax[1], mn, r'best-fit $\Sigma m_\nu$ (eV)'),
                (ax[2], wa, r'preference for evolving $w$ ($\sigma$)')):
    a.axvspan(2.59, 2.70, color='#d9d9d9', lw=0)
    a.plot(S, y, color='#1f4e79', lw=1.8)
    a.plot([0], [y[0]], 'o', color='#1f4e79', ms=5)
    a.set_title(t, fontsize=9)
    a.set_xlabel(r'shift $s$ of the CMB’s $\omega_{bc}$')
    a.set_xlim(-.1, 4.25)
    for q in ('top', 'right'):
        a.spines[q].set_visible(False)
ax[0].axhline(0, color='#a33', lw=1, ls='--')
ax[0].text(.1, -.42, 'closed below', color='#a33', fontsize=8)
ax[1].axhline(.059, color='#a33', lw=1, ls='--')
ax[1].text(.1, .068, 'oscillation floor', color='#a33', fontsize=8)
ax[2].set_ylim(0, 2.6)
fig.tight_layout(w_pad=1.4)
fig.savefig(os.path.join(HERE, '..', 'paper', 'P12_fig1.png'), dpi=220)
print('wrote P12_fig1.png')
