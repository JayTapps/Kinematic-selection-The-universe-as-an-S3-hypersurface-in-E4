#!/usr/bin/env python3
"""Figure 1 of F7. Left: the two ladders, d^2/(d+1) and d^2/4, crossing at d = 3 at nine fourths. Right: five quantities of the leaf, each of which is one at
d = 3 and at no other dimension.
Check F1: the ladders cross at 9/4; every one of the five is one at d = 3 and at no other whole d from 2 to 30. (Energy per bit is 1.00016 at d = 18,
and not one: f7_checks P11.)
Usage: python3 -I f7_figure.py --save figure.png"""
import sys
import numpy as np
from scipy.special import gamma
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, SOFT = '#191919', '#666666'
C = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac']
five = [('two ceilings', lambda d: (2 * d - 3) * (d + 1)**2 / 48),
        ('energy per bit', lambda d: d * (d - 1) * np.pi**(d / 2) / gamma(d / 2 + 1) / (8 * np.pi)),
        ('current', lambda d: d - 2),
        ('lowest note', lambda d: (d + 1) / 4),
        ('energy to count', lambda d: np.sqrt(np.pi) * gamma((d + 1) / 2) / gamma(d / 2) / (d - 1))]
ok = 9 / (3 + 1) == 9 / 4 and all(abs(f(3.) - 1) < 1e-12 and all(abs(f(float(k)) - 1) > 1e-5 for k in range(2, 31) if k != 3) for _, f in five)
print(f"[{'PASS' if ok else 'FAIL'}] F1: the crossing and the five ones")

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'text.color': INK, 'axes.labelcolor': SOFT, 'xtick.color': SOFT, 'ytick.color': SOFT, 'axes.edgecolor': '#bdbdbd'})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.6))
k = np.arange(1, 6); x = np.linspace(1, 5, 200)
for f, c, t, ty, va in ((lambda d: d * d / 4, C[1], '$d^2/4$', 5.75, 'center'), (lambda d: d * d / (d + 1), C[0], '$d^2/(d+1)$', 3.45, 'center')):
    a.plot(x, f(x), color=c, lw=2); a.plot(k, f(k), 'o', color=c, ms=6, mec='white', mew=1.2, zorder=4)
a.plot([3], [9 / 4], 'o', color=INK, ms=9, mec='white', mew=1.5, zorder=5)
a.plot([.85, 3], [9 / 4] * 2, color=SOFT, lw=1, ls=(0, (4, 3)), zorder=1); a.plot([3, 3], [0, 9 / 4], color=SOFT, lw=1, ls=(0, (4, 3)), zorder=1)
a.text(4.35, 5.55, '$d^2/4$', ha='right', fontsize=10); a.text(4.35, 2.75, '$d^2/(d+1)$', ha='left', va='top', fontsize=10)
a.set_xlim(.85, 5.25); a.set_ylim(0, 6.6); a.set_xticks(k); a.set_yticks([0, 9 / 4, 4, 6]); a.set_yticklabels(['0', '9/4', '4', '6'])
a.set_xlabel('dimension of the leaf, $d$'); a.set_title('two ladders', fontsize=9.5, loc='left')
x = np.linspace(2, 4, 200)
for (t, f), c in zip(five, C):
    b.plot(x, f(x), color=c, lw=2); b.plot([2, 4], [f(2.), f(4.)], 'o', color=c, ms=5.5, mec='white', mew=1.2, zorder=4)
    b.text(4.07, f(4.), t, fontsize=8.5, va='center')
b.plot([3], [1], 'o', color=INK, ms=9, mec='white', mew=1.5, zorder=5)
b.axhline(1, xmax=.72, color=SOFT, lw=1, ls=(0, (4, 3)), zorder=1)
b.set_xlim(1.93, 4.95); b.set_ylim(-.08, 2.8); b.set_xticks([2, 3, 4]); b.set_yticks([0, 1, 2])
b.set_xlabel('dimension of the leaf, $d$', x=.37); b.set_title('five quantities that are one at $d = 3$', fontsize=9.5, loc='left')
for q in (a, b):
    for sp_ in ('top', 'right'):
        q.spines[sp_].set_visible(False)
fig.tight_layout(w_pad=2)
if '--save' in sys.argv:
    fig.savefig(sys.argv[sys.argv.index('--save') + 1], dpi=220)
sys.exit(0 if ok else 1)
