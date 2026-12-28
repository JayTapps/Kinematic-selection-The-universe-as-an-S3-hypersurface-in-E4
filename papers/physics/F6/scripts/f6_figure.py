#!/usr/bin/env python3
"""Figure 1 of F6. Left: the naked dust cloud of W6 (rho_c = 0.01, L = 1, r_b = 0.8, Planck units): its central density in general relativity, and the
share of the ceiling that the walled modes feel on the same cloud (test 703's walled form). Right: the last stretch of a hole's life, entropy against
mass in units of M_end.
Check F1: general relativity's density passes sigma at 0.933 of the crash time and the walled form stays under 1% of sigma up to it, at the values of test 703.
Check F2: the four marks on the right are S = 1/24, 1/6, 1/2 and 1 at M/M_end = 1, 2, 2 sqrt 3 and 2 sqrt 6.
Usage: python3 -I f6_figure.py --save figure.png"""
import math
import sys
import numpy as np
from scipy.special import spherical_jn
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, SOFT = '#191919', '#666666'
BLUE, ORANGE = '#257de0', '#f47230'
SIG, LAM = 9 / 4, math.sqrt(6 * math.pi)
RHOC, RB = .01, .8
x, w = np.polynomial.legendre.leggauss(120)
K, WK = LAM * (x + 1) / 2, LAM * w / 2
SW = np.sqrt(WK)


def top(R, dm, l):
    J = spherical_jn(l, np.outer(K, R))
    N = np.outer(K, K) / (2 * np.pi**2) * ((J * dm) @ J.T)
    return np.linalg.eigvalsh(SW[:, None] * N * SW[None, :])[-1]


r = np.linspace(1e-5, RB, 2001)
Mr = 4 * np.pi * RHOC * (r**3 / 3 - r**5 / 5)
dm = 4 * np.pi * RHOC * (r**2 - r**4) * (r[1] - r[0])
tc = 1 / math.sqrt(6 * math.pi * RHOC)
T = np.concatenate([np.linspace(0, .9, 46), 1 - np.geomspace(.1, 1e-6, 60)])
gr = 1 / (6 * np.pi * (tc * (1 - T)) ** 2) / SIG
form = []
for t in T:
    R = np.clip(r**1.5 - 1.5 * np.sqrt(2 * Mr) * t * tc, 0, None) ** (2 / 3)
    form.append(max(top(R, dm, 0), top(R, dm, 1)) / SIG)
form = np.array(form)
cross = 1 - math.sqrt(RHOC / SIG)
ok1 = abs(cross - .9333) < 1e-4 and form.max() < .01 and abs(form[-1] * SIG - .01668) < 2e-4
marks = [(1, 1 / 24), (2, 1 / 6), (2 * math.sqrt(3), 1 / 2), (2 * math.sqrt(6), 1)]
ok2 = all(abs(m * m / 24 - S) < 1e-12 for m, S in marks)
print(f"[{'PASS' if ok1 else 'FAIL'}] F1: the density passes sigma at {cross:.4f} of the crash time; the walled form ends at {form[-1]*SIG:.5f}, {100*form[-1]:.2f}% of sigma")
print(f"[{'PASS' if ok2 else 'FAIL'}] F2: the marks")

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'text.color': INK, 'axes.labelcolor': SOFT, 'xtick.color': SOFT, 'ytick.color': SOFT, 'axes.edgecolor': '#bdbdbd'})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.5))
a.semilogy(T, gr, color=ORANGE, lw=2); a.semilogy(T, form, color=BLUE, lw=2)
a.axhline(1, color=SOFT, lw=1, ls=(0, (4, 3)))
a.set_xlim(0, 1.02); a.set_ylim(1e-3, 1e4)
a.set_yticks([1e-2, 1, 1e2, 1e4]); a.set_yticklabels(['1%', 'the cap', '100 ×', '10,000 ×']); a.minorticks_off()
a.set_xticks([0, .5, 1]); a.set_xticklabels(['0', '½', 'crash'])
a.set_xlabel('time'); a.set_title('a naked dust cloud', fontsize=9.5, loc='left')
a.text(.93, 60, 'density at the centre,\ngeneral relativity', fontsize=8.5, ha='right', va='bottom')
a.text(1, 2.6e-3, 'what the leaf\'s modes feel', fontsize=8.5, ha='right', va='center')
m = np.linspace(1, 6, 200)
b.plot(m, m**2 / 24, color=ORANGE, lw=2)
for (mm, S), t, dx, dy, ha in zip(marks, ['the end', 'lightest that matter makes', 'as light as one quantum', 'one nat: no shape left'], [0, .22, .22, -.2], [.1, -.04, -.04, .03], ['center', 'left', 'left', 'right']):
    b.plot([mm], [S], 'o', color=BLUE, ms=7, mec='white', mew=1.4, zorder=5)
    b.text(mm + dx, S + dy, t, fontsize=8.5, ha=ha, va='center')
b.set_xlim(0, 6.6); b.set_ylim(0, 1.5)
b.set_xticks([0, 1, 2, 4, 6]); b.set_yticks([0, .5, 1, 1.5]); b.set_yticklabels(['0', '½', '1', '1½'])
b.set_xlabel('mass, in units of $M_{\\rm end}$'); b.set_title('the last of a hole: entropy in nats', fontsize=9.5, loc='left')
for q in (a, b):
    for sp_ in ('top', 'right'):
        q.spines[sp_].set_visible(False)
fig.tight_layout(w_pad=2)
if '--save' in sys.argv:
    fig.savefig(sys.argv[sys.argv.index('--save') + 1], dpi=220)
sys.exit(0 if ok1 and ok2 else 1)
