#!/usr/bin/env python3
"""Figure 1 of P15: the size of a round leaf along the advance s (ds = dr/a) in flat, spherical and hyperbolic four-space.
Check F1: in units of the curvature radius all three agree as a -> 0, and the turn (S^4) and the run-out (H^4) are both at s = ln 2."""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

l2 = np.log(2)
s = np.linspace(-2.2, 3.4, 2000)
E, S4 = np.exp(s), 1/np.cosh(s - l2)
sh = np.append(s[s < l2 - 1e-3], l2 - 1e-3)      # up to a thousandth short of the run-out
H4 = -1/np.sinh(sh - l2)
ok = abs(S4[0]/E[0] - 1) < .01 and abs(H4[0]/E[0] - 1) < .01 and abs(s[S4.argmax()] - l2) < .003 and H4[-1] > 500
print(f"[{'PASS' if ok else 'FAIL'}] F1: common start; turn at s = {s[S4.argmax()]:.3f}, run-out at ln 2 = {l2:.3f}")
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9})
fig, ax = plt.subplots(figsize=(6.2, 3.5))
ax.semilogy(s, E, color='#1f5fa8', lw=2.2)
ax.semilogy(s, S4, color='#b5541c', lw=1.8)
ax.semilogy(sh, H4, color='#4d7c3a', lw=1.8)
ax.axvline(l2, color='0.6', lw=.8, ls=':')
ax.text(2.35, 17, 'flat: a shear\n(one way, for ever)', color='#1f5fa8', ha='right')
ax.text(2.0, .72, 'sphere: a turn\n(comes back)', color='#b5541c')
ax.text(.5, 26, 'hyperbolic: a boost\n(runs out)', color='#4d7c3a', ha='right')
ax.text(l2 + .06, .115, 's = ln 2', color='0.35')
ax.set_ylim(.1, 60)
ax.set_xlim(-2.2, 3.4)
ax.set_xlabel('advance s, measured in units of the leaf\'s own radius (ds = dr/a)')
ax.set_ylabel('radius of the leaf a\n(curvature radius = 1)')
for sp in ('top', 'right'):
    ax.spines[sp].set_visible(False)
fig.tight_layout()
if '--save' in sys.argv:
    fig.savefig(sys.argv[sys.argv.index('--save') + 1], dpi=220)
sys.exit(0 if ok else 1)
