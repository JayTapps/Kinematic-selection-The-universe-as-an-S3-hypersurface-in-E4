#!/usr/bin/env python3
"""Figure 1 of F5. Left: a leaf, an observer's direction, the shadow and its edge (a drawing of a section). Right: the largest hoop of a convex
horizon over 4 pi G M, for spheroids of every shape; Thorne's estimate is 1, and no convex horizon goes above 4/pi.
Check F1: the curve is 1 for the sphere and tends to 4/pi for a needle and for a disc.
Usage: python3 -I f5_figure.py --save figure.png"""
import math
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.integrate import quad

INK, SOFT, GRID = '#191919', '#666666', '#e4e4e4'
BLUE, ORANGE = '#257de0', '#f47230'


def ratio(q):
    """largest hoop over the mean hoop of the spheroid with axes 1, 1, q."""
    IH = 2 * math.pi * quad(lambda x: math.sqrt(1 - x * x + q * q * x * x), -1, 1, limit=200)[0]
    mer = quad(lambda t: math.sqrt(math.cos(t) ** 2 + (q * math.sin(t)) ** 2), 0, 2 * math.pi, limit=400)[0]
    return max(mer, 2 * math.pi) / (IH / 2)


Q = np.geomspace(1e-2, 1e2, 401)
Y = np.array([ratio(q) for q in Q])
ok = abs(ratio(1.0) - 1) < 1e-12 and abs(ratio(1e-4) - 4 / math.pi) < 1e-3 and abs(ratio(1e4) - 4 / math.pi) < 1e-3 and Y.max() < 4 / math.pi
print(f"[{'PASS' if ok else 'FAIL'}] F1: 1 for the sphere, {ratio(1e4):.4f} for a needle, {ratio(1e-4):.4f} for a disc; 4/pi = {4/math.pi:.4f}")

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'text.color': INK, 'axes.labelcolor': SOFT,
                     'xtick.color': SOFT, 'ytick.color': SOFT, 'axes.edgecolor': '#bdbdbd'})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.6), gridspec_kw=dict(width_ratios=[1, 1.1]))
t = np.linspace(0, 2 * np.pi, 800)
ang = .45
x0, y0 = 2.6 * np.cos(t), 1.7 * np.sin(t)
x, y = x0 * np.cos(ang) - y0 * np.sin(ang), x0 * np.sin(ang) + y0 * np.cos(ang)
il, ir = x.argmin(), x.argmax()
front = np.array([(yy - (y[il] + (y[ir] - y[il]) * (xx - x[il]) / (x[ir] - x[il]))) > 0 for xx, yy in zip(x, y)])
yf, yb = np.where(front, y, np.nan), np.where(~front, y, np.nan)
a.plot(x, yb, color='#a0a0a0', lw=2.2); a.plot(x, yf, color=ORANGE, lw=2.4)
sh = -3.3
for i in (il, ir):
    a.plot([x[i], x[i]], [y[i], sh], color=SOFT, lw=.9, ls=(0, (4, 3)))
    a.plot([x[i]], [y[i]], 'o', color=BLUE, ms=6, mec='white', mew=1.3, zorder=5)
    a.plot([x[i]], [sh], 'o', color=BLUE, ms=6, mec='white', mew=1.3, zorder=5)
a.plot([x[il], x[ir]], [sh, sh], color=INK, lw=3, solid_capstyle='butt', zorder=3)
a.annotate('', xy=(-3.6, 1.4), xytext=(-3.6, -.6), arrowprops=dict(arrowstyle='->', color=SOFT, lw=1.2))
a.text(-3.5, 1.75, '$\\hat w$', fontsize=10, ha='center')
a.text(.2, 1.15, 'seen', fontsize=8.5, ha='center'); a.text(0, -1.25, 'behind', fontsize=8.5, ha='center', color=SOFT)
a.text(0, sh - .25, 'the shadow, in flat three-space', fontsize=8.5, ha='center', va='top')
a.text(x[ir] + .15, y[ir] + .05, 'horizon', fontsize=8.5, va='center')
a.set_xlim(-4.1, 4.1); a.set_ylim(-4.2, 2.7); a.set_aspect('equal'); a.axis('off')
b.plot(Q, Y, color=ORANGE, lw=2)
b.axhline(4 / math.pi, color=SOFT, lw=1, ls=(0, (4, 3))); b.axhline(1, color=SOFT, lw=1, ls=(0, (4, 3)))
b.set_xscale('log'); b.set_xlim(1e-2, 1e2); b.set_ylim(.95, 1.35)
b.set_yticks([1, 1.1, 1.2, 4 / math.pi]); b.set_yticklabels(['1', '1.1', '1.2', '$4/\\pi$'])
b.set_xticks([1e-2, 1, 1e2]); b.set_xticklabels(['disc', 'sphere', 'needle']); b.minorticks_off()
b.set_title('largest hoop of a horizon, over $4\\pi GM$', fontsize=9.5, loc='left')
for sp_ in ('top', 'right'):
    b.spines[sp_].set_visible(False)
b.text(1, .965, "Thorne's 1972 estimate", fontsize=8.5, ha='center'); b.text(1, 1.295, 'no convex horizon goes above', fontsize=8.5, ha='center')
fig.tight_layout(w_pad=1.5)
if '--save' in sys.argv:
    fig.savefig(sys.argv[sys.argv.index('--save') + 1], dpi=220)
sys.exit(0 if ok else 1)
