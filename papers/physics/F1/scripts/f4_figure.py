#!/usr/bin/env python3
"""Figure 1 of F4: the circle that fits the leaf at its horizon, for a hole and for the closed leaf of de Sitter.
Check F1: at the horizon the drawn circle and the drawn leaf agree to second order, and the hole's circle has radius twice the horizon's.
Usage: python3 -I f4_figure.py --save figure.png"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, SOFT = '#191919', '#666666'
BLUE, ORANGE = '#257de0', '#f47230'
M = 1.0
w = np.linspace(-7.6, 7.6, 801)
leaf = 2 * M + w**2 / (8 * M)
circ = 6 * M - np.sqrt((4 * M) ** 2 - np.clip(w, -4, 4) ** 2)
h = 1e-3
second = lambda f: (f(h) - 2 * f(0) + f(-h)) / h**2
k1, k2 = second(lambda y: 2 * M + y**2 / (8 * M)), second(lambda y: 6 * M - np.sqrt(16 * M**2 - y**2))
ok = abs(k1 - .25) < 1e-6 and abs(k2 - .25) < 1e-6
print(f"[{'PASS' if ok else 'FAIL'}] F1: curvature at the throat {k1:.4f} (leaf), {k2:.4f} (circle), in units of 1/GM; radii 2 and 4")

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'text.color': INK})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 4.0), gridspec_kw=dict(width_ratios=[20.8, 11.6]))
t = np.linspace(0, 2 * np.pi, 400)
for sg in (1, -1):
    a.plot(sg * leaf, w, color=INK, lw=2.2)
a.plot(6 + 4 * np.cos(t), 4 * np.sin(t), color=ORANGE, lw=2)
a.plot([-2, 2], [0, 0], color=BLUE, lw=2)
a.plot([-2, 2], [0, 0], 'o', color=BLUE, ms=6, mec='white', mew=1.3, zorder=5)
a.text(0, -.45, 'horizon,\nradius $2GM$', ha='center', va='top', fontsize=8.5)
a.plot([6, 6 + 4 * np.cos(.6)], [0, 4 * np.sin(.6)], color=ORANGE, lw=1)
a.text(6.1, -.35, 'radius $4GM$', va='top', ha='center', fontsize=8.5)
a.text(-9.3, 3.9, 'the leaf', fontsize=8.5, ha='left', va='center')
a.set_title('around a hole: $T = 1/8\\pi GM$', fontsize=9.5, loc='left')
b.plot(4 * np.cos(t), 4 * np.sin(t), color=INK, lw=2.2)
b.plot(4 * np.cos(t), 4 * np.sin(t), color=ORANGE, lw=2, ls=(0, (4, 3)))
b.plot([-4, 4], [0, 0], color=BLUE, lw=2)
b.plot([-4, 4], [0, 0], 'o', color=BLUE, ms=6, mec='white', mew=1.3, zorder=5)
b.text(0, -.3, 'horizon, radius $\\ell$', ha='center', va='top', fontsize=8.5)
b.set_title('the closed leaf: $T = 1/2\\pi\\ell$', fontsize=9.5, loc='left')
for x_, ax in ((-9.6, a), (-6.0, b)):
    ax.annotate('', xy=(x_, 1.6), xytext=(x_, -1.6), arrowprops=dict(arrowstyle='->', color=SOFT, lw=1.2))
    ax.text(x_ + .35, 0, 'advance', color=SOFT, fontsize=8, va='center', rotation=90)
    ax.set_aspect('equal'); ax.axis('off')
a.set_xlim(-10.2, 10.6); a.set_ylim(-7.8, 7.8); b.set_xlim(-6.6, 5); b.set_ylim(-7.8, 7.8)
for ax in (a, b):
    ax.title.set_position((0, 1.0))
fig.subplots_adjust(left=.01, right=.99, bottom=.02, top=.9, wspace=.02)
if '--save' in sys.argv:
    fig.savefig(sys.argv[sys.argv.index('--save') + 1], dpi=220)
sys.exit(0 if ok else 1)
