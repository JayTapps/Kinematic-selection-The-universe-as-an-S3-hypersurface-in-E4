#!/usr/bin/env python3
"""Figure 1 of F3_P10. Left: a drawing of a preparation below the leaf and its mirror image above. Right: one mass of 1e-14 kg in two places
under Diosi and Penrose's rate, and the entanglement of two such masses by gravity, against time.
Check F1: the times are f3_checks P10's (11.6 ms, 25.0 s); when the masses are 1 per cent entangled the collapse is over (below 1e-5).
Usage: python3 -I f3_figure.py --save figure.png"""
import math
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, SOFT, GRID = '#191919', '#666666', '#e4e4e4'
BLUE, ORANGE = '#257de0', '#f47230'
G, hb, m, rho = 6.6743e-11, 1.054571817e-34, 1e-14, 3510.
R = (3 * m / (4 * math.pi * rho)) ** (1 / 3)
d, L = 450e-6, 250e-6
tG = hb / (G * m**2 * (6 / (5 * R) - 1 / L))
tau = math.pi * hb / (G * m**2 * abs(2 / d - 1 / (d - L) - 1 / (d + L)))
t = np.geomspace(1e-3, tau, 3000)
one, two = np.exp(-t / tG), np.sin(math.pi * t / (2 * tau))
t1 = 2 * tau / math.pi * math.asin(.01)
ok = abs(tG / .0116 - 1) < .01 and abs(tau / 25 - 1) < .01 and math.exp(-t1 / tG) < 1e-5
print(f"[{'PASS' if ok else 'FAIL'}] F1: hbar/E_G = {tG*1e3:.1f} ms, gate {tau:.1f} s; at 1% entanglement (t = {t1:.2f} s) the coherence left is {math.exp(-t1/tG):.0e}")

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'text.color': INK, 'axes.labelcolor': SOFT,
                     'xtick.color': SOFT, 'ytick.color': SOFT, 'axes.edgecolor': '#bdbdbd'})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.3), gridspec_kw=dict(width_ratios=[1, 1.15]))
x = np.linspace(0, 10, 400)
rng = np.random.default_rng(5)
y = np.linspace(0, 1, 60)
for x0 in (2.4, 5.0, 7.6):                                      # the same wandering line on both sides
    w = np.cumsum(rng.normal(size=60)) * .11; w -= w[0]
    a.plot(x0 + w, 3.1 * y, color='#a0a0a0', lw=1.6); a.plot(x0 + w, -3.1 * y, color=SOFT, lw=1.6)
    a.plot([x0], [0], 'o', ms=7, color=INK, mec='white', mew=1.5, zorder=5)
a.plot([0, 10], [0, 0], color=INK, lw=2, zorder=3)
a.text(10.2, 0, 'the leaf, $q$', va='center', fontsize=8.5)
a.text(10.2, -1.9, 'below: $F$\ngives $\\psi(q)$', va='center', fontsize=8.5)
a.text(10.2, 1.9, 'above: $\\Theta\\bar F$\ngives $\\bar\\psi(q)$', va='center', fontsize=8.5)
a.set_xlim(0, 14.6); a.set_ylim(-3.5, 3.5); a.axis('off')
a.set_title('chance = $\\bar\\psi(q)\\,\\psi(q)$', fontsize=9.5, loc='left')
b.plot(t, one, color=BLUE, lw=2); b.plot(t, two, color=ORANGE, lw=2)
b.set_xscale('log'); b.set_ylim(0, 1.04); b.set_xlim(1e-3, 40)
b.set_xticks([1e-3, 1e-2, 1e-1, 1, 10]); b.set_xticklabels(['1 ms', '10 ms', '0.1 s', '1 s', '10 s']); b.minorticks_off()
b.set_yticks([0, .5, 1]); b.grid(axis='y', color=GRID, lw=.8); b.set_axisbelow(True)
for sp in ('top', 'right'):
    b.spines[sp].set_visible(False)
b.text(.024, .62, 'coherence of one mass\nif it collapsed', fontsize=8.5, va='center')
b.text(4.4, .36, 'entanglement of two\non the leaf', fontsize=8.5, va='center', ha='right')
b.set_title('two masses of $10^{-14}$ kg', fontsize=9.5, loc='left')
fig.tight_layout(w_pad=1.5)
if '--save' in sys.argv:
    fig.savefig(sys.argv[sys.argv.index('--save') + 1], dpi=220)
sys.exit(0 if ok else 1)
