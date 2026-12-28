#!/usr/bin/env python3
"""Figure 1 of F1_P7: the entropy of all the radiation, and of each kind, while a cold hole evaporates; on the leaf and in general relativity.
Check F1: from the measured shares, light never falls on the leaf and falls in general relativity; the corrugon falls on the leaf.
Shares and beta are f1_checks P4 and P5. Usage: python3 -I f1_figure.py --save figure.png"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, SOFT, GRID = '#191919', '#666666', '#e4e4e4'
CORR, LIGHT, STR = '#257de0', '#f47230', '#00b894'
t = np.linspace(0, 1, 4001)
S = (1 - t) ** (2 / 3)
def held(f, b):
    return np.minimum(f * b * (1 - S), S + (1 - f) * b * (1 - S))
leaf, gr = dict(b=1.7305, c=.7126, l=.2607, s=.0267), dict(b=1.4847, l=.9070, s=.0930)
Lc, Ll, Ls, La = held(leaf['c'], leaf['b']), held(leaf['l'], leaf['b']), held(leaf['s'], leaf['b']), held(1, leaf['b'])
Gl, Gs, Ga = held(gr['l'], gr['b']), held(gr['s'], gr['b']), held(1, gr['b'])
up = lambda y: bool((np.diff(y) >= -1e-12).all())
ok = up(Ll) and up(Ls) and not up(Lc) and not up(Gl) and up(Gs) and abs(t[Lc.argmax()] - .724) < .002 and abs(t[Gl.argmax()] - .595) < .002
print(f"[{'PASS' if ok else 'FAIL'}] F1: leaf, light rises to the end, corrugon turns at {t[Lc.argmax()]:.3f} tau; GR, light turns at {t[Gl.argmax()]:.3f} tau")

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'text.color': INK, 'axes.labelcolor': SOFT,
                     'xtick.color': SOFT, 'ytick.color': SOFT, 'axes.edgecolor': '#bdbdbd'})
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.5), sharey=True)
def draw(ax, title, lines, labels):
    for y, col, lw in lines:
        ax.plot(t, y, color=col, lw=lw, solid_capstyle='round')
    for x0, y0, txt, col, ha in labels:
        ax.text(x0, y0, txt, color=INK, ha=ha, va='center', fontsize=8.5)
        if col:
            w = -.03 if ha == 'left' else .03
            ax.plot([x0 + w], [y0], 'o', color=col, ms=5, clip_on=False)
    ax.set_title(title, loc='left', fontsize=9.5, color=INK)
    ax.grid(axis='y', color=GRID, lw=.7)
    ax.set_axisbelow(True)
    ax.set_xlim(0, 1), ax.set_ylim(0, .76)
    ax.set_xlabel('time, as a fraction of the lifetime')
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
draw(axs[0], 'On the leaf', [(La, INK, 1.4), (Ls, STR, 2), (Ll, LIGHT, 2), (Lc, CORR, 2)],
     [(.33, .625, 'everything', INK, 'right'), (.79, .715, 'corrugon', CORR, 'left'), (.66, .16, 'light', LIGHT, 'left'), (.56, .055, 'stretch quantum', STR, 'left')])
draw(axs[1], 'In general relativity', [(Ga, INK, 1.4), (Gs, STR, 2), (Gl, LIGHT, 2)],
     [(.36, .60, 'everything', INK, 'right'), (.80, .56, 'light', LIGHT, 'left'), (.56, .035, 'gravitons', STR, 'left')])
axs[0].set_ylabel("entropy, as a fraction of the\nhole's entropy at the start")
fig.tight_layout(w_pad=2)
if '--save' in sys.argv:
    fig.savefig(sys.argv[sys.argv.index('--save') + 1], dpi=220)
sys.exit(0 if ok else 1)
