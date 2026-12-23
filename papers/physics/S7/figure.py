# The figure for S7: three turns and three tilts at a point of the leaf, joined in pairs by the star.
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 11})
E = {1: np.array([-.62, -.42]), 2: np.array([1., -.12]), 3: np.array([0., .95])}; TURN, TILT, G = "#1f4e8c", "#b3471d", "#8a8a8a"
fig, ax = plt.subplots(2, 3, figsize=(7.2, 5.3)); fig.subplots_adjust(left=.02, right=.98, top=.93, bottom=.02, hspace=.34, wspace=.05)
def arrow(a, p, q, c, lw=1.4, ls="-", z=3, m=11): a.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=m, color=c, lw=lw, ls=ls, shrinkA=0, shrinkB=0, zorder=z))
for col, i in enumerate((1, 2, 3)):
    j, k = {1: (2, 3), 2: (3, 1), 3: (1, 2)}[i]; a = ax[0, col]
    a.add_patch(Polygon([s*.72*E[j] + t*.72*E[k] for s, t in ((-1, -1), (1, -1), (1, 1), (-1, 1))], closed=True, fc=TURN, alpha=.13, ec=TURN, lw=.8, zorder=1))
    for m in (1, 2, 3): arrow(a, (0, 0), E[m], G if m != i else "k", 1.1 if m != i else 1.5); a.text(*(1.17*E[m]), f"$e_{m}$", ha="center", va="center", color="k" if m == i else "#555555")
    t = np.linspace(.15, 1.62*np.pi, 120); c = .47*(np.cos(t)[:, None]*E[j] + np.sin(t)[:, None]*E[k]); a.plot(*c.T, color=TURN, lw=2, zorder=4); arrow(a, c[-6], c[-1], TURN, 2, z=5, m=14)
    a.set_title(f"turn $J_{i}$: the plane $e_{j}e_{k}$", color=TURN, fontsize=11.5, pad=4)
    b = ax[1, col]; th = np.linspace(-1.15, 1.15, 60); b.plot(th, -.18*th**2 - .25, color="k", lw=1.6); b.text(-1.12, -.66, "leaf", ha="left", va="center", color="#555555", fontsize=10)
    O = np.array([0, -.25]); arrow(b, O, O + [0, 1.15], G, 1.3, "--"); n = np.array([np.sin(.62), np.cos(.62)]); arrow(b, O, O + 1.15*n, TILT, 2.2, m=14); arrow(b, O, O + [.95, 0], "k", 1.5)
    s = np.linspace(.04, .56, 40); d = O + .82*np.c_[np.sin(s), np.cos(s)]; b.plot(*d.T, color=TILT, lw=1.4); arrow(b, d[-4], d[-1], TILT, 1.4, m=10)
    b.text(-.12, .82, "$n$", ha="center"); b.text(1.07, -.26, f"$e_{i}$", va="center", ha="center"); b.set_title(f"tilt $T_{i}$: $n$ towards $e_{i}$", color=TILT, fontsize=11.5, pad=4)
    for q in (a, b): q.set_aspect("equal"); q.axis("off")
    a.set_xlim(-1.35, 1.35); a.set_ylim(-1.0, 1.2); b.set_xlim(-1.35, 1.35); b.set_ylim(-.85, 1.1)
for col in range(3):
    p0, p1 = ax[0, col].get_position(), ax[1, col].get_position(); x = (p0.x0 + p0.x1)/2; top, bot = p0.y0 - .004, p1.y1 + .058
    fig.add_artist(FancyArrowPatch((x, top), (x, bot), transform=fig.transFigure, arrowstyle="<|-|>", mutation_scale=12, color="k", lw=1.2)); fig.text(x + .014, (top + bot)/2, r"$\star$", va="center", ha="left", fontsize=15)
fig.savefig("paper/figure1.pdf"); fig.savefig("paper/figure1.png", dpi=170)
