#!/usr/bin/env python3
"""test_726 -- filed from P1's p1_checks, whose result numbers it uses.

Checks for P1 that no numbered test makes. (Draft bundle, 23 December 2026.)

P1  Theorem 4, the count: a unit weak step makes one left-handed fermion per left-handed doublet ('t Hooft). Per generation that
    is N_c quarks and one lepton, Delta B = Delta L = 1. At N_c = 3 every weak-singlet choice of members is uud e or udd nu, and
    its charge is zero; for general N_c the created hypercharge is N_c y_Q + y_L.
P2  Proposition 9(b): spiralling threads X = e^s exp(s W xi) x on flat E^4 give round leaves and the slip A = W alpha/(1 + W^2).
    The metric is computed from the embedding, at random points. Helicity 4 pi^2 W^2/(1 + W^2)^2 <= pi^2.
P3  Theorem 6: with the connection (-zeta, A), F_{a s} = -d_a zeta - d_s A_a. For A = 0 and nothing depending on s the threads'
    acceleration is -grad zeta. The leaves' own normal has no vorticity, whatever A is.
P4  Proposition 7: for a dipole field B_r B_theta is proportional to d_theta P_2.
P5  Theorem 6's numbers: Gravity Probe B's geodetic rate on an ideal circular orbit 642 km up is 6621.0 mas/yr, 1.05 standard
    deviations from the measured 6601.8 +- 18.3 and 0.2% from general relativity's published 6606.1.
P6  Section 2's remark: moving the wall from frequency to slope moves the photon's finite part from 11/120 by -1/4 to -19/120.
C1  Control for P1: three generations give the published 9 quarks and 3 leptons, Delta B = 3; both members of each doublet
    would give 18 and 6.
C2  Control for P2: a homogeneous slip over a round quotient does not have a round leaf: one eigenvalue of its metric is
    1 + W^2, the other two are 1. (First run: failed, because it compared matrix entries, which depend on the frame. Now it
    compares eigenvalues.)
"""
import itertools
import numpy as np, sympy as sp
R = sp.Rational; ok = []
def check(n, c, s=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ") + n + ("  " + s if s else ""), flush=True)

# P1
Nc, yQ, yL = sp.symbols('N_c y_Q y_L'); half = R(1, 2)
def step(nc):
    """All weak-singlet (T3 = 0) states with one member per doublet: (names, charge, B, L)."""
    out = set()
    for t in itertools.product((half, -half), repeat=nc + 1):
        if sum(t) == 0:
            q = sum(x + R(1, 6) for x in t[:nc]) + t[nc] - half
            out.add((''.join(sorted('u' if x > 0 else 'd' for x in t[:nc]))[::-1] + (' nu' if t[nc] > 0 else ' e'), q, R(nc, 3), 1))
    return out
S = step(3); hyper = Nc*yQ + yL
check("P1 one fermion per doublet: Delta B = Delta L = 1, states uud e and udd nu, charge 0; N_c = 3",
      {s[0] for s in S} == {'uud e', 'udd nu'} and all(s[1] == 0 and s[2] == s[3] == 1 for s in S)
      and sp.solve(hyper.subs({yQ: R(1, 6), yL: -half}), Nc) == [3]
      and [hyper.subs({Nc: k, yQ: R(1, 6), yL: -half}) for k in (2, 4)] == [-R(1, 6), R(1, 6)], str(sorted(s[0] for s in S)))
made = lambda per_doublet: (3*3*per_doublet, 3*per_doublet)                    # three generations: (quarks, leptons)
check("C1 three generations: 9 quarks and 3 leptons, not 18 and 6", made(1) == (9, 3) and made(2) != (9, 3))

# P2: xi = Ix with I a complex structure; X(s, x) = e^s exp(s W I) x
I = np.array([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]], float); rng = np.random.default_rng(3); worst = 0; berger = 0
for _ in range(200):
    W, s = rng.uniform(-3, 3), rng.uniform(-1, 1); x = rng.normal(size=4); x /= np.linalg.norm(x)
    T = np.linalg.svd(x[None, :])[2][1:]                                     # orthonormal frame of the leaf at x
    E = np.exp(s)*(np.cos(s*W)*np.eye(4) + np.sin(s*W)*I)                    # the thread map
    J = np.vstack([E @ (x + W*(I @ x)), (E @ T.T).T]); g = J @ J.T*np.exp(-2*s); al = T @ (I @ x)
    A = W*al/(1 + W*W); lapse = 1 + W*W; gam = (np.eye(3) - W*W/(1 + W*W)*np.outer(al, al))/lapse
    G = np.zeros((4, 4)); u = np.r_[1, A]; G += lapse*np.outer(u, u); G[1:, 1:] += lapse*gam
    worst = max(worst, abs(g - G).max(), abs(g[1:, 1:] - np.eye(3)).max())
    berger = max(berger, abs(np.linalg.eigvalsh(np.eye(3) + W*W*np.outer(al, al)) - [1, 1, 1 + W*W]).max())
w = sp.symbols('w', positive=True); hel = 4*sp.pi**2*w**2/(1 + w**2)**2
check("P2 spiralling threads: round leaves, A = W alpha/(1 + W^2), helicity at most pi^2 (at W = 1)",
      worst < 1e-12 and sp.solve(sp.diff(hel, w), w) == [1] and hel.subs(w, 1) == sp.pi**2, f"largest error {worst:.0e}")
check("C2 over a round quotient the leaf is squashed by 1 + W^2, so not round", berger < 1e-12, f"largest error {berger:.0e}")

# P3
s_, x_ = sp.symbols('s'), sp.symbols('x1:4'); X = (s_,) + x_
z = sp.Function('z')(*X); a = [sp.Function(f'a{i}')(*X) for i in range(3)]; conn = [-z] + a
F = lambda i, j: sp.diff(conn[j], X[i]) - sp.diff(conn[i], X[j])
p3a = all(sp.simplify(F(i, 0) + sp.diff(z, X[i]) + sp.diff(a[i-1], s_)) == 0 for i in (1, 2, 3))
z0 = sp.Function('z0')(*x_); phi = s_ + z0                                   # u_flat = e^phi ds; a_flat = i_u d u_flat, u = e^-phi d_s
acc = [sp.simplify(sp.exp(-phi)*(sp.diff(0, s_) - sp.diff(sp.exp(phi), xi))) for xi in x_]
N = sp.Function('N')(*X); p3c = True                                         # n_flat = N ds: n ^ dn = N ds ^ dN ^ ds = 0
w3 = [N, 0, 0, 0]; dw = lambda i, j: sp.diff(w3[j], X[i]) - sp.diff(w3[i], X[j])
for i, j, k in itertools.combinations(range(4), 3):
    p3c &= sp.simplify(w3[i]*dw(j, k) + w3[j]*dw(k, i) + w3[k]*dw(i, j)) == 0
check("P3 F_{a s} = -d zeta - d_s A; static acceleration -grad zeta; the normal has no vorticity",
      p3a and all(sp.simplify(q + sp.diff(z0, xi)) == 0 for q, xi in zip(acc, x_)) and p3c)

# P4
t = sp.symbols('theta'); r, Jm = sp.symbols('r J', positive=True)
ratio = sp.simplify((2*Jm*sp.cos(t)/r**3)*(Jm*sp.sin(t)/r**3)/sp.diff(sp.legendre(2, sp.cos(t)), t))
check("P4 B_r B_theta is proportional to d_theta P_2", sp.diff(ratio, t) == 0 and ratio != 0, f"ratio {ratio}")

# P5
GM, c, RE, yr = 3.986004418e14, 299792458., 6378.137e3, 365.25*86400; rad = RE + 642e3
geo = 1.5*GM**1.5/(c**2*rad**2.5)*yr*np.degrees(1)*3.6e6
check("P5 Gravity Probe B, ideal orbit: 6621.0; 1.05 sigma from the data; 0.2% from 6606.1",
      abs(geo - 6621.0) < .1 and abs((geo - 6601.8)/18.3 - 1.05) < .01 and abs(geo/6606.1 - 1) < .0025, f"{geo:.1f} mas/yr")

# P6
tt = sp.symbols('t', positive=True); freq = 1/(2*tt**2) - 1/(2*tt) + R(11, 120)
slope = sp.series(sp.exp(tt)*freq, tt, 0, 1).removeO().expand()
check("P6 11/120 - 1/4 = -19/120, and no 1/t term on the slope wall", slope.coeff(tt, 0) == -R(19, 120) == R(11, 120) - R(1, 4) and slope.coeff(tt, -1) == 0)

print(f"\np1_checks: {sum(ok)}/{len(ok)} pass"); raise SystemExit(0 if all(ok) else 1)
