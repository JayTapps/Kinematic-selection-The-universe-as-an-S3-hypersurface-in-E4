"""
test_789: the C^{1,1/2} estimate for the realizability equations on a leaf with a wall (ledger row 58; derivation Proposition 38.8).

Statement. M = adj K carries all six Gauss equations. For a smooth symmetric tensor Phi on E^4 put F(leaf) = int Phi(e_i, e_j) M^{ij} dV. By
Codazzi, used twice, the first variation of F under a normal displacement u is int u P dV with P cubic in K and NO derivative of K. Build the leaf octave by
octave: the j-th octave has height 2^{-j(1+a)} and K up to 2^{j(1-a)}, so it changes F by at most a constant times 2^{j(3(1-a) - (1+a))} = 2^{j(2-4a)}. So
    |F(leaf) - F(smooth part)| <= C sum_{j <= log2(Lambda a)} 2^{j(2-4a)},
bounded for a > 1/2 whatever the wall, the number of octaves under the wall at 1/2, a power of the wall below. Corrugations reach it.

PASS criteria (fixed before the run of this version):
P1  the first variation formula, no derivative of K in it, against finite differences: a graph over the three-torus, random Phi(x, x4), to 1e-7 relative.
P2  one corrugation of height e^{1+a} f(x/e): <R sqrt g> has exponent 4a - 2 at a = 0.4, 0.5, 0.6, 0.7, to 0.002, on the exact metric.
P3  at a = 1/2 a corrugation in every octave adds an equal share per octave: the last three shares agree to 5 per cent.
P4  the same stack at a = 0.6 converges and at 0.4 grows: the share ratio from octave to octave is within 0.03 of 2^{2-4a}.
P5  the rung below: <H sqrt g> has exponent 3a - 1, so W_1's threshold is 1/3 (rung k: (k+1)(1-a) = 1+a, a = k/(k+2)), to 0.002.
C1  control: a corrugation in one variable carries no curvature.
C2  control: P1 fails when the Codazzi step is left out (the term K_{kj} Phi_{i nu} dropped).
"""
import sys
import numpy as np
F = []
def check(name, ok, info=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name} :: {info}", flush=True)
    if not ok: F.append(name)

rng = np.random.default_rng(789)

# ---------- P1: the first variation of int Phi:adj K dV
Ng = 40; ax1 = 2*np.pi*np.arange(Ng)/Ng; XX = np.array(np.meshgrid(ax1, ax1, ax1, indexing='ij'))
def trig(seed, n=5, top=2):
    r = np.random.default_rng(seed); return [(r.integers(-top, top + 1, 3), r.uniform(0, 2*np.pi), r.normal()) for _ in range(n)]
def ev(T, amp):
    f = np.zeros(XX.shape[1:]); G = np.zeros((3,) + f.shape); H = np.zeros((3, 3) + f.shape)
    for k, ph, c in T:
        q = np.tensordot(k, XX, 1) + ph; f += c*amp*np.cos(q); G += -c*amp*np.sin(q)*k[:, None, None, None]; H += -c*amp*np.cos(q)*np.einsum('i,j->ij', k, k)[:, :, None, None, None]
    return f, G, H
fT, uT = trig(1), trig(2); rP = np.random.default_rng(3)
Cf = [(np.append(rP.integers(-1, 2, 3), rP.normal()*0.6), rP.uniform(0, 2*np.pi), (lambda m: m + m.T)(rP.normal(size=(4, 4)))) for _ in range(3)]
def Phi(X4):
    P = np.zeros((4, 4) + X4.shape); D = np.zeros((4,) + P.shape); DD = np.zeros((4,) + D.shape)
    for q, ph, C in Cf:
        t = np.tensordot(q[:3], XX, 1) + q[3]*X4 + ph; c, s_ = np.cos(t), np.sin(t)
        P += C[:, :, None, None, None]*c; D += -np.einsum('a,bc->abc', q, C)[..., None, None, None]*s_; DD += -np.einsum('d,a,bc->dabc', q, q, C)[..., None, None, None]*c
    return P, D, DD
E3 = np.zeros((3, 3, 3))
for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)): E3[i, j, k] = 1; E3[i, k, j] = -1
f0_, G0_, H0_ = ev(fT, 0.12); u0_, Gu_, Hu_ = ev(uT, 0.12)
def geom(t):
    f, G, H = f0_ + t*u0_, G0_ + t*Gu_, H0_ + t*Hu_
    w = np.sqrt(1 + np.sum(G**2, 0)); g = np.eye(3)[:, :, None, None, None] + np.einsum('i...,j...->ij...', G, G)
    gi = np.eye(3)[:, :, None, None, None] - np.einsum('i...,j...->ij...', G, G)/w**2
    X = np.concatenate([np.broadcast_to(np.eye(3)[:, :, None, None, None], (3, 3) + f.shape), G[:, None]], 1)      # X[i, A]
    nu = np.concatenate([-G, np.ones_like(f)[None]])/w
    return f, H/w, w, g, gi, X, nu
def Fval(t):
    f, K, w, g, gi, X, nu = geom(t); P, _, _ = Phi(f)
    Pij = np.einsum('AB...,iA...,jB...->ij...', P, X, X)
    return np.mean(0.5*np.einsum('ikm,jln,ij...,kl...,mn...->...', E3, E3, Pij, K, K, optimize=True)/w)
def variation(drop=False):
    f, K, w, g, gi, X, nu = geom(0.0); P, D, DD = Phi(f); u = u0_*nu[3]
    e = lambda *a: np.einsum(*a, optimize=True)
    Pij = e('AB...,iA...,jB...->ij...', P, X, X); Pin = e('AB...,iA...,B...->i...', P, X, nu); Pnn = e('AB...,A...,B...->...', P, nu, nu)
    Dnij = e('CAB...,C...,iA...,jB...->ij...', D, nu, X, X); Dkin = e('CAB...,kC...,iA...,B...->ki...', D, X, X, nu); DDlkij = e('DCAB...,lD...,kC...,iA...,jB...->lkij...', DD, X, X, X, X)
    Ku = e('pq...,iq...->ip...', gi, K)                      # K_i^p
    T = 0.5*e('ikm,jln,kl...,mn...->ij...', E3, E3, K, K)/w**2; s1 = e('ii...->...', Ku)
    br = DDlkij + e('lk...,ij...->lkij...', K, Dnij) + e('li...,kj...->lkij...', K, Dkin) - e('ij...,kp...,lp...->lkij...', Pij, Ku, K)
    if not drop: br = br + e('kj...,li...->lkij...', K, Dkin) + e('kj...,li...,...->lkij...', K, K, Pnn) - e('kj...,lp...,ip...->lkij...', K, Ku, Pij)
    I = e('ikm,jln,mn...,lkij...->...', E3, E3, K, br)/w**2
    I = I - 2*e('ij...,ij...->...', T, Dkin - e('ip...,pj...->ij...', Ku, Pij) + K*Pnn) + e('ij...,ij...->...', T, Dnij - 2*e('ip...,pj...->ij...', Ku, Pij)) + s1*e('ij...,ij...->...', T, Pij)
    return np.mean(u*I*w)
hs = 1e-3; fd = (8*(Fval(hs) - Fval(-hs)) - (Fval(2*hs) - Fval(-2*hs)))/(12*hs); va = variation(); vb = variation(True)
check("P1 the first variation of int Phi:M dV is cubic in K, with no derivative of K", abs(va/fd - 1) < 1e-7, f"formula {va:+.10e}, finite difference {fd:+.10e}")
check("C2 control: without the Codazzi terms it fails", abs(vb/fd - 1) > 1e-3, f"{vb:+.6e}")

# ---------- exact <R sqrt g> of a graph over the three-torus
def Rsqrtg(grad, hess):
    f1, f2, f3 = grad; h11, h22, h33, h12, h13, h23 = hess
    p2 = f1*f1 + f2*f2 + f3*f3; W2 = 1 + p2
    v1 = h11*f1 + h12*f2 + h13*f3; v2 = h12*f1 + h22*f2 + h23*f3; v3 = h13*f1 + h23*f2 + h33*f3
    q = v1*f1 + v2*f2 + v3*f3; vv = v1*v1 + v2*v2 + v3*v3
    t = h11 + h22 + h33; hh = h11**2 + h22**2 + h33**2 + 2*(h12**2 + h13**2 + h23**2)
    # S = W^{-1}(H - f (Hf)^T / W2);  R = (tr S)^2 - tr S^2
    trS = t - q / W2; trS2 = hh - 2*vv / W2 + q*q / W2**2
    return (trS**2 - trS2) / np.sqrt(W2)
def stack_mean(amps, freqs, N):
    """f = sum amps_j * f0(freqs_j x), f0 = cos x cos y + cos y cos z + cos z cos x + sin x sin y sin z; slabs in z"""
    x = 2*np.pi*np.arange(N)/N; tot = 0.0; step = max(1, 2**22 // N**2)
    for s in range(0, N, step):
        z = x[s:s+step]
        G = [0.0]*3; H = [0.0]*6
        for A, k in zip(amps, freqs):
            cx, sx = np.cos(k*x)[:, None, None], np.sin(k*x)[:, None, None]
            cy, sy = np.cos(k*x)[None, :, None], np.sin(k*x)[None, :, None]
            cz, sz = np.cos(k*z)[None, None, :], np.sin(k*z)[None, None, :]
            G[0] = G[0] + A*k*(-sx*(cy + cz) + cx*sy*sz)
            G[1] = G[1] + A*k*(-sy*(cx + cz) + sx*cy*sz)
            G[2] = G[2] + A*k*(-sz*(cx + cy) + sx*sy*cz)
            e = A*k*k; ss = sx*sy*sz
            H[0] = H[0] + e*(-cx*(cy + cz) - ss); H[1] = H[1] + e*(-cy*(cx + cz) - ss); H[2] = H[2] + e*(-cz*(cx + cy) - ss)
            H[3] = H[3] + e*(sx*sy + cx*cy*sz); H[4] = H[4] + e*(sx*sz + cx*sy*cz); H[5] = H[5] + e*(sy*sz + sx*cy*cz)
        tot += np.sum(Rsqrtg(G, H))
    return tot / N**3

# ---------- P2: <R sqrt g> = e^{-2} G(e^a) by scaling
e = np.array([2.0**-14, 2.0**-18]); slopes = []
for a in (0.4, 0.5, 0.6, 0.7):
    v = np.array([stack_mean([x**a], [1], 24) / x**2 for x in e])
    slopes.append(np.log(v[0]/v[1]) / np.log(e[0]/e[1]))
dev = [abs(s - (4*a - 2)) for s, a in zip(slopes, (0.4, 0.5, 0.6, 0.7))]
check("P2 averaged curvature scales as e^{4a-2}: zero above 1/2, finite at it, unbounded below", max(dev) < 0.002,
      "exponents " + ", ".join(f"{s:+.4f}" for s in slopes))

# ---------- P3, P4: one corrugation per octave
A = 0.12
def shares(a, J):
    m = [stack_mean([A*2.0**(-j*(1 + a)) for j in range(k)], [2**j for j in range(k)], max(24, 6*2**(k - 1))) for k in range(1, J + 1)]
    return np.array(m), np.diff(np.concatenate([[0.0], m]))
m, s = shares(0.5, 7)
check("P3 at 1/2 every octave adds an equal share", max(abs(s[-3:] / s[-1] - 1)) < 0.05, "shares " + ", ".join(f"{x:.6f}" for x in s))
ok = True; info = []
for a in (0.4, 0.6):
    _, t = shares(a, 7); r = t[-1] / t[-2]; ok &= abs(r - 2**(2 - 4*a)) < 0.03; info.append(f"a={a}: ratio {r:.4f} vs {2**(2-4*a):.4f}")
check("P4 the stack converges above 1/2 and grows below", ok, "; ".join(info))

# ---------- P5: the rung below, H sqrt g
def Hmean(d):
    x = 2*np.pi*np.arange(32)/32; X, Y, Z = np.meshgrid(x, x, x, indexing='ij'); G = 0; H = 0
    T = [((1, 0, 0), 0.3, 1.0), ((0, 1, 0), 1.1, 0.8), ((1, 1, 0), 0.4, 0.9), ((0, 1, 1), 0.2, 0.7), ((1, 0, 1), 2.0, 0.6), ((0, 0, 1), 0.9, 0.5)]
    for k, ph, c in T:
        k = np.array(k, float); q = k[0]*X + k[1]*Y + k[2]*Z + ph
        G = G - c*np.sin(q)*k[:, None, None, None]; H = H - c*np.cos(q)*np.einsum('i,j->ij', k, k)[:, :, None, None, None]
    G = d*G; H = d*H; W2 = 1 + np.sum(G**2, 0)               # H sqrt g = Delta f - f_i f_j f_ij / W^2; Delta f averages to zero exactly
    return -np.mean(np.einsum('i...,j...,ij...->...', G, G, H)/W2)
e = np.array([2.0**-24, 2.0**-28]); sl = []
for a in (0.25, 1/3, 0.5):
    v = np.array([Hmean(x**a)/x for x in e]); sl.append(np.log(v[0]/v[1])/np.log(e[0]/e[1]))
check("P5 the rung below has its threshold at 1/3", max(abs(q - (3*a - 1)) for q, a in zip(sl, (0.25, 1/3, 0.5))) < 0.002, "exponents " + ", ".join(f"{q:+.4f}" for q in sl) + " against -0.25, 0, +0.5")

# ---------- C1
x = 2*np.pi*np.arange(64)/64; z = np.zeros_like(x)
c1 = np.max(np.abs(Rsqrtg([np.cos(x), z, z], [-np.sin(x), z, z, z, z, z])))
check("C1 a corrugation in one variable carries no curvature", c1 < 1e-14, f"max {c1:.1e}")

print("test_789:", "ALL PASS" if not F else "FAILED " + ", ".join(F)); sys.exit(bool(F))
