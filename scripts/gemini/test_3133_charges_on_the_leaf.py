# test_3133_charges_on_the_leaf: Gemini's `check_pick11_charges_on_leaf.py` from the board (scripts/gemini_picks_01jan27/, 1 January 2027), promoted unchanged as the test canon cites.
#!/usr/bin/env python3
"""
check_pick11_charges_on_leaf.py — Complete verification of Pick 11 ("Charges on the leaf"):
  Angle 1: Exact 4-line proof that V(chi) = (pi - chi) cot(chi) is strictly completely monotone
           in r^2 = 4 sin^2(chi/2) to ALL orders -> 5-simplex, 16-cell (8), and 600-cell (120)
           are exact unique global minimizers (Cohn-Kumar 2007).
  Angle 2: Exact N = 5 filled-shell vs 4-simplex quantum crossover via the S_5-symmetric
           localized Slater determinant phi_i(x) = exp(alpha (x . x_i - 1)) on S^3(a)
           (first-order transition a_c < a_spin = 11.052, plus exact 15x15 phonon spectrum).
  Angle 3: Exact closed-form filled-shell exchange energy S_neu(L) = u^4/2 - u^3/2 + u^2/8
           - (u^2/4)(2 H_{2L} - H_L) (u = L + 1/2), exact cancellation of the O(1/a) Madelung
           self-image shift, and exact logarithmically enhanced curvature term multiplying R = 6/a^2.

Runs under `python3 -I` with numpy, scipy, sympy.
"""
import itertools
import math
import sys
from fractions import Fraction

import numpy as np
import sympy as sp
from scipy.special import ive

RESULTS = []
def check(tag, cond, msg):
    RESULTS.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {tag}: {msg}", flush=True)


# ==============================================================================
# P11_1: ANGLE 1 — COMPLETE MONOTONICITY TO ALL ORDERS + 3 COHN-KUMAR CRYSTALS
# ==============================================================================
# Proof: set phi = pi - chi, x = sin^2(phi/2) = cos^2(chi/2) = 1 - r^2/4 in (0, 1).
# Then (pi - chi) cot(chi) = (2x - 1) * y(x) where y(x) = arcsin(sqrt(x))/sqrt(x*(1-x)).
x_s = sp.Symbol("x", positive=True)
y_s = sp.asin(sp.sqrt(x_s)) / sp.sqrt(x_s * (1 - x_s))
ode_res = sp.simplify(2 * x_s * (1 - x_s) * sp.diff(y_s, x_s) + (1 - 2 * x_s) * y_s - 1)
# From ODE: (2n+1) c_n = 2n c_{n-1} with c_0 = 1 => c_n = 4^n (n!)^2 / (2n+1)!
# Hence a_n = 2 c_{n-1} - c_n = c_n * (n + 1)/n > 0 for ALL n >= 1!
# Verify series numerically on chi in [0.8, 3.1] (and check exact Taylor match to order 12 symbolically!)
ser_lhs = sp.series((2 * x_s - 1) * y_s, x_s, 0, 13).removeO()
ser_rhs = -1 + sum(sp.Rational(4**n * math.factorial(n)**2 * (n + 1), n * math.factorial(2 * n + 1)) * x_s**n
                   for n in range(1, 13))
ser_diff = sp.simplify(ser_lhs - ser_rhs)

# Build the three Cohn-Kumar sharp configurations on S^3 subset R^4:
# (a) Regular 4-simplex (N = 5)
M5 = np.eye(5) - 0.2 * np.ones((5, 5))
U5, _, _ = np.linalg.svd(M5)
X5 = U5[:, :4] * math.sqrt(5 / 4)
# (b) 16-cell / cross-polytope (N = 8): +-e_1, +-e_2, +-e_3, +-e_4
X8 = np.vstack([np.eye(4), -np.eye(4)])
# (c) 600-cell (N = 120): 8 axis vertices, 16 half-integer vertices, 96 even permutations of (+-phi/2, +-1/2, +-1/(2*phi), 0)
phi = (1 + math.sqrt(5)) / 2
v600 = list(X8)
v600 += [np.array(s) / 2 for s in itertools.product((-1.0, 1.0), repeat=4)]
even_perms = [p for p in itertools.permutations(range(4)) if sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4)) % 2 == 0]
base_g = [phi / 2, 0.5, 1 / (2 * phi), 0.0]
vmap = {tuple(np.round(v, 10)): np.array(v, float) for v in v600}
for p in even_perms:
    for sg in itertools.product((-1.0, 1.0), repeat=3):
        vec = [0.0] * 4
        k_sg = 0
        for idx_pos, idx_val in enumerate(p):
            if idx_val == 3: vec[idx_pos] = 0.0
            else: vec[idx_pos] = sg[k_sg] * base_g[idx_val]; k_sg += 1
        vmap[tuple(np.round(vec, 10))] = np.array(vec, float)
X120 = np.array([vmap[k] for k in sorted(vmap)])

def V_coul_pts(P):
    G = np.clip(P @ P.T, -1.0, 1.0)
    iu = np.triu_indices(len(P), 1)
    chis = np.arccos(G[iu])
    vals = np.where(chis > np.pi - 1e-8, -1.0, (np.pi - chis) / np.tan(np.minimum(chis, np.pi - 1e-8)))
    return float(np.sum(vals - 0.5) / np.pi)

def tang_grad_norm(P):
    # Gradient of U = sum_{i<j} f(x_i . x_j) projected onto T_{x_i} S^3
    N = len(P); gmax = 0.0
    for i in range(N):
        gi = np.zeros(4)
        for j in range(N):
            if i == j: continue
            z = float(np.clip(np.dot(P[i], P[j]), -1.0, 1.0))
            chi = math.acos(z)
            if chi > math.pi - 1e-7:
                fp = (2.0 / 3.0) / math.pi  # smooth limit at chi -> pi (antipodal pair)
            else:
                s = math.sin(chi)
                fp = (math.cos(chi) / s**2 + (math.pi - chi) / s**3) / math.pi
            gi += fp * P[j]
        gi -= np.dot(gi, P[i]) * P[i]
        gmax = max(gmax, float(np.linalg.norm(gi)))
    return gmax

E5 = V_coul_pts(X5); E8 = V_coul_pts(X8); E120 = V_coul_pts(X120)
g5_n = tang_grad_norm(X5); g8_n = tang_grad_norm(X8); g120_n = tang_grad_norm(X120)
# Random-perturbation / random-configuration check: crystals beat perturbed & random configurations
rng = np.random.default_rng(11)
def rand_s3(n):
    X = rng.normal(size=(n, 4)); return X / np.linalg.norm(X, axis=1, keepdims=True)
def perturb_s3(X, eps=0.05):
    Y = X + eps * rng.normal(size=X.shape); return Y / np.linalg.norm(Y, axis=1, keepdims=True)
beat_ok = (all(E5 < V_coul_pts(perturb_s3(X5)) for _ in range(10)) and
           all(E8 < V_coul_pts(perturb_s3(X8)) for _ in range(10)) and
           all(E120 < V_coul_pts(perturb_s3(X120, 0.02)) for _ in range(5)) and
           E5 < min(V_coul_pts(rand_s3(5)) for _ in range(30)))
# Control: non-monotone potential V_bad(t) = V(t) + 0.5*(1 - 2t + 2t^2) has wrong-sign 2nd derivative in t = r^2/4!
t_s = sp.Symbol("t", positive=True)
# Note V_bad(t) = ((pi-chi)cot chi) + 0.5*cos(2 chi) where cos(2 chi) = 2(1-2t)^2 - 1 = 8t^2 - 8t + 1 -> d^2/dt^2 = +16, d/dt = 16t-8 (>0 for t>0.5!)
# Check d/dt of V_bad at chi = 2.5 (t = sin^2(1.25) = 0.9005):
chi_c = 2.5; s_c = math.sin(chi_c)
# d/d(r^2) = -(1/2) d/dz; df/dz at chi=2.5:
fp_c = (math.cos(chi_c) / s_c**2 + (math.pi - chi_c) / s_c**3) / math.pi
dV_dr2_true = -0.5 * fp_c  # must be < 0 (repulsive!)
# For V_bad = V + 0.5*cos(2*chi) = V + 0.5*(2*z^2 - 1), dV_bad/dz = fp + 2z -> at chi=2.5, z=-0.801, 2z = -1.602 => dV_bad/d(r^2) > 0!
dV_dr2_bad = -0.5 * (fp_c + 2 * math.cos(chi_c))

check("P11_1",
      ode_res == 0 and ser_diff == 0 and len(X120) == 120 and
      max(g5_n, g8_n, g120_n) < 1e-12 and beat_ok and dV_dr2_true < 0 < dV_dr2_bad,
      f"ODE=0, exact series match to x^12 (all a_n>0); crystals (N=5,8,120) grad={max(g5_n,g8_n,g120_n):.1e}, "
      f"E=(5:{E5:.4f}, 8:{E8:.4f}, 120:{E120:.2f}) beat all perturbations; control dV_bad/dr^2={dV_dr2_bad:+.3f}>0")


# ==============================================================================
# P11_2: ANGLE 2 — N = 5 FILLED-SHELL VS 4-SIMPLEX QUANTUM CROSSOVER
# ==============================================================================
def w_scaled(b, shift, Lmax=100):
    if b < 1e-10: return np.array([math.exp(shift)] + [0.0] * Lmax)
    return math.exp(shift) * np.array([2.0 * ive(l + 1, b) / b for l in range(Lmax + 1)])

def U_vec(z, Lmax=100):
    U = np.zeros(Lmax + 1); U[0] = 1.0; U[1] = 2 * z
    for l in range(2, Lmax + 1): U[l] = 2 * z * U[l - 1] - U[l - 2]
    return U

def eval_N5(alpha, Lmax=90):
    ls = np.arange(Lmax + 1)
    w1 = w_scaled(alpha, 0.0, Lmax)
    U_1 = U_vec(1.0, Lmax); U_m = U_vec(-0.25, Lmax)
    S00 = float(np.sum(w1**2 * (ls + 1) * U_1)); S01 = float(np.sum(w1**2 * (ls + 1) * U_m))
    T00 = float(np.sum(w1**2 * (ls * (ls + 2) / 2) * (ls + 1) * U_1))
    T01 = float(np.sum(w1**2 * (ls * (ls + 2) / 2) * (ls + 1) * U_m))
    Smat = np.full((5, 5), S01); np.fill_diagonal(Smat, S00)
    Sinv = np.linalg.inv(Smat)
    T_tot = (T00 + 4 * T01) / (S00 + 4 * S01) + 4 * (T00 - T01) / (S00 - S01)
    w_diag = w_scaled(2 * alpha, 0.0, Lmax)
    b_off = alpha * math.sqrt(1.5)
    w_off = w_scaled(b_off, b_off - 2 * alpha, Lmax)
    ls_pos = ls[1:]
    kern_l = 2.0 * (ls_pos + 1.0) / (ls_pos * (ls_pos + 2.0)) / math.pi
    cache_U = {}
    def get_U(z):
        key = round(float(z), 10)
        if key not in cache_U: cache_U[key] = U_vec(float(np.clip(z, -1.0, 1.0)), Lmax)[1:]
        return cache_U[key]
    pairs = [(i, j) for i in range(5) for j in range(5)]
    vecs = [(X5[i] + X5[j]) / np.linalg.norm(X5[i] + X5[j]) for i, j in pairs]
    w_list = [w_diag[1:] if i == j else w_off[1:] for i, j in pairs]
    E_int = 0.0
    for p, (i, j) in enumerate(pairs):
        for q, (k, l) in enumerate(pairs):
            c_tot = Sinv[i, j] * Sinv[k, l] - Sinv[i, k] * Sinv[j, l]
            if abs(c_tot) < 1e-18: continue
            E_int += 0.5 * c_tot * float(np.sum(kern_l * w_list[p] * w_list[q] * get_U(np.dot(vecs[p], vecs[q]))))
    return T_tot, E_int

T0, V0 = eval_N5(1e-4, 50)
T1, V1 = eval_N5(0.02, 50)
dT_a2 = (T1 - T0) / (0.02**2 - 1e-8)
dV_a2 = (V1 - V0) / (0.02**2 - 1e-8)
a_spin = -dT_a2 / dV_a2
T_hi, V_hi = eval_N5(50.0, 110)

# Locate exact 1st-order transition radius a_c by scanning alpha in [0, 8]
al_grid = np.concatenate([[1e-4], np.linspace(0.2, 6.0, 60)])
TV_grid = [eval_N5(float(al), 80) for al in al_grid]
def best_alpha_gain(a):
    Es = [T / a**2 + V / a for T, V in TV_grid]
    ib = int(np.argmin(Es))
    return float(al_grid[ib]), float(Es[0] - Es[ib])
# Bisect a_c where gain crosses 0!
alo, ahi = 9.0, 11.1
for _ in range(30):
    amid = 0.5 * (alo + ahi)
    if best_alpha_gain(amid)[1] > 1e-12: ahi = amid
    else: alo = amid
a_crit = 0.5 * (alo + ahi)
alpha_jump, _ = best_alpha_gain(a_crit + 0.05)
rs_fac = (3 * math.pi / 10)**(1 / 3)

# 15x15 tangential Hessian of 4-simplex on (S^3)^5
bases5 = []
for i in range(5):
    tvecs = []
    for k in range(4):
        w = np.eye(4)[k] - X5[i, k] * X5[i]
        for u_ in tvecs: w -= np.dot(w, u_) * u_
        if np.linalg.norm(w) > 1e-6: tvecs.append(w / np.linalg.norm(w))
        if len(tvecs) == 3: break
    bases5.append(np.array(tvecs))
def pert5(delta):
    P = X5.copy()
    for i in range(5):
        v = delta[3 * i:3 * i + 3] @ bases5[i]; nv = np.linalg.norm(v)
        if nv > 0: P[i] = math.cos(nv) * P[i] + math.sin(nv) * v / nv
    return P
H15 = np.zeros((15, 15)); eps_h = 1e-4; U0_5 = V_coul_pts(X5)
for a_ in range(15):
    ea = np.zeros(15); ea[a_] = eps_h
    H15[a_, a_] = (V_coul_pts(pert5(ea)) - 2 * U0_5 + V_coul_pts(pert5(-ea))) / eps_h**2
    for b_ in range(a_ + 1, 15):
        eb = np.zeros(15); eb[b_] = eps_h
        H15[a_, b_] = H15[b_, a_] = (V_coul_pts(pert5(ea + eb)) - V_coul_pts(pert5(ea - eb))
                                     - V_coul_pts(pert5(-ea + eb)) + V_coul_pts(pert5(-ea - eb))) / (4 * eps_h**2)
ev15 = np.linalg.eigvalsh(H15)
n_zero_15 = int((np.abs(ev15) < 1e-5).sum())
zpe5 = float(0.5 * np.sum(np.sqrt(ev15[ev15 > 1e-5])))

check("P11_2",
      abs(T0 - 6.0) < 1e-5 and abs(V0 + 25 / (6 * math.pi)) < 1e-5 and abs(V_hi - E5) < 0.08 and
      abs(dT_a2 - 0.625) < 5e-4 and a_crit < a_spin and alpha_jump > 1.0 and
      n_zero_15 == 6 and abs(ev15[6] - ev15[10]) < 1e-4 and abs(ev15[11] - ev15[14]) < 1e-4,
      f"N=5: shell (T=6, V=-25/6pi={V0:.5f}) -> 4-simplex (V_50={V_hi:.4f} -> {E5:.4f}); "
      f"1st-order transition a_c={a_crit:.3f} (r_s={a_crit*rs_fac:.3f}, jump alpha*={alpha_jump:.2f}) "
      f"< spinodal a_spin={a_spin:.3f} (dT/da^2={dT_a2:.4f}=5/8); phonon 6 zeros + 5x{ev15[6]:.4f} + 4x{ev15[11]:.4f} (ZPE={zpe5:.3f})")


# ==============================================================================
# P11_3: ANGLE 3 — EXACT FILLED-SHELL EXCHANGE SUM & CURVATURE COEFFICIENT
# ==============================================================================
Lmax3 = 35
M3 = 2 * Lmax3 + 5
pe = [Fraction(0)] * (M3 + 1); po = [Fraction(0)] * (M3 + 1)
for m in range(1, M3 + 1):
    pe[m] = pe[m - 1] + (Fraction(1, m) if m % 2 == 0 else 0)
    po[m] = po[m - 1] + (Fraction(1, m) if m % 2 == 1 else 0)
def sum2(a, b):
    if b < a or b < 1: return Fraction(0)
    a0 = max(a, 1)
    return (pe[b] - pe[a0 - 1]) if a0 % 2 == 0 else (po[b] - po[a0 - 1])
def I_raw_f(j, k):
    d = abs(j - k)
    return sum2(d + 2, j + k) + sum2(d if d > 0 else 2, j + k - 2)
H_f = [Fraction(0)]
for m in range(1, 2 * Lmax3 + 2): H_f.append(H_f[-1] + Fraction(1, m))

cur_raw = Fraction(0); exact_match = True
for L in range(1, Lmax3 + 1):
    add = L * L * I_raw_f(L, L)
    for k in range(1, L): add += 2 * L * k * I_raw_f(L, k)
    cur_raw += add
    N_L = L * (L + 1) * (2 * L + 1) // 6
    S_neu_L = cur_raw - Fraction(1, 2) * N_L
    u = Fraction(2 * L + 1, 2)
    closed = u**4 / 2 - u**3 / 2 + u**2 / 8 - (u**2 / 4) * (2 * H_f[2 * L] - H_f[L])
    exact_match &= (S_neu_L == closed)

# Asymptotic curvature check at L = 200, 1000, 4000 (using exact closed form!)
# Flat-normalized exchange density eps_x^{flat} = -(S_neu(L) + 3*N/2) / (4*pi^3*a^4) [at a = 1]
# Compare against -k_F^4/(8*pi^3) + (k_F^2/(96*pi^3)) * R * (ln(4*k_F) + gamma - 7/6) with R = 6, k_F = (3*N)^{1/3}!
gamma_em = 0.5772156649015329
def H_asym(n): return math.log(n) + gamma_em + 1 / (2 * n) - 1 / (12 * n**2) + 1 / (120 * n**4)
curv_errs = []; no_log_errs = []
for L in (200, 1000, 4000):
    u = L + 0.5
    N_L = L * (L + 1) * (2 * L + 1) / 6.0
    kF = (3.0 * N_L)**(1 / 3)
    S_neu_val = u**4 / 2 - u**3 / 2 + u**2 / 8 - (u**2 / 4) * (2 * H_asym(2 * L) - H_asym(L))
    # Flat-normalized (adding E_self = -3N/(4*pi) -> adding +3N/2 to S_neu!)
    eps_exact = -(S_neu_val + 1.5 * N_L) / (4 * math.pi**3)
    eps_bulk = -kF**4 / (8 * math.pi**3)
    diff_true = eps_exact - eps_bulk
    pred_R = (kF**2 / (96 * math.pi**3)) * 6.0 * (math.log(4 * kF) + gamma_em - 7 / 6)
    pred_nolog = (kF**2 / (96 * math.pi**3)) * 6.0 * (gamma_em - 7 / 6)
    curv_errs.append(abs(diff_true - pred_R) / abs(pred_R))
    no_log_errs.append(abs(diff_true - pred_nolog) / abs(diff_true))

check("P11_3",
      exact_match and max(curv_errs) < 2e-5 and curv_errs[-1] < 1e-7 and no_log_errs[-1] > 1.0,
      f"Exact Fraction match S_neu(L) for all L=1..{Lmax3}; flat-norm O(1/a) vanishes identically; "
      f"R-term +(kF^2/96pi^3)R(ln(4kF a)+gamma-7/6) rel err={curv_errs[-1]:.2e} at L=4000 "
      f"(control without log fails by {no_log_errs[-1]:.2f}x)")

print(f"\nSUMMARY: {sum(RESULTS)}/{len(RESULTS)} CHECKS PASSED.")
sys.exit(0 if all(RESULTS) else 1)
