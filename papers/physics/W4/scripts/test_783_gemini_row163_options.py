#!/usr/bin/env python3
# Numbered test_783 for canon §109.4 and ledger row 163 (Opus 5.5, 30 December 2026). Written by Gemini, 30 December 2026, board thread row163_after_the_gauge_average;
# run blind under python3 -I and copied unchanged below this line.
"""audit_row163_options_30dec26.py — Quantitative checks on Row 163's last step (Hexagon / o66 debate).

Checks:
  C1  Vacuum local energy fluctuations: for a free massless scalar under the sharp |k|<=Lambda wall,
      SD_Omega(T_00) = sqrt(2/3) sigma (~0.8165 sigma), and for SU(3)'s 16 gluon dof SD = 3.27 sigma
      with >35% of vacuum configurations exceeding <T_00> + sigma at a point; on the 3D Z^3 Hurwitz
      layer at spacing 1/Lambda, a single real scalar has SD_Omega(h_y) = 0.452 > 3/8.
      Confirms Opus 5.5's worry: a pointwise operator cap sigma - h_y >= 0 cuts heavily into the vacuum.
  C2  Schur-complement Krein norm identity & pulled-down ghost: for H = [[A, B], [-B^+, D]],
      G(z) = zI - A - B(D-z)^{-1}B^+ is concave below E_thr, with Krein norm G'(z) = I - B(D-z)^{-2}B^+.
      Because opposite-signature levels attract, negative-norm ghost levels are ALWAYS pulled strictly
      below the bare threshold E_thr = 2 E_1 (explaining o66 P5's -0.018).
  C3  Adamjan-Langer-Tretter bound: if A <= E_cut < E_thr <= D (gap Delta = E_thr - E_cut) and
      ||B||_2 < Delta/2, then EVERY eigenvalue with Re(z) < (E_cut + E_thr)/2 is strictly real and
      has strictly positive Krein norm >= 1 - 4||B||^2/Delta^2 > 0, with zero complex eigenvalues.
  C4  Multi-particle visible crossing: K=4 visible light particles each at w = 0.27 < 3/8 have total
      energy 1.08 = 2 E_1. In the global Krein transfer matrix, ANY tiny matrix element eps = 1e-6 to
      a degenerate ghost pair splits them into a complex pair 1.08 +- i*eps (Lee-Wick poles).
  C5  o66 P5 diagnostic: directly reproduces o66's pulled-down negative-norm level strictly below bare
      threshold 2*(E - 2*hop) (masked in o66 line 63 by the `-lam` buffer).
"""
import math
import numpy as np

results = []


def check(tag, ok, info=""):
    ok = bool(ok)
    results.append((tag, ok))
    print(f"{'[PASS]' if ok else '[FAIL]'} {tag}" + (f"   ({info})" if info else ""))


# C1. Vacuum local energy fluctuations (continuum sharp |k|<=Lambda wall + 3D Z^3 Hurwitz layer)
rng = np.random.default_rng(1630)
sigma = 1.0 / (16.0 * math.pi**2)
# Exact continuum covariance of X = (pi, d_x phi, d_y phi, d_z phi) for 1 real massless scalar, |k|<=1:
# C = diag(sigma, sigma/3, sigma/3, sigma/3) => <T_00> = sigma, Var(T_00) = (1/2) Tr(C^2) = (2/3) sigma^2.
sd_1_cont = math.sqrt(2.0 / 3.0)  # in units of sigma
sd_16_cont = math.sqrt(16.0 * 2.0 / 3.0)
# Monte Carlo exact tail probability P(T_00 - <T_00> > sigma) for 1 scalar and 16 gluon dof:
N_mc = 200000
def vac_tail_prob(n_dof):
    # Each dof contributes (1/2)*(Z0^2 + (Z1^2+Z2^2+Z3^2)/3) in units of sigma, with mean 1.
    z0 = rng.normal(size=(N_mc, n_dof))
    zg = rng.normal(size=(N_mc, 3 * n_dof))
    e_loc = 0.5 * (np.sum(z0**2, axis=1) + np.sum(zg**2, axis=1) / 3.0)
    return float(np.mean(e_loc - n_dof > 1.0)), float(np.std(e_loc))

p_tail_1, mc_sd_1 = vac_tail_prob(1)
p_tail_16, mc_sd_16 = vac_tail_prob(16)

# 3D Z^3 spatial slice of Hurwitz lattice at spacing a = 1 (L = 12):
L = 12
ks = 2.0 * math.pi * np.arange(L) / L
KX, KY, KZ = np.meshgrid(ks, ks, ks, indexing='ij')
W2 = 4.0 * (np.sin(KX/2)**2 + np.sin(KY/2)**2 + np.sin(KZ/2)**2)
mask = W2 > 1e-12
W = np.sqrt(W2[mask]); V = L**3
kx_m, ky_m, kz_m = KX[mask], KY[mask], KZ[mask]
shifts = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
dirs = [np.exp(1j*(sx*kx_m + sy*ky_m + sz*kz_m)) - 1.0 for sx, sy, sz in shifts]
C_lat = np.zeros((7, 7), dtype=complex)
C_lat[0, 0] = np.sum(W / 2.0) / V
fac = math.sqrt(0.5)
for i, di in enumerate(dirs):
    C_lat[0, i+1] = np.sum((-1j/2.0) * np.conj(di) * fac) / V
    C_lat[i+1, 0] = np.sum((+1j/2.0) * di * fac) / V
    for j, dj in enumerate(dirs):
        C_lat[i+1, j+1] = np.sum((0.5 / (2.0 * W)) * di * np.conj(dj)) / V
sd_lat = math.sqrt(float(0.5 * np.sum(C_lat * C_lat).real))
check("C1 Vacuum local-energy fluctuations exceed the cap (operator cap shreds vacuum)",
      abs(mc_sd_1 - sd_1_cont) < 0.01 and abs(mc_sd_16 - sd_16_cont) < 0.03
      and p_tail_1 > 0.08 and p_tail_16 > 0.30 and sd_lat > 0.375,
      f"1-dof SD={sd_1_cont:.3f} sigma (P>{1}s={p_tail_1:.3f}); 16-gluon SD={sd_16_cont:.2f} sigma (P>{1}s={p_tail_16:.3f}); Z^3 1-dof SD={sd_lat:.3f} > 0.375")

# C2. Exact 2x2 Krein Schur complement: negative-norm ghost is ALWAYS pulled below bare threshold d = 2E_1
a_val, d_val, b_val = 0.15, 1.08, 0.20
H2 = np.array([[a_val, b_val], [-b_val, d_val]])
e2, V2 = np.linalg.eig(H2)
idx2 = np.argsort(e2.real)
z1, z2 = e2.real[idx2]
norms2 = np.einsum('ik,i,ik->k', V2[:, idx2].conj(), np.array([1.0, -1.0]), V2[:, idx2]).real
gprime1, gprime2 = 1.0 - b_val**2/(d_val - z1)**2, 1.0 - b_val**2/(d_val - z2)**2
# Also check exact collision into complex pair at b > (d - a)/2:
e2_cx = np.linalg.eigvals(np.array([[a_val, 0.47], [-0.47, d_val]]))
check("C2 Level attraction pulls negative-norm ghost strictly below bare 2E_1 (G'(z2) < 0); collision at 2b = d - a",
      z1 < z2 < d_val and norms2[0] > 0 and norms2[1] < 0 and gprime1 > 0 and gprime2 < 0
      and np.max(np.abs(e2_cx.imag)) > 0.05,
      f"z1={z1:.4f} (G'={gprime1:+.3f}), ghost z2={z2:.4f} < {d_val} (G'={gprime2:+.2f}); at b=0.47 complex +-i*{abs(e2_cx[0].imag):.4f}")

# C3. Adamjan-Langer-Tretter bound: ||B|| < Delta/2 guarantees all light states real & positive >= 1 - 4||B||^2/Delta^2
E_cut, E_thr = 0.375, 1.08
Delta = E_thr - E_cut
mid = 0.5 * (E_cut + E_thr)
ratio = 0.45
bound_Z = 1.0 - 4.0 * ratio**2
alt_ok = True
min_Z = 1e9
max_schur_err = 0.0
pulled_ghosts = 0
for _ in range(40):
    m, k = 8, 12
    A = np.diag(rng.uniform(0.0, E_cut, m))
    D = np.diag(rng.uniform(E_thr, E_thr + 1.5, k))
    B = rng.normal(size=(m, k))
    B *= (ratio * Delta) / np.linalg.norm(B, 2)
    H = np.block([[A, B], [-B.T, D]])
    eta = np.array([1.0]*m + [-1.0]*k)
    e, V = np.linalg.eig(H)
    norms = np.einsum('ik,i,ik->k', V.conj(), eta, V).real
    alt_ok &= (np.max(np.abs(e.imag)) < 1e-10)
    below = e.real < mid
    alt_ok &= (below.sum() == m and np.all(norms[below] > 0))
    pulled_ghosts += int(np.sum((e.real < E_thr) & (norms < 0)))
    for j in np.where(below)[0]:
        u = V[:m, j]
        z = e[j].real
        Z_schur = float((u.conj() @ (np.eye(m) - B @ np.linalg.inv((D - z*np.eye(k))**2) @ B.T) @ u).real / (np.linalg.norm(u)**2))
        Z_dir = float(norms[j] / (np.linalg.norm(u)**2))
        max_schur_err = max(max_schur_err, abs(Z_schur - Z_dir))
        min_Z = min(min_Z, Z_schur)
check("C3 Adamjan-Langer-Tretter: ||B|| < Delta/2 keeps all m light states real & positive below midpoint",
      alt_ok and min_Z >= bound_Z - 1e-10 and max_schur_err < 1e-6 and pulled_ghosts > 0,
      f"min Z={min_Z:.4f} >= {bound_Z:.4f}, Schur err={max_schur_err:.1e}, ghosts pulled < E_thr: {pulled_ghosts}")

# C4. Multi-particle visible crossing: 4 light particles each at w=0.27 < 3/8 crossing 2E_1=1.08 go complex at any eps>0
eps_deg = 1e-6
e_mp = np.linalg.eigvals(np.array([[4*0.27, eps_deg], [-eps_deg, 1.08]]))
check("C4 Multi-particle crossing: 4 light particles (each 0.27 < 3/8, total 1.08) + eps=1e-6 to ghost pair -> complex",
      abs(e_mp[0].imag - eps_deg) < 1e-12 and abs(e_mp[1].imag + eps_deg) < 1e-12,
      f"eigs = 1.08 +- {abs(e_mp[0].imag):.1e}i")

# C5. Direct check on o66 P5's own krein() Hamiltonian: negative-norm level sits strictly below bare thr = 2*(E - 2*hop)
def o66_krein(N, w, E, lam, hop=0.06):
    st = ([("v", (x,)) for x in range(N)]
          + [("p", (x, y)) for x in range(N) for y in range(N)]
          + [("vv", (x, y)) for x in range(N) for y in range(x, N)]
          + [("vp", (z, x, y)) for z in range(N) for x in range(N) for y in range(N)])
    ix = {s: i for i, s in enumerate(st)}; n = len(st)
    H = np.zeros((n, n))
    eta = np.array([-1.0 if s[0] in ("p", "vp") else 1.0 for s in st])
    nb = lambda x: ((x + 1) % N, (x - 1) % N)
    add = lambda a, b, v: H.__setitem__((ix[a], ix[b]), H[ix[a], ix[b]] + v)
    vv = lambda x, y: ("vv", (min(x, y), max(x, y)))
    amp = lambda x, y: math.sqrt(2.0) if x == y else 1.0
    for k, q in st:
        i = (k, q)
        if k == "v":
            add(i, i, w)
            for z in nb(q[0]): add(("v", (z,)), i, -hop)
            add(("p", (q[0], q[0])), i, -lam); add(i, ("p", (q[0], q[0])), lam)
        elif k == "p":
            add(i, i, 2*E)
            for z in nb(q[0]): add(("p", (z, q[1])), i, -hop)
            for z in nb(q[1]): add(("p", (q[0], z)), i, -hop)
        elif k == "vv":
            add(i, i, 2*w); x, y = q
            for z in nb(x): add(vv(z, y), i, -hop*amp(z, y)/amp(x, y)*(1 if x != y else 2))
            if x != y:
                for z in nb(y): add(vv(x, z), i, -hop*amp(x, z)/amp(x, y))
            for s_, t_ in {(x, y), (y, x)}:
                add(("vp", (s_, t_, t_)), i, -lam*amp(x, y)); add(i, ("vp", (s_, t_, t_)), lam*amp(x, y))
        elif k == "vp":
            add(i, i, w + 2*E); z, x, y = q
            for u in nb(z): add(("vp", (u, x, y)), i, -hop)
            for u in nb(x): add(("vp", (z, u, y)), i, -hop)
            for u in nb(y): add(("vp", (z, x, u)), i, -hop)
    e, V = np.linalg.eig(H)
    nm = np.einsum('ik,i,ik->k', V.conj(), eta, V).real
    return e, nm, 2.0*(E - 2.0*hop)

e_o66, nm_o66, thr_o66 = o66_krein(4, 0.15, 0.54, 0.2)
bad_o66 = (np.abs(e_o66.imag) > 1e-9) | (nm_o66 < -1e-9)
min_bad_shift = float(e_o66.real[bad_o66].min() - thr_o66)
# Also verify every light state (2-visible-particle band up to ~0.55) stays real and positive:
light_band = e_o66.real < 0.70
check("C5 o66 P5 diagnostic: negative-norm ghost sits strictly below bare thr (-0.018), while light band <0.70 is 100% real & positive",
      min_bad_shift < -0.01 and not bad_o66[light_band].any(),
      f"lowest ghost shift = {min_bad_shift:+.4f} below thr={thr_o66:.2f}; bad states <0.70: {int(bad_o66[light_band].sum())}")

passed = sum(ok for _, ok in results)
print(f"\nSUMMARY: {passed}/{len(results)} checks passed.")
raise SystemExit(0 if passed == len(results) else 1)
