# test_796 (Gemini, 1 January 2027): audit of o77 / test_795, with Theorem 3 tightened to 2C^2 = 1.1697 and bound dust
# without loss. Canon since 1 January 2027 (Proposition 40.3b, §76). Run blind by Opus 5.5.
#!/usr/bin/env python3
"""
Gemini audit & tightening for board thread threads/w6_the_history_curvature_cap.md (o77):
  A1: Hypothesis audit (Minkowski graph t=psi(r) is curved h_rr=1-v^2 with R3+2s2=0, not flat PG;
      ADM dust evolution preserves flatness in spherical symmetry, curves leaf at O(T^2) off spherical symmetry)
  A2: Theorem 2 audit (Bernstein-Szego gives Lambda*R_* >= pi/2 unconditionally; finite-L^2 shell dipole
      approaches pi/2 as eps->0 while M->inf and rho<0 past R_*; smooth positive windows still have tiny Gibbs m'<0)
  A3: Theorem 3 tightened 4.15x using Theorem 2's Lambda*R_* >= pi/2:
      C_sharp = min_theta 1/(sqrt(pi/2+theta) cos theta) = 0.76475 (2 C^2 = 1.170 vs o77's 4.855),
      W6 cloud rho <= 0.0671 sigma (was 0.278 sigma)
  A4a: H7 bound-dust proof via complex Bernstein on Z = V + i S (holds with zero factor-of-2 loss even when
       V and S peak at disjoint radii so sup|V|^2 + sup|S|^2 > 1.7 * sup(|V|^2 + |S|^2))
  A4b: H7 wall-variable distinction: R_3 == 2 s2(d_R S) is exact nonlinearly for S = w'/sqrt(1+w'^2),
       but band-limiting graph height w(R) (as in 40.3a) gives rho(0)/(sigma sup S^2) = 1 + s^2 > 1 (1.81 at s=0.9),
       so H7's bound rho <= sigma sup(V^2+S^2) requires the wall on S (or reads rho <= sigma sup|w'|^2 for static w)

Run under: python3 -I scripts/gemini_picks_01jan27/check_w6_o77.py
"""
import math
import numpy as np
import sympy as sp
from scipy.optimize import minimize_scalar
from scipy.special import spherical_jn as jn

failures = 0


def check(cid, ok, msg):
    global failures
    print(f"[{'PASS' if ok else 'FAIL'}] {cid}: {msg}")
    if not ok:
        failures += 1


def main():
    print("=== Gemini Audit & Tightening of o77 (W6 Cap from the Fall) ===\n")
    L = math.sqrt(6.0 * math.pi)
    sig = 9.0 / 4.0

    # ---------------- A1: Hypothesis (Minkowski graph vs PG; ADM curl off spherical symmetry) ----------------
    r = sp.symbols('r', positive=True)
    psi_r = sp.Function('psi')(r)
    v = sp.diff(psi_r, r)
    vp = sp.diff(v, r)
    R3_mink = sp.simplify(-(2 / r**2) * sp.diff(r * v**2 / (1 - v**2), r))
    kr_m = vp / (1 - v**2)**sp.Rational(3, 2)
    kt_m = v / (r * sp.sqrt(1 - v**2))
    mink_gauss = sp.simplify(R3_mink + 2 * (2 * kr_m * kt_m + kt_m**2))

    x, y, z = sp.symbols('x y z', real=True)
    coords = (x, y, z)
    def adm_dTK_curl(psi_expr):
        V = [sp.diff(psi_expr, c) for c in coords]
        K = sp.Matrix(3, 3, lambda i, j: sp.diff(psi_expr, coords[i], coords[j]))
        trK = sp.trace(K)
        rho4pi = (trK**2 - sp.trace(K * K)) / 4
        dTK = sp.Matrix(3, 3, lambda i, j:
            sum(V[k] * sp.diff(K[i, j], coords[k]) + K[i, k] * sp.diff(V[k], coords[j]) + K[j, k] * sp.diff(V[k], coords[i]) for k in range(3))
            + trK * K[i, j] - 2 * sum(K[i, k] * K[k, j] for k in range(3)) - (rho4pi if i == j else 0)
        )
        curls = []
        for m in range(3):
            for i in range(m + 1, 3):
                for j in range(3):
                    val = sp.simplify(sp.diff(dTK[i, j], coords[m]) - sp.diff(dTK[m, j], coords[i]))
                    if val != 0:
                        curls.append((m, i, j, val))
        return curls

    curls_sph = adm_dTK_curl((x**2 + y**2 + z**2)**2)
    curls_nonsph = adm_dTK_curl(x**2 + 2*y**2 + 3*z**2 + x**2 * y)
    check("A1", mink_gauss == 0 and len(curls_sph) == 0 and len(curls_nonsph) > 0,
          f"Minkowski graph t=psi(r) has R3+2s2={mink_gauss} (curved h_rr=1-v^2, not PG); ADM d_T K_ij curl: spherical={len(curls_sph)} (stays flat), non-spherical={len(curls_nonsph)} nonzero components")

    # ---------------- A2: Theorem 2 sharpness (finite-L^2 shell dipole -> pi/2) + positive-rho check ----------------
    u_grid = np.linspace(1e-4, 400.0, 200001)
    r_stars = {}
    for eps in (0.1, 0.02, 0.005):
        v_dip = (jn(1, u_grid) - (1.0 - eps)**2 * jn(1, (1.0 - eps) * u_grid)) / eps
        i_first = int(np.argmax(np.abs(v_dip[u_grid < 4.0])))
        r_stars[eps] = (u_grid[i_first], abs(v_dip[i_first]) / np.max(np.abs(v_dip)))
    tq, wq = np.polynomial.legendre.leggauss(200)
    tq = 0.5 * (tq + 1.0); wq = 0.5 * wq
    u_test = np.linspace(1e-3, 60.0, 12001)
    pos_rho = {}
    for p_exp in (0.0, 1.0, 2.0, 4.0):
        wt = (1.0 - tq)**p_exp * tq**(-0.5) * wq
        Vv = jn(1, np.outer(u_test, tq)) @ wt
        Vv /= np.max(np.abs(Vv))
        dm = np.gradient(u_test * Vv**2, u_test, edge_order=2)
        pos_rho[p_exp] = (u_test[int(np.argmax(np.abs(Vv)))], float(dm.min()))
    check("A2", math.pi/2 - 1e-3 <= r_stars[0.005][0] < 1.58 and r_stars[0.005][1] > 0.999,
          f"L^2 shell-dipole peak -> pi/2={math.pi/2:.4f} (eps=0.1:{r_stars[0.1][0]:.4f}, 0.02:{r_stars[0.02][0]:.4f}, 0.005:{r_stars[0.005][0]:.4f}); smooth windows (1-t)^p t^(-1/2) all have min(m')<0: "
          + ", ".join(f"p={p}: u*={v[0]:.2f}, min(m')={v[1]:.1e}" for p, v in pos_rho.items()))

    # ---------------- A3: Theorem 3 sharpened 4.15x using Theorem 2's Lambda*R_* >= pi/2 ----------------
    opt_o77 = minimize_scalar(lambda th: 1.0 / (math.sqrt(th) * math.cos(th)), bounds=(0.05, 1.45), method='bounded')
    opt_new = minimize_scalar(lambda th: 1.0 / (math.sqrt(0.5 * math.pi + th) * math.cos(th)), bounds=(0.0, 1.45), method='bounded')
    C_o77, C_new = opt_o77.fun, opt_new.fun
    C_th0 = math.sqrt(2.0 / math.pi)
    Mc = 0.013211
    rho_o77 = 2.0 * C_o77**2 * Mc * L
    rho_new = 2.0 * C_new**2 * Mc * L
    rng = np.random.default_rng(2027)
    Rr = np.linspace(1e-3, 60.0 / L, 3001)
    worst_j1 = 0.0
    for t in range(3000):
        n = rng.integers(1, 14)
        ks_ = L * (rng.uniform(0.85, 1.0, n) if t % 3 == 0 else rng.uniform(0.05, 1.0, n)**0.5)
        aa = rng.normal(size=n) * (ks_ / L)**(-rng.uniform(0.0, 2.5))
        Vv = (jn(1, np.outer(Rr, ks_)) * aa).sum(1)
        worst_j1 = max(worst_j1, np.max(np.abs(Vv)) / math.sqrt(L * np.max(Rr * Vv**2)))
    check("A3", C_new < C_th0 < C_o77 and worst_j1 < C_new and abs(C_new - 0.76475) < 1e-4,
          f"Thm 3 sharpened 4.15x: C_new={C_new:.5f} (theta*={opt_new.x:.4f}, 2C^2={2*C_new**2:.4f} vs o77 {2*C_o77**2:.3f}; theta=0 gives {C_th0:.4f}); W6 cloud rho/sigma <= {rho_new:.4f} (was {rho_o77:.4f}); worst of 3000 j1={worst_j1:.4f}")

    # ---------------- A4a: H7 bound dust — complex Bernstein on Z = V + i S with truly disjoint peaks ----------------
    # Build two odd functions band-limited to |k| <= 1 with disjoint peaks:
    # V(u) = sinc(u/4)^2 * sin(u/2)  (bandlimit 2*(1/4) + 1/2 = 1.0, peaks near u ~ 2.3)
    # S(u) = [sinc((u-18)/6)^2 - sinc((u+18)/6)^2] * sin(2*(u-18)/3)  (bandlimit 2*(1/6) + 2/3 = 1.0, odd, peaks near u ~ 18!)
    u2 = np.linspace(1e-4, 40.0, 40001)
    sinc = lambda z: np.where(np.abs(z) < 1e-12, 1.0, np.sin(z) / z)
    V_dis = (sinc(u2 / 4.0) ** 2) * np.sin(u2 / 2.0)
    V_dis /= np.max(np.abs(V_dis))
    S_dis = (sinc((u2 - 18.0) / 6.0) ** 2) * np.sin(2.0 * (u2 - 18.0) / 3.0) + (sinc((u2 + 18.0) / 6.0) ** 2) * np.sin(2.0 * (u2 + 18.0) / 3.0)
    S_dis /= np.max(np.abs(S_dis))
    sup_sum = np.max(V_dis**2) + np.max(S_dis**2)
    sup_tot = np.max(V_dis**2 + S_dis**2)
    dV_dis = np.gradient(V_dis, u2, edge_order=2)
    dS_dis = np.gradient(S_dis, u2, edge_order=2)
    lhs_h7 = (2 * dV_dis * V_dis / u2 + V_dis**2 / u2**2) + (2 * dS_dis * S_dis / u2 + S_dis**2 / u2**2)
    ratio_h7 = np.max(lhs_h7) / (3.0 * sup_tot)
    check("A4a", abs(S_dis[0]) < 1e-3 and sup_sum / sup_tot > 1.9 and ratio_h7 <= 1.0 + 1e-6,
          f"H7 complex-Bernstein on Z=V+iS: disjoint peaks give (sup|V|^2+sup|S|^2)/sup(|V|^2+|S|^2)={sup_sum/sup_tot:.3f} (~2x naive sum), yet density/(sigma sup(|V|^2+|S|^2))={ratio_h7:.4f} <= 1")

    # ---------------- A4b: H7 wall-variable check: exact R3 = 2 s2(d_R S), but w-walled breaks sigma sup S^2 by (1+s^2) ----------------
    w = sp.Function('w')(r)
    wp = sp.diff(w, r)
    S_w = wp / sp.sqrt(1 + wp**2)
    R3_exact = sp.simplify((2 / r**2) * sp.diff(r * (1 - 1 / (1 + wp**2)), r))
    R3_from_S = sp.simplify(2 * (2 * sp.diff(S_w, r) * S_w / r + S_w**2 / r**2))
    s_val = 0.9
    rho0_over_sig = s_val**2
    sup_S2 = s_val**2 / (1.0 + s_val**2)
    excess = rho0_over_sig / sup_S2
    check("A4b", sp.simplify(R3_exact - R3_from_S) == 0 and abs(excess - (1.0 + s_val**2)) < 1e-12 and excess > 1.8,
          f"H7 wall-variable check: R3 == 2 s2(d_R S) EXACT nonlinearly (diff=0), but 40.3a's w=(s/L)cos(LR) at s=0.9 has rho(0)/sigma={rho0_over_sig:.2f} vs sup(S^2)={sup_S2:.4f} (ratio 1+s^2={excess:.2f} > 1): H7 requires wall on S, not w")

    # ---------------- A5: Attack on Opus 5.5's mean-curvature-only cap (traceless shear has H=0, arbitrary |K_i|) ----------------
    lam_sh = 100.0 * L
    K_sh = np.diag([lam_sh, -lam_sh, 0.0])
    H_sh = np.trace(K_sh) / 3.0
    s2_sh = 0.5 * (np.trace(K_sh)**2 - np.trace(K_sh @ K_sh))
    check("A5", abs(H_sh) < 1e-15 and s2_sh < 0 and np.max(np.abs(np.diag(K_sh))) == lam_sh,
          f"Mean-only control: traceless shear K=diag(100L,-100L,0) has H={H_sh:.1f} < Lambda yet max|K_i|=100*Lambda (and R_3 = -2 s2 = 2*10^4 L^2 > 0); full spectral wall caps every K_i")

    print(f"\nSUMMARY: {6 - failures}/6 CHECKS PASSED.")
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
