#!/usr/bin/env python3
"""test_A01_d_star_blind.py -- Blind verification of derivation §69.3's tripod route
and Zhou's quadratic mass Q_d^*(a) on d-leg stars (Card A-01, Step 2).

Written strictly before inspecting scripts/main suite/test_688_d_star_tensor_ladder.py.

Setup:
  For a positive arm vector a = (a_1, ..., a_d) in R_{>0}^d (d >= 2):
    L(a)     = sum_i a_i
    R_eff(a) = (sum_i 1/a_i)^(-1)
    D_*(a)   = L(a) - R_eff(a)
    W(a)     = sum_{i<j} (a_i + a_j) = (d - 1) L(a)
    Q_d^*(a) = max_{p in Delta_d} 4 sum_i a_i p_i (1 - p_i),
               where Delta_d = {p >= 0 : sum_i p_i = 1}.

Pre-registered claims and pass criteria:
  P1 [exact, sympy]
     Interior KKT / Cauchy-Schwarz identity:
     For every d in {2, ..., 7}, symbolic identity
       4 sum_i a_i p_i (1 - p_i) = L - sum_i a_i (1 - 2 p_i)^2;
     at p_i^* = (1/2)(1 - (d - 2) R_eff / a_i), sum_i p_i^* = 1 identically,
     and F(p^*) = L - (d - 2)^2 R_eff identically.

  P2 [exact, Fraction]
     Short-arm drop-out at a = (1, 1, 1, 1/10):
     (d - 2) R_eff = 2/13 > 1/10 so arm 4 drops out; active set is {0, 1, 2},
     unique maximiser is p^* = (1/3, 1/3, 1/3, 0), and
       Q_4^*(1, 1, 1, 1/10) = Q_3^*(1, 1, 1) = 8/3
     exact in Fraction arithmetic (with KKT multiplier mu_4 = 14/15 > 0).
     Also verified on a 5-arm two-drop case a = (1, 1, 1, 1/10, 1/20) -> 8/3
     and on the exact threshold boundary a = (1, 1, 1, 1/3) where
     a_4 = (d - 2) R_eff = 1/3, giving p_4^* = 0 and L - 4 R_eff = 8/3 continuously.

  P3 [exact, Fraction]
     Regimes across d:
     (a) d = 2: Q_2^*(a) = L(a) > L - R_eff identically on 50 random rational vectors.
     (b) d = 3: a_i > R_eff always on R_{>0}^3, so Q_3^*(a) = L - R_eff = D_*(a)
         unconditionally on 50 extreme rational vectors.
     (c) d >= 4: Q_d^*(a) <= L - (d - 2)^2 R_eff < L - R_eff strictly for
         EVERY positive arm vector in R_{>0}^d (200 rational vectors across d = 4..7,
         covering both interior and arm-dropping regimes, with gap >= (d - 1)(d - 3) R_eff,
         and exact KKT satisfaction with |active| >= 3).

  P4 [numeric, independent simplex maximisation via scipy SLSQP, tol 1e-9]
     Across 120 random positive arm vectors spanning d in {2, 3, 4, 5, 6}
     (both uniform-range and heavy-tailed log-uniform vectors triggering
     multiple arm drop-outs), independent numerical maximisation of
     F(p) = 4 sum_i a_i p_i (1 - p_i) over the simplex Delta_d matches the
     exact active-set formula Q_d^*(a) to relative error < 1e-9
     (and maximiser p^* to L_inf error < 1e-5).

  P5 [exact + numeric, sympy + Fraction + tol 1e-12]
     Pairwise wires and AM-HM extremum:
     (a) W(a) = sum_{i<j}(a_i + a_j) = (d - 1) L(a) symbolically for d = 2..7.
     (b) At equal arms a = (c, ..., c):
           W / Q_d^* = d^2 / 4 = (d/2)^2,
           W / (L - R_eff) = d^2 / (d + 1),
         symbolically for all d > 0 and c > 0.
     (c) Global bounds W / (L - R_eff) <= d^2 / (d + 1) (AM-HM, equality iff equal arms)
         and W / Q_d^* <= d^2 / 4 (via uniform p_i = 1/d; equality iff equal arms for
         d >= 3, identical for d = 2), verified on 5000 random vectors for d = 2..7
         (max excess <= 1e-12).

  P6 [exact, sympy + Fraction]
     Unique crossing of the two ladders:
     d^2 / 4 - d^2 / (d + 1) = d^2 (d - 3) / (4 (d + 1)),
     so for d > 0 the two ladders cross ONLY at d = 3, at value 9/4.
     At d = 3, unit arms a = (1, 1, 1):
       D_* = Q_3^* = 8/3, W = 6, W / D_* = 9/4, and (4/3)*(9/4) = 3.

Controls (must fail the tested false condition):
  C1 [control] Resistor formula L - R_eff fails to equal Q_d^* at d = 4:
     at a = (1, 1, 1, 1), L - R_eff = 15/4 != 3 = Q_4^* (excess = 3/4 > 0);
     across 100 random d = 4 vectors, (L - R_eff) - Q_4^* > 0 in 100/100 cases.
  C2 [control] Naive interior formula L - (d - 2)^2 R_eff fails when a short arm
     violates a_i >= (d - 2) R_eff: at a = (1, 1, 1, 1/10), naive value is
     363/130 != 8/3 (overshoot 49/390 > 0) and unconstrained p_4 = -7/26 < 0.
  C3 [control] Unequal arms strictly break equality in W/(L - R_eff) = d^2/(d + 1)
     (for d = 2..5) and in W/Q_d^* = d^2/4 (for d = 3..5).
  C4 [control] The two ladders disagree at every integer d in {2, 4, 5, 6, 7}:
     d^2/4 != d^2/(d + 1) for all d != 3 in that range.

Exit code 0 iff all checks PASS.
"""

from fractions import Fraction
import random
import numpy as np
from scipy.optimize import minimize
import sympy as sp

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    msg = f"[{tag}] {name}"
    if detail:
        msg += f" :: {detail}"
    print(msg)
    if not cond:
        FAILURES.append(name)


def exact_Q_star(arms):
    """Exact active-set KKT solver for Q_d^*(a) in Fraction arithmetic.

    Returns (Q_val, p_star, active_indices, tau).
    """
    arms_f = [Fraction(x) for x in arms]
    d = len(arms_f)
    assert d >= 2 and all(x > 0 for x in arms_f)
    order = sorted(range(d), key=lambda i: arms_f[i], reverse=True)
    k = d
    while k > 2:
        prefix = order[:k]
        H = sum(Fraction(1, 1) / arms_f[i] for i in prefix)
        R_eff_S = Fraction(1, 1) / H
        tau = (k - 2) * R_eff_S
        if arms_f[order[k - 1]] > tau:
            break
        k -= 1
    active = set(order[:k])
    H = sum(Fraction(1, 1) / arms_f[i] for i in active)
    R_eff_S = Fraction(1, 1) / H
    tau = (k - 2) * R_eff_S
    p = [Fraction(0, 1)] * d
    for i in active:
        p[i] = Fraction(1, 2) * (Fraction(1, 1) - tau / arms_f[i])
    Q_val = sum(4 * arms_f[i] * p[i] * (1 - p[i]) for i in range(d))
    L_S = sum(arms_f[i] for i in active)
    Q_formula = L_S - (k - 2) ** 2 * R_eff_S
    assert Q_val == Q_formula, f"Internal mismatch: {Q_val} vs {Q_formula}"
    return Q_val, p, sorted(active), tau


def verify_kkt_exact(arms, p, active, tau):
    """Verify exact KKT optimality conditions for strictly concave F on Delta_d."""
    arms_f = [Fraction(x) for x in arms]
    d = len(arms_f)
    if sum(p) != 1 or any(pi < 0 for pi in p):
        return False
    active_set = set(active)
    for i in range(d):
        if i in active_set:
            if not (p[i] > 0 and arms_f[i] * (1 - 2 * p[i]) == tau):
                return False
        else:
            if not (p[i] == 0 and arms_f[i] <= tau):
                return False
    return True


def numeric_Q_star(arms_np):
    """Independent numerical maximisation of F(p) = 4 sum a_i p_i (1 - p_i) on Delta_d.

    Uses homogeneity Q_d^*(c a) = c Q_d^*(a) to normalise scale before SLSQP,
    then verifies primal feasibility on Delta_d.
    """
    a_raw = np.asarray(arms_np, dtype=float)
    scale = float(np.max(a_raw))
    a = a_raw / scale
    d = len(a)

    def neg_F(p):
        return -4.0 * float(np.sum(a * p * (1.0 - p)))

    def neg_grad(p):
        return -4.0 * a * (1.0 - 2.0 * p)

    p0 = np.full(d, 1.0 / d)
    res = minimize(
        neg_F,
        p0,
        jac=neg_grad,
        method="SLSQP",
        bounds=[(0.0, 1.0)] * d,
        constraints=[{"type": "eq", "fun": lambda p: np.sum(p) - 1.0,
                      "jac": lambda p: np.ones(d)}],
        options={"ftol": 1e-12, "maxiter": 1000},
    )
    if not res.success:
        # Fallback to trust-constr if SLSQP terminates on line-search noise near boundary
        from scipy.optimize import LinearConstraint, Bounds
        res = minimize(
            neg_F,
            p0,
            jac=neg_grad,
            hess=lambda p: np.diag(8.0 * a),
            method="trust-constr",
            bounds=Bounds(np.zeros(d), np.ones(d)),
            constraints=[LinearConstraint(np.ones((1, d)), [1.0], [1.0])],
            options={"gtol": 1e-12, "xtol": 1e-12, "maxiter": 1000},
        )
    p_opt = np.clip(res.x, 0.0, 1.0)
    p_opt = p_opt / np.sum(p_opt)
    q_opt = 4.0 * float(np.sum(a_raw * p_opt * (1.0 - p_opt)))
    return q_opt, p_opt


def main():
    # ------------------------------------------------------------------
    # P1: Exact symbolic interior identity and KKT structure
    # ------------------------------------------------------------------
    p1_ok = True
    for d in range(2, 8):
        a = sp.symbols(f"a1:{d+1}", positive=True)
        p = sp.symbols(f"p1:{d+1}", real=True)
        L = sum(a)
        R_eff = 1 / sum(1 / ai for ai in a)
        lhs = 4 * sum(ai * pi * (1 - pi) for ai, pi in zip(a, p))
        rhs = L - sum(ai * (1 - 2 * pi) ** 2 for ai, pi in zip(a, p))
        if sp.simplify(lhs - rhs) != 0:
            p1_ok = False
        p_star = [sp.Rational(1, 2) * (1 - (d - 2) * R_eff / ai) for ai in a]
        if sp.simplify(sum(p_star) - 1) != 0:
            p1_ok = False
        F_star = 4 * sum(ai * pi * (1 - pi) for ai, pi in zip(a, p_star))
        target = L - (d - 2) ** 2 * R_eff
        if sp.simplify(F_star - target) != 0:
            p1_ok = False
    check("P1 symbolic identity, maximiser sum=1, and Q_d^* = L - (d-2)^2 R_eff (d=2..7)",
          p1_ok, "exact in sympy")

    # ------------------------------------------------------------------
    # P2: Short-arm drop-out at a = (1, 1, 1, 1/10), multi-drop, boundary
    # ------------------------------------------------------------------
    a_drop = [Fraction(1), Fraction(1), Fraction(1), Fraction(1, 10)]
    R_eff_drop = Fraction(1, 1) / sum(Fraction(1, 1) / x for x in a_drop)
    Q_drop, p_drop, act_drop, tau_drop = exact_Q_star(a_drop)
    kkt_drop = verify_kkt_exact(a_drop, p_drop, act_drop, tau_drop)
    mu4 = 4 * (tau_drop - a_drop[3])
    p2a_ok = (
        R_eff_drop == Fraction(1, 13)
        and 2 * R_eff_drop == Fraction(2, 13)
        and a_drop[3] < 2 * R_eff_drop
        and act_drop == [0, 1, 2]
        and p_drop == [Fraction(1, 3), Fraction(1, 3), Fraction(1, 3), Fraction(0)]
        and Q_drop == Fraction(8, 3)
        and mu4 == Fraction(14, 15)
        and kkt_drop
    )
    check("P2a short arm drops out at a=(1,1,1,1/10) -> Q_4^* = 8/3",
          p2a_ok, f"Q_4^*={Q_drop}, p^*={p_drop}, mu_4={mu4}")

    a_drop2 = [Fraction(1), Fraction(1), Fraction(1), Fraction(1, 10), Fraction(1, 20)]
    Q_drop2, p_drop2, act_drop2, tau_drop2 = exact_Q_star(a_drop2)
    kkt_drop2 = verify_kkt_exact(a_drop2, p_drop2, act_drop2, tau_drop2)

    a_thresh = [Fraction(1), Fraction(1), Fraction(1), Fraction(1, 3)]
    R_eff_th = Fraction(1, 1) / sum(Fraction(1, 1) / x for x in a_thresh)
    L_th = sum(a_thresh)
    Q_th, p_th, act_th, tau_th = exact_Q_star(a_thresh)
    kkt_th = verify_kkt_exact(a_thresh, p_th, act_th, tau_th)
    p2b_ok = (
        Q_drop2 == Fraction(8, 3)
        and act_drop2 == [0, 1, 2]
        and kkt_drop2
        and a_thresh[3] == 2 * R_eff_th
        and Q_th == Fraction(8, 3)
        and L_th - 4 * R_eff_th == Fraction(8, 3)
        and kkt_th
    )
    check("P2b two-arm drop at d=5 and continuous threshold boundary a=(1,1,1,1/3)",
          p2b_ok, f"d=5 Q={Q_drop2}; boundary L-4R={L_th - 4*R_eff_th}, Q={Q_th}")

    # ------------------------------------------------------------------
    # P3: Exact regimes d=2, d=3, and d >= 4
    # ------------------------------------------------------------------
    rng = random.Random(20261221)

    p3a_ok = True
    for _ in range(50):
        arms = [Fraction(rng.randint(1, 500), rng.randint(1, 500)) for _ in range(2)]
        Q, p, act, tau = exact_Q_star(arms)
        L = sum(arms)
        R_eff = Fraction(1) / sum(Fraction(1) / x for x in arms)
        if not (Q == L and p == [Fraction(1, 2), Fraction(1, 2)] and Q > L - R_eff
                and verify_kkt_exact(arms, p, act, tau)):
            p3a_ok = False
    check("P3a d=2: Q_2^* = L > L - R_eff on 50 exact rational vectors", p3a_ok)

    p3b_ok = True
    for _ in range(50):
        arms = [Fraction(rng.randint(1, 10000), rng.randint(1, 100)) for _ in range(3)]
        Q, p, act, tau = exact_Q_star(arms)
        L = sum(arms)
        R_eff = Fraction(1) / sum(Fraction(1) / x for x in arms)
        if not (len(act) == 3 and all(x > R_eff for x in arms)
                and Q == L - R_eff and verify_kkt_exact(arms, p, act, tau)):
            p3b_ok = False
    check("P3b d=3: Q_3^* = L - R_eff = D_* unconditionally on 50 extreme rational vectors",
          p3b_ok)

    p3c_ok = True
    n_interior = 0
    n_dropped = 0
    for d in (4, 5, 6, 7):
        for trial in range(50):
            if trial % 2 == 0:
                arms = [Fraction(rng.randint(50, 200), 100) for _ in range(d)]
            else:
                arms = [Fraction(10 ** rng.randint(0, 3), rng.randint(1, 50)) for _ in range(d)]
            Q, p, act, tau = exact_Q_star(arms)
            L = sum(arms)
            R_eff = Fraction(1) / sum(Fraction(1) / x for x in arms)
            aff_bound = L - (d - 2) ** 2 * R_eff
            D_star = L - R_eff
            is_int = all(x >= (d - 2) * R_eff for x in arms)
            if is_int:
                n_interior += 1
                if Q != aff_bound:
                    p3c_ok = False
            else:
                n_dropped += 1
                if not (Q < aff_bound):
                    p3c_ok = False
            if not (Q < D_star and D_star - Q >= (d - 1) * (d - 3) * R_eff
                    and len(act) >= 3 and verify_kkt_exact(arms, p, act, tau)):
                p3c_ok = False
    check("P3c d=4..7: Q_d^* <= L - (d-2)^2 R_eff < L - R_eff unconditionally (200 rational vectors)",
          p3c_ok and n_interior > 20 and n_dropped > 20,
          f"interior={n_interior}, dropped={n_dropped}")

    # ------------------------------------------------------------------
    # P4: Independent numerical simplex maximisation vs exact active-set
    # ------------------------------------------------------------------
    max_q_err = 0.0
    max_p_err = 0.0
    num_drops_tested = 0
    for d in (2, 3, 4, 5, 6):
        for trial in range(24):
            if trial % 2 == 0:
                arms = [Fraction(rng.randint(10, 500), 100) for _ in range(d)]
            else:
                arms = [Fraction(int(round(10 ** rng.uniform(-2.0, 2.0) * 1000)), 1000)
                        for _ in range(d)]
                arms = [max(x, Fraction(1, 1000)) for x in arms]
            Q_ex, p_ex, act_ex, tau_ex = exact_Q_star(arms)
            if len(act_ex) < d:
                num_drops_tested += 1
            Q_num, p_num = numeric_Q_star([float(x) for x in arms])
            q_err = abs(float(Q_ex) - Q_num) / max(1.0, float(Q_ex))
            p_err = float(np.max(np.abs(np.array([float(pi) for pi in p_ex]) - p_num)))
            max_q_err = max(max_q_err, q_err)
            max_p_err = max(max_p_err, p_err)
    check("P4 independent SLSQP simplex maximisation matches exact Q_d^* across 120 random vectors",
          max_q_err < 1e-9 and max_p_err < 1e-5 and num_drops_tested >= 15,
          f"max_rel_Q_err={max_q_err:.2e}, max_p_err={max_p_err:.2e}, drop_cases={num_drops_tested}")

    # ------------------------------------------------------------------
    # P5: Pairwise wires W = (d-1)L, equal-arm ratios, and AM-HM bounds
    # ------------------------------------------------------------------
    p5a_ok = True
    for d in range(2, 8):
        a = sp.symbols(f"x1:{d+1}", positive=True)
        W = sum(a[i] + a[j] for i in range(d) for j in range(i + 1, d))
        if sp.simplify(W - (d - 1) * sum(a)) != 0:
            p5a_ok = False
    d_sym, c_sym = sp.symbols("d c", positive=True)
    W_eq = (d_sym - 1) * d_sym * c_sym
    Q_eq = d_sym * c_sym - (d_sym - 2) ** 2 * (c_sym / d_sym)
    D_eq = d_sym * c_sym - (c_sym / d_sym)
    r_Q_eq = sp.simplify(W_eq / Q_eq)
    r_D_eq = sp.simplify(W_eq / D_eq)
    p5b_ok = (
        sp.simplify(r_Q_eq - d_sym ** 2 / 4) == 0
        and sp.simplify(r_D_eq - d_sym ** 2 / (d_sym + 1)) == 0
    )
    amhm_id = sp.simplify((d_sym - 1) / (1 - 1 / d_sym ** 2) - d_sym ** 2 / (d_sym + 1))
    max_excess_D = -1.0
    max_excess_Q = -1.0
    for _ in range(5000):
        d = rng.randint(2, 7)
        arms_f = [10 ** rng.uniform(-2.0, 2.0) for _ in range(d)]
        L_f = sum(arms_f)
        R_f = 1.0 / sum(1.0 / x for x in arms_f)
        W_f = (d - 1) * L_f
        ratio_D = W_f / (L_f - R_f)
        max_excess_D = max(max_excess_D, ratio_D - (d * d) / (d + 1))
        s_arms = sorted(arms_f, reverse=True)
        k = d
        while k > 2:
            R_S = 1.0 / sum(1.0 / x for x in s_arms[:k])
            if s_arms[k - 1] > (k - 2) * R_S:
                break
            k -= 1
        R_S = 1.0 / sum(1.0 / x for x in s_arms[:k])
        Q_f = sum(s_arms[:k]) - ((k - 2) ** 2) * R_S
        ratio_Q = W_f / Q_f
        max_excess_Q = max(max_excess_Q, ratio_Q - (d * d) / 4.0)
    check("P5a W(a) = (d-1)L symbolically (d=2..7)", p5a_ok)
    check("P5b equal-arm ratios W/Q_d^* = d^2/4 and W/(L-R_eff) = d^2/(d+1)",
          p5b_ok, f"W/Q={r_Q_eq}, W/D={r_D_eq}")
    check("P5c global AM-HM bound W/(L-R_eff) <= d^2/(d+1) and W/Q_d^* <= d^2/4 (5000 random vectors)",
          amhm_id == 0 and max_excess_D <= 1e-12 and max_excess_Q <= 1e-12,
          f"max_excess_D={max_excess_D:.2e}, max_excess_Q={max_excess_Q:.2e}")

    # ------------------------------------------------------------------
    # P6: Unique crossing at d = 3, value 9/4, D_* = 8/3 vs W = 6
    # ------------------------------------------------------------------
    diff_ladders = sp.factor(d_sym ** 2 / 4 - d_sym ** 2 / (d_sym + 1))
    sols = sp.solve(sp.Eq(d_sym ** 2 / 4, d_sym ** 2 / (d_sym + 1)), d_sym)
    Q3_unit, p3_unit, act3_unit, _ = exact_Q_star([1, 1, 1])
    W3_unit = Fraction(2 * 3)
    ratio3_unit = W3_unit / Q3_unit
    p6_ok = (
        sp.simplify(diff_ladders - d_sym ** 2 * (d_sym - 3) / (4 * (d_sym + 1))) == 0
        and sols == [3]
        and Q3_unit == Fraction(8, 3)
        and W3_unit == Fraction(6)
        and ratio3_unit == Fraction(9, 4)
        and Fraction(4, 3) * Fraction(9, 4) == Fraction(3)
    )
    check("P6 two ladders cross only at d=3 (at 9/4), unit-arm D_*=8/3 vs W=6",
          p6_ok, f"diff={diff_ladders}, sols={sols}, W/D_*={ratio3_unit}")

    # ------------------------------------------------------------------
    # Controls (must fail the false claims)
    # ------------------------------------------------------------------
    Q4_eq, _, _, _ = exact_Q_star([1, 1, 1, 1])
    D4_eq = Fraction(4) - Fraction(1, 4)
    c1_rand_fail_count = 0
    for _ in range(100):
        arms = [Fraction(rng.randint(1, 500), 100) for _ in range(4)]
        Q4, _, _, _ = exact_Q_star(arms)
        D4 = sum(arms) - Fraction(1) / sum(Fraction(1) / x for x in arms)
        if D4 > Q4:
            c1_rand_fail_count += 1
    check("C1 [control] resistor formula L - R_eff fails as Q_4^* (overestimates in 100/100 cases)",
          D4_eq == Fraction(15, 4) and Q4_eq == Fraction(3) and D4_eq != Q4_eq
          and c1_rand_fail_count == 100,
          f"at (1,1,1,1): L-R_eff={D4_eq} != Q_4^*={Q4_eq}; overestimates={c1_rand_fail_count}/100")

    L_drop = sum(a_drop)
    naive_Q = L_drop - 4 * R_eff_drop
    naive_p4 = Fraction(1, 2) * (1 - 2 * R_eff_drop / a_drop[3])
    check("C2 [control] naive interior formula fails at (1,1,1,1/10) (infeasible p_4 < 0, overshoots Q_4^*)",
          naive_Q == Fraction(363, 130) and naive_Q > Q_drop and naive_p4 == Fraction(-7, 26) < 0,
          f"naive={naive_Q} > exact={Q_drop}, naive_p4={naive_p4}")

    c3_ok = True
    for d in (2, 3, 4, 5):
        arms_pert = [Fraction(1)] * (d - 1) + [Fraction(101, 100)]
        L_p = sum(arms_pert)
        R_p = Fraction(1) / sum(Fraction(1) / x for x in arms_pert)
        W_p = (d - 1) * L_p
        if not (W_p / (L_p - R_p) < Fraction(d * d, d + 1)):
            c3_ok = False
        if d >= 3:
            Q_p, _, _, _ = exact_Q_star(arms_pert)
            if not (W_p / Q_p < Fraction(d * d, 4)):
                c3_ok = False
    check("C3 [control] unequal arms strictly violate equal-arm ratio equalities",
          c3_ok)

    c4_diffs = {d: Fraction(d * d, 4) - Fraction(d * d, d + 1) for d in (2, 4, 5, 6, 7)}
    check("C4 [control] d^2/4 != d^2/(d+1) for d in {2, 4, 5, 6, 7}",
          all(v != 0 for v in c4_diffs.values()),
          ", ".join(f"d={k}: {v}" for k, v in c4_diffs.items()))

    print(f"\nSUMMARY: {len(FAILURES)} failures.")
    return 0 if not FAILURES else 1


if __name__ == "__main__":
    raise SystemExit(main())
