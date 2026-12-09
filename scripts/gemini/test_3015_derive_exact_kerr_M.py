#!/usr/bin/env python3
r"""test_3015_derive_exact_kerr_M — All-orders closed-form formulas for M(h) and det M(h) < 0 on the Kerr Doran slice.

Serves:
  Derivation §32, Theorem 32.4a, STATUS_LEDGER row 12 (exact all-orders closed-form expressions
  for the negative Einstein endomorphism M(h) and det M(h) < 0 on the Kerr proper-time Doran
  slice; imports test_3014_item5_kerr_doran_realizability.py).

Conventions:
  - Riemannian signature (+, +, +) on the spatial Kerr Doran slice in coordinates (r, x, \tilde\phi)
    with x = cos(theta), Sigma = r^2 + a^2 x^2, r2a2 = r^2 + a^2, and alpha = sqrt(2 M r (r^2 + a^2)).
  - Exact rational degree-4 jet evaluation via evaluate_kerr_doran_at (fractions.Fraction);
    zero floating-point tolerances.
  - Closed-form expressions under test:
      M^{\tilde\phi}_r = 0,  M^{\tilde\phi}_x = 0,  M^{\tilde\phi}_{\tilde\phi} = M a^2 r (1 + x^2) / Sigma^3,
      M^r_r = 3 M a^2 r [r^2 - 3 (r^2 + a^2) x^2 + a^2 x^4] / Sigma^4,
      M^x_x = M a^2 r [-3 r^2 + (5 r^2 + 9 a^2) x^2 - 7 a^2 x^4] / Sigma^4,
      M^r_x = M a^2 x [r^2 (7 r^2 + 9 a^2) - a^2 (5 r^2 + 3 a^2) x^2] / Sigma^4,
      M^x_r = ((1 - x^2) / (r^2 + a^2)) M^r_x,
      B(r, x, a) = 3 r^2 (r^2 + a^2)(3 + x^2) + (4 r^4 + 9 r^2 a^2 + 9 a^4) x^2 (1 - x^2),
      det_{2x2}(M_{(r,x)}) = -[M^2 a^4 / (Sigma^6 (r^2 + a^2))] B(r, x, a) < 0,
      det M(h)             = -[M^3 a^6 r (1 + x^2) / (Sigma^9 (r^2 + a^2))] B(r, x, a) < 0.

Pre-registered claims:
  P1 [exact]  Across all 5 rational (r, x, a, M) points with rational alpha, the azimuthal row
              matches M^{\tilde\phi}_r = 0, M^{\tilde\phi}_x = 0, and
              M^{\tilde\phi}_{\tilde\phi} = M a^2 r (1 + x^2) / Sigma^3 > 0.
  P2 [exact]  Across all 5 test points, the (r, x) block entries M^r_r, M^x_x, M^r_x, M^x_r
              match the closed-form formulas with difference 0, and
              M^r_r + M^x_x + M^{\tilde\phi}_{\tilde\phi} = tr M = -2 M a^2 r P_2(x) / Sigma^3.
  P3 [exact]  Across all 5 test points, det_{2x2}(M_{(r,x)}) and det M(h) match the closed-form
              formulas with difference 0 and satisfy det_{2x2} < 0 and det M(h) < 0 strictly.
  C1 [control] Perturbing the closed-form formulas (sign flip on det M, changing coefficient 7 -> 6
              in M^r_x, or replacing 3 + x^2 -> 3 - x^2 in B) fails to match the metric-computed
              M(h) and det M(h) at all 5 test points (5 / 5 mismatches each).
  C2 [control] Evaluating the closed-form det M at shifted spin a_pert = a + 1/2 fails to match
              the metric-computed det M(h) at all 5 test points (5 / 5 mismatches).
"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # merge note: sibling imports under python3 -I
import sys
from test_3014_item5_kerr_doran_realizability import evaluate_kerr_doran_at, Fr

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def closed_form_kerr_M(r, x, a, M):
    Sig = r * r + a * a * x * x
    r2a2 = r * r + a * a
    m_ph = M * a ** 2 * r * (1 + x ** 2) / Sig ** 3
    m_rr = 3 * M * a ** 2 * r * (r ** 2 - 3 * r2a2 * x ** 2 + a ** 2 * x ** 4) / Sig ** 4
    m_xx = M * a ** 2 * r * (-3 * r ** 2 + (5 * r ** 2 + 9 * a ** 2) * x ** 2 - 7 * a ** 2 * x ** 4) / Sig ** 4
    m_rx = M * a ** 2 * x * (r ** 2 * (7 * r ** 2 + 9 * a ** 2) - a ** 2 * (5 * r ** 2 + 3 * a ** 2) * x ** 2) / Sig ** 4
    m_xr = ((1 - x ** 2) / r2a2) * m_rx
    bracket = 3 * r ** 2 * r2a2 * (3 + x ** 2) + (4 * r ** 4 + 9 * r ** 2 * a ** 2 + 9 * a ** 4) * x ** 2 * (1 - x ** 2)
    det2 = -(M ** 2 * a ** 4 / (Sig ** 6 * r2a2)) * bracket
    detM = -(M ** 3 * a ** 6 * r * (1 + x ** 2) / (Sig ** 9 * r2a2)) * bracket
    tr_want = -M * a ** 2 * r * (3 * x ** 2 - 1) / Sig ** 3
    return {
        "m_ph": m_ph,
        "m_rr": m_rr,
        "m_xx": m_xx,
        "m_rx": m_rx,
        "m_xr": m_xr,
        "det2": det2,
        "detM": detM,
        "tr": tr_want,
    }


if __name__ == "__main__":
    exact_pts = [
        (Fr(2), Fr(1, 2), Fr(1), Fr(5)),
        (Fr(3), Fr(2, 5), Fr(2), Fr(78)),
        (Fr(5, 2), Fr(3, 7), Fr(3, 2), Fr(85, 2)),
        (Fr(7, 3), Fr(-3, 5), Fr(4, 3), Fr(910, 27)),
        (Fr(4), Fr(4, 5), Fr(3), Fr(200)),
    ]

    p1_ok = 0
    p2_ok = 0
    p3_ok = 0
    c1_sign_mis = 0
    c1_rx_mis = 0
    c1_br_mis = 0
    c2_spin_mis = 0

    for (r, x, a, M) in exact_pts:
        res = evaluate_kerr_doran_at(r, x, a, M)
        M0 = res["M0"]
        cf = closed_form_kerr_M(r, x, a, M)

        if M0[2][0] == 0 and M0[2][1] == 0 and M0[2][2] == cf["m_ph"] and cf["m_ph"] > 0:
            p1_ok += 1

        if (
            M0[0][0] == cf["m_rr"]
            and M0[1][1] == cf["m_xx"]
            and M0[0][1] == cf["m_rx"]
            and M0[1][0] == cf["m_xr"]
            and (M0[0][0] + M0[1][1] + M0[2][2]) == res["trM"] == cf["tr"]
        ):
            p2_ok += 1

        det2_metric = M0[0][0] * M0[1][1] - M0[0][1] * M0[1][0]
        if det2_metric == cf["det2"] < 0 and res["detM"] == cf["detM"] < 0:
            p3_ok += 1

        # C1 perturbations
        if res["detM"] != -cf["detM"]:
            c1_sign_mis += 1
        Sig = r * r + a * a * x * x
        r2a2 = r * r + a * a
        m_rx_bad = M * a ** 2 * x * (r ** 2 * (6 * r ** 2 + 9 * a ** 2) - a ** 2 * (5 * r ** 2 + 3 * a ** 2) * x ** 2) / Sig ** 4
        if M0[0][1] != m_rx_bad:
            c1_rx_mis += 1
        bracket_bad = 3 * r ** 2 * r2a2 * (3 - x ** 2) + (4 * r ** 4 + 9 * r ** 2 * a ** 2 + 9 * a ** 4) * x ** 2 * (1 - x ** 2)
        detM_bad_br = -(M ** 3 * a ** 6 * r * (1 + x ** 2) / (Sig ** 9 * r2a2)) * bracket_bad
        if res["detM"] != detM_bad_br:
            c1_br_mis += 1

        # C2 spin perturbation
        cf_spin_bad = closed_form_kerr_M(r, x, a + Fr(1, 2), M)
        if res["detM"] != cf_spin_bad["detM"]:
            c2_spin_mis += 1

    n = len(exact_pts)
    check(
        "P1: Azimuthal row matches M^{phi~}_r = M^{phi~}_x = 0 and M^{phi~}_{phi~} = M a^2 r (1+x^2)/Sigma^3 > 0",
        p1_ok == n,
        f"matched={p1_ok}/{n} points",
    )
    check(
        "P2: (r, x) block entries M^r_r, M^x_x, M^r_x, M^x_r and trace match closed forms",
        p2_ok == n,
        f"matched={p2_ok}/{n} points",
    )
    check(
        "P3: det_{2x2}(M_{(r,x)}) < 0 and det M(h) < 0 match exact closed-form formulas",
        p3_ok == n,
        f"matched={p3_ok}/{n} points",
    )
    check(
        "C1 [control]: Perturbed closed forms (sign flip, 7->6 in M^r_x, 3+x^2->3-x^2 in bracket) disagree with metric",
        c1_sign_mis == n and c1_rx_mis == n and c1_br_mis == n,
        f"mismatches=(sign:{c1_sign_mis}/{n}, rx_coeff:{c1_rx_mis}/{n}, bracket:{c1_br_mis}/{n})",
    )
    check(
        "C2 [control]: Shifted spin a -> a + 1/2 in closed-form det M disagrees with metric-computed det M",
        c2_spin_mis == n,
        f"mismatches={c2_spin_mis}/{n} points",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
