#!/usr/bin/env python3
r"""
test_3005_item2_l2_classification.py — Exact Classification of All l <= 2 Spherical
Harmonic Polynomials on S^3 Satisfying Cod_gamma(S_f) == 0.

Serves:
  - Derivation §102.3, row 151 (MB Open Problem 7, l <= 2 sector: Family 1 only)
  - Gemini running notes §1.2A

Conventions:
  - Pure Python stdlib only; imports exact rational S^3 jet utilities from test_3004.
  - After SO(4) diagonalization, f(x) = (1/2)(lam0 x0^2 + lam1 x1^2 + lam2 x2^2) + b.x + const.
  - Evaluated at the rational stereographic point pt = (1/2, 1/3, 1/5) on S^3.

Pre-registered claims:
  P1 [exact]   Pure single-axis quadratic harmonics (1/2) x_i^2 (i=0, 1, 2) satisfy
               Cod_gamma(S_f)(pt) == 0.
  P2 [exact]   Cross-term tensors C_01, C_02, C_12 satisfy the exact S^3 zonal sum rule
               C_01 + C_02 + C_12 == 0 at pt (from x0^2 + x1^2 + x2^2 = 1 - x3^2).
  P3 [exact]   (C_01, C_02) has rank 2 at pt (explicit nonzero 2x2 minor), so
               Cod_gamma(S_f) == 0 <=> lam0*lam1 = lam0*lam2 = lam1*lam2 (at least 3 equal
               eigenvalues of A, i.e., Family 1).

Controls (must fail the claimed condition):
  C1 [control] Non-zonal quadratic f = (1/2)(x0^2 + 2 x1^2 + 5 x2^2) (distinct eigenvalues)
               fails Cod_gamma(S_f)(pt) == 0 and equals the exact bilinear combination
               (lam0*lam1 - lam1*lam2) C_01 + (lam0*lam2 - lam1*lam2) C_02.

Changes from initial version (card G-06, 25 Nov 2026):
  - Converted to ks-scripts standard with check() printing [PASS]/[FAIL], __main__ guard,
    and exit 1 on failure.
  - Added control C1 verifying a generic distinct-eigenvalue quadratic fails Codazzi and
    matches the cross-term bilinear expansion.
"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # merge note: sibling imports under python3 -I
import sys
from test_3004_item2_open_prob7 import (
    Fr, coords, embed, round_metric, inv3, christoffel, L_and_S, cod
)

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


if __name__ == "__main__":
    pt = (Fr(1, 2), Fr(1, 3), Fr(1, 5))
    y = coords(pt)
    x, si = embed(y)
    gam = round_metric(si)
    Gm0 = christoffel(gam, inv3(gam))

    def eval_cod_S(lams):
        f = x[0] * x[0] * Fr(lams[0], 2) + x[1] * x[1] * Fr(lams[1], 2) + x[2] * x[2] * Fr(lams[2], 2)
        _, S, _, _ = L_and_S(f, gam, Gm0)
        C = cod(S, Gm0)
        return {k: v.at(0) for k, v in C.items()}

    ok_pure = True
    for i in range(3):
        lams = [1 if j == i else 0 for j in range(3)]
        ok_pure &= all(v == 0 for v in eval_cod_S(lams).values())
    check("P1 [exact]: pure single-axis quadratics (1/2) x_i^2 (i=0,1,2) satisfy Cod_gamma(S_f)(pt) == 0", ok_pure)

    C01 = eval_cod_S([1, 1, 0])
    C02 = eval_cod_S([1, 0, 1])
    C12 = eval_cod_S([0, 1, 1])
    keys = sorted(C01.keys())

    sum_rule_ok = all(C01[k] + C02[k] + C12[k] == 0 for k in keys)
    check(
        "P2 [exact]: S^3 cross-term sum rule C_01 + C_02 + C_12 == 0 holds across all 9 components",
        sum_rule_ok,
        f"{len(keys)} components",
    )

    found_2x2 = False
    minor_info = ""
    for r0 in range(len(keys)):
        for r1 in range(r0 + 1, len(keys)):
            k0, k1 = keys[r0], keys[r1]
            det2 = C01[k0] * C02[k1] - C01[k1] * C02[k0]
            if det2 != 0:
                found_2x2 = True
                minor_info = f"components {k0}, {k1}: det={det2}"
                break
        if found_2x2:
            break
    check("P3 [exact]: (C_01, C_02) has rank 2 at pt (nonzero 2x2 minor)", found_2x2, minor_info)

    # C1 [control]: Generic non-zonal lams = (1, 2, 5) fails Codazzi and equals bilinear expansion
    l0, l1, l2 = 1, 2, 5
    C_gen = eval_cod_S([l0, l1, l2])
    c01_w = l0 * l1 - l1 * l2
    c02_w = l0 * l2 - l1 * l2
    matches_bilinear = all(C_gen[k] == c01_w * C01[k] + c02_w * C02[k] for k in keys)
    gen_nz = any(v != 0 for v in C_gen.values())
    check(
        "C1 [control]: non-zonal quadratic (lam=1,2,5) fails Cod_gamma(S_f)==0 and matches bilinear expansion",
        gen_nz and matches_bilinear,
        f"weights=({c01_w}, {c02_w}), max|C_gen|={max(abs(v) for v in C_gen.values())}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
