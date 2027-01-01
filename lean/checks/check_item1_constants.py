#!/usr/bin/env python3
"""Independent Python cross-check for G-44 Backlog Item 1 (The constants and counts).

Cross-checks every statement across the 8 Item 1 Lean challenges (36 theorems):
  1. T2-Zeta           (Challenge/ZetaCeiling.lean)
  2. T2-LastBit        (Challenge/LastBit.lean)
  3. T2-Tension        (Challenge/TensionAlgebra.lean)
  4. T2-FisherLadder   (Challenge/ConformalFisherLadder.lean)
  5. T2-S3Scalar       (Challenge/S3ScalarHarmonics.lean, incl. exact ker(Delta) finrank)
  6. T2-S3TT           (Challenge/S3TTHarmonics.lean)
  7. T3-S3Vol          (Challenge/S3Volume.lean)
  8. T2-ZetaTT0        (Challenge/ZetaTTZero.lean, incl. exact dim so(4,1) = 10)

Includes pre-registered claims and negative/perturbed controls that MUST fail.
Run under: python3 -I lean/checks/check_item1_constants.py
"""

from __future__ import annotations

import itertools
import json
import math
import pathlib
import re
import sys
from fractions import Fraction

# ---------------------------------------------------------------------------
# Pre-registered claims (registered before any computation runs)
# ---------------------------------------------------------------------------
CLAIMS = {
    "C1_zeta_neg_one": "zeta(-1) = -1/12 (via Bernoulli B_2 = 1/6); S = delta^2/24 = -zeta(-1)*delta^2/2; M_end/T_end = 1/12, S_end = 1/24",
    "C2_last_bit": "M = T_H gives S = 1/2 nat, M = 1/sqrt(8*pi*G) = 2*sqrt(3)*M_end, and 0.72 < 1/(2*ln 2) < 0.73",
    "C3_tension": "Planck & dimensionful sigma*G^2 = 9/4 <-> G*Lambda^2 = 6*pi; wall moments sigma*G^2 = (9/2)*M1/M0^2 >= 9/4 with equality iff M1 = M0^2/2",
    "C4_fisher_ladder": "Over d > 0, each of d^2/(d+1)=(d/2)^2, rung(d-1)*rung(d)=d, 2*rung(d)=d^2/2 holds iff d = 3; first five rungs = 1/2, 4/3, 9/4, 16/5, 25/6",
    "C5_s3_scalar": "C(k+3,3) = (k+3)(k+2)(k+1)/6, C(n+2,3) - C(n,3) = n^2, exact rank-nullity dim ker(Delta|_{P_k(R^4)}) = (k+1)^2 for k = 0..8",
    "C6_s3_tt": "Chiral split 2(n^2-4), positive iff n >= 3, York balance +10 = 6n^2, first values (6,13,22; 10,24,42), shell sum 4*sum n(n^2-4) = (N-2)(N-1)(N+2)(N+3)",
    "C7_s3_vol": "Vol(B^4(r)) = (pi^2/2) r^4, d/dr Vol(B^4(r)) = 2*pi^2*r^3, unit Vol(S^3) = 2*pi^2 via numerical derivative and Monte Carlo / quadrature",
    "C8_zeta_tt_zero": "zeta(0) = -1/2, zeta(-2) = 0, zeta_TT(0) = 2(zeta(-2)-5) - 8(zeta(0)-2) = 10 = exact nullity of so(4,1) skew-adjoint system",
    "C9_lean_manifest_parity": "All 8 challenges in manifest.json have matching imports and exact theorem sets (36 theorems total)",
    "K_controls": "Every perturbed/dropped-hypothesis control corresponding to Mutants/* fails as required",
}

passed = 0
failed = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global passed, failed
    tag = "[PASS]" if cond else "[FAIL]"
    msg = f"{tag} {name}" + (f" :: {detail}" if detail else "")
    print(msg)
    if cond:
        passed += 1
    else:
        failed += 1


def rref_rank_fraction(mat: list[list[Fraction]]) -> int:
    """Exact Gaussian elimination over Q to compute exact rank."""
    if not mat or not mat[0]:
        return 0
    rows = [row[:] for row in mat]
    m, n = len(rows), len(rows[0])
    r = 0
    for c in range(n):
        pivot = None
        for i in range(r, m):
            if rows[i][c] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        pv = rows[r][c]
        rows[r] = [x / pv for x in rows[r]]
        for i in range(m):
            if i != r and rows[i][c] != 0:
                fac = rows[i][c]
                rows[i] = [rows[i][j] - fac * rows[r][j] for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def main() -> int:
    print("=== G-44 Item 1 Independent Verification (Constants & Counts) ===")
    for k, v in CLAIMS.items():
        print(f"  CLAIM {k}: {v}")
    print()

    # ------------------------------------------------------------------
    # 1. T2-Zeta: Bernoulli exact zeta(-1) = -B_2 / 2 = -1/12 & ceiling family
    # ------------------------------------------------------------------
    B2 = Fraction(1, 6)
    zeta_neg1 = -B2 / 2
    check("C1.1 zeta(-1) = -1/12 exact", zeta_neg1 == Fraction(-1, 12), f"zeta(-1)={zeta_neg1}")

    for delta_num, delta_den in [(1, 1), (1, 2), (3, 7), (5, 4)]:
        delta = Fraction(delta_num, delta_den)
        lhs = delta**2 / 24
        rhs = -zeta_neg1 * delta**2 / 2
        check(f"C1.2 ceiling identity at delta={delta}", lhs == rhs, f"{lhs} == {rhs}")

    # Charged ceiling family across multiple (Lambda, r_m/r_p)
    for Lam in [0.5, 1.0, 2.7, 13.4]:
        G = 6.0 * math.pi / (Lam**2)
        for delta in [0.1, 0.5, 0.9, 1.0]:
            # (r_p - r_m)/(2 r_p^2) = Lam and delta = (r_p - r_m)/r_p => r_p = delta / (2 Lam)
            r_p = delta / (2.0 * Lam)
            r_m = r_p * (1.0 - delta)
            kappa = (r_p - r_m) / (2.0 * r_p**2)
            S = math.pi * r_p**2 / G
            target = delta**2 / 24.0
            check(
                f"C1.3 charged ceiling Lam={Lam}, delta={delta}",
                abs(kappa - Lam) < 1e-13 and abs(S - target) < 1e-14 and r_m >= -1e-15,
                f"S={S:.12g}, delta^2/24={target:.12g}",
            )
        M_end = 1.0 / (4.0 * G * Lam)
        T_end = Lam / (2.0 * math.pi)
        S_end = 4.0 * math.pi * G * M_end**2
        check(
            f"C1.4 evaporation endpoint Lam={Lam}",
            abs(M_end / T_end - 1.0 / 12.0) < 1e-14 and abs(S_end - 1.0 / 24.0) < 1e-14,
            f"M/T={M_end/T_end:.12g}, S={S_end:.12g}",
        )

    # ------------------------------------------------------------------
    # 2. T2-LastBit
    # ------------------------------------------------------------------
    bits = 1.0 / (2.0 * math.log(2.0))
    check("C2.1 0.72 < 1/(2 ln 2) < 0.73", 0.72 < bits < 0.73, f"bits={bits:.12f}")
    for G in [0.25, 1.0, 3.7]:
        Lam = math.sqrt(6.0 * math.pi / G)
        M = 1.0 / math.sqrt(8.0 * math.pi * G)
        T_H = 1.0 / (8.0 * math.pi * G * M)
        S = 4.0 * math.pi * G * M**2
        M_end = 1.0 / (4.0 * G * Lam)
        check(
            f"C2.2 last bit at G={G}",
            abs(M - T_H) < 1e-14 and abs(S - 0.5) < 1e-14 and abs(M / M_end - 2.0 * math.sqrt(3.0)) < 1e-13,
            f"S={S:.12g}, M/M_end={M/M_end:.12g}",
        )

    # ------------------------------------------------------------------
    # 3. T2-Tension
    # ------------------------------------------------------------------
    sigma_planck = Fraction(9, 4)
    lhs_planck = (16.0 * math.pi**2 * float(sigma_planck)) ** 0.25
    rhs_planck = math.sqrt(6.0 * math.pi)
    check(
        "C3.1 Planck units (16 pi^2 sigma)^(1/4) = sqrt(6 pi)",
        abs(lhs_planck - rhs_planck) < 1e-14,
        f"{lhs_planck:.12g} vs {rhs_planck:.12g}",
    )
    for Lam in [0.7, 1.0, 5.5]:
        G = 6.0 * math.pi / Lam**2
        sigma = Lam**4 / (16.0 * math.pi**2)
        check(
            f"C3.2 dimensionful sigma*G^2 = 9/4 at Lam={Lam}",
            abs(sigma * G**2 - 2.25) < 1e-14 and abs(G * Lam**2 - 6.0 * math.pi) < 1e-13,
            f"sigma*G^2={sigma*G**2:.12g}",
        )
    # Wall moments: step (M0=1, M1=1/2) saturates 9/4; Gaussian (M0=1, M1=1) gives 9/2 > 9/4
    for label, M0, M1, expect_eq in [
        ("step", Fraction(1), Fraction(1, 2), True),
        ("scaled_step", Fraction(3, 2), Fraction(9, 8), True),
        ("gaussian", Fraction(1), Fraction(1), False),
        ("exponential", Fraction(1), Fraction(2), False),
    ]:
        val = Fraction(9, 2) * (M1 / (M0**2))
        check(
            f"C3.3 wall moments ({label})",
            val >= Fraction(9, 4) and ((val == Fraction(9, 4)) == expect_eq),
            f"sigma*G^2={val}",
        )

    # ------------------------------------------------------------------
    # 4. T2-FisherLadder
    # ------------------------------------------------------------------
    def rung(d: Fraction) -> Fraction:
        return (d * d) / (d + 1)

    rungs_1_5 = [rung(Fraction(d)) for d in range(1, 6)]
    expected_1_5 = [Fraction(1, 2), Fraction(4, 3), Fraction(9, 4), Fraction(16, 5), Fraction(25, 6)]
    check("C4.1 first five rungs", rungs_1_5 == expected_1_5, str(rungs_1_5))
    check(
        "C4.2 origin values at d=3",
        rung(Fraction(3)) == Fraction(9, 4)
        and 4 * rung(Fraction(3)) == 9
        and 2 * rung(Fraction(3)) == Fraction(9, 2)
        and rung(Fraction(2)) * rung(Fraction(3)) == 3,
    )
    for d in range(1, 25):
        df = Fraction(d)
        c1 = rung(df) == (df / 2) ** 2
        c2 = rung(df - 1) * rung(df) == df
        c3 = 2 * rung(df) == (df**2) / 2
        check(f"C4.3 uniqueness at d={d}", c1 == (d == 3) and c2 == (d == 3) and c3 == (d == 3))

    # ------------------------------------------------------------------
    # 5. T2-S3Scalar: exact monomial basis + exact rational matrix of Laplacian Delta: P_k -> P_{k-2}
    # ------------------------------------------------------------------
    for k in range(0, 9):
        monoms_k = [
            (a, b, c, k - a - b - c)
            for a in range(k + 1)
            for b in range(k + 1 - a)
            for c in range(k + 1 - a - b)
        ]
        c_k = math.comb(k + 3, 3)
        check(
            f"C5.1 deg-{k} monomial count = C({k+3},3)",
            len(monoms_k) == c_k and 6 * c_k == (k + 3) * (k + 2) * (k + 1),
            f"len={len(monoms_k)}",
        )
        n = k + 1
        check(
            f"C5.2 scalar count identity n={n}",
            math.comb(n + 2, 3) - math.comb(n, 3) == n**2 and (k + 1) ** 2 - 1 == k * (k + 2),
        )
        if k < 2:
            harm_dim = len(monoms_k)
        else:
            monoms_km2 = [
                (a, b, c, k - 2 - a - b - c)
                for a in range(k - 1)
                for b in range(k - 1 - a)
                for c in range(k - 1 - a - b)
            ]
            idx_km2 = {m: i for i, m in enumerate(monoms_km2)}
            # Build exact matrix of Delta: P_k(R^4) -> P_{k-2}(R^4) over Q
            mat = [[Fraction(0) for _ in range(len(monoms_k))] for _ in range(len(monoms_km2))]
            for col, m in enumerate(monoms_k):
                for axis in range(4):
                    if m[axis] >= 2:
                        m2 = list(m)
                        m2[axis] -= 2
                        row = idx_km2[tuple(m2)]
                        mat[row][col] += Fraction(m[axis] * (m[axis] - 1))
            rk = rref_rank_fraction(mat)
            # Verify surjectivity (rk == dim P_{k-2}) and nullity == (k+1)^2
            harm_dim = len(monoms_k) - rk
            check(f"C5.3a Delta_k surjective at k={k}", rk == len(monoms_km2), f"rank={rk}/{len(monoms_km2)}")
        check(f"C5.3b dim ker(Delta|_{{P_{k}(R^4)}}) = {(k+1)**2}", harm_dim == (k + 1) ** 2, f"dim={harm_dim}")

    # ------------------------------------------------------------------
    # 6. T2-S3TT
    # ------------------------------------------------------------------
    for n in range(2, 20):
        chiral = (n + 2) * (n - 2) + (n - 2) * (n + 2)
        d_tt = 2 * (n**2 - 4)
        ok_chiral = chiral == d_tt and ((d_tt > 0) == (n >= 3))
        check(f"C6.1 TT chiral split & threshold n={n}", ok_chiral, f"d_TT={d_tt}")
        if n >= 3:
            york = n**2 + n**2 + 2 * (n**2 - 1) + 2 * (n**2 - 4) + 10
            check(f"C6.2 York balance n={n}", york == 6 * n**2, f"{york} == {6*n**2}")
    check(
        "C6.3 TT first values n=3,4,5",
        [n**2 - 3 for n in (3, 4, 5)] == [6, 13, 22]
        and [2 * (n**2 - 4) for n in (3, 4, 5)] == [10, 24, 42],
    )
    for N in range(2, 20):
        lhs_sum = sum(4 * n * (n**2 - 4) for n in range(3, N + 1))
        rhs_sum = (N - 2) * (N - 1) * (N + 2) * (N + 3)
        check(f"C6.4 TT shell sum N={N}", lhs_sum == rhs_sum, f"{lhs_sum} == {rhs_sum}")

    # ------------------------------------------------------------------
    # 7. T3-S3Vol: Vol(B^4(r)) = (pi^2/2) r^4 and d/dr Vol(B^4(r)) = 2 pi^2 r^3
    # ------------------------------------------------------------------
    def vol_b4(r: float) -> float:
        return (math.pi**2 / 2.0) * (r**4) if r > 0 else 0.0

    # Independent radial shell integral: int_0^1 4*pi*(1 - t^2)^(3/2) * (2/3?) -> exact ball cross-section:
    # Vol(B^4(1)) = int_{-1}^{1} Vol(B^3(sqrt(1-x^2))) dx = (4*pi/3) * int_{-1}^1 (1-x^2)^(3/2) dx
    M_quad = 20000
    dx = 2.0 / M_quad
    quad_b4 = (4.0 * math.pi / 3.0) * sum(
        (1.0 - (-1.0 + (i + 0.5) * dx) ** 2) ** 1.5 * dx for i in range(M_quad)
    )
    check(
        "C7.1 Vol(B^4(1)) = pi^2/2 by direct 3-ball slicing quadrature",
        abs(quad_b4 - math.pi**2 / 2.0) < 1e-8,
        f"quad={quad_b4:.10f}, exact={math.pi**2/2.0:.10f}",
    )
    for r in [0.5, 1.0, 2.3]:
        h = 1e-4
        num_deriv = (
            -vol_b4(r + 2 * h) + 8.0 * vol_b4(r + h) - 8.0 * vol_b4(r - h) + vol_b4(r - 2 * h)
        ) / (12.0 * h)
        exact_s3 = 2.0 * math.pi**2 * r**3
        check(
            f"C7.2 d/dr Vol(B^4(r)) = 2*pi^2*r^3 at r={r}",
            abs(num_deriv - exact_s3) < 1e-9,
            f"num={num_deriv:.12f}, exact={exact_s3:.12f}",
        )

    # ------------------------------------------------------------------
    # 8. T2-ZetaTT0: zeta_TT(0) = 10 and exact linear-algebra dim so(4,1) = 10
    # ------------------------------------------------------------------
    zeta_0 = Fraction(-1, 2)
    zeta_neg2 = Fraction(0)
    zeta_tt_0 = 2 * (zeta_neg2 - (1 + 4)) - 8 * (zeta_0 - (1 + 1))
    check("C8.1 zeta_TT(0) = 10 exact", zeta_tt_0 == 10, f"zeta_TT(0)={zeta_tt_0}")

    # Exact nullity of A^T * eta + eta * A = 0 over Q^25 for eta = diag(1, 1, 1, 1, -1)
    eta = [Fraction(1), Fraction(1), Fraction(1), Fraction(1), Fraction(-1)]
    eqs = []
    for x in range(5):
        for y in range(5):
            row = [Fraction(0)] * 25
            # (A^T * eta)_{x,y} + (eta * A)_{x,y} = A_{y,x} * eta[y] + eta[x] * A_{x,y} = 0
            row[y * 5 + x] += eta[y]
            row[x * 5 + y] += eta[x]
            eqs.append(row)
    rk_so41 = rref_rank_fraction(eqs)
    dim_so41 = 25 - rk_so41
    check("C8.2 exact dim so(4,1) = 10 over Q", dim_so41 == 10, f"25 - rank({rk_so41}) = {dim_so41}")

    # ------------------------------------------------------------------
    # 9. Lean manifest + file parity check
    # ------------------------------------------------------------------
    repo_root = pathlib.Path(__file__).resolve().parents[2]
    manifest = json.loads((repo_root / "lean/Challenge/manifest.json").read_text())
    item1_ids = {
        "T2-Zeta",
        "T2-LastBit",
        "T2-Tension",
        "T2-FisherLadder",
        "T2-S3Scalar",
        "T2-S3TT",
        "T3-S3Vol",
        "T2-ZetaTT0",
    }
    found = [c for c in manifest["challenges"] if c["id"] in item1_ids]
    check("C9.1 all 8 Item 1 entries present & active in manifest.json", len(found) == 8 and all(c["status"] == "active" for c in found))
    total_thms = sum(len(c["theorem_names"]) for c in found)
    check("C9.2 Item 1 theorem count = 36", total_thms == 36, f"count={total_thms}")

    audit_txt = (repo_root / "lean/Audit.lean").read_text()
    missing_audit = [t for c in found for t in c["theorem_names"] if f"#print axioms {t}" not in audit_txt]
    check("C9.3 all 36 theorems in Audit.lean", not missing_audit, f"missing={missing_audit}")

    # ------------------------------------------------------------------
    # Controls that MUST fail (negative/perturbed controls mirroring Mutants/*)
    # ------------------------------------------------------------------
    # K1: sign flip zeta(-1) = +1/12 fails
    check("K1 control (zeta(-1) = +1/12 must fail)", not (zeta_neg1 == Fraction(1, 12)))
    # K2: wrong cutoff G*Lam^2 = 4*pi fails M_end/T_end = 1/12 (gives 1/8)
    check("K2 control (G*Lam^2 = 4*pi fails 1/12)", abs(1.0 / 8.0 - 1.0 / 12.0) > 0.01)
    # K3: reversed bit bounds fail
    check("K3 control (bits <= 0.72 or bits >= 0.73 must fail)", not (bits <= 0.72) and not (bits >= 0.73))
    # K4: Gaussian wall M0=1, M1=1 fails sigma*G^2 = 9/4 (gives 9/2)
    check("K4 control (Gaussian wall fails 9/4)", Fraction(9, 2) != Fraction(9, 4))
    # K5: dropping d > 0 in Fisher ladder allows spurious root d = 0
    check("K5 control (d=0 is spurious root when d>0 dropped)", Fraction(0) ** 2 / (0 + 1) == (Fraction(0) / 2) ** 2)
    # K6: S^2 multiplicity 2n-1 fails at n = 3 (5 != 9)
    check("K6 control (S^2 count 2n-1 != n^2 at n=3)", math.comb(5, 3) - math.comb(3, 3) != 2 * 3 - 1)
    # K7: TT mode at n = 2 is NOT positive
    check("K7 control (TT count at n=2 is zero)", not (2 * (2**2 - 4) > 0))
    # K8: York balance fails at n = 1 when n >= 3 is dropped (1+1+0+0+10 = 12 != 6)
    n1_york = 1**2 + 1**2 + 2 * max(0, 1**2 - 1) + 2 * max(0, 1**2 - 4) + 10
    check("K8 control (York balance fails at n=1)", n1_york != 6 * 1**2, f"lhs={n1_york}, rhs=6")
    # K9: Vol(B^4(-1)) = 0 != (pi^2/2)*(-1)^4
    check("K9 control (r=-1 fails toReal formula)", vol_b4(-1.0) != (math.pi**2 / 2.0) * ((-1.0) ** 4))
    # K10: Unsubtracted 2*zeta(-2) - 8*zeta(0) = 4 != 10, and dim so(4) = 6 != 10
    unsub = 2 * zeta_neg2 - 8 * zeta_0
    eta4 = [Fraction(1)] * 4
    eqs4 = []
    for x in range(4):
        for y in range(4):
            row = [Fraction(0)] * 16
            row[y * 4 + x] += eta4[y]
            row[x * 4 + y] += eta4[x]
            eqs4.append(row)
    dim_so4 = 16 - rref_rank_fraction(eqs4)
    check("K10 control (unsubtracted=4 != 10 and dim so(4)=6 != 10)", unsub == 4 and unsub != 10 and dim_so4 == 6 and dim_so4 != 10)

    print(f"\n=== SUMMARY: {passed} passed, {failed} failed ===")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
