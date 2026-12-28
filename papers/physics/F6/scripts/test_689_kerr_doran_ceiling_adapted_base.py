#!/usr/bin/env python3
"""test_689 — Kerr's infalling leaf under the causal ceiling over an adapted flat base (Proposition 32.8).

Claude's independent check of Gemini's Step 1 (test_3064, branch gemini/kerr-pappas-hierarchy-14dec26), written from
the derivation alone, before reading test_3064's code: the leaf metric is Proposition 32.2's, the base is flat E^3 in
oblate spheroidal coordinates pulled back by a radial map and a pure-gauge twist,

    dr~ = dr / sqrt(1 + b^2),  b^2 = 2 M a^2 / (r (r^2 + a^2)),   r~(r_+) = r_+,
    d phi~ = d phi^ + w dr,    w = r b / ((r^2 + a^2)(1 + b^2)),

and the corrugation's slope over the base is s with s^2 = tr(g_base^{-1} h) - 3 (Condition 18.1: s < 1; the stretch
ratio of Theorem 112.2 is the largest eigenvalue of g_base^{-1} h, and s < 1 keeps it below 2).

  P1 [exact, sympy]  in the frame where the base is diag(1/(1+b^2), 1) on the (r, phi~) block, with
                     kappa^2 = r^2 sin^2(theta) / (r^2 + a^2 cos^2(theta)):
                     det = 1 + b^2 and (lambda_1 - 1)(lambda_2 - 1) = b^4 kappa^2 (1 - kappa^2)/(1 + b^2) >= 0,
                     so the block is short (both eigenvalues >= 1) with trace excess in [0, b^2].
  P2 [numeric]       over r in [r_+, 60 M] x theta in [0, pi] at eight spins up to a = 0.999 M, the full 3 x 3 leaf
                     against the pulled-back base: smallest eigenvalue >= 1 - 1e-9 (strictly short) and
                     s <= a / r_+ + 1e-9, the supremum reached at the horizon's equator.
  P3 [exact]         at the horizon's equator, b^2(r_+) = a^2 / r_+^2, so s(r_+, pi/2) = a / r_+ = a/(M + sqrt(M^2 - a^2)):
                     1/sqrt(3) at Smarr's spin (sqrt3/2) M, 1 only at a = M.
  C1 [control]       without the twist (w = 0) the leaf is not short over the base at a = 0.8 M.
  C2 [control]       Theorem 112.2's uniformly scaled flat base, c x0 with the largest c keeping it short, has a larger
                     slope than the adapted base at a = 0.9 M.
"""
import sys
import numpy as np
import sympy as sp

FAIL = 0


def check(name, ok, detail=""):
    global FAIL
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)
    if not ok:
        FAIL += 1


# ---------- P1: the exact block identity ----------
def block_residuals(n=200, dps=50):
    """The 2x2 (r, phi~) block of Proposition 32.2's leaf against the base, at n random points to dps digits
    (exact identities checked by high-precision evaluation, the archive's method for sqrt-laden expressions)."""
    import mpmath as mp
    mp.mp.dps = dps
    rng = np.random.default_rng(689)
    worst = mp.mpf(0)
    for _ in range(n):
        M = mp.mpf(1)
        a = mp.mpf(rng.uniform(0.01, 0.999))
        rp = M + mp.sqrt(M * M - a * a)
        r = rp + mp.mpf(rng.uniform(0, 30))
        th = mp.mpf(rng.uniform(0.01, 3.13))
        Sig, A = r**2 + a**2 * mp.cos(th)**2, r**2 + a**2
        alpha = mp.sqrt(2 * M * r * A)
        bb2 = 2 * M * a**2 / (r * A)
        w = r * mp.sqrt(bb2) / (A * (1 + bb2))
        s2 = mp.sin(th)**2
        cc = a * s2 * alpha / Sig
        H = mp.matrix([[Sig / A, -Sig / A * cc], [-Sig / A * cc, Sig / A * cc**2 + A * s2]])
        G = mp.matrix([[Sig / A / (1 + bb2) + A * s2 * w**2, -A * s2 * w], [-A * s2 * w, A * s2]])
        BH = mp.inverse(G) * H
        det, tr = mp.det(BH), BH[0, 0] + BH[1, 1]
        k2 = r**2 * s2 / Sig
        prod = bb2**2 * k2 * (1 - k2) / (1 + bb2)
        for res in (det - (1 + bb2), det - tr + 1 - prod, tr - 2 - (bb2 - prod)):
            worst = max(worst, abs(res))
    return worst


worst = block_residuals()
check("P1 [exact to 50 digits, 200 points] det = 1 + b^2, (l1-1)(l2-1) = b^4 k^2 (1-k^2)/(1+b^2) >= 0, "
      "trace excess = b^2 - that", worst < mp_tol if (mp_tol := 1e-40) else False, f"largest residual {float(worst):.1e}")


# ---------- P2: the full leaf over the pulled-back base ----------
def leaf_and_base(r, th, a, M=1.0, rt=None, twist=True):
    Sig = r**2 + a**2 * np.cos(th)**2
    A = r**2 + a**2
    alpha = np.sqrt(2 * M * r * A)
    s2 = np.sin(th)**2
    c = a * s2 * alpha / Sig
    h = np.array([[Sig / A, 0, -Sig / A * c],
                  [0, Sig, 0],
                  [-Sig / A * c, 0, Sig / A * c**2 + A * s2]])
    bb2 = 2 * M * a**2 / (r * A)
    w = r * np.sqrt(bb2) / (A * (1 + bb2)) if twist else 0.0
    Sigt = rt**2 + a**2 * np.cos(th)**2
    At = rt**2 + a**2
    drt = 1.0 / np.sqrt(1 + bb2)
    # base: Sigt/At drt^2 + Sigt dth^2 + At s2 (dphi - w dr)^2 in coordinates (r, th, phi~)
    g = np.array([[Sigt / At * drt**2 + At * s2 * w**2, 0, -At * s2 * w],
                  [0, Sigt, 0],
                  [-At * s2 * w, 0, At * s2]])
    return h, g


def radial_map(a, M, rs):
    rp = M + np.sqrt(M * M - a * a)
    out = np.empty_like(rs)
    acc, prev = rp, rp
    for i, r in enumerate(rs):
        if i:
            u = np.linspace(prev, r, 9)
            f = 1.0 / np.sqrt(1 + 2 * M * a**2 / (u * (u**2 + a**2)))
            acc += np.trapezoid(f, u)
            prev = r
        out[i] = acc
    return out


def scan(a, M=1.0, twist=True, scale=None):
    rp = M + np.sqrt(M * M - a * a)
    rs = np.concatenate([rp + np.geomspace(1e-9, 1.0, 40) - 1e-9, np.linspace(rp + 1.0, 60.0, 120)])
    rts = radial_map(a, M, rs) if scale is None else scale * rs
    lmin, smax, where = np.inf, 0.0, None
    for r, rt in zip(rs, rts):
        for th in np.linspace(1e-3, np.pi - 1e-3, 61):
            if scale is None:
                h, g = leaf_and_base(r, th, a, M, rt, twist)
            else:
                h, g = leaf_and_base(r, th, a, M, rt, twist)
                g = g.copy()
                g[0, 0] = (rt**2 + a**2 * np.cos(th)**2) / (rt**2 + a**2) * scale**2
                g[0, 2] = g[2, 0] = 0.0
            ev = np.linalg.eigvals(np.linalg.solve(g, h)).real
            lmin = min(lmin, ev.min())
            s = np.sqrt(max(ev.sum() - 3, 0))
            if s > smax:
                smax, where = s, (r, th)
    return lmin, smax, where, rp


ok, rows = True, []
for a in (0.1, 0.3, 0.5, 0.6213, 0.8, np.sqrt(3) / 2, 0.95, 0.999):
    lmin, smax, (rw, thw), rp = scan(a)
    good = lmin >= 1 - 1e-9 and smax <= a / rp + 1e-9 and abs(rw - rp) < 1e-6 and abs(thw - np.pi / 2) < 0.06
    ok &= good
    rows.append(f"a={a:.4f}: lmin={lmin:.9f}, s_max={smax:.6f} vs a/r+={a / rp:.6f} at r-r+={rw - rp:.1e}")
check("P2 [numeric] the leaf strictly short over the adapted base, s <= a/r_+, attained at the horizon equator", ok,
      "; ".join(rows[i] for i in (0, 5, 7)))

# ---------- P3 ----------
a, M = sp.symbols("a M", positive=True)
rp = M + sp.sqrt(M**2 - a**2)
b2rp = sp.simplify(2 * M * a**2 / (rp * (rp**2 + a**2)) - a**2 / rp**2)
smarr = sp.simplify((a / rp).subs(a, sp.sqrt(3) / 2 * M))
ext = sp.simplify((a / rp).subs(a, M))
check("P3 [exact] b^2(r_+) = a^2/r_+^2; s = a/r_+ is 1/sqrt3 at Smarr's spin and 1 only at a = M",
      sp.simplify(b2rp) == 0 and sp.simplify(smarr - 1 / sp.sqrt(3)) == 0 and ext == 1, f"Smarr {smarr}, extremal {ext}")

# ---------- controls ----------
lmin_nt, _, _, _ = scan(0.8, twist=False)
check("C1 [control] without the twist the leaf is not short over the base at a = 0.8 M", lmin_nt < 1 - 1e-3,
      f"lmin = {lmin_nt:.4f}")


def best_uniform(a, M=1.0):
    """largest c with the flat map c x0 (no radial map, no twist) short on r >= r_+, then its slope."""
    rp = M + np.sqrt(M * M - a * a)
    lo, hi = 0.05, 1.0
    for _ in range(18):
        c = 0.5 * (lo + hi)
        lmin, _ = scan_uniform(a, c)
        lo, hi = (c, hi) if lmin >= 1 - 1e-9 else (lo, c)
    return lo, scan_uniform(a, lo)[1]


def scan_uniform(a, c, M=1.0):
    rp = M + np.sqrt(M * M - a * a)
    rs = np.concatenate([rp + np.geomspace(1e-6, 1.0, 20), np.linspace(rp + 1.0, 60.0, 40)])
    lmin, smax = np.inf, 0.0
    for r in rs:
        for th in np.linspace(1e-3, np.pi - 1e-3, 21):
            h, _ = leaf_and_base(r, th, a, M, r, False)
            Sig, A = r**2 + a**2 * np.cos(th)**2, r**2 + a**2
            g = c**2 * np.diag([Sig / A, Sig, A * np.sin(th)**2])
            ev = np.linalg.eigvals(np.linalg.solve(g, h)).real
            lmin = min(lmin, ev.min())
            smax = max(smax, np.sqrt(max(ev.sum() - 3, 0)))
    return lmin, smax


cu, su = best_uniform(0.9)
_, sa, _, rp9 = scan(0.9)
check("C2 [control] Theorem 112.2's uniformly scaled flat base needs a larger slope than the adapted base at a = 0.9 M",
      su > sa + 0.05, f"uniform c = {cu:.4f}, s = {su:.4f}; adapted s = {sa:.4f} = a/r+ {0.9 / rp9:.4f}")

print(f"\n{'ALL PASS' if FAIL == 0 else f'{FAIL} FAILED'}")
sys.exit(1 if FAIL else 0)
