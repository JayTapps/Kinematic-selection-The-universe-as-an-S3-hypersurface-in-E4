#!/usr/bin/env python3
"""claude_check_g38 -- Claude's blind check of G-38's Step 1 (25 December 2026), written from N1 and the card alone.

In N1's convention Phi(u) = sum 2 pi n^2 (2 pi n^2 e^{2u} - 3) e^{5u/2} exp(-pi n^2 e^{2u}), with hat Phi(r) = xi(1/2 + ir).
Polya's kernel keeps the leading term at both ends, Phi*(u) = 8 pi^2 cosh(9u/2) exp(-2 pi cosh 2u), and
    hat Phi*(w) = int Phi*(u) e^{iwu} du = 8 pi^2 Re K_{9/4 + iw/2}(2 pi).
Re K vanishes where the phase F(w) = arg K_{9/4 + iw/2}(2 pi) crosses pi/2 + k pi, so F/pi is the exact smooth count of
the zeros. The claim under test is
    N*(w) = (w/2pi) ln(w/(2 pi e)) + 7/8 + B*/w + O(w^-3),   B* = 2 pi - 143/(48 pi) = 5.33489...
Checks (python3 -I, mpmath only, about two minutes):
  K1  the closed form against direct quadrature of the transform at w = 10, 30 (relative 1e-20);
  K2  the zeros counted by sign changes of Re K below T = 100, 200, 250 are the nearest integer to N*(T); the first is
      between 8.75 and 9.25 (not at zeta's 14.13: with B* = 5.33 the count is already 1/2 at w = 9);
  K3  w R(w) -> B*, with R = F/pi - (w/2pi) ln(w/(2 pi e)) - 7/8: at w = 80, 120, ..., 240 the excess w R - B* falls and
      (w R - B*) w^2 is constant to 5 per cent (the O(w^-3) term), and |w R - B*| < 2e-3 at w = 240;
  K4  arg K at 40 digits agrees with 400 digits at w = 240 to 1e-30 (no loss of precision in the phase);
  C1  control: with 3/4 in place of 7/8, w R rises with slope 1/8 (within 2 per cent), so the constant is decided.
(A first version located zeros with an Anderson root-finder; above w = 140 it returned points off the zeros by about
0.01, which scattered w R between 3.8 and 5.0. The phase needs no root-finding.)
"""
import sys
import mpmath as mp

mp.mp.dps = 40
results = []
BSTAR = 2 * mp.pi - mp.mpf(143) / (48 * mp.pi)


def check(name, ok, detail):
    results.append(bool(ok))
    print("[%s] %-3s %s" % ("PASS" if ok else "FAIL", name, detail), flush=True)


def K(w, dps=40):
    with mp.workdps(dps):
        return +mp.besselk(mp.mpf(9) / 4 + 1j * mp.mpf(w) / 2, 2 * mp.pi)


def nsmooth(w, const=mp.mpf(7) / 8):
    return w / (2 * mp.pi) * mp.log(w / (2 * mp.pi * mp.e)) + const


def main():
    with mp.workdps(60):
        def quad(w):
            f = lambda u: 8 * mp.pi**2 * mp.cosh(9 * u / 2) * mp.exp(-2 * mp.pi * mp.cosh(2 * u)) * mp.cos(w * u)
            return 2 * mp.quad(f, [0, 0.5, 1, 1.5, 2, 3])
        errs = [abs(quad(w) / (8 * mp.pi**2 * mp.re(K(w, 60))) - 1) for w in (10, 30)]
    check("K1", max(errs) < 1e-20, "closed form vs quadrature, relative errors %s" % ", ".join("%.1e" % e for e in errs))

    step = mp.mpf("0.25")
    w, F_prev, Fu, re_prev = mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.re(K(0))
    crossings, phase = [], {}
    targets = {80, 100, 120, 160, 200, 240, 250}
    while w < 250:
        w += step
        k = K(w)
        d = mp.arg(k) - F_prev
        d -= 2 * mp.pi * mp.nint(d / (2 * mp.pi))
        Fu += d
        F_prev = mp.arg(k)
        if re_prev * mp.re(k) < 0:
            crossings.append(float(w))
        re_prev = mp.re(k)
        if abs(w - mp.nint(w)) < 1e-12 and int(mp.nint(w)) in targets:
            phase[int(mp.nint(w))] = abs(Fu)
    counts = [(T, sum(1 for c in crossings if c <= T), float(nsmooth(T) + BSTAR / T)) for T in (100, 200, 250)]
    check("K2", all(c == round(n) for _, c, n in counts) and 8.75 < crossings[0] < 9.25,
          "first sign change by w = %.2f; zeros below T against N*(T): %s"
          % (crossings[0], "; ".join("T=%d: %d vs %.3f" % c for c in counts)))

    rows = []
    for T in (80, 120, 160, 200, 240):
        wR = T * (phase[T] / mp.pi - nsmooth(T))
        rows.append((T, float(wR), float((wR - BSTAR) * T * T)))
    exc = [r[1] - float(BSTAR) for r in rows]
    c3 = [r[2] for r in rows]
    check("K3", all(exc[i + 1] < exc[i] for i in range(len(exc) - 1)) and max(c3) / min(c3) < 1.05 and abs(exc[-1]) < 2e-3,
          "w R(w) at w = 80..240: %s (B* = %.6f); (w R - B*) w^2 = %s"
          % (", ".join("%.6f" % r[1] for r in rows), float(BSTAR), ", ".join("%.2f" % r[2] for r in rows)))

    diff = abs(mp.arg(K(240, 40)) - mp.arg(K(240, 400)))
    check("K4", diff < 1e-30, "arg K at w = 240: 40 digits against 400 digits differ by %.1e" % float(diff))

    alt = [(T, float(T * (phase[T] / mp.pi - nsmooth(T, mp.mpf(3) / 4)))) for T in (80, 240)]
    slope = (alt[1][1] - alt[0][1]) / (alt[1][0] - alt[0][0])
    check("C1", abs(slope / 0.125 - 1) < 0.02, "with 3/4 in place of 7/8, w R rises with slope %.5f (1/8 = 0.125)" % slope)

    print("SUMMARY: %d/%d PASS" % (sum(results), len(results)))
    print("OVERALL:", "PASS" if all(results) else "FAIL")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
