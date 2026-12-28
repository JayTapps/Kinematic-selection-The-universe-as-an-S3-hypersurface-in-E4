#!/usr/bin/env python3
"""test_741: what the leaf-frame wall does to locality (W4 Section 4; Hexagon's note of 28 December 2026 on 2611.01400v3).

The corrugation's wall is a cut on the leaf's modes, |k| <= Lambda, with the dependence along the advance left exact, so
the Euclidean covariance 1{|k| <= Lambda}/(k4^2 + |k|^2) is not SO(4)-invariant at the wall. After the reconstruction the
massless Wightman function is
    W_L(t, r) = (1/4 pi^2 r) int_0^L sin(k r) e^{-i k t} dk
              = (1/8 pi^2 r) [ (1 - e^{i L (r - t)})/(r - t) + (1 - e^{-i L (r + t)})/(r + t) ],
and the commutator at spacelike separation is
    W_L(t, r) - W_L(-t, r) = -(i/4 pi^2 r) [ sin L(r - t)/(r - t) - sin L(r + t)/(r + t) ].

Checks (each printed PASS or FAIL from the computed values; exit 1 on any FAIL):
  P1  the closed form of W_L equals the mode integral at six points (quadrature to 1e-10).
  P2  the commutator's closed form equals W_L(t, r) - W_L(-t, r), and at r = 2, t = 1, L = pi/2 it is -i/(6 pi^2), the
      moderators' value: a wall-scale oscillation, nonzero at spacelike separation.
  P3  smeared with Gaussians of width s at spacelike separation (centres D = 30 apart in space, T = 10 in time), the
      walled commutator differs from the Lorentz-invariant one (the same smearing with no wall) only through modes above
      the wall, by an amount that falls faster than any power of 1/(L s): log|C_wall - C_inv| is linear in (L s)^2 with
      slope close to -1, the Gaussian's own decay above the wall.
  C1  control: at timelike separation (T = 40 > D = 30) the walled commutator is the invariant one's, unsuppressed, and
      a thousand times or more above the wall's effect at spacelike separation.
"""
import math, cmath, warnings
warnings.simplefilter('ignore')
import numpy as np
from scipy.integrate import quad

ok = []


def check(name, cond, info=""):
    ok.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name + ("  | " + info if info else ""), flush=True)


def W_closed(t, r, L):
    return (1 / (8 * math.pi ** 2 * r)) * ((1 - cmath.exp(1j * L * (r - t))) / (r - t) + (1 - cmath.exp(-1j * L * (r + t))) / (r + t))


def W_modes(t, r, L):
    re = quad(lambda k: math.sin(k * r) * math.cos(k * t), 0, L, limit=400)[0]
    im = quad(lambda k: -math.sin(k * r) * math.sin(k * t), 0, L, limit=400)[0]
    return (re + 1j * im) / (4 * math.pi ** 2 * r)


pts = [(1.0, 2.0, math.pi / 2), (0.3, 1.7, 3.0), (2.5, 4.0, 5.0), (0.7, 5.0, 10.0), (3.0, 3.5, 2.0), (1.2, 0.8, 4.0)]
err = max(abs(W_closed(t, r, L) - W_modes(t, r, L)) for t, r, L in pts)
check("P1 the closed form of the walled Wightman function equals the mode integral", err < 1e-10, "max difference %.1e" % err)

comm = lambda t, r, L: -(1j / (4 * math.pi ** 2 * r)) * (math.sin(L * (r - t)) / (r - t) - math.sin(L * (r + t)) / (r + t))
e2 = max(abs(comm(t, r, L) - (W_closed(t, r, L) - W_closed(-t, r, L))) for t, r, L in pts)
val = comm(1.0, 2.0, math.pi / 2)
check("P2 the commutator's closed form holds, and at r = 2, t = 1, L = pi/2 it is -i/(6 pi^2)",
      e2 < 1e-12 and abs(val - (-1j / (6 * math.pi ** 2))) < 1e-15, "value %.6f i, -1/(6 pi^2) = %.6f" % (val.imag, -1 / (6 * math.pi ** 2)))


def smeared(L, s, T, D):
    # [phi(f), phi(g)] with f, g Gaussians of width s in space and time, f at the origin, g at (T, D e_z):
    # C = int_{|k|<=L} d^3k/((2 pi)^3 2|k|) (e^{-i|k|T} - e^{i|k|T}) e^{i k.D} e^{-k^2 s^2},
    # and after the angular integral C = (1/(4 pi^2 D)) int_0^L (-2i sin(kT)) sin(kD) e^{-k^2 s^2} dk
    f = lambda k: -2 * math.sin(k * T) * math.sin(k * D) * math.exp(-k * k * s * s)
    v = quad(f, 0, L, limit=2000, epsabs=1e-300, epsrel=1e-12)[0]
    vinf = quad(f, 0, np.inf, limit=4000, epsabs=1e-300, epsrel=1e-12)[0]
    return v / (4 * math.pi ** 2 * D), vinf / (4 * math.pi ** 2 * D)


L, T, D = 1.0, 10.0, 30.0
ss = [2.0, 2.5, 3.0, 3.5, 4.0]
rows = []
for s_ in ss:
    c, cinv = smeared(L, s_, T, D)
    rows.append((s_, abs(c - cinv)))
x = np.array([(L * s_) ** 2 for s_, _ in rows])
y = np.log(np.array([d for _, d in rows]))
slope = np.polyfit(x, y, 1)[0]
decays = all(rows[i + 1][1] < rows[i][1] for i in range(len(rows) - 1))
check("P3 smeared at spacelike separation, the wall changes the commutator by less than any power of 1/(L s)",
      decays and -1.3 < slope < -0.7,
      "|C_wall - C_inv| from %.1e (s = %.1f) to %.1e (s = %.1f); slope of its log in (L s)^2: %.2f" % (rows[0][1], ss[0], rows[-1][1], ss[-1], slope))

c_t, cinv_t = smeared(L, 3.0, 40.0, D)
spacelike_effect = rows[2][1]
check("C1 control: at timelike separation the walled commutator is unsuppressed, far above the spacelike wall effect",
      abs(c_t) > 1e3 * spacelike_effect and abs(c_t - cinv_t) < 0.05 * abs(cinv_t),
      "|C| = %.2e at T = 40 against %.1e at spacelike separation (s = 3)" % (abs(c_t), spacelike_effect))

print("%d/%d" % (sum(ok), len(ok)))
raise SystemExit(0 if all(ok) else 1)
