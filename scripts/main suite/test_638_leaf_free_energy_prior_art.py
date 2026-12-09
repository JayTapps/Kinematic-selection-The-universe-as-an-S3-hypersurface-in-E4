"""test_638 -- the leaf's free energy in closed form, against the published forms (prior art).

Derivation §99. From Fable's x02 and x14 J (rh/, 10-12 November), rewritten.
For a scalar of mass nu on the unit round leaf (levels n^2 + nu^2, degeneracy n^2), F = (1/2) sum n^2 ln(n^2 + nu^2),
zeta-regularised. Claims registered before the run:
 P1. F(nu) = zeta(3)/(4 pi^2) - (pi/6) nu^3 - pi int_0^nu t^2/(e^{2 pi t} - 1) dt (a Bose integral at beta = 2 pi),
     equal to the direct zeta determinant at nu = 0.3, 1, 2.5.
 P2. It is minus Anninos-Denef-Law-Sun's eq. (50) (arXiv:2009.12464):
     -[pi nu^3/6 - Li_3(e^{-2 pi nu})/4 pi^2 - (nu/2 pi) Li_2 - (nu^2/2) Li_1].
 P3. dF/d(nu^2) = -(pi/4) nu coth(pi nu): Klebanov-Pufu-Safdi eq. (91) (arXiv:1105.4598).
 P4. At nu = i/2 (the leaf's own conformal scalar) the closed form gives KPS's ln2/8 - 3 zeta(3)/(16 pi^2).
 P5. The Dirac version has dF_D/d(nu^2) = (4 nu^2 + 1) pi tanh(pi nu)/(8 nu): KPS eq. (99).
"""
import mpmath as mp

mp.mp.dps = 30
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


def F_direct(v):
    v = mp.mpf(v)
    q = 1 + 1j*v
    d = (mp.diff(lambda s: mp.zeta(s - 2, q), 0) - 2j*v*mp.diff(lambda s: mp.zeta(s - 1, q), 0)
         - v**2*mp.diff(lambda s: mp.zeta(s, q), 0))
    return -mp.re(d)


F_closed = lambda v: mp.zeta(3)/(4*mp.pi**2) - mp.pi/6*v**3 - mp.pi*mp.quad(lambda t: t**2/mp.expm1(2*mp.pi*t), [0, v])


def F_adls(v):
    e = mp.exp(-2*mp.pi*v)
    return -(mp.pi*v**3/6 - mp.polylog(3, e)/(4*mp.pi**2) - v/(2*mp.pi)*mp.polylog(2, e) - v**2/2*mp.polylog(1, e))


vs = [mp.mpf(x) for x in ('0.3', '1', '2.5')]
gate("P1 closed form = direct zeta determinant", all(abs(F_closed(v) - F_direct(v)) < mp.mpf(10)**-15 for v in vs))
gate("P2 = minus ADLS eq. (50)", all(abs(F_closed(v) - F_adls(v)) < mp.mpf(10)**-20 for v in vs))
gate("P3 dF/d(nu^2) = -(pi/4) nu coth(pi nu)",
     all(abs(mp.diff(F_adls, v)/(2*v) + mp.pi/4*v*mp.coth(mp.pi*v)) < mp.mpf(10)**-15 for v in vs))
nu = mp.mpc(0, 0.5)
bose = mp.pi*mp.quad(lambda y: (1j*y)**2/mp.expm1(2*mp.pi*1j*y)*1j, [0, mp.mpf(1)/2])
Fc = mp.zeta(3)/(4*mp.pi**2) - mp.pi/6*nu**3 - bose
gate("P4 at nu = i/2: ln2/8 - 3 zeta(3)/(16 pi^2)",
     abs(mp.im(Fc)) < mp.mpf(10)**-20 and abs(mp.re(Fc) - (mp.log(2)/8 - 3*mp.zeta(3)/(16*mp.pi**2))) < mp.mpf(10)**-20)
dFD = lambda t: (mp.pi*(t**2 + mp.mpf(1)/4) - 2*mp.pi*(t**2 + mp.mpf(1)/4)/(mp.exp(2*mp.pi*t) + 1))/(2*t)
gate("P5 Dirac: dF_D/d(nu^2) = (4 nu^2 + 1) pi tanh(pi nu)/(8 nu)",
     all(abs(dFD(v) - (4*v**2 + 1)*mp.pi*mp.tanh(mp.pi*v)/(8*v)) < mp.mpf(10)**-20 for v in vs))
print("\nALL PASS" if ok else "\nSOME FAIL")
raise SystemExit(0 if ok else 1)
