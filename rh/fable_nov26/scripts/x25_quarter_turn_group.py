"""x25 -- the group behind the turn: is the turned axis the boost axis, and what "measure + group, then OS" is here.

Setting. Canon section 46: the plane of the advance is a real 2-plane in E^4 (normal, leaf direction); i is the
quarter turn in it; the half turn is the reflection. Canon Prop. 44.1 / 4a.2c: the OS reflection is the inversion
through the reflection leaf and gives s <-> 1 - s. Canon section 54.4: the heat trace on a level is a Gaussian,
e^(-pi (n/Lambda a)^2). Level variable x = n/(Lambda a). The classical group picture (Weil's representation,
Tate's thesis; from memory) says these are one structure: the group SL(2,R) of the (x, p) phase plane.

Claims registered before the first run (15 November, night).

 Q1. The Fourier transform F f(p) = int f(x) e^(-2 pi i x p) dx is the quarter turn of the phase plane:
     F h_n = (-i)^n h_n on the oscillator states h_n(x) = H_n(sqrt(2 pi) x) e^(-pi x^2), n = 0..4.
     So F^2 is parity (the half turn, canon's reflection of the normal) and F^4 = 1 (the full turn).
 Q2. The ignition comb is fixed by the quarter turn (Poisson): sum_n f(n) = sum_n (F f)(n),
     for f(x) = e^(-pi t (x - 0.3)^2), t = 0.7. (Theta inversion is this, for t alone.)
 Q3. The quarter turn reverses the advance: for even f, with M[f](s) = int_0^oo f(x) x^(s-1) dx,
        M[F f](s) = pi^(1/2 - s) Gamma(s/2)/Gamma((1-s)/2) * M[f](1 - s),
     checked for f = x^2 e^(-pi x^2) at s = 0.3 + 2i. (Conjugating the dilation by F sends s to 1 - s.)
 Q4. The same element is the inversion: F[e^(i pi tau x^2)](p) = (-i tau)^(-1/2) e^(i pi (-1/tau) p^2), tau -> -1/tau,
     with fixed point tau = i. (tau = 0.3 + 1.1i, p = 0.4.) So "i is the quarter turn" (section 46) and "the OS
     reflection is the inversion through the reflection leaf" (Prop. 44.1) are one group element.
"""
import mpmath as mp

mp.mp.dps = 30
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


def F(f, p, L=8):
    return mp.quad(lambda x: f(x)*mp.exp(-2j*mp.pi*x*p), mp.linspace(-L, L, 65))


# ------------------------------------------------------------------ Q1
p0 = mp.mpf('0.3')
okQ1 = True
for n in range(5):
    h = lambda x, n=n: mp.hermite(n, mp.sqrt(2*mp.pi)*x)*mp.exp(-mp.pi*x*x)
    okQ1 &= abs(F(h, p0) - (-1j)**n*h(p0)) < mp.mpf(10)**-20
gate("Q1 the Fourier transform is the quarter turn: F h_n = (-i)^n h_n; half turn = parity; full turn = 1", okQ1)

# ------------------------------------------------------------------ Q2
t, c = mp.mpf('0.7'), mp.mpf('0.3')
lhs = mp.nsum(lambda n: mp.exp(-mp.pi*t*(n - c)**2), [-mp.inf, mp.inf])
rhs = mp.nsum(lambda n: mp.exp(-mp.pi*n*n/t)*mp.exp(-2j*mp.pi*c*n)/mp.sqrt(t), [-mp.inf, mp.inf])
gate("Q2 the ignition comb is fixed by the quarter turn (Poisson summation)", abs(lhs - rhs) < mp.mpf(10)**-25)

# ------------------------------------------------------------------ Q3
s = mp.mpf('0.3') + 2j
f = lambda x: x*x*mp.exp(-mp.pi*x*x)
Ff = lambda p: (1/(2*mp.pi) - p*p)*mp.exp(-mp.pi*p*p)
okFf = abs(F(f, p0) - Ff(p0)) < mp.mpf(10)**-20
# (first run: quadrature in x of x^(s-1) near 0, which oscillates without end there, was good to 1e-10 only and the
#  gate failed at 1e-12. My numerics. Now integrated in y = ln x on a fixed mesh. Claim unchanged.)
M = lambda g, z: mp.quad(lambda y: g(mp.exp(y))*mp.exp(z*y), mp.linspace(-140, 3, 287))
ratio = M(Ff, s)/M(f, 1 - s)
pred = mp.pi**(mp.mpf(1)/2 - s)*mp.gamma(s/2)/mp.gamma((1 - s)/2)
print(f"      M[Ff](s)/M[f](1-s) = {mp.nstr(ratio, 12)};  pi^(1/2-s) Gamma(s/2)/Gamma((1-s)/2) = {mp.nstr(pred, 12)}", flush=True)
gate("Q3 the quarter turn reverses the advance: s -> 1 - s, with the Gamma ratio", okFf and abs(ratio/pred - 1) < mp.mpf(10)**-12)

# ------------------------------------------------------------------ Q4
tau = mp.mpf('0.3') + 1.1j
g = lambda x: mp.exp(1j*mp.pi*tau*x*x)
p1 = mp.mpf('0.4')
val = F(g, p1, L=12)
pred4 = (-1j*tau)**(-mp.mpf(1)/2)*mp.exp(1j*mp.pi*(-1/tau)*p1*p1)
gate("Q4 the quarter turn is the inversion tau -> -1/tau, fixed point tau = i",
     abs(val - pred4) < mp.mpf(10)**-18 and abs(-1/mp.mpc(0, 1) - mp.mpc(0, 1)) < mp.mpf(10)**-25)

print("\nALL PASS" if ok else "\nSOME FAIL")
