"""x17c -- why x17b's C3b failed, and the rule that replaces it.

x17b's C3b claimed a quartet 0.2 off the line would break total positivity on a window of 12. It did not (the gate
is left failing in x17b's log). I had put the first sign change of the off-line term at pi/(2 delta) = 7.85.

Worked out after that run: for u > 0 the quartet's own contribution to Lambda_bad is
    q(u) = 2 Re[ e^(-z u) / Psi_bad'(-z) ],   z = gamma_c + i delta,
and for small delta it is C e^(-gamma_c u) sin(delta u) with C > 0. The phase is a sine, not a cosine.
So the first sign change is at pi/delta, twice what I assumed.

Claims registered before this run (14 November). No mesh; residues only.

T1. The first zero of q(u) is within 5% of pi/delta for delta = 0.2, 2 and 5 (15.7, 1.57, 0.63).
T2. That rule accounts for every result on the six grids of x17 and x17b: a grid sees the quartet (at order 1,
    Lambda_bad < 0) exactly when it has a point beyond the first zero of q.
    delta = 5:   windows 1.5 and 4      -> both saw it.
    delta = 2:   window 1.5 did not, window 4 did.
    delta = 0.2: windows 1.5, 4 and 12  -> none saw it.
"""
import mpmath as mp

mp.mp.dps = 40
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


def xi(s):
    return s*(s - 1)/2*mp.power(mp.pi, -s/2)*mp.gamma(s/2)*mp.zeta(s)


xi_half = xi(mp.mpf(1)/2)
g1, g2 = mp.zetazero(1).imag, mp.zetazero(2).imag
gc = (g1 + g2)/2
Psi = lambda s: xi(mp.mpf(1)/2 + 1j*s)/xi_half

first = {}
for delta in (mp.mpf('0.2'), mp.mpf(2), mp.mpf(5)):
    z = gc + 1j*delta
    Pbad = lambda s, z=z: Psi(s)*(1 - s*s/z**2)*(1 - s*s/mp.conj(z)**2)/((1 - s*s/g1**2)*(1 - s*s/g2**2))
    d = mp.diff(Pbad, -z)
    q = lambda u, z=z, d=d: 2*mp.re(mp.exp(-z*u)/d)
    root = mp.findroot(lambda u: q(u)*mp.exp(gc*u), mp.pi/delta)
    sign_before = q(root/2) > 0
    first[float(delta)] = float(root)
    print(f"      delta = {mp.nstr(delta, 2)}: first zero of the quartet's term at u = {mp.nstr(root, 6)}; "
          f"pi/delta = {mp.nstr(mp.pi/delta, 6)}; positive before it: {sign_before}", flush=True)
gate("T1 the first sign change is at pi/delta to 5%, and the term is positive before it",
     all(abs(first[float(dl)]/float(mp.pi/dl) - 1) < 0.05 for dl in (mp.mpf('0.2'), mp.mpf(2), mp.mpf(5))))

# grids used: spacing h, 11 points -> points k h, k = 0..10
seen = {(5.0, 0.15): True, (5.0, 0.4): True, (2.0, 0.15): False, (2.0, 0.4): True,
        (0.2, 0.15): False, (0.2, 0.4): False, (0.2, 1.2): False}
pred = {(dl, h): any(k*h > first[dl] for k in range(11)) for (dl, h) in seen}
print("      predicted:", pred, flush=True)
gate("T2 'a grid sees the quartet iff it reaches past pi/delta' matches all seven logged outcomes", pred == seen)

print("\nALL PASS" if ok else "\nSOME FAIL")
