#!/usr/bin/env python3
"""
test_655 -- W8'S MECHANISM IS THE CONDITIONAL WAVEFUNCTION: THE NODE IS THE PARTICLE, COLLAPSE
IS CONDITIONING ON THE ONE LEAF'S CONFIGURATION, AND THERE IS NO FUNDAMENTAL RATE, NO
SPONTANEOUS NOISE AND NO SPONTANEOUS RADIATION.

Ledger rows 26 and 124; derivation Theorem 43.1, Proposition 43.2, §43.3, §59, §70.2, §108;
cleanup list item 3 (X3).

Canon's pieces: one leaf, one configuration (Proposition 43.2); the lift is sourced configuration
by configuration, since a gravitating bundle that collapses signals (§108.3); Bohm's equations with
the bundle's worldlines as the guidance flow and its crossing density |psi|^2 the measure's
(Theorem 43.1, §59). Put together, the particle is the node and a measurement outcome is the
conditional wavefunction of the measured system given the actual configuration of the rest
(Duerr, Goldstein and Zanghi 1992).

Units hbar = 1. Pre-registered checks (written before the first run):

  P1 [exact] The node reading is forced (Gisin 1990; Polchinski 1991). Alice and Bob share
     (|up>|L> + |down>|R>)/sqrt2, Bob's mass at L or R, and Bob reads the field F of his mass at a
     probe (F_L, F_R). Field sourced by the actual configuration: Bob's <F> and <F^2> are the same
     whichever basis Alice measures in (to 1e-15). Field sourced by the bundle's |psi|^2 with
     collapse: <F^2> differs between Alice's Z and X choices by exactly (F_L - F_R)^2/4, a signal.
     So the gravitating object is the configuration: the node.

  P2 [numeric] Deterministic nodes give Born's frequencies (equivariance). A free particle in
     psi_0 = c_+ G(x; +k0) + c_- G(x; -k0), two Gaussian packets on top of each other moving apart,
     |c_+|^2 = 0.3. 4000 nodes drawn from |psi_0|^2 (seed 655) are moved by v = Im(psi'/psi) with
     no randomness; at t = 12 the packets have separated and the fraction of nodes with x > 0 is
     0.3 within 3 binomial sigma. Nodes cannot cross: the order of the 4000 nodes is the same at
     t = 0 and t = 12.
     [Re-posed after the first run, 2 December 2026. As first registered, the nodes were moved by
     fixed-step RK4 (6000 steps). The Born fraction passed (0.3005), but 4 neighbouring nodes
     swapped order, all starting within 0.004 of the dividing trajectory (x_0 = 0.837 to 0.841),
     which passes between the separating packets where |psi| is small and the flow is steep. With
     4 times the steps, 1 swap was left, and the overlap fell from 61.7 to 0.013: integration
     error, shrinking with the step. The re-posed check moves the nodes with the adaptive DOP853
     integrator at rtol = atol = 1e-11; the claim and its tolerances are unchanged.]

  P3 [exact + numeric] Effective collapse. A pointer y is coupled to the system's branch,
     H = lambda * s * p_y with s = +-1 on the two branches, so
     Psi(x, y, t) = c_+ phi_+(x) chi(y - lambda t) + c_- phi_-(x) chi(y + lambda t), chi Gaussian of
     width w. The conditional wavefunction psi_Y(x) = Psi(x, Y) at the actual pointer position Y
     has branch weights |c_+ chi(Y - lambda t)| : |c_- chi(Y + lambda t)|. For 4000 pointer nodes
     drawn from |Psi|^2 at lambda t = 8w: the empty branch's relative amplitude is below 1e-6 for
     every node more than 2w from the midpoint, the fraction within 2w of it is below 1e-3, and
     the occupied branch is + for a fraction 0.3 within 3 sigma.

  P4 [exact] No fundamental rate. The time for the empty branch's relative amplitude at the
     typical pointer node (Y at the occupied branch's centre) to fall below epsilon is
     t_c = (w/lambda) sqrt(ln(|c_-/c_+|/epsilon)) in closed form: it scales as 1/lambda and does
     not contain G, the mass or the branches' gravitational energy E_G. Checked: t_c ratios 1, 1/2,
     1/4 for lambda = 1, 2, 4 (to 1e-12), and t_c unchanged when the mass is multiplied by 10
     (E_G by 100), while Diosi-Penrose's hbar/E_G changes by 1/100.

  P5 [exact + numeric] No spontaneous noise, so no spontaneous radiation. A localisation map of
     the Diosi-Penrose/GRW type, rho(x, x') -> rho(x, x') exp(-(x - x')^2/4 r^2) at rate L, raises
     <p^2> at L/(2 r^2) (sympy, exact), so <H> rises at L/(4 m r^2): the kicks a charged particle
     radiates in the underground tests. The leaf's dynamics is the Schrodinger evolution of the
     universal wavefunction with deterministic nodes: on a 256-point grid a unitary step conserves
     <H> and <p^2> of a free packet to 1e-12 over 200 steps, and a real stationary state's nodes
     have v = 0 exactly. So the spontaneous emission rate is zero at every smearing length; the
     bound R_0 > 2.54 A constrains models with the noise term, which the leaf does not have.

  Controls (must fail):
  C1 The gravitating, collapsing bundle signals (P1's difference is nonzero).
  C2 Nodes drawn from a distribution other than |psi_0|^2 (uniform on the packets' 2-sigma core)
     miss Born's 0.3 by more than 5 binomial sigma: the measure is the theory's own.
  C3 lambda = 0: no effective collapse (both branches keep their weights at every Y).
  C4 The localisation map with L > 0 heats: <p^2> rises.

Exits 0 if every check passes, 1 otherwise.
"""

import math
import sys

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))


# ----------------------------------------------------------------------------------------------
# P1: Gisin-Polchinski on the leaf
# ----------------------------------------------------------------------------------------------
def p1():
    FL, FR = 1.7, -0.4
    up, dn = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    L, R = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    Psi = (np.kron(up, L) + np.kron(dn, R)) / math.sqrt(2)

    def alice_outcomes(basis):
        if basis == "Z":
            vecs = [up, dn]
        else:
            vecs = [(up + dn) / math.sqrt(2), (up - dn) / math.sqrt(2)]
        out = []
        for a in vecs:
            bob = np.kron(a.conj(), np.eye(2)) @ Psi  # Bob's unnormalised state
            p = float(np.vdot(bob, bob).real)
            out.append((p, bob / math.sqrt(p)))
        return out

    stats = {}
    for basis in ("Z", "X"):
        # node reading: the field is the actual mass position's; Bob's mass at L with prob |<L|bob>|^2
        m1 = m2 = 0.0
        # bundle reading: the field is sourced by Bob's |psi|^2 (mean field) after Alice's collapse
        b1 = b2 = 0.0
        for p, bob in alice_outcomes(basis):
            pL, pR = abs(bob[0]) ** 2, abs(bob[1]) ** 2
            m1 += p * (pL * FL + pR * FR)
            m2 += p * (pL * FL**2 + pR * FR**2)
            Fmean = pL * FL + pR * FR
            b1 += p * Fmean
            b2 += p * Fmean**2
        stats[basis] = (m1, m2, b1, b2)
    dnode = max(abs(stats["Z"][0] - stats["X"][0]), abs(stats["Z"][1] - stats["X"][1]))
    dbund = stats["Z"][3] - stats["X"][3]
    check("P1 the lift sourced by the actual configuration carries no signal; the node is the particle",
          dnode < 1e-15, f"node reading |d<F>|, |d<F^2>| <= {dnode:.1e}")
    check("C1 [control] a gravitating collapsing bundle signals: d<F^2> = (F_L - F_R)^2/4",
          abs(dbund - (FL - FR) ** 2 / 4) < 1e-14 and dbund > 0,
          f"d<F^2> = {dbund:.6f}, (F_L - F_R)^2/4 = {(FL - FR) ** 2 / 4:.6f}")


# ----------------------------------------------------------------------------------------------
# P2: equivariance with deterministic nodes
# ----------------------------------------------------------------------------------------------
S0, K0 = 1.0, 3.0
CP = math.sqrt(0.3)
CM = math.sqrt(0.7)


def packet(x, t, k):
    # free Gaussian, hbar = m = 1, initial width S0 at x = 0, momentum k
    a = S0**2 + 0.5j * t
    return (2 * math.pi * S0**2) ** -0.25 * (S0**2 / a) ** 0.5 * np.exp(
        -(x - k * t) ** 2 / (4 * a) + 1j * k * x - 0.5j * k * k * t)


def psi_free(x, t):
    return CP * packet(x, t, +K0) + CM * packet(x, t, -K0)


def dpsi_free(x, t):
    out = 0
    for c, k in ((CP, K0), (CM, -K0)):
        a = S0**2 + 0.5j * t
        out = out + c * packet(x, t, k) * (-(x - k * t) / (2 * a) + 1j * k)
    return out


def velocity(x, t):
    return np.imag(dpsi_free(x, t) / psi_free(x, t))


def sample_born(n, rng):
    # rejection sampling from |psi_0|^2
    xs = []
    xg = np.linspace(-8, 8, 4001)
    pmax = (np.abs(psi_free(xg, 0.0)) ** 2).max() * 1.05
    while len(xs) < n:
        x = rng.uniform(-8, 8, size=4 * n)
        u = rng.uniform(0, pmax, size=4 * n)
        keep = x[u < np.abs(psi_free(x, 0.0)) ** 2]
        xs.extend(keep.tolist())
    return np.array(xs[:n])


def evolve(x, t1):
    sol = solve_ivp(lambda t, y: velocity(y, t), (0.0, t1), x, method="DOP853",
                    rtol=1e-11, atol=1e-11)
    return sol.y[:, -1]


def p2():
    rng = np.random.default_rng(655)
    n = 4000
    x0 = np.sort(sample_born(n, rng))
    x1 = evolve(x0.copy(), 12.0)
    frac = float((x1 > 0).mean())
    sig = math.sqrt(0.3 * 0.7 / n)
    order_kept = bool(np.all(np.diff(x1) > 0))
    check("P2 deterministic nodes from |psi_0|^2 end in the + packet with Born's 0.3; nodes never cross",
          abs(frac - 0.3) < 3 * sig and order_kept,
          f"fraction {frac:.4f} (Born 0.3, sigma {sig:.4f}); order kept: {order_kept}")

    # C2: wrong initial distribution
    xu = np.sort(rng.uniform(-2 * S0, 2 * S0, size=n))
    xu1 = evolve(xu.copy(), 12.0)
    fu = float((xu1 > 0).mean())
    check("C2 [control] nodes not drawn from |psi_0|^2 miss Born's 0.3 by > 5 sigma",
          abs(fu - 0.3) > 5 * sig, f"fraction {fu:.4f}")


# ----------------------------------------------------------------------------------------------
# P3, P4: the pointer and the conditional wavefunction
# ----------------------------------------------------------------------------------------------
def chi(y, w):
    return (2 * math.pi * w * w) ** -0.25 * np.exp(-y * y / (4 * w * w))


def p3_p4():
    rng = np.random.default_rng(6550)
    w = 1.0
    n = 4000
    cp, cm = math.sqrt(0.3), math.sqrt(0.7)

    def sample_pointer(lt):
        branch = rng.random(n) < cp**2      # the system's branch is |c|^2-distributed ...
        y = rng.normal(0.0, w, size=n)      # ... and the pointer node |chi|^2-distributed about it
        return np.where(branch, y + lt, y - lt), branch

    lt = 8 * w
    Y, br = sample_pointer(lt)
    ap = np.abs(cp * chi(Y - lt, w))
    am = np.abs(cm * chi(Y + lt, w))
    occupied_plus = ap > am
    rel = np.minimum(ap, am) / np.maximum(ap, am)
    overlap = np.abs(Y) < 2 * w       # pointer between the branches
    ok_rel = bool((rel[~overlap] < 1e-6).all())
    f_overlap = float(overlap.mean())
    fplus = float(occupied_plus.mean())
    sig = math.sqrt(0.3 * 0.7 / n)
    check("P3 effective collapse: at lambda t = 8w the conditional wavefunction is one branch, "
          "with Born's frequencies",
          ok_rel and f_overlap < 1e-3 and abs(fplus - 0.3) < 3 * sig,
          f"max empty/occupied outside overlap {rel[~overlap].max():.1e}; overlap fraction "
          f"{f_overlap:.1e}; + branch {fplus:.4f}")

    # C3: no coupling, no collapse
    Y0, _ = sample_pointer(0.0)
    r0 = np.abs(cm * chi(Y0, w)) / np.abs(cp * chi(Y0, w))
    check("C3 [control] lambda = 0: both branches keep their weights at every pointer position",
          bool(np.allclose(r0, cm / cp)), f"ratio {r0.min():.6f}..{r0.max():.6f} = c_-/c_+")

    # P4: the collapse time in closed form
    lam, t, eps, ww = sp.symbols("lambda t epsilon w", positive=True)
    # typical node: Y = lambda t (centre of the + branch); empty branch's relative amplitude
    rel_expr = sp.exp(-(2 * lam * t) ** 2 / (4 * ww**2)) * sp.Symbol("r", positive=True)
    tc = sp.solve(sp.Eq(rel_expr, eps), t)[0]
    tc = sp.simplify(tc)
    r_val = cm / cp
    tc_num = [float(tc.subs({lam: L_, ww: 1, eps: 1e-6, sp.Symbol("r", positive=True): r_val}))
              for L_ in (1, 2, 4)]
    ratios = [tc_num[0] / v for v in tc_num]
    free_syms = tc.free_symbols
    no_grav = not any(str(s) in ("G", "m", "E_G") for s in free_syms)
    # Diosi-Penrose: tau_DP = hbar/E_G with E_G ~ G m^2 / R; mass x10 -> tau_DP / 100
    G, m, Rr = sp.symbols("G m R", positive=True)
    tau_dp = 1 / (G * m**2 / Rr)
    dp_ratio = sp.simplify(tau_dp.subs(m, 10 * m) / tau_dp)
    check("P4 no fundamental rate: t_c scales as 1/lambda and holds no G, mass or E_G; "
          "Diosi-Penrose's hbar/E_G would move by 1/100",
          abs(ratios[1] - 2) < 1e-12 and abs(ratios[2] - 4) < 1e-12 and no_grav
          and dp_ratio == sp.Rational(1, 100),
          f"t_c = {tc}; t_c(1):t_c(2):t_c(4) = 1:{1/ratios[1]:.3f}:{1/ratios[2]:.3f}; "
          f"symbols {sorted(map(str, free_syms))}")


# ----------------------------------------------------------------------------------------------
# P5: no noise, no heating, no radiation
# ----------------------------------------------------------------------------------------------
def p5():
    x, xp, r, L, tt = sp.symbols("x xprime r L t", positive=True)
    # <p^2> = -d^2/dx^2 rho(x, x') at x = x' ; the localisation multiplies rho by D(x - x', t)
    D = sp.exp(-L * tt * (1 - sp.exp(-(x - xp) ** 2 / (4 * r**2))))   # Poisson-averaged hits
    dp2 = sp.simplify(-sp.diff(D, x, 2).subs(xp, x))                     # added <p^2> at time t
    rate = sp.simplify(sp.diff(dp2, tt))
    ok_rate = sp.simplify(rate - L / (2 * r**2)) == 0

    # unitary step on a grid: free packet, Crank-Nicolson
    N, Lbox = 256, 40.0
    xg = np.linspace(-Lbox / 2, Lbox / 2, N, endpoint=False)
    dx = xg[1] - xg[0]
    psi = np.exp(-(xg + 3) ** 2 / 4 + 1.5j * xg)
    psi /= np.sqrt((np.abs(psi) ** 2).sum() * dx)
    lap = (np.diag(np.ones(N - 1), 1) + np.diag(np.ones(N - 1), -1) - 2 * np.eye(N))
    lap[0, -1] = lap[-1, 0] = 1
    H = -0.5 * lap / dx**2
    dt = 0.01
    A = np.eye(N) + 0.5j * dt * H
    B = np.eye(N) - 0.5j * dt * H
    U = np.linalg.solve(A, B)

    def energy(v):
        return float(np.real(np.vdot(v, H @ v)) * dx)

    e0 = energy(psi)
    p2_0 = 2 * e0
    v = psi.copy()
    for _ in range(200):
        v = U @ v
    de = abs(energy(v) - e0)
    dp2_num = abs(2 * energy(v) - p2_0)

    # a real stationary state: nodes at rest
    xs = sp.symbols("x", real=True)
    ground = sp.exp(-xs**2 / 2)                      # oscillator ground state, real
    vel = sp.simplify(sp.im(sp.diff(ground, xs) / ground))
    check("P5 no spontaneous noise: a localisation map heats at L/(2 r^2) in <p^2>; the leaf's "
          "unitary evolution conserves <H>, and a real stationary state's nodes are at rest",
          ok_rate and de < 1e-12 and dp2_num < 1e-12 and vel == 0,
          f"d<p^2>/dt = {rate}; unitary |d<H>| = {de:.1e} over 200 steps; v_ground = {vel}")

    # C4: the localisation map heats
    rho = np.outer(psi, psi.conj())
    Dm = np.exp(-(xg[:, None] - xg[None, :]) ** 2 / (4 * 1.0**2))
    rho2 = rho * Dm

    def p2_of(rho_):
        return float(np.real(np.trace(2 * H @ rho_)) * dx)
    check("C4 [control] one localisation hit raises <p^2> (by about 1/(2 r^2) at r = 1)",
          p2_of(rho2) - p2_of(rho) > 0.4,
          f"<p^2>: {p2_of(rho):.4f} -> {p2_of(rho2):.4f}")


def main():
    print("=== test_655: the conditional wavefunction ===")
    p1()
    p2()
    p3_p4()
    p5()
    n_fail = sum(1 for _, ok in RESULTS if not ok)
    print(f"\n{len(RESULTS)} checks, {len(RESULTS) - n_fail} pass, {n_fail} fail")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
