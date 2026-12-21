"""x06 -- the dent fork: the two-lift energy, polarised, is the entangling phase.

Setting. W8's Proposition 2.1 (read, not re-derived): for a difference of mass distributions d_rho,
  E_G[d_rho] = (1/8 pi G) int |grad(Phi_A - Phi_B)|^2 = (G/2) int int d_rho(x) d_rho(y)/|x - y|.
That is a quadratic form. Its bilinear form is B(d1, d2) = G int int d1(x) d2(y)/|x - y|, with
E_G[d] = B(d, d)/2.

Claims registered before the first run.

A. Two bodies, each with two possible places (L, R). If the dent is tied to where each body is, place by
   place, the four joint places carry gravitational energies -G m1 m2/d_ij, and the phase that cannot be
   removed by acting on either body alone is
       (phi_LL + phi_RR - phi_LR - phi_RL) = +(t/hbar) * B(d1, d2),
   with d_i = m_i (delta_L - delta_R): the two-lift form of W8 between the two bodies. [OS]
   (Correction recorded: this header first read "-(t/hbar) B ... minus the two-lift form". That sign was
   my slip in writing the header; the gate below was written with the correct sign, phase = -E t/hbar
   with E = -G m1 m2/d, and passed on its first run. Header corrected after the run, 11 November.)
B. If instead each body's dent is sourced by its density m|psi|^2 (half at each place), every joint place
   sees the same potential, and that combination is zero: no entanglement.
C. Numbers for the proposed experiment (Bose et al. 2017, values quoted from memory, to verify):
   m = 1e-14 kg, superposition size 250 um, centres 450 um apart, 2.5 s. The two relative phases are
   about +0.44 and -0.12 rad.
   (Checked 12 November against PRL 119, 240401: the four parameters are the paper's. The paper prints
   the phases as ~0.7 and ~-0.2. The +0.44 and -0.12 gated below are my direct evaluation of
   G m^2 t/(hbar d) with those parameters, not the paper's printed numbers. Reason for the difference
   not known. Comment only; no code changed.)
"""
import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


G, m1, m2, t, hbar = sp.symbols('G m1 m2 t hbar', positive=True)
dLL, dLR, dRL, dRR = sp.symbols('d_LL d_LR d_RL d_RR', positive=True)
dist = {('L', 'L'): dLL, ('L', 'R'): dLR, ('R', 'L'): dRL, ('R', 'R'): dRR}

# A: dent tied to the place of each body
phi = {k: -(-G*m1*m2/d)*t/hbar for k, d in dist.items()}        # phase = -E t/hbar, E = -G m1 m2/d
ent = phi[('L', 'L')] + phi[('R', 'R')] - phi[('L', 'R')] - phi[('R', 'L')]
sgn = {'L': 1, 'R': -1}
B = sum(G*(m1*sgn[i])*(m2*sgn[j])/dist[(i, j)] for i in 'LR' for j in 'LR')   # bilinear two-lift form
gate("A  the entangling phase is the two-lift form between the bodies: ent = +(t/hbar) B(d1,d2)",
     sp.simplify(ent - t/hbar*B) == 0)
# (sign note: with phase = -E t/hbar and E = -G m1 m2/d, the combination equals +(t/hbar) B)

# B: each dent sourced by half the mass at each place -> every joint place has the same energy
E_mean = -G*sum((m1/2)*(m2/2)/dist[(i, j)] for i in 'LR' for j in 'LR')
phi_mf = {k: -E_mean*t/hbar for k in dist}
ent_mf = phi_mf[('L', 'L')] + phi_mf[('R', 'R')] - phi_mf[('L', 'R')] - phi_mf[('R', 'L')]
gate("B  density-sourced dents give no entangling phase", sp.simplify(ent_mf) == 0)

# C: numbers
Gn, hb = 6.674e-11, 1.0546e-34
m, dx, d, tt = 1e-14, 250e-6, 450e-6, 2.5
ph = lambda sep: Gn*m*m*tt/(hb*sep)
p_same, p_near, p_far = ph(d), ph(d - dx), ph(d + dx)
print(f"      phases: same-side {p_same:.3f}, nearest {p_near:.3f}, farthest {p_far:.3f} rad")
print(f"      relative: nearest {p_near - p_same:+.3f}, farthest {p_far - p_same:+.3f}; "
      f"entangling combination {2*p_same - p_near - p_far:+.3f} rad")
gate("C  the relative phases are about +0.44 and -0.12 rad",
     abs((p_near - p_same) - 0.44) < 0.02 and abs((p_far - p_same) + 0.12) < 0.02)

print("\nALL PASS" if ok else "\nSOME FAIL")
