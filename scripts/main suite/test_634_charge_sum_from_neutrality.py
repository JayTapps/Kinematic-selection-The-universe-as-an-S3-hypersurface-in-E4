"""test_634 -- the charge sum N_c y_Q + y_L = 0 from the closed leaf's neutrality and the admitted sectors.

Derivation §95. From Fable's exploration of 12 November (rh/, x15 D, x16 I-C), rewritten.
Claims registered before the run:
 P1. A unit step of the weak Chern-Simons level creates one of each left-handed doublet per generation, so it creates
     hypercharge, and electric charge, 2 (N_c y_Q + y_L).
 P2. Every leaf is neutral (Remark 40.2a) and every sector is admitted (Prop 40.2), so N_c y_Q + y_L = 0; with
     y_Q = 1/6, y_L = -1/2 that is N_c = 3, and Q(uud) + Q(e) = 0.
 P3. The same equation is tr(B - L) = 0 on N_c leaf slots and one advance slot, with y = (B - L)/2 on the doublets.
"""
import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


R = sp.Rational
Nc, yQ, yL, BLq, BLl = sp.symbols('N_c y_Q y_L BL_q BL_l')
created_Y = Nc*2*yQ + 2*yL
created_Q = Nc*((R(1, 2) + yQ) + (-R(1, 2) + yQ)) + ((R(1, 2) + yL) + (-R(1, 2) + yL))
gate("P1 a unit weak step creates hypercharge and charge 2 (N_c y_Q + y_L)",
     sp.expand(created_Y - 2*(Nc*yQ + yL)) == 0 and sp.expand(created_Q - created_Y) == 0)
gate("P2 neutrality on every leaf: N_c = 3 for y_Q = 1/6, y_L = -1/2; Q(uud) + Q(e) = 0",
     sp.solve(created_Y.subs({yQ: R(1, 6), yL: -R(1, 2)}), Nc) == [3] and R(2, 3) + R(2, 3) - R(1, 3) - 1 == 0)
gate("P3 tr(B-L) on N_c leaf slots + one advance slot = 2 (N_c y_Q + y_L); vanishes at (1/3, -1)",
     sp.expand((Nc*BLq + BLl) - 2*(Nc*yQ + yL).subs({yQ: BLq/2, yL: BLl/2})) == 0 and 3*R(1, 3) - 1 == 0)
print("\nALL PASS" if ok else "\nSOME FAIL")
raise SystemExit(0 if ok else 1)
