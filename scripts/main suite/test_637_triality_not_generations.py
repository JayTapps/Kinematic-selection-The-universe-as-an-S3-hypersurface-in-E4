"""test_637 -- triality on T + T*E^4 does not give three generations.

Derivation §98; RETRACTIONS F33; ledger row 43. From Fable's x16 I-F (rh/, 12 November),
rewritten. test_631 P7 checked triality against the leaf's SO(4) inside G_2; the test that matters is space and the
internal group together. Claims registered before the run:
 P1. Under Spin(4)_space x Spin(4)_internal in Spin(8) the three eights are (2,2;1,1)+(1,1;2,2),
     (2,1;2,1)+(1,2;1,2) and (2,1;1,2)+(1,2;2,1): a vector of each factor; like-chirality bispinors; unlike-chirality
     bispinors. Three different things, not three copies of one.
 P2. The three characters agree on G_2's two-parameter torus and differ on generic rank-3 and rank-4 tori: a group
     acting alike on all three has rank at most 2; the Standard Model group has rank 4.
 P3. B - L = diag(1/3, 1/3, 1/3, -1) on the vector eight is {0, 0, +-2/3 (x3)} on one spinor eight and
     {+-1, +-1/3 (x3)} on the other: it does not act alike on the three.
"""
import itertools
import numpy as np

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


e = np.eye(4)
w_v = [s*e[i] for i in range(4) for s in (1, -1)]
w_s = [np.array(c)/2 for c in itertools.product((1, -1), repeat=4) if c.count(-1) % 2 == 0]
w_c = [np.array(c)/2 for c in itertools.product((1, -1), repeat=4) if c.count(-1) % 2 == 1]
su2 = lambda w: ((w[0] + w[1])/2, (w[0] - w[1])/2, (w[2] + w[3])/2, (w[2] - w[3])/2)
content = lambda ws: sorted(tuple(float(v) for v in su2(w)) for w in ws)
rep = lambda dims: sorted(itertools.product(*[[(d - 1)/2 - k for k in range(d)] for d in dims]))
gate("P1 8_v, 8_s, 8_c are a vector of each factor, like-chirality and unlike-chirality bispinors",
     content(w_v) == sorted(rep((2, 2, 1, 1)) + rep((1, 1, 2, 2)))
     and content(w_s) == sorted(rep((2, 1, 2, 1)) + rep((1, 2, 1, 2)))
     and content(w_c) == sorted(rep((2, 1, 1, 2)) + rep((1, 2, 2, 1))))
chi = lambda ws, th: float(sum(np.cos(np.dot(w, th)) for w in ws))
rng = np.random.default_rng(7)
g2 = all(abs(chi(w_v, t) - chi(w_s, t)) < 1e-12 and abs(chi(w_v, t) - chi(w_c, t)) < 1e-12
         for t in (np.array([p, q, -p - q, 0.0]) for p, q in rng.uniform(0, 6, (20, 2))))
t3, t4 = np.array([0.7, 1.9, 2.3, 0.0]), np.array([0.7, 1.9, 2.3, 1.1])
gate("P2 the characters agree on G_2's torus only: rank at most 2",
     g2 and abs(chi(w_v, t3) - chi(w_s, t3)) > 0.1 and abs(chi(w_s, t4) - chi(w_c, t4)) > 0.1)
BL = np.array([1/3, 1/3, 1/3, -1.0])
bl = lambda ws: sorted(round(float(np.dot(w, BL)), 6) for w in ws)
gate("P3 B - L acts differently on the three eights",
     bl(w_s) == sorted([0.0, 0.0] + [round(2/3, 6)]*3 + [round(-2/3, 6)]*3)
     and bl(w_c) == sorted([1.0, -1.0] + [round(1/3, 6)]*3 + [round(-1/3, 6)]*3) and bl(w_v) == bl(w_c))
print("\nALL PASS" if ok else "\nSOME FAIL")
raise SystemExit(0 if ok else 1)
