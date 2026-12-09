"""
AUDIT 2 / BATCH 2 — KS_ift_closed_range_setup_postaudit.md, sections 4-5.

Checks, all independent of the document's route:
  C1  symbol identity  ||sigma(Cod)(xi)H||^2 = 2|xi|^2 ||H||^2  on symbol-TT
  C2  ker sigma(Cod)(xi) on the FULL symmetric space = span{xi (x) xi}, dim 1
  C3  THE DOCUMENT'S CLAIM UNDER TEST (sec 5, final para):
      "ker = span{xi(x)xi} ... it is precisely the direction that xi^a H_ak = 0
       removes. The trace-free condition alone would not suffice."
      -> tr(xi(x)xi) = |xi|^2 != 0, so trace-free ALSO removes it.
      Test injectivity of sigma(Cod) on trace-free-only tensors.
  C4  index-position arithmetic behind the sec-3 chain:
      dK_endo = h - (1/2)Lap h   but   dK_lower = 2h - (1/2)Lap h,
      differing by exactly h (lowering with the perturbed metric).

Correction lineage:
  - 2026-07-28: C4 first written with dM_endo = -1 + lam/2. WRONG: the convention
    is -Lap h = lam h, so (1/2)Lap h = -(lam/2)h and dM_endo = -1 - lam/2.
    All four C4 lines reported NO on the first run. This was an audit-script
    error, NOT a document error; the document's arithmetic is correct.
  - 2026-07-28: symbol-TT basis was built by alternating projections, returning
    dim 3 instead of 2. Rebuilt directly from an orthonormal frame of xi-perp.
"""
import numpy as np
rng = np.random.default_rng(20260728)

n = 3


def sym_traceless_transverse(xi):
    """random H: symmetric, trace-free, xi^a H_ab = 0  (symbol-TT)."""
    while True:
        A = rng.normal(size=(n, n))
        H = 0.5 * (A + A.T)
        # project out trace
        H -= np.trace(H) / n * np.eye(n)
        # project out the xi-longitudinal part, then retrace
        u = xi / np.linalg.norm(xi)
        P = np.eye(n) - np.outer(u, u)
        H = P @ H @ P
        H -= np.trace(H) / n * np.eye(n)
        H = P @ H @ P            # re-transversalise after de-tracing
        if np.linalg.norm(H) > 1e-8:
            return H


def cod_symbol(xi, H):
    """(sigma(Cod)(xi)H)_{ajk} = xi_a H_jk - xi_j H_ak"""
    return np.einsum('a,jk->ajk', xi, H) - np.einsum('j,ak->ajk', xi, H)


# ---------------- C1: the identity ----------------
err = 0.0
for _ in range(200):
    xi = rng.normal(size=n)
    H = sym_traceless_transverse(xi)
    lhs = np.sum(cod_symbol(xi, H) ** 2)
    rhs = 2 * xi @ xi * np.sum(H * H)
    err = max(err, abs(lhs - rhs) / rhs)
print(f"C1  ||sigma H||^2 = 2|xi|^2||H||^2 on symbol-TT : max rel err {err:.3e}"
      f"  -> {'PASS (identity)' if err < 1e-12 else 'FAIL'}")

# ---------------- C2 / C3: kernels, by explicit rank count ----------------
# Build sigma(Cod)(xi) as a matrix on the 6-dim space of symmetric 3x3,
# then restrict to subspaces and measure the kernel dimension.
basis = []
for i in range(n):
    for j in range(i, n):
        E = np.zeros((n, n))
        E[i, j] = E[j, i] = 1.0
        basis.append(E / np.linalg.norm(E))
basis = np.array(basis)                      # (6,3,3)


def kernel_dim(xi, sub):
    """sub: (m,3,3) orthonormal-ish basis of a subspace of symmetric tensors."""
    cols = [cod_symbol(xi, B).ravel() for B in sub]
    Mx = np.array(cols).T
    s = np.linalg.svd(Mx, compute_uv=False)
    tol = max(Mx.shape) * np.finfo(float).eps * (s[0] if len(s) else 1.0) * 100
    return int(np.sum(s < tol)), s


def orth(vs):
    """Gram-Schmidt a list of (3,3) tensors, drop near-zero."""
    out = []
    for V in vs:
        W = V.copy()
        for U in out:
            W = W - np.sum(W * U) * U
        nrm = np.linalg.norm(W)
        if nrm > 1e-10:
            out.append(W / nrm)
    return np.array(out)


xi = rng.normal(size=n)

# full symmetric space (dim 6)
k_full, s_full = kernel_dim(xi, basis)
# is xi (x) xi in the kernel?
xx = np.outer(xi, xi)
res_xx = np.linalg.norm(cod_symbol(xi, xx))

# trace-free ONLY (dim 5): project basis to trace-free, orthonormalise
tf = orth([B - np.trace(B) / n * np.eye(n) for B in basis])
k_tf, _ = kernel_dim(xi, tf)

# transverse ONLY (dim 3): xi^a H_ab = 0, trace unrestricted
u = xi / np.linalg.norm(xi)
P = np.eye(n) - np.outer(u, u)
tr_only = orth([P @ B @ P for B in basis])
k_tr, _ = kernel_dim(xi, tr_only)

# symbol-TT (dim 2)
e1 = np.linalg.svd(np.outer(u, u))[0][:, 1]
e2 = np.linalg.svd(np.outer(u, u))[0][:, 2]
tt = orth([np.outer(e1, e1) - np.outer(e2, e2),
           np.outer(e1, e2) + np.outer(e2, e1)])
k_tt, _ = kernel_dim(xi, tt)

print(f"\nC2  full symmetric space (dim {len(basis)}): ker dim = {k_full}"
      f"   ||sigma(xi(x)xi)|| = {res_xx:.3e}"
      f"  -> {'PASS ker = span{xi(x)xi}' if k_full == 1 and res_xx < 1e-12 else 'FAIL'}")
print(f"C3  trace-free ONLY   (dim {len(tf)}): ker dim = {k_tf}"
      f"  -> trace-free alone {'SUFFICES (doc sentence is FALSE)' if k_tf == 0 else 'does NOT suffice'}")
print(f"    transverse ONLY  (dim {len(tr_only)}): ker dim = {k_tr}"
      f"  -> transversality alone {'suffices' if k_tr == 0 else 'does NOT suffice'}")
print(f"    symbol-TT        (dim {len(tt)}): ker dim = {k_tt}"
      f"  -> {'PASS injective' if k_tt == 0 else 'FAIL'}")

# does the ISOMETRY survive on trace-free-only? (expected: no)
worst = 0.0
for _ in range(200):
    A = rng.normal(size=(n, n))
    H = 0.5 * (A + A.T)
    H -= np.trace(H) / n * np.eye(n)          # trace-free, NOT transverse
    lhs = np.sum(cod_symbol(xi, H) ** 2)
    rhs = 2 * xi @ xi * np.sum(H * H)
    worst = max(worst, abs(lhs - rhs) / rhs)
print(f"    isometry on trace-free-only: max rel dev {worst:.3f}"
      f"  -> {'identity FAILS there (as expected)' if worst > 1e-6 else 'unexpectedly holds'}")

# ---------------- C4: the index-position arithmetic ----------------
# On TT with -Lap h = lam h:
#   dM_endo   = -h + (1/2)Lap h            (document sec 3)
#   dK_endo   = -dM_endo = h - (1/2)Lap h  = ((-Lap+2)/2) h
#   dK_lower  = h + dK_endo = 2h - (1/2)Lap h = ((-Lap+4)/2) h   <- document's dK
#   DF        = Cod(dK_lower) - Cod(h) = Cod( ((-Lap+2)/2) h )   <- factorisation
print("\nC4  index-position arithmetic on TT (-Lap h = lam h):")
for lam in [6, 12, 20, 30]:
    dM_endo = -1 - lam / 2          # coefficient of h  (-Lap h = lam h)
    dK_endo = -dM_endo
    dK_lower = 1 + dK_endo          # lowering an index with g = gamma + h adds h
    DF = dK_lower - 1               # connection variation contributes -Cod(h)
    m_prog = (lam + 2) / 2          # programme's -m(lam) = (lam+2)/2
    ok_endo = abs(dK_endo - (lam + 2) / 2) < 1e-12
    ok_lower = abs(dK_lower - (lam + 4) / 2) < 1e-12
    ok_DF = abs(DF - m_prog) < 1e-12
    print(f"   lam={lam:3d}: dK_endo=({lam}+2)/2 {'OK' if ok_endo else 'NO'} | "
          f"dK_lower=({lam}+4)/2 {'OK' if ok_lower else 'NO'} | "
          f"DF coeff {DF:6.1f} vs programme {m_prog:6.1f} {'OK' if ok_DF else 'NO'}")
print("   => dK_endo and dK_lower differ by exactly h. Both appear in sec 3 under\n"
      "      the same glyph; 'dK = -dM' is true only for the ENDOMORPHISM, while\n"
      "      'dK = ((-Lap+4)/2)h' is the LOWER-INDEX tensor. Result unaffected.")
