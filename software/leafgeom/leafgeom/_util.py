"""Small helpers shared by the modules: simplification and numerical evaluation."""
import numpy as np
import sympy as sp


def simp(expr, how="simplify"):
    """Simplify a sympy expression or matrix. `how` is 'simplify', 'cancel' or None."""
    if how is None:
        return expr
    f = {"simplify": sp.simplify, "cancel": sp.cancel, "trigsimp": sp.trigsimp}[how]
    if isinstance(expr, sp.MatrixBase):
        return expr.applyfunc(f)
    return f(expr)


def lam(coords, expr):
    """Vectorised numerical evaluator for a scalar sympy expression; constants broadcast."""
    f = sp.lambdify(coords, expr, modules="numpy")

    def g(*args):
        out = f(*args)
        shape = np.broadcast(*[np.asarray(a) for a in args]).shape
        return np.broadcast_to(np.asarray(out, dtype=complex if np.iscomplexobj(out) else float), shape).copy()

    return g


def lam_matrix(coords, M):
    """Evaluator returning an array of shape (..., r, c) for a sympy Matrix."""
    fs = [[lam(coords, M[i, j]) for j in range(M.shape[1])] for i in range(M.shape[0])]

    def g(*args):
        rows = [np.stack([f(*args) for f in row], axis=-1) for row in fs]
        return np.stack(rows, axis=-2)

    return g


def gauss_grid(domain, npts):
    """Tensor-product Gauss-Legendre nodes and weights on a box [(lo, hi), ...]."""
    nodes, weights = [], []
    for (lo, hi), n in zip(domain, npts):
        x, w = np.polynomial.legendre.leggauss(n)
        nodes.append(0.5 * (hi - lo) * x + 0.5 * (hi + lo))
        weights.append(0.5 * (hi - lo) * w)
    mesh = np.meshgrid(*nodes, indexing="ij")
    W = weights[0]
    for w in weights[1:]:
        W = np.multiply.outer(W, w)
    return mesh, W


def is_zero(expr, coords, trials=6, seed=7, tol=1e-10):
    """Zero test: symbolic first (with trig rewritten), then numeric at random points."""
    e = sp.sympify(expr)
    if e == 0:
        return True
    try:
        if sp.simplify(sp.expand_trig(e).rewrite(sp.cos)) == 0:
            return True
    except Exception:
        pass
    f = sp.lambdify(coords, e, "numpy")
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(trials):
        pt = 0.2 + 1.1 * rng.random(len(coords))
        try:
            v = complex(f(*pt))
        except (ZeroDivisionError, ValueError):
            continue
        if np.isfinite(v):
            vals.append(abs(v))
    return bool(vals) and max(vals) < tol
