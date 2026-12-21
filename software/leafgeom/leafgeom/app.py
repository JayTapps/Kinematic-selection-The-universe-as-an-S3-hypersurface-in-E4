"""leafgeom's point-and-click front end. Start it with:  python -m leafgeom"""
import numpy as np
import sympy as sp
import streamlit as st

from leafgeom import Hypersurface, Metric, realizability, integrals, classify, physics, milnor
from leafgeom import examples as ex

FUNCS = {k: getattr(sp, k) for k in ("sin", "cos", "tan", "exp", "log", "sqrt", "sinh", "cosh", "tanh", "pi", "E")}


def parse(text, names):
    syms = {n: sp.Symbol(n, real=True) for n in names}
    return sp.parse_expr(text, local_dict={**FUNCS, **syms}), [syms[n] for n in names]


def yes(v):
    return "yes" if v else "no"


st.set_page_config(page_title="leafgeom", layout="wide")
st.title("leafgeom — hypersurfaces of Euclidean four-space")
st.caption("Give it a shape in R⁴ or just a metric; it returns curvatures, realizability, integral geometry and more.")

mode = st.sidebar.radio("What do you have?", ["A hypersurface (a shape in R⁴)", "A metric (only distances)"])

# =========================================================================================
if mode.startswith("A hypersurface"):
    choice = st.sidebar.selectbox("Hypersurface", [
        "Round sphere S³(a)", "Ellipsoid", "Tube S¹×S² (a doughnut)", "Paraboloid graph", "Flamm leaf (Schwarzschild slice)",
        "Your own: parametrisation X(u,v,w)", "Your own: graph w = f(x,y,z)", "Your own: radial graph r = R(chi,theta,phi)"])
    closed_default, hs, box = True, None, None
    try:
        if choice.startswith("Round"):
            a = st.sidebar.number_input("radius a", 0.1, 100.0, 1.0)
            hs = ex.round_sphere(a)
        elif choice == "Ellipsoid":
            vals = [st.sidebar.number_input(f"semi-axis {k}", 0.1, 100.0, d) for k, d in zip("abcd", (1.0, 1.3, 1.6, 2.0))]
            hs = ex.ellipsoid(*vals)
        elif choice.startswith("Tube"):
            R = st.sidebar.number_input("circle radius R", 0.2, 100.0, 2.0)
            rho = st.sidebar.number_input("tube radius ρ (< R)", 0.05, 50.0, 0.5)
            hs = ex.tube(R, rho)
        elif choice.startswith("Paraboloid"):
            p, q, s = [st.sidebar.number_input(f"coefficient of {v}²", -10.0, 10.0, d) for v, d in zip("xyz", (1.0, 2.0, 3.0))]
            hs, closed_default, box = ex.paraboloid(p, q, s), False, [(-1, 1)] * 3
        elif choice.startswith("Flamm"):
            M = st.sidebar.number_input("mass M", 0.1, 100.0, 1.0)
            hs, closed_default, box = ex.flamm(M), False, [(2.05 * M, 8 * M), (0.1, np.pi - 0.1), (0, 2 * np.pi)]
        elif "parametrisation" in choice:
            st.sidebar.markdown("Coordinates **u, v, w**. Use sin, cos, exp, sqrt, pi …")
            comps = [st.sidebar.text_input(f"X{k + 1}", d) for k, d in enumerate(("cos(u)", "sin(u)*cos(v)", "sin(u)*sin(v)*cos(w)", "2*sin(u)*sin(v)*sin(w)"))]
            X = [parse(c, ["u", "v", "w"])[0] for c in comps]
            hs = Hypersurface(X, [sp.Symbol(n, real=True) for n in ("u", "v", "w")], name="your hypersurface")
            box = [(st.sidebar.number_input(f"{n} from", -100.0, 100.0, lo), st.sidebar.number_input(f"{n} to", -100.0, 100.0, hi))
                   for n, lo, hi in (("u", 0.0, float(np.pi)), ("v", 0.0, float(np.pi)), ("w", 0.0, float(2 * np.pi)))]
            hs.domain = box
            hs.orient_outward([0.5 * (lo + hi) + 0.1 for lo, hi in box])
        elif "graph w" in choice:
            f, xs = parse(st.sidebar.text_input("f(x, y, z)", "x**2 + y**2 + z**2 + x*y*z"), ["x", "y", "z"])
            hs, closed_default, box = Hypersurface.graph(f, xs, name="your graph"), False, [(-1, 1)] * 3
        else:
            Rr, angs = parse(st.sidebar.text_input("R(chi, theta, phi)", "1 + 0.2*cos(chi)**2"), ["chi", "theta", "phi"])
            hs = Hypersurface.radial(Rr, angs, name="your radial graph")
            hs.orient_outward()
    except Exception as e:  # bad input
        st.error(f"Could not read the hypersurface: {e}")
        st.stop()

    names = [str(s) for s in hs.x]
    dom = getattr(hs, "domain", None) or box
    mid = [0.5 * (float(lo) + float(hi)) for lo, hi in dom]
    st.sidebar.markdown("**Look at the point**")
    pt = [st.sidebar.number_input(n, value=round(m + 0.13 * (k + 1), 3), format="%.3f") for k, (n, m) in enumerate(zip(names, mid))]
    closed = st.sidebar.checkbox("closed: integrate over the whole coordinate box", value=closed_default and hasattr(hs, "domain"))
    want_phys = st.sidebar.checkbox("physics layer (read it as a KS leaf)", value=False)
    Lam = st.sidebar.number_input("cutoff Λ (Planck units)", 0.1, 1e6, 10.0) if want_phys else None
    want_intr = st.sidebar.checkbox("also run its own metric through the realizability engine (slower)", value=False)

    st.subheader(hs.name)
    try:
        F = hs.frame(*pt)
    except Exception as e:
        st.error(f"That point is not on the hypersurface's chart: {e}")
        st.stop()
    k = np.sort(np.real(np.linalg.eigvals(F["S"])))
    sig = F["sigma"]
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("principal curvatures", ", ".join(f"{v:.4g}" for v in k))
    c2.metric("mean curvature σ₁", f"{sig[1]:.5g}")
    c3.metric("scalar curvature R = 2σ₂", f"{2 * sig[2]:.5g}")
    c4.metric("Gauss–Kronecker σ₃", f"{sig[3]:.5g}")
    st.caption("Principal curvatures are the bending rates in the three principal directions. σ₂ is intrinsic (Gauss), "
               "σ₃ = 0 marks the degenerate branch, and its integral counts the Gauss map's degree.")

    left, right = st.columns([1, 1])
    with left:
        st.markdown("**Classification** (checked at five points)")
        rng = np.random.default_rng(3)
        lo = np.array([float(a) for a, _ in dom]); hi = np.array([float(b) for _, b in dom])
        samples = lo + (0.15 + 0.7 * rng.random((5, 3))) * (hi - lo)
        cl = classify(hs, samples)
        st.table({"class": list(cl), "": [yes(v) for v in cl.values()]})
    with right:
        st.markdown("**Picture** (the first three coordinates; colour = mean curvature)")
        import matplotlib.pyplot as plt
        g = [np.linspace(float(a) + 1e-3, float(b) - 1e-3, 26) for a, b in dom]
        mesh = np.meshgrid(*g, indexing="ij")
        Fm = hs.frame(*mesh)
        P = Fm["X"].reshape(-1, 4)
        col = Fm["sigma"][..., 1].reshape(-1)
        fig = plt.figure(figsize=(5, 4.2))
        ax = fig.add_subplot(projection="3d")
        lo_c, hi_c = float(np.min(col)), float(np.max(col))
        if hi_c - lo_c < 1e-9 * max(1.0, abs(hi_c)):
            lo_c, hi_c = lo_c - 0.5, hi_c + 0.5
        sc = ax.scatter(P[:, 0], P[:, 1], P[:, 2], c=col, s=2, cmap="viridis", vmin=lo_c, vmax=hi_c)
        cb = fig.colorbar(sc, ax=ax, shrink=0.6, label="σ₁")
        cb.formatter.set_useOffset(False)
        cb.update_ticks()
        ax.set_xlabel("x₁"); ax.set_ylabel("x₂"); ax.set_zlabel("x₃")
        st.pyplot(fig)

    if closed:
        st.markdown("### Integral geometry of the closed hypersurface")
        I = integrals(hs, domain=dom)
        M = I["M_k = ∫σ_k dA"]
        a1, a2, a3, a4 = st.columns(4)
        a1.metric("3-volume ∫dA", f"{M[0]:.6g}")
        a2.metric("enclosed 4-volume", f"{I['enclosed volume']:.6g}")
        a3.metric("Gauss map degree", f"{I['Gauss map degree']:.4f}")
        a4.metric("Reilly bound on λ₁", f"{I['Reilly bound on λ1']:.5g}")
        rows = {
            "∫σ₀, ∫σ₁, ∫σ₂, ∫σ₃": ", ".join(f"{v:.6g}" for v in M),
            "quermassintegrals W₀…W₄ (Schneider)": ", ".join(f"{v:.6g}" for v in I["quermassintegrals W_k (Schneider)"]),
            "Steiner coefficients of V(t)": ", ".join(f"{v:.6g}" for v in I["Steiner coefficients of V(t)"]),
            "Alexandrov–Fenchel deficits (≥ 0 if convex; 0 if round)": ", ".join(f"{v:.4g}" for v in I["AF deficits, curvature form: M1²-3M0M2, M2²-3M1M3"]),
            "inner focal distance": f"{I['inner focal distance 1/max k']:.5g}",
            "Minkowski checks (should be ~0)": ", ".join(f"{v:.1e}" for v in I["Minkowski residuals (should be 0)"]),
        }
        st.table({"quantity": list(rows), "value": list(rows.values())})
        if want_phys:
            st.markdown("### Physics layer: read as a leaf of Kinematic Selection")
            lad = physics.ladder(M, Lam)
            cons = physics.constants(Lam)
            st.table({"quantity": list(cons) + list(lad), "value": [f"{v:.6g}" for v in list(cons.values()) + list(lad.values())]})
    if want_intr:
        with st.spinner("running its induced metric through the Gauss inversion …"):
            r = realizability(hs.metric()).at(*pt)
        st.markdown("### Its own metric, through the realizability engine")
        st.write(r)

# =========================================================================================
else:
    choice = st.sidebar.selectbox("Metric", ["Round S³", "Hyperbolic H³", "Sol", "Nil", "S²×ℝ", "H²×ℝ", "Flat ℝ³",
                                             "Berger sphere", "Schwarzschild slice", "Your own metric"])
    defaults = {"Round S³": (0.7, 1.1, 0.3), "Hyperbolic H³": (0.1, 0.2, 1.3), "Sol": (0.1, 0.2, 0.3), "Nil": (0.3, 0.2, 0.1),
                "S²×ℝ": (0.7, 0.4, 0.2), "H²×ℝ": (0.1, 1.3, 0.2), "Flat ℝ³": (0.1, 0.2, 0.3), "Berger sphere": (0.7, 0.4, 0.2),
                "Schwarzschild slice": (2.5, 1.0, 0.5), "Your own metric": (0.3, 0.4, 0.5)}
    try:
        if choice == "Round S³":
            m = ex.round_S3_metric(st.sidebar.number_input("radius", 0.1, 100.0, 1.0))
        elif choice == "Hyperbolic H³":
            m = ex.hyperbolic_metric(st.sidebar.number_input("curvature radius a", 0.1, 100.0, 1.0))
        elif choice == "Sol":
            m = ex.sol_metric()
        elif choice == "Nil":
            m = ex.nil_metric()
        elif choice == "S²×ℝ":
            m = ex.S2xR_metric()
        elif choice == "H²×ℝ":
            m = ex.H2xR_metric()
        elif choice == "Flat ℝ³":
            m = ex.flat_metric()
        elif choice == "Berger sphere":
            eps = st.sidebar.number_input("fibre squash ε (1 = round)", 0.05, 3.0, 0.5)
            m = ex.berger_metric(sp.nsimplify(eps))
        elif choice == "Schwarzschild slice":
            m = ex.schwarzschild_slice_metric(sp.nsimplify(st.sidebar.number_input("mass M", 0.1, 100.0, 1.0)))
        else:
            cn = [c.strip() for c in st.sidebar.text_input("coordinate names", "x, y, z").split(",")]
            st.sidebar.markdown("Metric components g_ij (symmetric):")
            ent = {}
            for (i, j), d in {(0, 0): "1", (0, 1): "0", (0, 2): "0", (1, 1): "exp(2*x)", (1, 2): "0", (2, 2): "1 + y**2"}.items():
                ent[(i, j)] = parse(st.sidebar.text_input(f"g{i + 1}{j + 1}", d), cn)[0]
            g = sp.Matrix(3, 3, lambda i, j: ent[(min(i, j), max(i, j))])
            m = Metric(g, [sp.Symbol(n, real=True) for n in cn])
    except Exception as e:
        st.error(f"Could not read the metric: {e}")
        st.stop()
    c = st.sidebar.number_input("ambient curvature c (0 = R⁴, 1 = S⁴, −1 = H⁴)", -5.0, 5.0, 0.0)
    names = [str(s) for s in m.x]
    st.sidebar.markdown("**Check at the point**")
    pt = [st.sidebar.number_input(n, value=float(d), format="%.3f") for n, d in zip(names, defaults[choice])]

    st.subheader(f"{choice}: is it a hypersurface?")
    with st.spinner("computing curvature and the Gauss inversion …"):
        R = realizability(m, c=sp.nsimplify(c))
        verdict, res = R.verdict([pt])
        r = res[0]
    st.success(verdict) if verdict.startswith("locally realizable") else (st.warning(verdict) if "degenerate" in verdict else st.error(verdict))
    a1, a2, a3 = st.columns(3)
    a1.metric("det M at the point", f"{r['det M']:.6g}")
    a2.metric("eigenvalues of M", ", ".join(f"{v:.4g}" for v in r["eigenvalues of M"]))
    a3.metric("branch", r["branch"].split(":")[0])
    st.caption("M = −(Einstein tensor) − c·Id. A hypersurface has M = adj(shape operator), so det M = (det S)². "
               "det M < 0: impossible. det M > 0: the shape is fixed up to sign (rigid) and the Codazzi equation decides. "
               "det M = 0: the degenerate branch, where one metric can bend in many ways. M positive definite: convex.")
    if r["det M"] > 1e-12:
        b1, b2, b3 = st.columns(3)
        b1.metric("principal curvatures it would need", ", ".join(f"{v:.4g}" for v in r["principal curvatures (candidate)"]))
        b2.metric("locally convex?", yes(r["convex"]))
        b3.metric("largest Codazzi residual", f"{r['max |Codazzi|']:.3g}")
    with st.expander("Symbolic details"):
        st.latex(r"\det\mathbb M = " + sp.latex(sp.simplify(R.detM)))
        st.write("scalar curvature:", sp.simplify(m.scalar))
        if r["det M"] > 1e-12:
            C = R.codazzi
            nz = [(i, j, k, C[i][j][k]) for i in range(3) for j in range(i + 1, 3) for k in range(3) if sp.simplify(C[i][j][k]) != 0]
            st.write("nonzero Codazzi components C_ijk = ∇_i h_jk − ∇_j h_ik:" if nz else "every Codazzi component vanishes")
            for i, j, k, v in nz[:12]:
                st.latex(f"C_{{{names[i]}{names[j]}{names[k]}}} = " + sp.latex(sp.simplify(v)))
    with st.expander("Conformal flatness and heat-kernel coefficients"):
        st.write("conformally flat (Cotton tensor = 0):", yes(m.is_conformally_flat()))
        hk = m.heat_kernel
        st.latex(r"a_1 = " + sp.latex(hk["a1"]) + r",\qquad a_2 = " + sp.latex(hk["a2"]))
    with st.expander("Lie groups: Milnor's frame"):
        l = [st.number_input(f"λ{k + 1}", -10.0, 10.0, d) for k, d in zip(range(3), (1.0, 0.0, 0.0))]
        mm = milnor(*l)
        st.write({"Ric": [str(v) for v in mm["Ric"]], "M": [str(v) for v in mm["M"]], "det M": str(mm["det M"])})
