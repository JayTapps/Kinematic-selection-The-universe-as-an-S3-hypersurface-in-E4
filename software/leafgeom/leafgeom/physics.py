"""The physics layer (off by default): a closed hypersurface of E^4 read as a leaf of
Kinematic Selection. Everything here is the framework's reading, stated as such; the maths
modules do not depend on it.

Inputs: the curvature integrals M_k = W_k of the leaf (KS's ladder, W_k = ∫σ_k dV) and the
cutoff Λ (the wall). Planck units, G = c = ħ = 1, unless Λ is given in other units.
"""
from math import pi, sqrt


def constants(Lambda):
    """Route 2 at saturation: G = 6π/Λ², σ = Λ⁴/16π², so σG² = 9/4 for every Λ."""
    G = 6 * pi / Lambda ** 2
    sigma = Lambda ** 4 / (16 * pi ** 2)
    return {"G": G, "sigma": sigma, "sigma G^2": sigma * G ** 2,
            "Ceiling–Flamm radius 1/Λ": 1 / Lambda,
            "tension's Hubble rate sqrt(8πGσ/3)": sqrt(8 * pi * G * sigma / 3)}


def ladder(M, Lambda, a=None):
    """Action per unit advance on the leaf, (Λ⁴/16π²)W0 + (Λ²/24π²)W2 (+ 31/(240a) on a round
    leaf of radius a), the energy rung E = W2/(4πG), and the tension-to-energy ratio."""
    W0, W1, W2, W3 = M
    c = constants(Lambda)
    out = {"W0 (leaf volume)": W0, "W1 (∫H)": W1, "W2 (½∫R)": W2, "W3 (2π² deg ν)": W3,
           "tension rung (Λ⁴/16π²) W0": Lambda ** 4 / (16 * pi ** 2) * W0,
           "Einstein–Hilbert rung (Λ²/24π²) W2": Lambda ** 2 / (24 * pi ** 2) * W2,
           "energy rung W2/(4πG)": W2 / (4 * pi * c["G"])}
    out["tension / energy"] = out["tension rung (Λ⁴/16π²) W0"] / out["energy rung W2/(4πG)"]
    if a is not None:
        out["Casimir term 31/(240a)"] = 31 / (240 * a)
        out["(Λa)²/2 (round-leaf value of the ratio)"] = (Lambda * a) ** 2 / 2
        out["shape modes born (ℓ ≥ 2 with ℓ(ℓ+2) ≤ (Λa)²)"] = sum(
            (l + 1) ** 2 for l in range(2, int(Lambda * a) + 2) if l * (l + 2) <= (Lambda * a) ** 2)
    return out
