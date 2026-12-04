"""Test PT-H, step 1: the algebra (protocol ../PROTOCOL_PTH.txt). No data."""
import numpy as np
rng = np.random.default_rng(2026111605)
def sym(): a = rng.normal(size=(3, 3)); return a + a.T
def asy(): a = rng.normal(size=(3, 3)); return a - a.T
def jarl(Mu, Md):
    Hu, Hd = Mu @ Mu.conj().T, Md @ Md.conj().T
    return np.linalg.det(Hu @ Hd - Hd @ Hu).imag
def wrap(x): return (x + np.pi / 2) % np.pi - np.pi / 2          # distance to {0, pi}

d1 = h1 = a1 = 0.0
for _ in range(20000):
    S, A, t = sym(), asy(), rng.normal()
    d1 = max(d1, abs(np.linalg.det(S + t * A) - np.linalg.det(S - t * A)) / (abs(np.linalg.det(S + t * A)) + 1e-300))
    M = S + 1j * t * A
    h1 = max(h1, np.abs(M - M.conj().T).max())
    a1 = max(a1, abs(wrap(np.angle(np.linalg.det(M)))))
print(f"1a  det(S+tA) even in t: max rel diff {d1:.1e}; S + i t A Hermitian: {h1:.1e}; |arg det| mod pi: {a1:.1e}")

a2, jmin, jmed = 0.0, np.inf, []
for _ in range(20000):
    H, F, G = sym(), sym(), asy()
    r, s, tu, tau = rng.normal(size=4)
    Md = H + F + 1j * tau * G
    Mu = r * (H + s * F + 1j * tu * tau * G)
    a2 = max(a2, abs(wrap(np.angle(np.linalg.det(Mu) * np.linalg.det(Md)))))
    j = abs(jarl(Mu, Md)) / (np.linalg.norm(Mu) ** 6 * np.linalg.norm(Md) ** 6)
    jmed.append(j); jmin = min(jmin, j)
print(f"1b  Hermitian pair: |arg det(Mu Md)| mod pi max {a2:.1e}; normalised |Jarlskog| median {np.median(jmed):.2e}, "
      f"min {jmin:.1e} (nonzero generically)")

# 1c: one symmetry type. M = S1 + e^{i p} S2. arg det independent of the Yukawa values only if p = 0 or pi.
ps = np.linspace(0, np.pi, 181)
spread = []
for p in ps:
    vals = []
    for _ in range(400):
        S1, S2 = sym(), sym()
        vals.append(wrap(np.angle(np.linalg.det(S1 + np.exp(1j * p) * S2))))
    spread.append(np.std(vals))
spread = np.array(spread)
flat = ps[spread < 1e-9]
print(f"1c  one type, M = S1 + e^(ip) S2: phases at which arg det (mod pi) does not depend on S1, S2: "
      f"{np.round(flat, 4).tolist()} (of 181 values in [0, pi]); spread at p = pi/2: {spread[90]:.2f} rad")
jz = []
for _ in range(2000):
    S1, S2, S3, S4 = sym(), sym(), sym(), sym()
    jz.append(abs(jarl(S1 + S2, S3 + S4)) / (np.linalg.norm(S1 + S2) ** 6 * np.linalg.norm(S3 + S4) ** 6))
print(f"    at relatively real VEVs both matrices are real: normalised |Jarlskog| max {max(jz):.1e}")
# the mixed-type case for comparison: M = S + e^{ip} A
spread2 = []
for p in ps:
    vals = [wrap(np.angle(np.linalg.det(sym() + np.exp(1j * p) * asy()))) for _ in range(400)]
    spread2.append(np.std(vals))
spread2 = np.array(spread2)
print(f"    two types, M = S + e^(ip) A: Yukawa-independent at p = {np.round(ps[spread2 < 1e-9], 4).tolist()}")
