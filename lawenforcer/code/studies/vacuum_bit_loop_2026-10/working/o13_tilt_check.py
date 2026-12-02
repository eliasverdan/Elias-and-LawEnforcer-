"""O13 (vacuum-bit loop, iteration 4), part 3, added after the referee (referee_iter04.txt M2): which combination of the
three su(8)-adjoint couplings decides product against entangled inside the rank-one U(8) orbit. Post-hoc check, exact
algebra plus numerical minimisation; written independently of o13_atlas_lib.py and of the referee's scripts.

Set-up (G_o13_groundwork.txt B.3-B.8; referee M2). Linear arena H in Sym^2(C^8), C^8 = C^4 (colour, lepton index 3)
(x) C^2 (SU(2)_R), index p = 2I + a. G = H H^dagger; t = tr G, q = tr G^2. The traceless part of G splits under
SU(4) x SU(2)_R into G_(15,1) + G_(1,3) + G_(15,3) (the su(8) adjoint 63). Heavy real fields coupled linearly to these
three pieces give, at tree level, -sum_A c_A |G_A|^2. With the spectral single trace the potential is
    V = -2 c2 t + 2 c4 q - c1 |G_(15,1)|^2 - c3 |G_(1,3)|^2 - c13 |G_(15,3)|^2      (gamma = 0).
Claims checked:
 T1 |G_(15,1)|^2 + |G_(1,3)|^2 + |G_(15,3)|^2 = q - t^2/8 for every H (so equal couplings c give -c (q - t^2/8)).
 T2 on rank-one H = h h^T, |h| = 1, h = vec M with Schmidt values (x, y), delta = x^2 y^2:
    |G_(15,1)|^2 = (3/4 - 2 delta)/2, |G_(1,3)|^2 = (1/2 - 2 delta)/4, |G_(15,3)|^2 = 3/8 + (3/2) delta,
    and the sextet norm ||S||^2 = ||P_(6,1,1) H||^2 = delta.
 T3 hence on the rank-one orbit the exchange is const + eta_eff ||S||^2, eta_eff = c1 + c3/2 - (3/2) c13 [A]:
    the eta sign of RA Thm 10.2 (product vs entangled inside the rank-one U(8) orbit) is the sign of eta_eff.
 T4 global minimisation near the U(8) point (c = 1.07 x 2c4, inside b < c < 8b/7, b = 2 c4): with
    (c1, c3, c13) = c (1 + e, 1 + e, 1 - e), every global minimum is product (delta = 0, the D5 orbit) for e > 0 and
    maximally entangled (delta = 1/4) for e < 0, with depth -c2^2 / v, v the fixed-norm value at that point.
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(SR, 'scripts', '_deps'))
import numpy as np                      # noqa: E402
from scipy.optimize import minimize     # noqa: E402

rng = np.random.default_rng(20261017)
checks = []
T0 = time.time()


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


def as4(G):
    return G.reshape(4, 2, 4, 2)          # G[I, a, J, b] = G[2I + a, 2J + b]


def pieces(G):
    """Orthogonal PS pieces of a Hermitian 8x8 G: (1,1), (15,1), (1,3), (15,3)."""
    G4 = as4(G)
    t = np.trace(G).real
    A = np.einsum('iaja->ij', G4)         # partial trace over SU(2)_R
    B = np.einsum('iaib->ab', G4)         # partial trace over colour
    A0 = A - t / 4 * np.eye(4)
    B0 = B - t / 2 * np.eye(2)
    G11 = t / 8 * np.eye(8)
    G151 = np.kron(A0, np.eye(2)) / 2
    G13 = np.kron(np.eye(4), B0) / 4
    G153 = G - G11 - G151 - G13
    return G11, G151, G13, G153


def n2(X):
    return float(np.real(np.vdot(X, X)))


def sextet(H):
    H4 = as4(H)                           # antisymmetric in (I, J) and in (a, b); H symmetric
    S4 = 0.5 * (H4 - H4.transpose(2, 1, 0, 3))
    return S4.reshape(8, 8)


def rand_sym():
    M = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    return M + M.T


# T1: the identity for general H, and orthogonality of the pieces
worst1, worst_orth = 0.0, 0.0
for _ in range(50):
    H = rand_sym()
    H /= np.linalg.norm(H)
    G = H @ H.conj().T
    t, q = np.trace(G).real, np.trace(G @ G).real
    P = pieces(G)
    worst1 = max(worst1, abs(n2(P[1]) + n2(P[2]) + n2(P[3]) - (q - t ** 2 / 8)))
    for i in range(4):
        for j in range(i + 1, 4):
            worst_orth = max(worst_orth, abs(np.vdot(P[i], P[j])))
check("T1 |G_(15,1)|^2 + |G_(1,3)|^2 + |G_(15,3)|^2 = q - t^2/8 for general H; the pieces are orthogonal",
      worst1 < 1e-12 and worst_orth < 1e-12, f"{worst1:.1e}, {worst_orth:.1e}")


def rank_one(x, y):
    U, _ = np.linalg.qr(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))
    V, _ = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))
    M = x * np.outer(U[:, 0], V[:, 0]) + y * np.outer(U[:, 1], V[:, 1])
    h = M.reshape(8)                      # h[2I + a] = M[I, a]
    return np.outer(h, h)


worst2 = 0.0
for _ in range(60):
    th = rng.uniform(0, np.pi / 2)
    x, y = np.cos(th), np.sin(th)
    d = x ** 2 * y ** 2
    H = rank_one(x, y)
    G = H @ H.conj().T
    _, G151, G13, G153 = pieces(G)
    pred = ((0.75 - 2 * d) / 2, (0.5 - 2 * d) / 4, 0.375 + 1.5 * d, d)
    got = (n2(G151), n2(G13), n2(G153), n2(sextet(H)))
    worst2 = max(worst2, max(abs(a - b) for a, b in zip(pred, got)))
check("T2 on rank-one h h^T: (3/4 - 2d)/2, (1/2 - 2d)/4, 3/8 + 3d/2 and ||S||^2 = d", worst2 < 1e-12, f"{worst2:.1e}")

worst3 = 0.0
for _ in range(30):
    c1, c3, c13 = rng.uniform(0.5, 1.5, size=3)
    vals = []
    for th in np.linspace(0, np.pi / 4, 7):
        H = rank_one(np.cos(th), np.sin(th))
        _, G151, G13, G153 = pieces(H @ H.conj().T)
        vals.append((n2(sextet(H)), -(c1 * n2(G151) + c3 * n2(G13) + c13 * n2(G153))))
    S2, E = np.array(vals).T
    slope = np.polyfit(S2, E, 1)[0]
    worst3 = max(worst3, abs(slope - (c1 + c3 / 2 - 1.5 * c13)))
check("T3 on the rank-one orbit the exchange is const + eta_eff ||S||^2, eta_eff = c1 + c3/2 - (3/2) c13", worst3 < 1e-10,
      f"{worst3:.1e}")

# T4: global minimisation of V (units 2 c4 = 1, c2 = 1, gamma = 0)
C2, C4X2 = 1.0, 1.0


def make_V(c1, c3, c13):
    def V_and_grad(z):
        S = (z[:64] + 1j * z[64:]).reshape(8, 8)
        H = S + S.T
        G = H @ H.conj().T
        _, G151, G13, G153 = pieces(G)
        t = np.trace(G).real
        q = np.trace(G @ G).real
        V = -2 * C2 * t + C4X2 * q - c1 * n2(G151) - c3 * n2(G13) - c13 * n2(G153)
        KG = c1 * G151 + c3 * G13 + c13 * G153        # the pieces are orthogonal projections of G
        W = -2 * C2 * np.eye(8) + 2 * C4X2 * G - 2 * KG
        Z = H.conj().T @ W
        Zs = Z + Z.T
        g = np.concatenate([2 * Zs.real.reshape(64), -2 * Zs.imag.reshape(64)])
        return V, g
    return V_and_grad


f = make_V(1.1, 1.0, 0.9)
z0 = rng.normal(size=128) * 0.3
_, g0 = f(z0)
dz = rng.normal(size=128)
h = 1e-6
fd = (f(z0 + h * dz)[0] - f(z0 - h * dz)[0]) / (2 * h)
check("T4a analytic gradient against central differences", abs(fd - g0 @ dz) < 1e-6 * max(1, abs(fd)),
      f"{fd:.8f} vs {g0 @ dz:.8f}")


def analyse(z):
    S = (z[:64] + 1j * z[64:]).reshape(8, 8)
    H = S + S.T
    G = H @ H.conj().T
    t, q = np.trace(G).real, np.trace(G @ G).real
    w, U = np.linalg.eigh(G)
    hvec = U[:, -1]
    sv = np.linalg.svd(hvec.reshape(4, 2), compute_uv=False)
    d = (sv[0] * sv[1]) ** 2 / (sv[0] ** 2 + sv[1] ** 2) ** 2
    return t, q / t ** 2, d


c = 1.07
print(f"\nglobal minimisation at c = {c} x 2c4 (window 1 < c < 8/7), gamma = 0; couplings c (1 + e, 1 + e, 1 - e)")
print("   e       eta_eff    V_min (all starts)          rank-one q/t^2      delta at the minima     predicted V_min")
ok4 = True
for e in (+0.02, +0.005, -0.005, -0.02):
    c1, c3, c13 = c * (1 + e), c * (1 + e), c * (1 - e)
    eta = c1 + c3 / 2 - 1.5 * c13
    fV = make_V(c1, c3, c13)
    res = []
    for k in range(40):
        z0 = rng.normal(size=128) * 0.5
        r = minimize(fV, z0, jac=True, method='L-BFGS-B', options={'maxiter': 3000, 'gtol': 1e-10})
        res.append((r.fun, *analyse(r.x)))
    res = np.array(res)
    Vmin = res[:, 0].min()
    glob = res[np.abs(res[:, 0] - Vmin) < 1e-6 * abs(Vmin)]
    d_target = 0.0 if eta > 0 else 0.25
    v = C4X2 - (c1 * (0.375 - d_target) + c3 * (0.125 - d_target / 2) + c13 * (0.375 + 1.5 * d_target))
    Vpred = -C2 ** 2 / v
    print(f"   {e:+.3f}  {eta:+.5f}   {Vmin:12.6f} ({len(glob)}/40 global)   [{glob[:, 2].min():.6f}, {glob[:, 2].max():.6f}]"
          f"   [{glob[:, 3].min():.6f}, {glob[:, 3].max():.6f}]   {Vpred:12.6f}")
    ok4 &= (abs(glob[:, 3] - d_target).max() < 1e-4 and abs(Vmin - Vpred) < 1e-6 * abs(Vpred)
            and abs(glob[:, 2] - 1).max() < 1e-6 and len(glob) >= 20)
check("T4b every global minimum is product (delta = 0) for eta_eff > 0 and maximally entangled (delta = 1/4) for "
      "eta_eff < 0, on the rank-one orbit, at the predicted depth", ok4)
print(f"\n{sum(checks)}/{len(checks)} checks passed  ({time.time() - T0:.0f} s)")
