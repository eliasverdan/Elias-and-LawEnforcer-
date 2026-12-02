"""Referee check for ITER_06 card I6-05 (a loop-induced (15,1,3)): the size of the one-loop coefficient.

ITER_06 estimates c13 ~ c1 c3 F/(16 pi^2) "with F an O(1) loop function", so the window (r = c13/c > 2/3) needs
c F > 32 pi^2/3 ~ 105, "about 100 times too weak".

Here: the leading-log one-loop term that the box with one heavy (15,1,1) and one heavy (1,1,3) line produces below
their mass m is the EFT running of the exchange quartic. For canonically normalised real fields phi (kinetic
tr|dH|^2 = |dphi|^2/2) and quartic V4, V4(m_R) = V4(m) - (L/32 pi^2) Tr[(d^2 V4)^2], L = ln(m/m_R). With
V4 = b|G|^2 + gamma t^2 - c1|G15|^2 - c3|G13|^2 - c13|G153|^2 - d t^2 (G = H H^+, the ITER_05 pieces), the c1 c3 cross
term is  dV4 = -(L/16 pi^2) c1 c3 Tr[h1 h3](H),  h_k the Hessians of the pieces.  So in ITER_06's notation
F = L * kappa, with kappa the (15,1,3)-equivalent of Tr[h1 h3]. This script computes Tr[h_x h_y] at the window's
competitor states (D5, E, the S-invertible decuplet, the rank-two colour T, E2, the colour-rank-4 decuplet, the spread
point) and reads kappa off the gaps that c13 enters.
Checks: Hessian against finite differences; the O(N) beta function (16 pi^2 beta = 2(N+8) lambda^2 for
V = lambda/4 (phi.phi)^2, N = 72); the G-piece normalisations (|G15|^2 = (pA - 1/4)/2 etc.).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
import time

sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np  # noqa: E402

T0 = time.time()
rng = np.random.default_rng(61818)
checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


def gellmann(n):
    mats = []
    for j in range(n):
        for k in range(j + 1, n):
            m = np.zeros((n, n), complex); m[j, k] = m[k, j] = 1; mats.append(m)
            m = np.zeros((n, n), complex); m[j, k] = -1j; m[k, j] = 1j; mats.append(m)
    for l in range(1, n):
        m = np.zeros((n, n), complex)
        m[:l, :l] = np.eye(l); m[l, l] = -l
        mats.append(m * np.sqrt(2 / (l * (l + 1))))
    return mats                                   # tr(T_a T_b) = 2 delta_ab


L4, L2 = gellmann(4), gellmann(2)
X11 = [np.eye(8, dtype=complex) / np.sqrt(8)]
X15 = [np.kron(T, np.eye(2)) / 2 for T in L4]
X13 = [np.kron(np.eye(4), s) / np.sqrt(8) for s in L2]
X153 = [np.kron(T, s) / 2 for T in L4 for s in L2]
allX = X11 + X15 + X13 + X153
gram = np.array([[np.trace(a @ b).real for b in allX] for a in allX])
check("64 Hermitian generators, orthonormal in tr(XY)", len(allX) == 64 and np.allclose(gram, np.eye(64)))

# orthonormal basis of complex symmetric 8x8 matrices
Bs = []
for i in range(8):
    for j in range(i, 8):
        m = np.zeros((8, 8), complex)
        if i == j:
            m[i, i] = 1
        else:
            m[i, j] = m[j, i] = 1 / np.sqrt(2)
        Bs.append(m)
NB = len(Bs)
Nr = 2 * NB


def H_of(phi):
    z = (phi[:NB] + 1j * phi[NB:]) / np.sqrt(2)
    return np.tensordot(z, np.array(Bs), axes=1)


def phi_of(H):
    z = np.array([np.trace(B.conj().T @ H) for B in Bs])
    return np.sqrt(2) * np.concatenate([z.real, z.imag])


def Amat(X):
    C = np.array([[np.trace(Bk.conj().T @ X @ Bl) for Bl in Bs] for Bk in Bs])
    R, I = C.real, C.imag
    return 0.5 * np.block([[R, -I], [I, R]])


A11 = [Amat(X) for X in X11]
A15 = [Amat(X) for X in X15]
A13 = [Amat(X) for X in X13]
A153 = [Amat(X) for X in X153]
phi0 = rng.normal(size=Nr)
H0 = H_of(phi0)
G0 = H0 @ H0.conj().T
ok = all(abs(phi0 @ A @ phi0 - np.trace(G0 @ X).real) < 1e-10 for A, X in zip(A15 + A13, X15 + X13))
check("Q_X(phi) = phi^T A_X phi = tr(G X)", ok)
check("canonical normalisation: tr(H^+ H) = |phi|^2 / 2", abs(np.trace(H0.conj().T @ H0).real - phi0 @ phi0 / 2) < 1e-10)


def piece(phi, As):
    return float(sum((phi @ A @ phi) ** 2 for A in As))


def hess(phi, As):
    h = np.zeros((Nr, Nr))
    for A in As:
        v = A @ phi
        h += 8 * np.outer(v, v) + 4 * (phi @ v) * A
    return h


Aall = A11 + A15 + A13 + A153
# Hessian check by finite differences on |G15|^2
f = lambda p: piece(p, A15)  # noqa: E731
hh = hess(phi0, A15)
e = 1e-4
idx = rng.choice(Nr, size=6, replace=False)
dev = 0.0
for i in idx:
    for j in idx:
        ei = np.zeros(Nr); ei[i] = e
        ej = np.zeros(Nr); ej[j] = e
        fd = (f(phi0 + ei + ej) - f(phi0 + ei - ej) - f(phi0 - ei + ej) + f(phi0 - ei - ej)) / (4 * e * e)
        dev = max(dev, abs(fd - hh[i, j]) / max(1, abs(hh[i, j])))
check("Hessian formula 8 (A phi)(A phi)^T + 4 Q A matches finite differences", dev < 1e-5, f"max rel dev {dev:.1e}")
# O(N) check: V = lambda/4 (phi.phi)^2  <=>  t^2 = (phi.phi)^2/4 = 8 Q11^2  ->  V = lambda t^2 = 8 lambda Q11^2
lam = 1.0
hO = 8 * lam * hess(phi0, A11)
trM4 = np.trace(hO @ hO)
check("O(72) control: Tr M^4 = (N + 8) lambda^2 (phi.phi)^2 for V = lambda/4 (phi.phi)^2, N = 72",
      abs(trM4 - 80 * lam ** 2 * (phi0 @ phi0) ** 2) < 1e-8 * trM4, f"ratio {trM4 / (80 * (phi0 @ phi0) ** 2):.12f}")
print("     (=> d lambda/dt = (N+8) lambda^2/(8 pi^2), the textbook 16 pi^2 beta = 2(N+8) lambda^2: normalisation right)")


# ---------------------------------------------------------------- states (t = 1)
def sym_from(vs, ws):
    H = sum(w * np.outer(v, v) for v, w in zip(vs, ws))
    return H / np.sqrt(np.trace(H @ H.conj().T).real)


def ket(a, al):
    v = np.zeros(8, complex)
    v[2 * a + al] = 1
    return v


states = {
    "D5": sym_from([ket(3, 0)], [1]),
    "E": sym_from([(ket(0, 0) + ket(1, 1)) / np.sqrt(2)], [1]),
    "S-dec": np.kron(np.outer(np.eye(4)[3], np.eye(4)[3]), np.eye(2) / np.sqrt(2)).astype(complex),
    "T": np.kron((np.outer(np.eye(4)[0], np.eye(4)[0]) + np.outer(np.eye(4)[1], np.eye(4)[1])) / np.sqrt(2),
                 np.outer([1, 0], [1, 0])).astype(complex),
    "E2": sym_from([(ket(0, 0) + ket(1, 1)) / np.sqrt(2), (ket(2, 0) + ket(3, 1)) / np.sqrt(2)], [1, 1]),
    "col4": np.kron(np.eye(4) / 2, np.outer([1, 0], [1, 0])).astype(complex),
    "spread": np.eye(8, dtype=complex) / np.sqrt(8),
}


def purities(G):
    rho = G / np.trace(G).real
    r4 = rho.reshape(4, 2, 4, 2)
    rA = np.einsum('iaja->ij', r4)
    rB = np.einsum('iaib->ab', r4)
    return np.trace(rho @ rho).real, np.trace(rA @ rA).real, np.trace(rB @ rB).real


ok = True
for name, H in states.items():
    assert np.allclose(H, H.T)
    G = H @ H.conj().T
    q, pA, pB = purities(G)
    p = phi_of(H)
    n15, n13, n153 = piece(p, A15), piece(p, A13), piece(p, A153)
    ok &= abs(np.trace(G).real - 1) < 1e-12
    ok &= abs(n15 - (pA - 0.25) / 2) < 1e-12 and abs(n13 - (pB - 0.5) / 4) < 1e-12
    ok &= abs(n153 - (q - pA / 2 - pB / 4 + 1 / 8)) < 1e-12
    print(f"    {name:7s}: (q, pA, pB) = ({q:.4f}, {pA:.4f}, {pB:.4f}); |G15|^2 {n15:.4f}, |G13|^2 {n13:.4f}, "
          f"|G153|^2 {n153:.4f}")
check("states have t = 1 and the ITER_05 piece formulas hold (|G15|^2 = (pA-1/4)/2, |G13|^2 = (pB-1/2)/4, ...)", ok)

# ---------------------------------------------------------------- Tr[h_x h_y] at the states
pieces = {"1": A11, "15": A15, "3": A13, "153": A153}
T = {}
for name, H in states.items():
    p = phi_of(H)
    hs = {k: hess(p, v) for k, v in pieces.items()}
    hs["G"] = hs["1"] + hs["15"] + hs["3"] + hs["153"]          # Hessian of |G|^2
    T[name] = {(x, y): float(np.sum(hs[x] * hs[y])) for x in hs for y in hs}

print("\n    Tr[h_x h_y] at t = 1 (x, y in: G = |G|^2, 1 = |G11|^2 = t^2/8, 15, 3, 153):")
for name in states:
    print(f"    {name:7s}: " + ", ".join(f"{x}{y} {T[name][(x, y)]:8.3f}" for (x, y) in
                                       [("G", "G"), ("G", "15"), ("G", "3"), ("15", "15"), ("3", "3"), ("15", "3")]))

# kappa: the (15,1,3)-equivalent of the cross term Tr[h15 h3]
# dW = (L/16pi^2) c1 c3 Tr[h15 h3]; a tree c13 enters (gap_S, gap_T, gap_E, Q(D5)) as c13 (3/8, 1/4, -3/8, -3/8)
x13 = {nm: T[nm][("15", "3")] for nm in states}
kS = (x13["D5"] - x13["S-dec"]) / (3 / 8)
kT = (x13["D5"] - x13["T"]) / (1 / 4)
kE = (x13["D5"] - x13["E"]) / (-3 / 8)
kB = x13["D5"] / (3 / 8)
print(f"\n    cross term Tr[h15 h3]: D5 {x13['D5']:.4f}, S-dec {x13['S-dec']:.4f}, T {x13['T']:.4f}, E {x13['E']:.4f}")
print(f"    (15,1,3)-equivalent kappa read from gap_S {kS:.3f}, gap_T {kT:.3f}, gap_E {kE:.3f}, Q(D5) {kB:.3f}")
check("kappa from the binding gap (S-decuplet, condition (ii)) is positive (the window-helping sign)", kS > 0,
      f"kappa_S = {kS:.3f}")
print(f"    => F = kappa * L with L = ln(m/m_R); at L = 1, 2, 4: F_S = {kS:.1f}, {2 * kS:.1f}, {4 * kS:.1f}")

# ---------------------------------------------------------------- the whole one-loop shift for F2 at r = 0
print("\n    Whole leading-log shift of the gaps per unit (L/32pi^2), b = 1 (couplings in units of b), tree c13 = 0:")
print("    the window needs gap_S, gap_T, gap_E > 0 and Q(D5) > 0 at once (tree, c1 = c3 = c, r = 0: impossible).")


def gaps_tree(c1, c3, c13, b=1.0, gam=0.0, d=0.0):
    gS = ((c3 + 3 * c13) / 4 - b) / 2
    gT = ((c1 + c13) / 2 - b) / 2
    gE = (2 * c1 + c3 - 3 * c13) / 8
    qD = b + gam - (3 * c1 + c3 + 3 * c13 + 8 * d) / 8
    return np.array([gS, gT, gE, qD])


def loop_shift(name_list, w):
    """dW per unit L/(32 pi^2) at each state: Tr[(sum_x w_x h_x)^2]."""
    out = {}
    for nm in name_list:
        s = 0.0
        for x, wx in w.items():
            for y, wy in w.items():
                s += wx * wy * T[nm][(x, y)]
        out[nm] = s
    return out


for c in [1.0, 2.0, 3.0, 4.0]:
    w = {"G": 1.0, "15": -c, "3": -c}
    sh = loop_shift(["D5", "S-dec", "T", "E"], w)
    dg = np.array([sh["D5"] - sh["S-dec"], sh["D5"] - sh["T"], sh["D5"] - sh["E"], -sh["D5"]])
    print(f"    c = {c:.1f}: tree (gS, gT, gE, Q(D5)) = {np.round(gaps_tree(c, c, 0), 3)}; loop shift x (L/32pi^2) = "
          f"{np.round(dg, 2)}")

print(f"\n{sum(checks)}/{len(checks)} checks passed ({time.time() - T0:.1f} s)")
