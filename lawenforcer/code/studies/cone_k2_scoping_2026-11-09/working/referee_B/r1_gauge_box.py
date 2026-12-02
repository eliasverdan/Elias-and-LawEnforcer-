"""Referee B, check 1 (9 Nov 2026): the one-loop gauge box along an elementary X in M_{4x2}(C), X -> U X W^dagger.

Independent of working/B/b1_x_checks.py: real-field formalism (phi in R^16, real antisymmetric generators), exact
sympy arithmetic for the product and maximally entangled orientations, and a numerical check in a randomly rotated
orthonormal basis of su(4) + su(2)_R.

Normalisation (stated once): kinetic term tr[(D X)^dagger (D X)] = (1/2)|D phi|^2 with X = (phi_re + i phi_im)/sqrt(2);
canonical gauge fields; generators with tr(T_a T_b) = delta_ab/2 in the fundamental; mass matrix
M^2_ab = g_a g_b (theta_a phi).(theta_b phi); "per unit norm" = t = tr X^dagger X = 1 (|phi|^2 = 2);
gauge part of the one-loop quartic beta functional 16 pi^2 dV/dt = (3/2) tr M_V^4. With V_4 = alpha t^2 + beta q,
q = tr (X^dagger X)^2, unit norm gives alpha + beta (product, q = 1) and alpha + beta/2 (entangled, q = 1/2), so
16 pi^2 beta_beta ⊃ 2 [box(product) - box(entangled)] and 16 pi^2 beta_alpha ⊃ box(product) - 16 pi^2 beta_beta.
Calibration in the same code: the SM Higgs doublet box (3/8)[2 g^4 + (g^2 + g'^2)^2].
Run: py -3.11 -B r1_gauge_box.py > r1_gauge_box_output.txt
"""
import numpy as np
import sympy as sp

# ---------------------------------------------------------------- exact (sympy) part
g4, gR, g, gp = sp.symbols('g4 gR g gp', positive=True)


def gellmann(n):
    """Exact Hermitian generators of su(n), tr(T_a T_b) = delta_ab/2."""
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = sp.zeros(n, n)
            m[i, j] = m[j, i] = sp.Rational(1, 2)
            out.append(m)
            m = sp.zeros(n, n)
            m[i, j] = -sp.I / 2
            m[j, i] = sp.I / 2
            out.append(m)
    for k in range(1, n):
        m = sp.zeros(n, n)
        for i in range(k):
            m[i, i] = 1
        m[k, k] = -k
        out.append(m / sp.sqrt(2 * k * (k + 1)))
    return out


def realify(Lc):
    """Complex-linear map on C^N given as an N x N complex matrix acting on vec -> real 2N x 2N matrix."""
    A, B = sp.re(Lc), sp.im(Lc)
    return sp.Matrix(sp.BlockMatrix([[A, -B], [B, A]]))


def left_action(T, nrow=4, ncol=2):
    """X -> i T X on vec(X) (row-major index (I,a) -> 2I + a)."""
    return sp.kronecker_product(sp.I * T, sp.eye(ncol))


def right_action(t, nrow=4, ncol=2):
    """X -> -i X t on vec(X): (X t)_{Ia} = sum_b X_{Ib} t_{ba}, i.e. kron(1, t^T)."""
    return sp.kronecker_product(sp.eye(nrow), -sp.I * t.T)


T4 = gellmann(4)
T2 = gellmann(2)
thetas = [(g4, realify(left_action(T))) for T in T4] + [(gR, realify(right_action(t))) for t in T2]


def phi_of(Xm):
    v = sp.Matrix([Xm[i, a] for i in range(4) for a in range(2)])
    return sp.sqrt(2) * sp.Matrix.vstack(sp.re(v), sp.im(v))


def box_exact(Xm):
    phi = phi_of(Xm)
    cols = [gc * (th * phi) for gc, th in thetas]
    n = len(cols)
    M2 = sp.zeros(n, n)
    for a in range(n):
        for b in range(a, n):
            M2[a, b] = M2[b, a] = sp.expand((cols[a].T * cols[b])[0, 0])
    trM2 = sp.expand(M2.trace())
    trM4 = sp.expand(sum(M2[a, b] ** 2 for a in range(n) for b in range(n)))
    return sp.simplify(sp.Rational(3, 2) * trM4), sp.simplify(trM2)


Xp = sp.zeros(4, 2)
Xp[3, 0] = 1                                  # rank one: the nu_R line up to PS
Xe = sp.zeros(4, 2)
Xe[0, 0] = Xe[1, 1] = 1 / sp.sqrt(2)         # maximally entangled, colour-breaking
bp, tp = box_exact(Xp)
be, te = box_exact(Xe)
print("(1) EXACT GAUGE BOX PER UNIT NORM, (3/2) tr M_V^4 (sympy, real-field formalism)")
print("    product   :", sp.factor(bp), "   tr M_V^2 =", tp)
print("    entangled :", sp.factor(be), "   tr M_V^2 =", te)
diff = sp.factor(sp.expand(bp - be))
print("    product - entangled =", diff)
bb = sp.factor(sp.expand(2 * (bp - be)))
ba = sp.expand(bp - 2 * (bp - be))
print("    => 16 pi^2 beta_beta  gauge part =", bb)
print("    => 16 pi^2 beta_alpha gauge part =", ba)
print("    record PQ l.272/303/304: 99/32, 9/8, 9/8; 2.25 g4^2(g4^2-gR^2); 0.84375 g4^4 + 3.375 g4^2 gR^2 + 1.125 gR^4")
ok = (sp.expand(bp - (sp.Rational(99, 32) * g4**4 + sp.Rational(9, 8) * g4**2 * gR**2 + sp.Rational(9, 8) * gR**4)) == 0
      and sp.expand(be - (sp.Rational(63, 32) * g4**4 + sp.Rational(9, 4) * g4**2 * gR**2 + sp.Rational(9, 8) * gR**4)) == 0
      and sp.expand(bb - sp.Rational(9, 4) * g4**2 * (g4**2 - gR**2)) == 0
      and sp.expand(ba - (sp.Rational(27, 32) * g4**4 + sp.Rational(27, 8) * g4**2 * gR**2 + sp.Rational(9, 8) * gR**4)) == 0)
print("    all four match B and the record exactly:", ok)

# SM calibration in the same formalism: H doublet, SU(2) x U(1)_Y with Y = 1/2
s2 = gellmann(2)
th_sm = [(g, realify(sp.I * t)) for t in s2] + [(gp, realify(sp.I * sp.eye(2) / 2))]
H = sp.Matrix([0, 1])
phiH = sp.sqrt(2) * sp.Matrix.vstack(sp.re(H), sp.im(H))
colsH = [gc * (th * phiH) for gc, th in th_sm]
M2H = sp.Matrix(4, 4, lambda a, b: sp.expand((colsH[a].T * colsH[b])[0, 0]))
boxH = sp.factor(sp.Rational(3, 2) * sum(M2H[a, b] ** 2 for a in range(4) for b in range(4)))
print("    SM calibration: (3/2) tr M_V^4 at H^dag H = 1:", boxH, " expected (3/8)[2g^4+(g^2+gp^2)^2]:",
      sp.expand(boxH - sp.Rational(3, 8) * (2 * g**4 + (g**2 + gp**2) ** 2)) == 0)

# ---------------------------------------------------------------- numerical part: random basis, general X
rng = np.random.default_rng(91109)


def rand_basis(n):
    """Random orthonormal basis of su(n) in the trace form tr(T_a T_b) = delta_ab/2."""
    G = [np.array(sp.N(m), dtype=complex) for m in gellmann(n)]
    d = len(G)
    Q, _ = np.linalg.qr(rng.normal(size=(d, d)))
    return [sum(Q[a, b] * G[b] for b in range(d)) for a in range(d)]


def realify_np(L):
    return np.block([[L.real, -L.imag], [L.imag, L.real]])


B4 = rand_basis(4)
B2 = rand_basis(2)
for Bset in (B4, B2):
    Gm = np.array([[np.trace(A @ Bm).real for Bm in Bset] for A in Bset])
    assert np.allclose(Gm, 0.5 * np.eye(len(Bset)), atol=1e-12)
th4 = [realify_np(np.kron(1j * T, np.eye(2))) for T in B4]
th2 = [realify_np(np.kron(np.eye(4), -1j * t.T)) for t in B2]
for th in th4 + th2:
    assert np.allclose(th, -th.T, atol=1e-12)


def box_num(X, a4, aR):
    z = X.reshape(8)
    phi = np.sqrt(2.0) * np.concatenate([z.real, z.imag])
    cols = [a4 * (th @ phi) for th in th4] + [aR * (th @ phi) for th in th2]
    C = np.array(cols)
    M2 = C @ C.T
    return 1.5 * np.sum(M2 * M2), np.trace(M2)


print()
print("(2) RANDOM ROTATED BASIS, GENERAL X (unit norm): box(X) vs linear-in-delta prediction")
print("    prediction: box(X) = box_prod - 4 delta * 1.125 g4^2 (g4^2 - gR^2), delta = det(X^+X)/t^2")
worst = 0.0
for k in range(6):
    X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    X /= np.sqrt(np.trace(X.conj().T @ X).real)
    d = np.linalg.det(X.conj().T @ X).real
    for a4, aR in [(0.568090, 0.540755), (0.47, 0.61), (1.0, 0.3)]:
        bx, t2 = box_num(X, a4, aR)
        pred = (99 / 32 * a4**4 + 9 / 8 * a4**2 * aR**2 + 9 / 8 * aR**4) - 4 * d * 1.125 * a4**2 * (a4**2 - aR**2)
        worst = max(worst, abs(bx - pred))
        if k < 2:
            print(f"    delta={d:.4f} g4={a4} gR={aR}: box={bx:.12f} pred={pred:.12f} trM2={t2:.10f}"
                  f" (Schur value {15/4*a4**2+3/2*aR**2:.10f})")
print(f"    max |box - prediction| over 18 cases: {worst:.2e}")
