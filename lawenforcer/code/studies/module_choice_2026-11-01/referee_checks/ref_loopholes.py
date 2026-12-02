"""ref_loopholes.py -- referee checks of the loopholes of REFEREE_BRIEF item 5 (a), (b), (d).

Own construction, the same as ref_independent.py (copied from the referee's own script; nothing from working/):
  K_F lifted to A_PS ([Finite] eq:finite-representation, eq:finite-J-gamma) and the Cartan carrier
  ([Finite] eq:pi-blocks, eq:JGamma-abstract); A_SM = iota(C + H + M_3(C)) ([Finite] eq:embedding).
(a) A_SM-level gradings on the CC bimodule: gamma_F with the e_R pair flipped. Valid KO-six grading for A_SM?
    Quark Yukawa? Hypercharge anomalies of {gamma = +1}?
(b) Fluctuations by A_PS (beyond first order, CCvS 2013) of a vacuum D in F_SM: do one-forms pi(a)[D, pi(b)], their
    J-images, or the second-order terms pi^o(a)[A, pi^o(b)] reach the quark doublet-singlet block?
(d) Two families with a family-dependent support split (one CC family, one Cartan family, the same A_PS): first-order
    quark doublet -> singlet maps for A_SM, complex, with no grading/J/Hermiticity condition; generic rank.
Run:  python ref_loopholes.py > ref_loopholes_output.txt
"""
import time

import numpy as np

rng = np.random.default_rng(31337)
I2, I3, I4 = (np.eye(k, dtype=complex) for k in (2, 3, 4))
Z2, Z3, Z4 = (np.zeros((k, k), complex) for k in (2, 3, 4))
T0 = time.time()


def say(*a):
    print(*a, flush=True)


def quat(a, b):
    return np.array([[a, b], [-np.conj(b), np.conj(a)]], dtype=complex)


def Emat(n, i, j):
    M = np.zeros((n, n), complex)
    M[i, j] = 1.0
    return M


def bdiag(*Bs):
    n = sum(B.shape[0] for B in Bs)
    M = np.zeros((n, n), complex)
    o = 0
    for B in Bs:
        k = B.shape[0]
        M[o:o + k, o:o + k] = B
        o += k
    return M


def mx(A):
    return float(np.max(np.abs(A))) if np.size(A) else 0.0


QB = [quat(1, 0), quat(1j, 0), quat(0, 1), quat(0, 1j)]
APS = ([(Emat(4, i, j), Z2, Z2) for i in range(4) for j in range(4)]
       + [(1j * Emat(4, i, j), Z2, Z2) for i in range(4) for j in range(4)]
       + [(Z4, q, Z2) for q in QB] + [(Z4, Z2, q) for q in QB])


def iota(lam, q, m3):
    m = np.zeros((4, 4), complex)
    m[:3, :3] = m3
    m[3, 3] = lam
    return (m, q, np.diag([lam, np.conj(lam)]))


ASM = ([iota(1, Z2, Z3), iota(1j, Z2, Z3)] + [iota(0, q, Z3) for q in QB]
       + [iota(0, Z2, Emat(3, i, j)) for i in range(3) for j in range(3)]
       + [iota(0, Z2, 1j * Emat(3, i, j)) for i in range(3) for j in range(3)])
e3, eH = iota(0, Z2, I3), iota(0, I2, Z3)


def swapU(nfam):
    n = 32 * nfam
    U = np.zeros((n, n))
    for f in range(nfam):
        for k in range(4):
            kk = (k + 2) % 4
            U[32 * f + 8 * kk:32 * f + 8 * kk + 8, 32 * f + 8 * k:32 * f + 8 * k + 8] = np.eye(8)
    return U


def pi_KF(a):
    m, qL, qR = a
    return bdiag(np.kron(qL, I4), np.kron(qR, I4), np.kron(I2, m), np.kron(I2, m))


def pi_CA(a):
    m, qL, qR = a
    return bdiag(np.kron(m, I2), np.kron(np.conj(m), I2), np.kron(I4, np.conj(qL)), np.kron(I4, np.conj(qR)))


class Car:
    def __init__(self, pis, g=None):
        self.pis = pis
        self.n = 32 * len(pis)
        self.U = swapU(len(pis))
        self.g = g

    def pi(self, a):
        return bdiag(*[p(a) for p in self.pis])

    def J(self, X):
        return self.U @ np.conj(X) @ self.U.T

    def opp(self, X):
        return self.J(X.conj().T)

    def proj(self):
        E = np.eye(self.n, dtype=complex)
        p3, pH = self.pi(e3), self.pi(eH)
        P3 = p3 + self.opp(p3) - p3 @ self.opp(p3)
        Pd = pH + self.opp(pH) - pH @ self.opp(pH)
        return P3, Pd, E


def vR(X):
    return np.concatenate([X.real.ravel(), X.imag.ravel()])


def mR(v, n):
    h = v.size // 2
    return (v[:h] + 1j * v[h:]).reshape(n, n)


def real_rank(mats, tol=1e-9):
    if len(mats) == 0:
        return 0
    A = np.array([vR(m) for m in mats])
    s = np.linalg.svd(A, compute_uv=False)
    return 0 if s[0] < 1e-12 else int(np.sum(s > tol * s[0]))


def kinematic_basis(car):
    n, g = car.n, car.g
    d = np.real(np.diag(g))
    Pp, Mm = np.where(d > 0)[0], np.where(d < 0)[0]
    gens = []
    for i in Mm:
        for j in Pp:
            for ph in (1.0, 1j):
                B = np.zeros((n, n), complex)
                B[i, j] = ph
                gens.append(B + B.conj().T)
    cons = np.array([vR(car.J(D) - D) for D in gens]).T
    u, s, vt = np.linalg.svd(cons, full_matrices=False)
    r = int(np.sum(s > 1e-10 * s[0]))
    Nc = vt[r:].T
    basis = np.einsum('km,kij->mij', Nc, np.array(gens))
    Q, _ = np.linalg.qr(np.array([vR(D) for D in basis]).T)
    return np.array([mR(Q[:, k], n) for k in range(Q.shape[1])])


def first_order(car, Dbasis, alg):
    pis = [car.pi(x) for x in alg]
    opps = [car.opp(p) for p in pis]
    K = len(Dbasis)
    G = np.zeros((K, K))
    for a in pis:
        C = Dbasis @ a - a @ Dbasis
        Ms = np.concatenate([(C @ bo - bo @ C).reshape(K, -1) for bo in opps], axis=1)
        G += (Ms.conj() @ Ms.T).real
    w, V = np.linalg.eigh((G + G.T) / 2)
    r0 = int(np.sum(w < 1e-9 * w[-1]))
    gap = w[r0] / max(w[r0 - 1], 1e-300) if r0 else np.inf
    return np.einsum('km,kij->mij', V[:, :r0], Dbasis), gap


def sgn(*s):
    return np.diag(np.concatenate([np.full(8, x) for x in s])).astype(complex)


# ================================================================== (a) A_SM-level gradings on the CC bimodule
say('=== (a) an A_SM-level grading on the CC bimodule: gamma_F with the e_R pair flipped ===')
gF = sgn(1, -1, -1, 1)                  # K_F gamma_F on (PL, PR, AL, AR)
iE_PR = 8 + 1 * 4 + 3                   # PR = C^2 (x) C^4: weak index 1 (conj lambda), colour 3: e_R
iE_AR = 24 + 1 * 4 + 3                  # its J-image in AR
iN_PR, iN_AR = 8 + 3, 24 + 3            # nu_R and its J-image
g_e = gF.copy()
g_e[iE_PR, iE_PR] *= -1
g_e[iE_AR, iE_AR] *= -1
g_n = gF.copy()
g_n[iN_PR, iN_PR] *= -1
g_n[iN_AR, iN_AR] *= -1
car = Car([pi_KF])
for tag, g in (('gamma_F', gF), ('gamma_F, e_R pair flipped', g_e), ('gamma_F, nu_R pair flipped', g_n)):
    car.g = g
    jodd = mx(car.J(g) + g)
    invol = mx(g @ g - np.eye(32))
    c_sm = max(mx(g @ car.pi(x) - car.pi(x) @ g) for x in ASM)
    c_ps = max(mx(g @ car.pi(x) - car.pi(x) @ g) for x in APS)
    kin = kinematic_basis(car)
    F, gap = first_order(car, kin, ASM)
    P3, Pd, E = car.proj()
    Yq = real_rank([P3 @ (E - Pd) @ D @ Pd @ P3 for D in F])
    Yl = real_rank([(E - P3) @ (E - Pd) @ D @ Pd @ (E - P3) for D in F])
    # hypercharge Y = i (pi - pi^o)(X_Y), X_Y = (i(B-L)/2, 0, i diag(-1/2, 1/2)); nu_R has Y = 0
    XY = (1j * np.diag([1 / 6, 1 / 6, 1 / 6, -1 / 2]), Z2, 1j * np.diag([-0.5, 0.5]))
    Yop = 1j * (car.pi(XY) - car.opp(car.pi(XY)))
    Pp = (np.eye(32) + g) / 2
    y = np.real(np.diag(Yop))
    w = np.real(np.diag(Pp))
    a3 = float(np.sum(w * y ** 3))
    a1 = float(np.sum(w * y))
    # SU(2)^2 U(1): doublet entries are P_d; weight sum of Y over {gamma=+1} doublets (per doublet component)
    a21 = float(np.sum(w * y * np.real(np.diag(Pd))) / 2)
    say(f'  {tag:28s}: J-odd {jodd:.0e}, involution {invol:.0e}, [g, pi(A_SM)] {c_sm:.0e}, [g, pi(A_PS)] {c_ps:.1e}; '
        f'dim_R F_SM = {len(F)} (gap {gap:.1e}); Y_q = {Yq}, Y_l = {Yl}; over {{gamma=+1}}: sum Y^3 = {a3:+.3f}, '
        f'sum Y = {a1:+.3f}, SU(2)^2-U(1) = {a21:+.3f}')
say('  (Y on {gamma_F=+1}: Q_L 1/6, L_L -1/2, ubar -2/3, dbar 1/3, nubar 0, ebar 1 -> all anomalies 0.)')

# ================================================================== (b) fluctuations by A_PS
say('\n=== (b) fluctuations by A_PS of a generic vacuum D in F_SM ===')
CARS = {'K_F (CC, gamma_F)': (pi_KF, sgn(1, -1, -1, 1)),
        'Cartan carrier (Gamma)': (pi_CA, sgn(1, -1, -1, 1)),
        'Cartan bimodule, RS gamma_F': (pi_CA, sgn(1, 1, -1, -1)),
        'CC bimodule, colour grading': (pi_KF, sgn(1, 1, -1, -1))}
for tag, (p, g) in CARS.items():
    car = Car([p], g)
    kin = kinematic_basis(car)
    F, gap = first_order(car, kin, ASM)
    D = np.einsum('k,kij->ij', rng.normal(size=len(F)), F)
    P3, Pd, E = car.proj()
    Q = lambda X: P3 @ (E - Pd) @ X @ Pd @ P3          # quark doublet -> quark singlet block
    pisP = [car.pi(x) for x in APS]
    oppP = [car.opp(x) for x in pisP]
    one = [pa @ (D @ pb - pb @ D) for pa in pisP for pb in pisP]          # pi(a)[D, pi(b)], basis pairs
    r1 = real_rank([Q(X) for X in one] + [1j * Q(X) for X in one])        # complex span of quark blocks
    oneJ = [car.J(X) for X in one]
    r1J = real_rank([Q(X) for X in oneJ] + [1j * Q(X) for X in oneJ])
    # second order: pi^o(a)[A, pi^o(b)] with A = random elements of the first-order span (+ J-image)
    two = []
    for _ in range(300):
        A1 = sum(c * X for c, X in zip(rng.normal(size=40), [one[k] for k in rng.choice(len(one), 40)]))
        A1 = A1 + car.J(A1)
        ao, bo = oppP[rng.integers(40)], oppP[rng.integers(40)]
        two.append(ao @ (A1 @ bo - bo @ A1))
    r2 = real_rank([Q(X) for X in two] + [1j * Q(X) for X in two])
    say(f'  {tag:28s}: |quark block of D| = {mx(Q(D)):.1e}; complex rank of quark blocks: first-order one-forms '
        f'{r1 // 2 if r1 % 2 == 0 else r1 / 2}, their J-images {r1J // 2 if r1J % 2 == 0 else r1J / 2}, '
        f'second-order terms (300 random) {r2 // 2 if r2 % 2 == 0 else r2 / 2}')

# ================================================================== (d) two families with different supports
say('\n=== (d) two families, family-dependent support split: quark doublet -> singlet first-order maps ===')


def quark_block_solve(car, npairs=12):
    P3, Pd, E = car.proj()
    n = car.n
    dq = np.where(np.real(np.diag(Pd @ P3)) > 0.5)[0]
    sq = np.where(np.real(np.diag((E - Pd) @ P3)) > 0.5)[0]
    assert np.allclose(Pd @ P3, np.diag(np.diag(Pd @ P3))) and np.allclose(P3, np.diag(np.diag(P3)))
    S = np.eye(n)[:, sq]
    Dq = np.eye(n)[:, dq]
    pis = [car.pi(x) for x in ASM]
    opps = [car.opp(p) for p in pis]
    rows = []
    for _ in range(npairs):
        a = sum(c * p for c, p in zip(rng.normal(size=24), pis))
        b = sum(c * o for c, o in zip(rng.normal(size=24), opps))
        a_s, a_d, b_s, b_d = S.T @ a @ S, Dq.T @ a @ Dq, S.T @ b @ S, Dq.T @ b @ Dq
        assert mx(a @ S - S @ a_s) < 1e-12 and mx(b @ Dq - Dq @ b_d) < 1e-12
        # L(X) = X (a_d b_d) - a_s X b_d - b_s X a_d + (b_s a_s) X ; row-major vec(A X B) = (A kron B^T) vec X
        ns, nd = len(sq), len(dq)
        L = (np.kron(np.eye(ns), (a_d @ b_d).T) - np.kron(a_s, b_d.T) - np.kron(b_s, a_d.T)
             + np.kron(b_s @ a_s, np.eye(nd)))
        rows.append(L)
    M = np.vstack(rows)
    u, s, vh = np.linalg.svd(M, full_matrices=False)
    r = int(np.sum(s > 1e-10 * s[0]))
    Nul = vh[r:].conj().T
    Xs = [Nul[:, k].reshape(len(sq), len(dq)) for k in range(Nul.shape[1])]
    # verify on all basis pairs, as full operators
    worst = 0.0
    for X in Xs:
        Dm = S @ X @ Dq.T
        for a in pis:
            Ca = Dm @ a - a @ Dm
            for bo in opps:
                worst = max(worst, mx(Ca @ bo - bo @ Ca))
    Xg = sum(complex(rng.normal(), rng.normal()) * X for X in Xs) if Xs else np.zeros((len(sq), len(dq)))
    rk = int(np.sum(np.linalg.svd(Xg, compute_uv=False) > 1e-9)) if Xs else 0
    return len(Xs), worst, rk, len(dq), len(sq)


for tag, pis in (('one CC family (K_F)', [pi_KF]), ('two CC families', [pi_KF, pi_KF]),
                 ('one CC + one Cartan family', [pi_KF, pi_CA]), ('two Cartan families', [pi_CA, pi_CA])):
    car = Car(pis)
    dimX, worst, rk, nd, ns = quark_block_solve(car)
    say(f'  {tag:28s}: complex dim of first-order doublet->singlet maps = {dimX} (residual on all basis pairs '
        f'{worst:.1e}); generic rank {rk} of {min(nd, ns)} (doublet states {nd}, singlet states {ns})')

say(f'\nrun time {time.time() - T0:.0f} s')
