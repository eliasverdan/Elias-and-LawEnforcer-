"""ref_loopholes2.py (generated from the referee's ref_loopholes.py header) -- referee checks of the loopholes of REFEREE_BRIEF item 5 (a), (b), (d).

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



# ================================================================== (b') colour-invariant vacuum, A_PS fluctuations
say("=== (b') A_PS fluctuations of a generic COLOUR-INVARIANT vacuum D in F_SM ===")
su3 = []
for i in range(3):
    for j in range(3):
        if i != j:
            su3.append(iota(0, Z2, Emat(3, i, j) - Emat(3, j, i)))
            su3.append(iota(0, Z2, 1j * (Emat(3, i, j) + Emat(3, j, i))))
su3.append(iota(0, Z2, 1j * np.diag([1, -1, 0])))
su3.append(iota(0, Z2, 1j * np.diag([1, 1, -2])))
CARS = {'Cartan bimodule, RS gamma_F': (pi_CA, sgn(1, 1, -1, -1)),
        'CC bimodule, colour grading': (pi_KF, sgn(1, 1, -1, -1)),
        'Cartan carrier (Gamma)': (pi_CA, sgn(1, -1, -1, 1)),
        'K_F (CC, gamma_F)': (pi_KF, sgn(1, -1, -1, 1))}
for tag, (p, g) in CARS.items():
    car = Car([p], g)
    kin = kinematic_basis(car)
    F, gap = first_order(car, kin, ASM)
    Gc = [car.pi(x) - car.opp(car.pi(x)) for x in su3]          # gauge colour generators
    cols = np.array([np.concatenate([vR(D @ G - G @ D) for G in Gc]) for D in F]).T
    u, s, vt = np.linalg.svd(cols, full_matrices=False)
    r = int(np.sum(s > 1e-10 * s[0]))
    Fc = np.einsum('km,kij->mij', vt[r:].T, F)
    D = np.einsum('k,kij->ij', rng.normal(size=len(Fc)), Fc)
    P3, Pd, E = car.proj()
    Q = lambda X: P3 @ (E - Pd) @ X @ Pd @ P3
    pisP = [car.pi(x) for x in APS]
    oppP = [car.opp(x) for x in pisP]
    one = [pa @ (D @ pb - pb @ D) for pa in pisP for pb in pisP]
    r1 = real_rank([Q(X) for X in one] + [1j * Q(X) for X in one]) // 2
    r1J = real_rank([Q(car.J(X)) for X in one] + [1j * Q(car.J(X)) for X in one]) // 2
    two = []
    for _ in range(300):
        A1 = sum(c * X for c, X in zip(rng.normal(size=40), [one[k] for k in rng.choice(len(one), 40)]))
        A1 = A1 + car.J(A1)
        ao, bo = oppP[rng.integers(40)], oppP[rng.integers(40)]
        two.append(ao @ (A1 @ bo - bo @ A1))
    r2 = real_rank([Q(X) for X in two] + [1j * Q(X) for X in two]) // 2
    # colour-invariant part of the second-order quark blocks: average over the colour group is the projection onto
    # the commutant; test whether the span contains a colour-invariant nonzero quark block
    vecs = np.array([vR(Q(X)) for X in two] + [vR(Q(1j * X)) for X in two]).T
    uu, ss, vv = np.linalg.svd(vecs, full_matrices=False)
    basisQ = [mR(uu[:, k], 32) for k in range(int(np.sum(ss > 1e-9 * ss[0])))] if ss[0] > 1e-12 else []
    if basisQ:
        cc = np.array([np.concatenate([vR(B @ G - G @ B) for G in Gc]) for B in basisQ]).T
        s2 = np.linalg.svd(cc, compute_uv=False)
        ninv = int(np.sum(s2 < 1e-9 * max(s2[0], 1e-300))) + max(0, len(basisQ) - cc.shape[0])
    else:
        ninv = 0
    say(f'  {tag:28s}: dim_R colour-invariant F_SM = {len(Fc)}; |quark block of D| = {mx(Q(D)):.1e}; complex rank of '
        f'quark blocks: one-forms {r1}, J-images {r1J}, second order {r2}; colour-invariant quark blocks in the '
        f'second-order span (real dim) {ninv}')
say(f'run time {time.time() - T0:.0f} s')
