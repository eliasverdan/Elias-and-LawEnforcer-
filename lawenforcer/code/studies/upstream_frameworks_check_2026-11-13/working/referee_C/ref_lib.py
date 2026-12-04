"""Referee C, independent library for Test EM. Nothing imported from em/.
C^8 = C^4 (colour) x C^2 (SU(2)_R), index p = 2*I + a.  Decuplet = (10,1,3) = Sym^2(C^4) x Sym^2(C^2),
sextet = (6,1,1) = Lambda^2 x Lambda^2, both inside Sym^2(C^8).
The orthonormal bases are obtained from an eigen-decomposition (not the product basis used in em_lib.py).
"""
import numpy as np

D = 30


def su_gens(n):
    """Hermitian generators of su(n) in the fundamental, tr(Ta Tb) = delta_ab / 2."""
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = 0.5; m[j, i] = 0.5; out.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; out.append(m)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1.0; d[k] = -k
        out.append(np.diag(d).astype(complex) / np.sqrt(2.0 * k * (k + 1)))
    return out


def build():
    """Returns dict with decuplet basis Bd (30,8,8), sextet basis Bs (6,8,8), generators T4 (15,30,30), T2 (3,30,30)."""
    # all 8x8 matrices as vectors (64); operators: transpose (full), colour-transpose (swap colour indices only)
    def idx(I, a, J, b):
        return ((2 * I + a) * 8) + (2 * J + b)
    Tfull = np.zeros((64, 64)); Tcol = np.zeros((64, 64))
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    Tfull[idx(J, b, I, a), idx(I, a, J, b)] = 1.0
                    Tcol[idx(J, a, I, b), idx(I, a, J, b)] = 1.0
    # commuting involutions; decuplet: Tfull = +1, Tcol = +1 ; sextet: Tfull = +1, Tcol = -1
    K = Tfull + 3.0 * Tcol
    w, U = np.linalg.eigh(K)
    dec = U[:, np.abs(w - 4.0) < 1e-9]
    sex = U[:, np.abs(w - (-2.0)) < 1e-9]
    assert dec.shape[1] == 30 and sex.shape[1] == 6, (dec.shape, sex.shape)
    Bd = dec.T.reshape(30, 8, 8).astype(complex)
    Bs = sex.T.reshape(6, 8, 8).astype(complex)
    X4 = [np.kron(t, np.eye(2)) for t in su_gens(4)]
    X2 = [np.kron(np.eye(4), t) for t in su_gens(2)]
    def rep(X):
        XB = np.einsum('pr,irq->ipq', X, Bd) + np.einsum('ipr,qr->ipq', Bd, X)      # X H + H X^T
        return np.einsum('kpq,ipq->ki', Bd.conj(), XB)
    T4 = np.array([rep(X) for X in X4]); T2 = np.array([rep(X) for X in X2])
    return {'Bd': Bd, 'Bs': Bs, 'T4': T4, 'T2': T2, 'X4': X4, 'X2': X2}


def to_z(H, Bd):
    return np.einsum('ipq,pq->i', Bd.conj(), H)


def to_H(z, Bd):
    return np.einsum('i,ipq->pq', z, Bd)


def spectral_projectors(A, tol=1e-7):
    w, U = np.linalg.eigh((A + A.conj().T) / 2)
    out = []; s = 0
    for n in range(1, len(w) + 1):
        if n == len(w) or w[n] - w[n - 1] > tol:
            V = U[:, s:n]; out.append((float(w[s:n].mean()), V @ V.conj().T)); s = n
    return out


def two_particle(T4, T2):
    """Projectors on the PS irreps of C^30 x C^30 from the spectral projectors of C4, C2 and SWAP taken separately."""
    E = np.eye(D)
    def cas(Ts):
        C = np.zeros((D * D, D * D), complex)
        for T in Ts:
            Lm = np.kron(T, E) + np.kron(E, T)
            C += Lm @ Lm
        return C
    C4, C2 = cas(T4), cas(T2)
    SW = np.zeros((D * D, D * D))
    for i in range(D):
        for j in range(D):
            SW[i * D + j, j * D + i] = 1.0
    p4 = spectral_projectors(C4); p2 = spectral_projectors(C2)
    psw = [(1.0, (np.eye(D * D) + SW) / 2), (-1.0, (np.eye(D * D) - SW) / 2)]
    irreps = []
    for c4, P4 in p4:
        for c2, P2 in p2:
            Q = P4 @ P2
            for sg, Ps in psw:
                P = Q @ Ps
                dim = int(round(np.trace(P).real))
                if dim > 0:
                    irreps.append({'c4': c4, 'c2': c2, 'sw': sg, 'dim': dim, 'P': (P + P.conj().T) / 2})
    return irreps, SW, C4, C2


def a_t(c):
    return (3.0 + c) / (1.0 - c)


def b_u(c):
    return (3.0 - c) / (1.0 + c)


def amp_ops(T4, T2, Psym):
    """Operator lists (as (d,d,d,d) arrays M[k,l,i,j] = <k l| M |i j>), written from the referee's own derivation.
    C1: Delta_i(p1) Delta*_j(p2) -> Delta_k(p3) Delta*_l(p4)
        t-channel structure  tC1 = sum_A T_ki T_jl      coefficient  -g^2 (s-u)/t = +g^2 a_t
        s-channel structure  sC1 = sum_A T_ji T_kl      coefficient  -g^2 (t-u)/s = -g^2 c
        contact              -4 Y[k,j;i,l]              (V4 = Y[a,b;c,d] z*_a z*_b z_c z_d)
    C2: Delta_i(p1) Delta_j(p2) -> Delta_k(p3) Delta_l(p4)
        t: sum_A T_ki T_lj  coefficient +g^2 (s-u)/t = -g^2 a_t ;  u: sum_A T_li T_kj  coefficient +g^2 (s-t)/u = -g^2 b_u
        contact -4 Y[k,l;i,j]
    """
    d = D
    def tt(Ts, spec):
        return np.einsum(spec, Ts, Ts)
    ops = {'C1': {}, 'C2': {}}
    for name, Ts in (('4', T4), ('R', T2)):
        ops['C1']['t' + name] = tt(Ts, 'aki,ajl->klij')
        ops['C1']['s' + name] = tt(Ts, 'aji,akl->klij')
        ops['C2']['t' + name] = tt(Ts, 'aki,alj->klij')
        ops['C2']['u' + name] = tt(Ts, 'ali,akj->klij')
    Y = [P.reshape(d, d, d, d) for P in Psym]
    ops['C1']['Y'] = [np.einsum('kjil->klij', y) for y in Y]
    ops['C2']['Y'] = [y.copy() for y in Y]
    return ops


def amplitude(ops, ch, c, g4, gR, lam):
    o = ops[ch]
    if ch == 'C1':
        M = g4 ** 2 * (a_t(c) * o['t4'] - c * o['s4']) + gR ** 2 * (a_t(c) * o['tR'] - c * o['sR'])
    else:
        M = -g4 ** 2 * (a_t(c) * o['t4'] + b_u(c) * o['u4']) - gR ** 2 * (a_t(c) * o['tR'] + b_u(c) * o['uR'])
    for l, y in zip(lam, o['Y']):
        M = M - 4.0 * l * y
    return M


def e2_exact(M, N=None, d=D):
    """Referee's own derivation: Haar average over product states of 2 d/(d-1) ||Q1 x Q2 M psi1 psi2||^2.
    E[|psi><psi| x |psi><psi|] etc. worked out with E[psi_i psi*_j] = delta/d and
    E[psi_i psi_j psi*_k psi*_l] = (delta_ik delta_jl + delta_il delta_jk)/(d(d+1))."""
    if N is None:
        N = M
    ip = np.vdot(M, N)
    t1 = np.vdot(np.einsum('klkj->lj', M), np.einsum('klkj->lj', N))
    t2 = np.vdot(np.einsum('klil->ki', M), np.einsum('klil->ki', N))
    tr = np.conj(np.einsum('klkl->', M)) * np.einsum('klkl->', N)
    return 2.0 * d / (d - 1.0) * (d * d * ip - d * (t1 + t2) + tr) / (d * d * (d + 1.0) ** 2)


def haar(rng, n, d=D):
    x = rng.normal(size=(n, d)) + 1j * rng.normal(size=(n, d))
    return x / np.linalg.norm(x, axis=1, keepdims=True)


def e2_mc(M, rng, n=4000, d=D):
    """Brute force: build |out> = (1 + i eps M)|psi1 psi2> for small eps, compute the linear entropy of the reduced
    state of the NORMALISED vector, divide by eps^2. No use of the Q-projector formula."""
    eps = 1e-4
    p1 = haar(rng, n, d); p2 = haar(rng, n, d)
    vals = []
    for s in range(n):
        psi = np.outer(p1[s], p2[s])
        out = psi + 1j * eps * np.einsum('klij,ij->kl', M, psi)
        out = out / np.linalg.norm(out)
        rho = out @ out.conj().T
        vals.append(d / (d - 1.0) * (1.0 - np.trace(rho @ rho).real) / eps ** 2)
    vals = np.array(vals)
    return vals.mean(), vals.std() / np.sqrt(n)


def lin_ent(A, d=D):
    """A: (n,d,d) coefficient matrices (not normalised)."""
    G = np.einsum('ski,skj->sij', A.conj(), A)
    n2 = np.einsum('sii->s', G).real
    n4 = np.einsum('sij,sij->s', G.conj(), G).real
    return d / (d - 1.0) * (1.0 - n4 / n2 ** 2)
