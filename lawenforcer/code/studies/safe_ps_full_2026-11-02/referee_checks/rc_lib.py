"""rc_lib.py -- the referee's own implementation (Test SPS-F). Imports nothing from ../working/.

Group theory for SU(4) x SU(2)_L x SU(2)_R built from scratch, in randomised bases (a random unitary per factor irrep
and per field), Clebsch tensors by null spaces factor by factor, and an explicit one-loop Machacek-Vaughn Yukawa beta
function plus the two-loop gauge coefficients, written from the MV/Luo-Wang-Xiao formulas with kappa = 1/2:

  L = -1/2 Y^a_ij psi_i psi_j phi_a + h.c. (Weyl psi, real phi), alpha = g^2/16pi^2, Yh = Y/4pi:
  dYh^a/dt = 1/2 (Y2F^T Yh^a + Yh^a Y2F) + 2 sum_b Yh^b Yh^a+ Yh^b + sum_b Re Tr(Yh^a+ Yh^b) Yh^b
             - 3 (Ch^T Yh^a + Yh^a Ch),  Y2F = sum_b Yh^b+ Yh^b,  Ch = sum_f alpha_f C2_f(F)
  beta(alpha_f) = -2 alpha_f^2 [b0_f + sum_g b1_fg alpha_g + Tr(C2_f(F) Y2F)/d_f]
"""
import itertools
from fractions import Fraction as Fr

import numpy as np

FACT = ('4', 'L', 'R')
DG = {'4': 15, 'L': 3, 'R': 3}
CA = {'4': Fr(4), 'L': Fr(2), 'R': Fr(2)}


# ------------------------------------------------------------------------------------------- basic matrices
def rand_unitary(n, rng):
    if n == 1:
        return np.eye(1, dtype=complex)
    z = (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) / np.sqrt(2)
    q, r = np.linalg.qr(z)
    d = np.diag(r)
    return q * (d / abs(d))


def su4_fund():
    """Hermitian basis of su(4) in the fundamental, Tr(t_A t_B) = delta_AB / 2 (diagonal ones first)."""
    N = 4
    out = []
    for k in range(1, N):
        d = np.zeros(N)
        d[:k] = 1.0
        d[k] = -k
        out.append(np.diag(d).astype(complex) / np.sqrt(2 * k * (k + 1)))
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex)
            m[i, j] = m[j, i] = 0.5
            out.append(m)
            m = np.zeros((N, N), complex)
            m[i, j] = -0.5j
            m[j, i] = 0.5j
            out.append(m)
    return out


def spin_gens(dim):
    """Spin j = (dim-1)/2 generators (Jx, Jy, Jz), basis m = -j, ..., +j (ascending)."""
    if dim == 1:
        return [np.zeros((1, 1), complex) for _ in range(3)]
    j = (dim - 1) / 2
    ms = -j + np.arange(dim)
    Jp = np.zeros((dim, dim))
    for k in range(dim - 1):
        Jp[k + 1, k] = np.sqrt(j * (j + 1) - ms[k] * (ms[k] + 1))
    return [((Jp + Jp.T) / 2).astype(complex), ((Jp - Jp.T) / 2j).astype(complex), np.diag(ms).astype(complex)]


T4 = su4_fund()


def _sym2_isometry(n):
    cols = []
    for i in range(n):
        for j in range(i, n):
            v = np.zeros((n, n))
            if i == j:
                v[i, i] = 1.0
            else:
                v[i, j] = v[j, i] = 1 / np.sqrt(2)
            cols.append(v.reshape(-1))
    return np.array(cols).T.astype(complex)


def _traceless_isometry(n):
    # orthonormal basis of the traceless n x n matrices (vec form), orthogonal complement of vec(1)
    I = np.eye(n).reshape(-1) / np.sqrt(n)
    P = np.eye(n * n) - np.outer(I, I)
    w, V = np.linalg.eigh(P)
    return V[:, w > 0.5].astype(complex)


def su4_irrep(name):
    t = T4
    if name == '1':
        return [np.zeros((1, 1), complex) for _ in t]
    if name == '4':
        return [x.copy() for x in t]
    if name == '4b':
        return [-x.conj() for x in t]
    if name in ('10', '10b'):
        P = _sym2_isometry(4)
        g = [P.conj().T @ (np.kron(x, np.eye(4)) + np.kron(np.eye(4), x)) @ P for x in t]
        return g if name == '10' else [-x.conj() for x in g]
    if name == '15':
        Q = _traceless_isometry(4)
        return [Q.conj().T @ (np.kron(x, np.eye(4)) + np.kron(np.eye(4), -x.conj())) @ Q for x in t]
    raise ValueError(name)


CAS4 = {'1': Fr(0), '4': Fr(15, 8), '4b': Fr(15, 8), '10': Fr(9, 2), '10b': Fr(9, 2), '15': Fr(4)}
DIM4 = {'1': 1, '4': 4, '4b': 4, '10': 10, '10b': 10, '15': 15}


def cas_su2(dim):
    j = Fr(dim - 1, 2)
    return j * (j + 1)


def conj_rotate(gens, U):
    return [U @ g @ U.conj().T for g in gens]


# ------------------------------------------------------------------------------------------- fields
class Ferm:
    """Fermion type (r4, dL, dR), r4 in {'4','4b'}; factor generators in a random basis per factor."""

    def __init__(self, key, rng):
        self.key = key
        r4, dL, dR = key
        self.dims = (4, dL, dR)
        self.d = 4 * dL * dR
        self.f = {'4': conj_rotate(su4_irrep(r4), rand_unitary(4, rng)),
                  'L': conj_rotate(spin_gens(dL), rand_unitary(dL, rng)),
                  'R': conj_rotate(spin_gens(dR), rand_unitary(dR, rng))}
        self.cas = {'4': CAS4[r4], 'L': cas_su2(dL), 'R': cas_su2(dR)}
        self.gens = full_gens(self.f, self.dims)


def full_gens(f, dims):
    I = [np.eye(n) for n in dims]
    return {'4': [np.kron(np.kron(t, I[1]), I[2]) for t in f['4']],
            'L': [np.kron(np.kron(I[0], t), I[2]) for t in f['L']],
            'R': [np.kron(np.kron(I[0], I[1]), t) for t in f['R']]}


class Scalar:
    """Scalar multiplet. field 'complex' (complex coordinates, real components (Re, Im)) or 'real' ((15,2,2) with a
    real structure). rtype: 'complex' if the irrep is of complex type (Delta's), else 'real'."""

    def __init__(self, name, s4, dL, dR, field, rng):
        self.name, self.s4, self.dL, self.dR, self.field = name, s4, dL, dR, field
        self.dims = (DIM4[s4], dL, dR)
        self.n = DIM4[s4] * dL * dR
        self.f = {'4': conj_rotate(su4_irrep(s4), rand_unitary(DIM4[s4], rng)),
                  'L': conj_rotate(spin_gens(dL), rand_unitary(dL, rng)),
                  'R': conj_rotate(spin_gens(dR), rand_unitary(dR, rng))}
        self.cas = {'4': CAS4[s4], 'L': cas_su2(dL), 'R': cas_su2(dR)}
        self.cg = full_gens(self.f, self.dims)
        self.rtype = 'complex' if s4 in ('10', '10b') else 'real'
        if field == 'complex':
            self.nreal = 2 * self.n
            self.theta = {fa: [self._real_gen(t) for t in self.cg[fa]] for fa in FACT}
            self.E = None
        else:
            self.nreal = self.n
            self.E = self._real_basis()
            self.theta = {fa: [self.E.conj().T @ t @ self.E for t in self.cg[fa]] for fa in FACT}
        for fa in FACT:
            for th in self.theta[fa]:
                assert np.allclose(th, th.conj().T, atol=1e-12) and np.allclose(th.real, 0, atol=1e-12)

    def _real_gen(self, t):
        """theta on (x, y), phi = (x + i y)/sqrt2, from delta phi = -i t phi = -i theta acting on (x, y)."""
        n = self.n
        M = np.zeros((2 * n, 2 * n))
        for k in range(2 * n):
            v = np.zeros(2 * n)
            v[k] = 1.0
            phi = (v[:n] + 1j * v[n:]) / np.sqrt(2)
            dphi = -1j * (t @ phi)
            M[:n, k] = np.sqrt(2) * dphi.real
            M[n:, k] = np.sqrt(2) * dphi.imag
        return 1j * M          # delta x = M x = -i theta x  =>  theta = i M

    def _real_basis(self):
        """Orthonormal E with phi = E x (x real) spanning the fixed set of the antilinear map v -> U v*, U the
        intertwiner U t* = -t U (real type: U symmetric unitary)."""
        n = self.n
        Uf = []
        for fa, dim in zip(FACT, self.dims):
            if dim == 1:
                Uf.append(np.eye(1, dtype=complex))
                continue
            rows = [np.kron(t.conj().T, np.eye(dim)) + np.kron(np.eye(dim), t) for t in self.f[fa]]
            A = np.vstack(rows)          # factor by factor: U_f t* + t U_f = 0, vec column-major
            w, V = np.linalg.eigh(A.conj().T @ A)
            assert w[0] < 1e-9 * max(1, w[-1]) and w[1] > 1e-6 * max(1, w[-1]), 'intertwiner not unique'
            u = V[:, 0].reshape(dim, dim, order='F')
            Uf.append(u / np.sqrt(np.trace(u.conj().T @ u).real / dim))
        U = np.kron(np.kron(Uf[0], Uf[1]), Uf[2])
        for fa in FACT:
            for t in self.cg[fa]:
                assert np.allclose(U @ t.conj(), -t @ U, atol=1e-9)
        assert np.allclose(U.conj().T @ U, np.eye(n), atol=1e-9)
        assert np.allclose(U, U.T, atol=1e-9), 'not real type'
        # Takagi: U = W W^T with W unitary; U = A + iB, A, B real symmetric commuting
        Ar, Bi = U.real, U.imag
        c = 0.7071067811865476 + 0.123
        w2, O = np.linalg.eigh(Ar + c * Bi)
        lam = np.diag(O.T @ U @ O)
        assert np.allclose(O.T @ U @ O, np.diag(lam), atol=1e-8)
        W = O @ np.diag(np.sqrt(lam))
        assert np.allclose(W @ W.T, U, atol=1e-8)
        E = W
        assert np.allclose(U @ E.conj(), E, atol=1e-8) and np.allclose(E.conj().T @ E, np.eye(n), atol=1e-8)
        return E


def make_scalar(name, rng):
    if name == 'DR':
        return Scalar('DR', '10', 1, 3, 'complex', rng)
    if name == 'DL':
        return Scalar('DL', '10b', 3, 1, 'complex', rng)
    if name == 'Phi':
        return Scalar('Phi', '1', 2, 2, 'complex', rng)
    if name == 'Sr':
        return Scalar('Sr', '15', 2, 2, 'real', rng)
    if name == 'Sc':
        return Scalar('Sc', '15', 2, 2, 'complex', rng)
    raise ValueError(name)


# ------------------------------------------------------------------------------------------- invariants
def null_vectors(mats, tol=1e-9):
    H = sum(m.conj().T @ m for m in mats)
    w, V = np.linalg.eigh(H)
    scale = max(1.0, abs(w[-1]))
    keep = w < tol * scale
    if keep.any() and (~keep).any():
        gap = w[~keep].min() / max(w[keep].max(), 1e-300)
    else:
        gap = np.inf
    return V[:, keep], gap


def factor_inv(ga, gb, gc):
    """Basis of C[i,j,k] with sum_i (ga)_{i i'} C_{ijk} + ... = 0, i.e. (ga^T x 1 x 1 + 1 x gb^T x 1 + 1 x 1 x gc^T)
    vec C = 0 (vec in C order, i major)."""
    da, db, dc = ga[0].shape[0], gb[0].shape[0], gc[0].shape[0]
    Ia, Ib, Ic = np.eye(da), np.eye(db), np.eye(dc)
    mats = [np.kron(np.kron(a.T, Ib), Ic) + np.kron(np.kron(Ia, b.T), Ic) + np.kron(np.kron(Ia, Ib), c.T)
            for a, b, c in zip(ga, gb, gc)]
    V, gap = null_vectors(mats)
    return [V[:, k].reshape(da, db, dc) for k in range(V.shape[1])], gap


def clebsches(fr, fs, sc, diag):
    """Gauge invariant couplings psi_r psi_s phi (kind 'holo') and psi_r psi_s phi* ('anti') for complex fields, or
    psi_r psi_s Sigma for the real field; returned in real scalar components, shape (nreal, d_r, d_s), orthonormal
    within each (kind, symmetry). For diag, projected on symmetric / antisymmetric parts in (i, j)."""
    out = []
    variants = [('real', sc.f)] if sc.field == 'real' else [
        ('holo', sc.f), ('anti', {fa: [-t.conj() for t in sc.f[fa]] for fa in FACT})]
    gaps = []
    for kind, sf in variants:
        facs = []
        for fa in FACT:
            inv, gap = factor_inv(fr.f[fa], fs.f[fa], sf[fa])
            gaps.append(gap)
            facs.append(inv)
        tens = []
        for c4, cL, cR in itertools.product(*facs):
            # c4[i, p, x]: (r, s, phi) indices of the SU(4) factor; cL[j, q, y]; cR[k, r, z].
            # psi_r index = (i, j, k) in kron order, psi_s = (p, q, r), phi = (x, y, z).
            C = np.einsum('ipx,jqy,krz->ijkpqrxyz', c4, cL, cR).reshape(fr.d, fs.d, sc.n)
            tens.append(C)
        for C in tens:
            Cm = np.moveaxis(C, 2, 0)
            if sc.field == 'complex':
                n = sc.n
                Y = np.zeros((2 * n, fr.d, fs.d), complex)
                if kind == 'holo':
                    Y[:n], Y[n:] = Cm / np.sqrt(2), 1j * Cm / np.sqrt(2)
                else:
                    Y[:n], Y[n:] = Cm / np.sqrt(2), -1j * Cm / np.sqrt(2)
            else:
                Y = np.einsum('aij,ab->bij', Cm, sc.E)
            out.append((kind, Y))
    res = []
    for kind, Y in out:
        if diag:
            for sgn in (1, -1):
                P = 0.5 * (Y + sgn * np.transpose(Y, (0, 2, 1)))
                if np.linalg.norm(P) > 1e-8 * max(1.0, np.linalg.norm(Y)):
                    res.append((kind, sgn, P))
        else:
            res.append((kind, None, Y))
    final = []
    groups = {}
    for kind, sym, Y in res:
        groups.setdefault((kind, sym), []).append(Y)
    for (kind, sym), Ys in groups.items():
        basis = []
        for Y in Ys:
            v = Y.copy()
            for B in basis:
                v = v - np.vdot(B, v) * B
            if np.linalg.norm(v) > 1e-8:
                basis.append(v / np.linalg.norm(v))
        for B in basis:
            final.append((kind, sym, B))
    return final, gaps


def invariance_residual(fr, fs, sc, Y):
    worst = 0.0
    for fa in FACT:
        for A in range(len(fr.gens[fa])):
            a, b, th = fr.gens[fa][A], fs.gens[fa][A], sc.theta[fa][A]
            R = np.einsum('ki,bkj->bij', a, Y) + np.einsum('bik,kj->bij', Y, b) - np.einsum('ba,aij->bij', th, Y)
            worst = max(worst, np.abs(R).max())
    return worst


# ------------------------------------------------------------------------------------------- content and engine
class Model:
    """Fermion types with copies N[key]; scalar multiplets; explicit fermion space (flavour-major per type)."""

    def __init__(self, N, scal_names, rng):
        self.keys = list(N)
        self.N = dict(N)
        self.types = {k: Ferm(k, rng) for k in self.keys}
        self.scal = [make_scalar(s, rng) for s in scal_names]
        self.off, o = {}, 0
        for k in self.keys:
            self.off[k] = o
            o += self.N[k] * self.types[k].d
        self.nF = o
        self.soff, o = [], 0
        for s in self.scal:
            self.soff.append(o)
            o += s.nreal
        self.nS = o
        self.TF = {fa: [] for fa in FACT}
        self.TS = {fa: [] for fa in FACT}
        for fa in FACT:
            for A in range(15 if fa == '4' else 3):
                M = np.zeros((self.nF, self.nF), complex)
                for k in self.keys:
                    sl = self.tslice(k)
                    M[sl, sl] = np.kron(np.eye(self.N[k]), self.types[k].gens[fa][A])
                self.TF[fa].append(M)
                S = np.zeros((self.nS, self.nS), complex)
                for i, s in enumerate(self.scal):
                    sl = slice(self.soff[i], self.soff[i] + s.nreal)
                    S[sl, sl] = s.theta[fa][A]
                self.TS[fa].append(S)
        self.C2F = {fa: np.real(sum(t @ t for t in self.TF[fa])) for fa in FACT}
        self.C2S = {fa: np.real(sum(t @ t for t in self.TS[fa])) for fa in FACT}

    def tslice(self, k):
        return slice(self.off[k], self.off[k] + self.N[k] * self.types[k].d)

    def b_numeric(self):
        b0, b1 = {}, {}
        for f in FACT:
            CAf, d = float(CA[f]), DG[f]
            trF, trS = np.trace(self.C2F[f]), np.trace(self.C2S[f])
            b0[f] = 11 / 3 * CAf - 2 / 3 * trF / d - 1 / 6 * trS / d
            for g in FACT:
                v = -2 * np.trace(self.C2F[f] @ self.C2F[g]) / d - 2 * np.trace(self.C2S[f] @ self.C2S[g]) / d
                if f == g:
                    v += 34 / 3 * CAf ** 2 - 10 / 3 * CAf * trF / d - 1 / 3 * CAf * trS / d
                b1[(f, g)] = v
        return b0, b1

    def structures(self):
        out = []
        for mi, sc in enumerate(self.scal):
            for i, rk in enumerate(self.keys):
                for sk in self.keys[i:]:
                    fin, _ = clebsches(self.types[rk], self.types[sk], sc, rk == sk)
                    for kind, sym, Y in fin:
                        if rk == sk and sym == -1 and self.N[rk] < 2:
                            continue
                        out.append({'mi': mi, 'r': rk, 's': sk, 'kind': kind, 'sym': sym, 'C': Y})
        return out

    def assemble(self, structs, F):
        Y = np.zeros((self.nS, self.nF, self.nF), complex)
        for st, Fk in zip(structs, F):
            r, s = st['r'], st['s']
            base = self.soff[st['mi']]
            for a in range(st['C'].shape[0]):
                blk = np.kron(Fk, st['C'][a])
                Y[base + a, self.tslice(r), self.tslice(s)] += blk
                if r != s:
                    Y[base + a, self.tslice(s), self.tslice(r)] += blk.T
        return Y

    def project(self, B, structs):
        out = []
        for st in structs:
            r, s = st['r'], st['s']
            Nr, Ns = self.N[r], self.N[s]
            dr, ds = self.types[r].d, self.types[s].d
            base = self.soff[st['mi']]
            n = st['C'].shape[0]
            blk = B[base:base + n, self.tslice(r), self.tslice(s)].reshape(n, Nr, dr, Ns, ds)
            out.append(np.einsum('afigj,aij->fg', blk, st['C'].conj()))
        return out


def beta_explicit(Y, alpha, C2F):
    """One-loop MV beta of every Yh^a (dense, Y shape (nS, nF, nF))."""
    Yd = np.conj(np.transpose(Y, (0, 2, 1)))
    Y2F = np.einsum('aij,ajk->ik', Yd, Y)
    Y2S = np.real(np.einsum('aij,bij->ab', Y.conj(), Y))       # Re Tr(Y^a+ Y^b)
    Ch = sum(alpha[f] * C2F[f] for f in alpha)
    nz = [b for b in range(Y.shape[0]) if np.any(Y[b])]
    out = np.zeros_like(Y)
    for a in range(Y.shape[0]):
        V = np.zeros(Y.shape[1:], complex)
        if np.any(Y[a]):
            for b in nz:
                V += Y[b] @ Yd[a] @ Y[b]
        out[a] = 0.5 * (Y2F.T @ Y[a] + Y[a] @ Y2F) + 2 * V - 3 * (Ch.T @ Y[a] + Y[a] @ Ch)
    out += np.einsum('ab,bij->aij', Y2S, Y)
    return out, Y2F, Y2S


# ------------------------------------------------------------------------------------------- exact b coefficients
def exact_b(ferms, scalars):
    """ferms: list of ((r4, dL, dR), N); scalars: list of ((s4, dL, dR), nreal_copies) where nreal_copies counts real
    components / (dim of the complex irrep), i.e. 2 for a complex field, 1 for a real field."""
    b0 = {a: Fr(11, 3) * CA[a] for a in FACT}
    b1 = {(a, b): (Fr(34, 3) * CA[a] ** 2 if a == b else Fr(0)) for a in FACT for b in FACT}
    fields = []
    for (r4, dL, dR), N in ferms:
        fields.append(({'4': CAS4[r4], 'L': cas_su2(dL), 'R': cas_su2(dR)}, Fr(DIM4[r4] * dL * dR * N), 'F'))
    for (s4, dL, dR), c in scalars:
        fields.append(({'4': CAS4[s4], 'L': cas_su2(dL), 'R': cas_su2(dR)}, Fr(DIM4[s4] * dL * dR * c), 'S'))
    for cas, dim, kind in fields:
        for a in FACT:
            tr = dim * cas[a] / DG[a]
            b0[a] -= (Fr(2, 3) if kind == 'F' else Fr(1, 6)) * tr
            for b in FACT:
                b1[(a, b)] -= 2 * dim * cas[a] * cas[b] / DG[a]
            b1[(a, a)] -= (Fr(10, 3) if kind == 'F' else Fr(1, 3)) * CA[a] * tr
    return b0, b1
