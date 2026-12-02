"""spsf_groups.py -- representations, contents, Clebsch structures, pair and link rules (Test SPS-F, PROTOCOL 2.2, 2.4).

Conventions (PROTOCOL 2.1): Weyl fermions, real scalar components, L = -1/2 Y^a_ij psi_i psi_j phi_a + h.c.
Gauge group SU(4) x SU(2)_L x SU(2)_R; generators Hermitian, Tr_fund(T^A T^B) = delta/2.
A fermion type is an irrep (r4, 2jL, 2jR) with r4 in {'4', '4b'}; its space is C^4 (x) C^(2jL+1) (x) C^(2jR+1).
A complex scalar multiplet phi = (a + i b)/sqrt2 has real components (a_alpha, b_alpha); a real multiplet (real Sigma) has
the real basis of the real structure U_J = 1 (x) sigma2 (x) sigma2 on (15,2,2).
"""
import itertools
from fractions import Fraction as Fr

import numpy as np

SVD_TOL = 1e-9

# ----------------------------------------------------------------------------------------------- basic generators
def sun_fund(N):
    gens = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; gens.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; gens.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        m[np.arange(k), np.arange(k)] = 1.0
        m[k, k] = -k
        gens.append(m / np.sqrt(2 * k * (k + 1)))
    return gens


def spin(j2):
    dim = j2 + 1
    if dim == 1:
        return [np.zeros((1, 1), complex) for _ in range(3)]
    j = j2 / 2
    m = j - np.arange(dim)
    Jp = np.zeros((dim, dim))
    for k in range(1, dim):
        Jp[k - 1, k] = np.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
    return [((Jp + Jp.T) / 2).astype(complex), ((Jp - Jp.T) / 2j).astype(complex), np.diag(m).astype(complex)]


T4 = sun_fund(4)


def sym_basis(n):
    out = []
    for i in range(n):
        for j in range(i, n):
            B = np.zeros((n, n), complex)
            if i == j:
                B[i, i] = 1.0
            else:
                B[i, j] = B[j, i] = 1 / np.sqrt(2)
            out.append(B)
    return out


def _rep10():
    basis = sym_basis(4)
    return [np.array([[np.vdot(Bp, t @ Bq + Bq @ t.T) for Bq in basis] for Bp in basis]) for t in T4]


def _rep15():
    f = np.zeros((15, 15, 15))
    for A, B, C in itertools.product(range(15), repeat=3):
        f[A, B, C] = (-2j * np.trace((T4[A] @ T4[B] - T4[B] @ T4[A]) @ T4[C])).real
    return [-1j * f[A] for A in range(15)]


_R10 = _rep10()
_R15 = _rep15()


def rep4(name):
    if name == '1':
        return [np.zeros((1, 1), complex) for _ in T4]
    if name == '4':
        return [t.copy() for t in T4]
    if name == '4b':
        return [-t.conj() for t in T4]
    if name == '10':
        return [t.copy() for t in _R10]
    if name == '10b':
        return [-t.conj() for t in _R10]
    if name == '15':
        return [t.copy() for t in _R15]
    raise ValueError(name)


DIM4 = {'1': 1, '4': 4, '4b': 4, '10': 10, '10b': 10, '15': 15}
CAS4 = {'1': Fr(0), '4': Fr(15, 8), '4b': Fr(15, 8), '10': Fr(9, 2), '10b': Fr(9, 2), '15': Fr(4)}
CONJ4 = {'1': '1', '4': '4b', '4b': '4', '10': '10b', '10b': '10', '15': '15'}
FACTORS = ('4', 'L', 'R')
CA = {'4': Fr(4), 'L': Fr(2), 'R': Fr(2)}
DG = {'4': 15, 'L': 3, 'R': 3}


def cas2(j2):
    return Fr(j2, 2) * (Fr(j2, 2) + 1)


def kron3(a, b, c):
    return np.kron(np.kron(a, b), c)


def gens_on(g4, gL, gR):
    """Generators on C^n4 (x) C^nL (x) C^nR, as {'4': [...], 'L': [...], 'R': [...]}."""
    I4, IL, IR = np.eye(g4[0].shape[0]), np.eye(gL[0].shape[0]), np.eye(gR[0].shape[0])
    return {'4': [kron3(t, IL, IR) for t in g4], 'L': [kron3(I4, t, IR) for t in gL],
            'R': [kron3(I4, IL, t) for t in gR]}


# ----------------------------------------------------------------------------------------------- fermions
class FType:
    def __init__(self, key):
        self.key = key
        r4, jL2, jR2 = key
        self.r4, self.jL2, self.jR2 = r4, jL2, jR2
        self.d = 4 * (jL2 + 1) * (jR2 + 1)
        self.gens = gens_on(rep4(r4), spin(jL2), spin(jR2))
        self.cas = {'4': CAS4[r4], 'L': cas2(jL2), 'R': cas2(jR2)}
        self.name = f"({'4' if r4 == '4' else '4b'},{jL2 + 1},{jR2 + 1})"

    def lr_gens(self):
        """Generators of SU(2)_L x SU(2)_R on the C^(dL dR) factor alone (L first, then R)."""
        gL, gR = spin(self.jL2), spin(self.jR2)
        IL, IR = np.eye(self.jL2 + 1), np.eye(self.jR2 + 1)
        return [np.kron(t, IR) for t in gL] + [np.kron(IL, t) for t in gR]


# ----------------------------------------------------------------------------------------------- scalars
class Multiplet:
    """name; s4 in DIM4; (jL2, jR2); field 'complex' or 'real'; rtype 'complex' (Delta's) or 'real' (Phi, Sigma).
    Complex coordinates phi_alpha, alpha = alpha4 * n22 + alpha22. Real components: complex field -> (Re, Im) blocks
    of size n; real field -> the real basis E of U_J = 1 (x) sigma2 (x) sigma2."""

    def __init__(self, name, s4, jL2, jR2, field, rtype):
        self.name, self.s4, self.jL2, self.jR2, self.field, self.rtype = name, s4, jL2, jR2, field, rtype
        self.n4, self.n22 = DIM4[s4], (jL2 + 1) * (jR2 + 1)
        self.n = self.n4 * self.n22                       # complex dimension of the coordinate space
        self.cgens = gens_on(rep4(s4), spin(jL2), spin(jR2))   # generators on complex coordinates
        self.cas = {'4': CAS4[s4], 'L': cas2(jL2), 'R': cas2(jR2)}
        if field == 'complex':
            self.nreal = 2 * self.n
            self.theta = {f: [self._realify(t) for t in self.cgens[f]] for f in FACTORS}
            self.E = None
        else:
            assert s4 == '15' and jL2 == 1 and jR2 == 1
            self.nreal = self.n
            s2 = np.array([[0, -1j], [1j, 0]])
            UJ = np.kron(np.eye(15), np.kron(s2, s2)).real
            w, O = np.linalg.eigh(UJ)
            self.E = O @ np.diag(np.where(w > 0, 1.0, 1j))      # E E^T = U_J, E unitary
            assert np.allclose(self.E @ self.E.T, UJ) and np.allclose(self.E.conj().T @ self.E, np.eye(self.n))
            self.theta = {f: [self.E.conj().T @ t @ self.E for t in self.cgens[f]] for f in FACTORS}
            for f in FACTORS:
                for th in self.theta[f]:
                    assert np.allclose(th.real, 0, atol=1e-12) and np.allclose(th, -th.T, atol=1e-12)

    @staticmethod
    def _realify(t):
        tR, tI = t.real, t.imag
        return 1j * np.block([[tI, tR], [-tR, tI]])

    def lr_cgens(self):
        gL, gR = spin(self.jL2), spin(self.jR2)
        IL, IR = np.eye(self.jL2 + 1), np.eye(self.jR2 + 1)
        return [np.kron(t, IR) for t in gL] + [np.kron(IL, t) for t in gR]


def make_multiplet(name):
    if name == 'DR':
        return Multiplet('Delta_R', '10', 0, 2, 'complex', 'complex')
    if name == 'DL':
        return Multiplet('Delta_L', '10b', 2, 0, 'complex', 'complex')
    if name == 'Phi':
        return Multiplet('Phi', '1', 1, 1, 'complex', 'real')
    if name == 'Sr':
        return Multiplet('Sigma', '15', 1, 1, 'real', 'real')
    if name == 'Sc':
        return Multiplet('Sigma', '15', 1, 1, 'complex', 'real')
    raise ValueError(name)


# ----------------------------------------------------------------------------------------------- contents
BASE_FERMIONS = {('4', 1, 0): 3, ('4b', 0, 1): 3}          # psi_L (4,2,1), psi_R^c (4bar,1,2)
BASES = {'B0': ['DR', 'DL', 'Phi'], 'BSr': ['DR', 'DL', 'Phi', 'Sr'], 'BSc': ['DR', 'DL', 'Phi', 'Sc']}
CLASSES = {'V1': [(1, 0), (0, 1)], 'V2': [(0, 0)], 'V3': [(1, 1)], 'V4': [(2, 0), (0, 2)], 'V5': [(2, 2)],
           'V6': [(1, 2), (2, 1)]}
TYPE_ORDER = [(r4, a, b) for r4 in ('4', '4b') for a in (0, 1, 2) for b in (0, 1, 2)]


class Content:
    """A content of the class K (base, {class: N}), or a custom one (custom=(N dict, list of Multiplet, label))
    for the controls."""

    def __init__(self, base, mult, custom=None):
        self.base = base
        self.mult = {k: int(v) for k, v in mult.items() if v}
        if custom is None:
            N = dict(BASE_FERMIONS)
            for cls, n in self.mult.items():
                for (jL2, jR2) in CLASSES[cls]:
                    for r4 in ('4', '4b'):
                        N[(r4, jL2, jR2)] = N.get((r4, jL2, jR2), 0) + n
            self.mnames = list(BASES[base])
            mults = [make_multiplet(m) for m in self.mnames]
            label = base + ('' if not self.mult else
                            ' + ' + ' + '.join(f'{c}x{n}' for c, n in sorted(self.mult.items())))
        else:
            N, mults, label = custom
            self.mnames = [m.name for m in mults]
        self.keys = [k for k in TYPE_ORDER if N.get(k, 0) > 0]
        self.N = {k: N[k] for k in self.keys}
        self.types = {k: FType(k) for k in self.keys}
        self.mults = mults
        self.label = label
        self._b_coefficients()

    def _b_coefficients(self):
        b0 = {a: Fr(11, 3) * CA[a] for a in FACTORS}
        b1 = {(a, b): (Fr(34, 3) * CA[a] ** 2 if a == b else Fr(0)) for a in FACTORS for b in FACTORS}
        fields = [(self.types[k].cas, self.types[k].d * self.N[k], 'F') for k in self.keys]
        fields += [(m.cas, m.nreal, 'S') for m in self.mults]
        for cas, dim, kind in fields:
            for a in FACTORS:
                tr = Fr(dim) * cas[a] / DG[a]
                b0[a] -= (Fr(2, 3) if kind == 'F' else Fr(1, 6)) * tr
                for b in FACTORS:
                    b1[(a, b)] -= 2 * Fr(dim) * cas[a] * cas[b] / DG[a]
                b1[(a, a)] -= (Fr(10, 3) if kind == 'F' else Fr(1, 3)) * CA[a] * tr
        self.b0, self.b1 = b0, b1
        self.NAF = [a for a in FACTORS if b0[a] < 0]


# ----------------------------------------------------------------------------------------------- pair rules (2.4)
def su2_contains(ja2, jb2, J2):
    return abs(ja2 - jb2) <= J2 <= ja2 + jb2 and (ja2 + jb2 - J2) % 2 == 0


def su2_sym(j2, J2):
    """Symmetry of the spin-J part of j x j: (-1)^(2j - J)."""
    return -1 if (j2 - J2 // 2) % 2 else 1


def su4_contains(r4, s4, target):
    if target == '10b':
        return r4 == '4b' and s4 == '4b'
    if target == '10':
        return r4 == '4' and s4 == '4'
    if target in ('1', '15'):
        return {r4, s4} == {'4', '4b'}
    return False


def rule_couplings(m, rk, sk):
    """Couplings of the unordered type pair (rk, sk) to multiplet m by the tensor-product rules.
    Returns a list of (kind, sym): kind in {'holo', 'anti', 'real'}; sym = +1/-1 for a diagonal pair, else None."""
    out = []
    r4, rL, rR = rk
    s4, sL, sR = sk
    if not (su2_contains(rL, sL, m.jL2) and su2_contains(rR, sR, m.jR2)):
        return out
    diag = rk == sk
    kinds = [('real', m.s4)] if m.field == 'real' else [('holo', CONJ4[m.s4]), ('anti', m.s4)]
    for kind, target in kinds:
        if su4_contains(r4, s4, target):
            sym = None
            if diag:
                sym = 1 * su2_sym(rL, m.jL2) * su2_sym(rR, m.jR2)    # SU(4) part 10 / 10bar is symmetric
            out.append((kind, sym))
    return out


def rule_pairs(content):
    """For each multiplet index: list of (rk, sk, couplings) over unordered pairs with idx(rk) <= idx(sk)."""
    keys = content.keys
    res = []
    for m in content.mults:
        lst = []
        for i, rk in enumerate(keys):
            for sk in keys[i:]:
                c = rule_couplings(m, rk, sk)
                if c:
                    lst.append((rk, sk, c))
        res.append(lst)
    return res


def lp_pairs(content, pairs):
    """Allowed pairs for the LP: off-diagonal any coupling; diagonal if a symmetric coupling exists, or an
    antisymmetric one with N_r >= 2."""
    out = []
    for lst in pairs:
        keep = []
        for rk, sk, c in lst:
            if rk != sk:
                keep.append((rk, sk))
            elif any(sym == 1 for _, sym in c) or (any(sym == -1 for _, sym in c) and content.N[rk] >= 2):
                keep.append((rk, sk))
        out.append(keep)
    return out


def fpm_sets(content, pairs):
    """F+ / F- for complex-type multiplets (types touched by holomorphic / antiholomorphic couplings)."""
    out = []
    for m, lst in zip(content.mults, pairs):
        if m.rtype != 'complex':
            out.append((None, None))
            continue
        Fp, Fm = set(), set()
        for rk, sk, c in lst:
            for kind, sym in c:
                if rk == sk and sym == -1 and content.N[rk] < 2:
                    continue
                (Fp if kind == 'holo' else Fm).update([rk, sk])
        out.append((Fp, Fm))
    return out


def link_sets(content, pairs):
    """link(sigma) by the rules of PROTOCOL 2.4 (a superset of the true link set)."""
    lpp = lp_pairs(content, pairs)
    fpm = fpm_sets(content, pairs)
    edges = [set(frozenset(p) for p in lst) for lst in lpp]
    M = len(content.mults)

    def couples_across(e, Fp, Fm):
        for p in e:
            ps = list(p)
            r, s = (ps[0], ps[0]) if len(ps) == 1 else ps
            if (r in Fp and s in Fm) or (r in Fm and s in Fp):
                return True
        return False

    def four_chain(es, et):
        nodes = set(itertools.chain.from_iterable(es)) | set(itertools.chain.from_iterable(et))
        def has(e, a, b):
            return frozenset((a, b)) in e
        for r1 in nodes:
            for r2 in nodes:
                if not has(es, r1, r2):
                    continue
                for r3 in nodes:
                    if not has(et, r2, r3):
                        continue
                    for r4 in nodes:
                        if has(es, r3, r4) and has(et, r4, r1):
                            return True
        return False

    out = []
    for i, m in enumerate(content.mults):
        L = set()
        for j, tau in enumerate(content.mults):
            if m.rtype == 'complex':
                Fp, Fm = fpm[i]
                if couples_across(edges[j], Fp, Fm):
                    L.add(j)
            else:
                if tau.rtype == 'real':
                    if four_chain(edges[i], edges[j]):
                        L.add(j)
                else:
                    Fp, Fm = fpm[j]
                    if couples_across(edges[i], Fp, Fm):
                        L.add(j)
        out.append(L)
    return out


# ----------------------------------------------------------------------------------------------- Clebsch tensors
def null_space(rows, tol=SVD_TOL):
    A = np.vstack(rows)
    assert A.shape[0] >= A.shape[1]
    s, vh = np.linalg.svd(A, full_matrices=False)[1:]       # rows >= columns: vh is square and complete
    smax = s[0] if s.size and s[0] > 0 else 1.0
    rank = int(np.sum(s > tol * smax))
    return vh[rank:].conj(), (s[rank - 1] / smax if rank else 1.0, s[rank] / smax if rank < len(s) else 0.0)


def factor_invariants(gr, gs, gsig):
    """Basis of C[i, j, alpha] with (gr^T x 1 x 1 + 1 x gs^T x 1 + 1 x 1 x gsig^T) vec C = 0 for every generator."""
    dr, ds, dg = gr[0].shape[0], gs[0].shape[0], gsig[0].shape[0]
    Ir, Is, Ig = np.eye(dr), np.eye(ds), np.eye(dg)
    rows = [kron3(a.T, Is, Ig) + kron3(Ir, b.T, Ig) + kron3(Ir, Is, c.T) for a, b, c in zip(gr, gs, gsig)]
    ns, gap = null_space(rows)
    return [v.reshape(dr, ds, dg) for v in ns], gap


def clebsch(content, mi, rk, sk):
    """Clebsch tensors for multiplet index mi and type pair (rk, sk): list of (kind, sym, Y[a, i, j]) with Y in
    real scalar components (shape nreal x d_r x d_s), orthonormal per kind. Also returns the raw null-space dims."""
    m = content.mults[mi]
    tr, ts = content.types[rk], content.types[sk]
    g4r, g4s = rep4(tr.r4), rep4(ts.r4)
    lr_r, lr_s = tr.lr_gens(), ts.lr_gens()
    m4 = rep4(m.s4)
    mlr = m.lr_cgens()
    variants = [('real', m4, mlr)] if m.field == 'real' else [('holo', m4, mlr),
                                                               ('anti', [-t.conj() for t in m4],
                                                                [-t.conj() for t in mlr])]
    out, dims, gaps = [], {}, []
    for kind, g4m, glrm in variants:
        c4, gp4 = factor_invariants(g4r, g4s, g4m)
        c22, gp22 = factor_invariants(lr_r, lr_s, glrm)
        gaps += [gp4, gp22]
        full = [np.einsum('ija,klb->ikjlab', a, b).reshape(tr.d, ts.d, m.n) for a in c4 for b in c22]
        dims[kind] = len(full)
        for C in full:
            if m.field == 'complex':
                n = m.n
                Y = np.zeros((2 * n, tr.d, ts.d), complex)
                Cm = np.moveaxis(C, 2, 0)
                if kind == 'holo':
                    Y[:n], Y[n:] = Cm / np.sqrt(2), 1j * Cm / np.sqrt(2)
                else:
                    Y[:n], Y[n:] = Cm / np.sqrt(2), -1j * Cm / np.sqrt(2)
            else:
                Y = np.einsum('ija,ab->bij', C, m.E)
            out.append([kind, Y])
    res = []
    if rk == sk:
        for kind, Y in out:
            for sgn in (1, -1):
                P = 0.5 * (Y + sgn * np.transpose(Y, (0, 2, 1)))
                if np.linalg.norm(P) > 1e-8 * max(1.0, np.linalg.norm(Y)):
                    res.append([kind, sgn, P])
    else:
        res = [[kind, None, Y] for kind, Y in out]
    # orthonormalise within (kind, sym)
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
            nv = np.linalg.norm(v)
            if nv > 1e-8:
                basis.append(v / nv)
        for B in basis:
            final.append((kind, sym, B))
    return final, dims, gaps


def check_invariance(content, mi, rk, sk, Y):
    """max over generators of || t_r^T Y^b + Y^b t_s - sum_a theta_ba Y^a || (real-component form)."""
    m = content.mults[mi]
    tr, ts = content.types[rk], content.types[sk]
    worst = 0.0
    for f in FACTORS:
        for A in range(len(tr.gens[f])):
            a, b, th = tr.gens[f][A], ts.gens[f][A], m.theta[f][A]
            R = np.einsum('ki,bkj->bij', a, Y) + np.einsum('bik,kj->bij', Y, b) - np.einsum('ba,aij->bij', th, Y)
            worst = max(worst, np.abs(R).max())
    return worst


_CLEBSCH_CACHE = {}


def clebsch_cached(content, mi, rk, sk):
    m = content.mults[mi]
    key = (m.name, m.field, m.s4, m.jL2, m.jR2, rk, sk)
    if key not in _CLEBSCH_CACHE:
        _CLEBSCH_CACHE[key] = clebsch(content, mi, rk, sk)
    return _CLEBSCH_CACHE[key]


def structures(content):
    """All Clebsch structures of a content: list of dicts {mi, r, s, kind, sym, C}."""
    pairs = rule_pairs(content)
    out = []
    for mi, lst in enumerate(pairs):
        for rk, sk, c in lst:
            fin, dims, gaps = clebsch_cached(content, mi, rk, sk)
            for kind, sym, C in fin:
                if rk == sk and sym == -1 and content.N[rk] < 2:
                    continue
                out.append({'mi': mi, 'r': rk, 's': sk, 'kind': kind, 'sym': sym, 'C': C})
    return out
