# Pati-Salam LR model: fields, gauge generators, fermion mass matrix, invariant enumeration.
# Real coordinates x in R^128: x[0:60] Delta_R, x[60:120] Delta_L, x[120:128] Phi.
# H_R[a,i,b,j] (4,2,4,2) symmetric in (a,b) and in (i,j); 8x8 matrix by reshape (index 2a+i).
# Normalisation: Tr H^dag H (8x8 trace) + ... = 1/2 |x|^2  (canonical kinetic terms).
import numpy as np, itertools

def sym_basis(n):
    out = []
    for a in range(n):
        for b in range(a, n):
            M = np.zeros((n, n))
            if a == b: M[a, a] = 1
            else: M[a, b] = M[b, a] = 1/np.sqrt(2)
            out.append(M)
    return out
S4 = sym_basis(4); S2 = sym_basis(2)
BD = np.array([np.einsum('ab,ij->aibj', S, t) for S in S4 for t in S2])   # (30,4,2,4,2)
BF = np.zeros((4, 2, 2));
for i in range(2):
    for j in range(2): BF[2*i+j, i, j] = 1
NX = 128
s2 = np.sqrt(2)
BASIS = {}
BR = np.zeros((NX, 4, 2, 4, 2), complex); BL = np.zeros((NX, 4, 2, 4, 2), complex); BP = np.zeros((NX, 2, 2), complex)
for k in range(30):
    BR[2*k] = BD[k]/s2; BR[2*k+1] = 1j*BD[k]/s2
    BL[60+2*k] = BD[k]/s2; BL[60+2*k+1] = 1j*BD[k]/s2
for k in range(4):
    BP[120+2*k] = BF[k]/s2; BP[120+2*k+1] = 1j*BF[k]/s2
BASIS['R'] = BR; BASIS['Rc'] = BR.conj(); BASIS['L'] = BL; BASIS['Lc'] = BL.conj(); BASIS['F'] = BP; BASIS['Fc'] = BP.conj()

def fields(x):
    """x (...,128) -> HR (...,4,2,4,2), HL, Phi (...,2,2)"""
    return (np.tensordot(x, BR, axes=([-1], [0])), np.tensordot(x, BL, axes=([-1], [0])), np.tensordot(x, BP, axes=([-1], [0])))
def coords(HR, HL, Phi):
    x = np.real(np.einsum('naibj,aibj->n', BR.conj(), HR)) + np.real(np.einsum('naibj,aibj->n', BL.conj(), HL)) \
        + np.real(np.einsum('nij,ij->n', BP.conj(), Phi))
    return 2*x   # since <B_n,B_n> = 1/2
# ---------------- gauge generators ----------------
def su_gens(n):
    g = []
    for a in range(n):
        for b in range(a+1, n):
            M = np.zeros((n, n), complex); M[a, b] = M[b, a] = 0.5; g.append(M)
            M = np.zeros((n, n), complex); M[a, b] = -0.5j; M[b, a] = 0.5j; g.append(M)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        g.append(np.diag(d).astype(complex)/np.sqrt(2*k*(k+1)))
    return g
T4 = su_gens(4); T2 = su_gens(2)
def act(gen, grp, HR, HL, Phi):
    """infinitesimal gauge action (coupling stripped): returns (dHR,dHL,dPhi)."""
    if grp == '4':
        dR = 1j*(np.einsum('ac,cibj->aibj', gen, HR)+np.einsum('bc,aicj->aibj', gen, HR))
        dL = 1j*(np.einsum('ac,cibj->aibj', gen, HL)+np.einsum('bc,aicj->aibj', gen, HL))
        dP = 0*Phi
    elif grp == 'R':
        dR = 1j*(np.einsum('ik,akbj->aibj', gen, HR)+np.einsum('jk,aibk->aibj', gen, HR))
        dL = 0*HL; dP = -1j*Phi @ gen
    else:
        dL = 1j*(np.einsum('ik,akbj->aibj', gen, HL)+np.einsum('jk,aibk->aibj', gen, HL))
        dR = 0*HR; dP = 1j*gen @ Phi
    return dR, dL, dP
GROUPS = ['4']*15+['L']*3+['R']*3
GENS = T4+T2+T2
E128 = np.eye(NX)
def build_thetas():
    ths = []
    for gen, grp in zip(GENS, GROUPS):
        th = np.zeros((NX, NX))
        for i in range(NX):
            HR, HL, Ph = fields(E128[i])
            th[:, i] = coords(*act(gen, grp, HR, HL, Ph))
        assert np.allclose(th, -th.T, atol=1e-12)
        ths.append(th)
    return ths
THETAS = build_thetas()
# ---------------- fermions ----------------
# per family: psi_L (8: index 2a+i), psi^c (8).  48 Weyl: family f block [16f:16f+16]
def MF_blocks(x):
    HR, HL, Ph = fields(x)
    A = np.zeros((16, 16), complex); A[:8, :8] = HL.reshape(8, 8).conj(); A[8:, 8:] = HR.reshape(8, 8)
    B = np.zeros((16, 16), complex); K = np.kron(np.eye(4), Ph.conj()); B[:8, 8:] = K; B[8:, :8] = K.T
    return A, B
def MF(x, f, y):
    A, B = MF_blocks(x)
    M = np.zeros((48, 48), complex)
    for i in range(3):
        M[16*i:16*i+16, 16*i:16*i+16] = f[i]*A + (y*B if i == 2 else 0)
    return M
def Ys_of(f, y): return np.array([MF(E128[i], f, y) for i in range(NX)])
def fermion_gens():
    tF = []
    for gen, grp in zip(GENS, GROUPS):
        b = np.zeros((16, 16), complex)
        if grp == '4':
            b[:8, :8] = np.kron(gen, np.eye(2)); b[8:, 8:] = -np.kron(gen.T, np.eye(2))
        elif grp == 'L':
            b[:8, :8] = np.kron(np.eye(4), gen)
        else:
            b[8:, 8:] = -np.kron(np.eye(4), gen.T)
        tF.append(np.kron(np.eye(3), b))
    return tF
TF = fermion_gens()
# ---------------- discrete symmetries on coordinates ----------------
def lin_map(fn):
    M = np.zeros((NX, NX))
    for i in range(NX):
        M[:, i] = coords(*fn(*fields(E128[i])))
    return M
PMAT = lin_map(lambda R, L, P: (L, R, P.conj().T))          # parity: R<->L, Phi -> Phi^dag
CPMAT = lin_map(lambda R, L, P: (R.conj(), L.conj(), P.conj()))
CMAT = PMAT @ CPMAT                                           # R -> L*, L -> R*, Phi -> Phi^T
# ---------------- einsum invariants ----------------
EPS = np.array([[0., 1.], [-1., 0.]])
SLOTS = {'R': [('c', 'u'), ('r', 'u'), ('c', 'u'), ('r', 'u')], 'Rc': [('c', 'd'), ('r', 'd'), ('c', 'd'), ('r', 'd')],
         'L': [('c', 'u'), ('l', 'u'), ('c', 'u'), ('l', 'u')], 'Lc': [('c', 'd'), ('l', 'd'), ('c', 'd'), ('l', 'd')],
         'F': [('l', 'u'), ('r', 'd')], 'Fc': [('l', 'd'), ('r', 'u')]}
def apply_eps(T, axes, offset=1):
    """apply eps on the given tensor axes (axes counted after `offset` leading batch axes)."""
    for ax in axes:
        T = np.moveaxis(np.tensordot(T, EPS, axes=([ax+offset], [1])), -1, ax+offset)
    return T
_BV = {}
def basis_var(letter, epsaxes):
    key = (letter, tuple(epsaxes))
    if key not in _BV:
        _BV[key] = apply_eps(BASIS[letter], epsaxes, 1)
    return _BV[key]
def matchings(items):
    if not items: yield []; return
    a = items[0]
    for k in range(1, len(items)):
        b = items[k]; rest = items[1:k]+items[k+1:]
        for m in matchings(rest): yield [(a, b)]+m
def enumerate_type(letters):
    """all delta/eps contraction patterns for a quartic monomial type; returns list of (letters, epsaxes(tuple per operand), einsum-string)."""
    slots = [(o, ax)+SLOTS[l][ax] for o, l in enumerate(letters) for ax in range(len(SLOTS[l]))]
    cu = [s for s in slots if s[2] == 'c' and s[3] == 'u']; cd = [s for s in slots if s[2] == 'c' and s[3] == 'd']
    if len(cu) != len(cd): return []
    out = []
    grp_match = {}
    for g in 'rl':
        gs = [s for s in slots if s[2] == g]
        if len(gs) % 2: return []
        ms = []
        for m in matchings(gs):
            if any(a[0] == b[0] for a, b in m): continue
            ms.append(m)
        grp_match[g] = ms
    letters_pool = 'abcdefghijklmnopqrstuvwxyz'
    for perm in itertools.permutations(range(len(cd))):
        cpairs = [(cu[i], cd[perm[i]]) for i in range(len(cu))]
        for mr in grp_match['r']:
            for ml in grp_match['l']:
                idx = {}; eps_axes = [[] for _ in letters]; n = 0
                for a, b in cpairs+mr+ml:
                    ch = letters_pool[n]; n += 1
                    idx[(a[0], a[1])] = ch; idx[(b[0], b[1])] = ch
                    if a[2] != 'c' and a[3] == b[3]:
                        eps_axes[b[0]].append(b[1])
                subs = [''.join(idx[(o, ax)] for ax in range(len(SLOTS[l]))) for o, l in enumerate(letters)]
                out.append((tuple(letters), tuple(tuple(e) for e in eps_axes), subs))
    return out
class Inv:
    """real invariant = Re or Im of an einsum monomial of four field tensors."""
    def __init__(self, letters, epsaxes, subs, part):
        self.letters, self.epsaxes, self.subs, self.part = letters, epsaxes, subs, part
        self.bv = [basis_var(l, e) for l, e in zip(letters, epsaxes)]
        self.es_val = ','.join('Z'+s for s in subs)+'->Z'
        self.es_grad = []
        for s in range(4):
            rest = [('Z'+subs[k]) for k in range(4) if k != s]
            self.es_grad.append(','.join(rest)+'->Z'+subs[s])
        self.bsub = ['Y'+s for s in subs]
    def ops(self, x):
        return [np.tensordot(x, b, axes=([-1], [0])) for b in self.bv]
    def _pp(self, v):
        return v.real if self.part == 're' else v.imag
    def val(self, x):
        x = np.atleast_2d(x)
        return self._pp(np.einsum(self.es_val, *self.ops(x)))
    def valgrad(self, x):
        """x (Z,128) -> value (Z,), gradient (Z,128)"""
        x = np.atleast_2d(x)
        ops = self.ops(x)
        g = np.zeros(x.shape, complex); v = None
        for s in range(4):
            G = np.einsum(self.es_grad[s], *[ops[k] for k in range(4) if k != s])
            nd = G.ndim-1
            g += np.tensordot(G, self.bv[s], axes=(list(range(1, nd+1)), list(range(1, nd+1))))
            if v is None:
                v = np.sum((G*ops[s]).reshape(len(x), -1), axis=1)
        return self._pp(v), self._pp(g)
    def name(self):
        return "%s[%s](%s)eps%s" % (self.part, ' '.join(self.letters), ','.join(self.subs), self.epsaxes)

X_NEUTRAL_TYPES = [  # one representative per conjugate pair
    ('R', 'Rc', 'R', 'Rc'), ('L', 'Lc', 'L', 'Lc'), ('F', 'Fc', 'F', 'Fc'), ('R', 'Rc', 'L', 'Lc'),
    ('R', 'Rc', 'F', 'Fc'), ('L', 'Lc', 'F', 'Fc'),
    ('R', 'Lc', 'F', 'F'), ('R', 'Lc', 'F', 'Fc'), ('R', 'Lc', 'Fc', 'Fc'),
    ('R', 'R', 'Lc', 'Lc'), ('F', 'F', 'F', 'F'), ('F', 'F', 'F', 'Fc'), ('R', 'Rc', 'F', 'F'), ('L', 'Lc', 'F', 'F')]

def build_basis(types=X_NEUTRAL_TYPES, npts=48, seed=7, verbose=True):
    rng = np.random.default_rng(seed)
    xs = rng.normal(size=(npts, NX))
    basis = []; report = []
    for letters in types:
        cands = enumerate_type(letters)
        rows = []; meta = []
        for (lt, ea, subs) in cands:
            ops = [np.tensordot(xs, basis_var(l, e), axes=([-1], [0])) for l, e in zip(lt, ea)]
            v = np.einsum(','.join('Z'+s for s in subs)+'->Z', *ops)
            rows.append(v.real); meta.append((lt, ea, subs, 're'))
            rows.append(v.imag); meta.append((lt, ea, subs, 'im'))
        M = np.array(rows)
        sv = np.linalg.svd(M, compute_uv=False)
        rank = int(np.sum(sv > 1e-9*sv[0]))
        # greedy selection of independent rows in enumeration order
        chosen = []; Q = np.zeros((0, npts))
        for r, row in enumerate(M):
            nr = np.linalg.norm(row)
            if nr < 1e-9: continue
            res = row - Q.T @ (Q @ row)
            if np.linalg.norm(res) > 1e-7*nr:
                Q = np.vstack([Q, res/np.linalg.norm(res)]); chosen.append(r)
                if len(chosen) == rank: break
        for r in chosen: basis.append(Inv(*meta[r]))
        report.append((letters, len(cands), rank))
        if verbose: print("type %-16s candidates %5d  numerical rank (real invariants) %d" % (' '.join(letters), len(cands), rank), flush=True)
    return basis, report
