# Generalised Pati-Salam LR model with optional colour sextets.  Adapted from
# vacuum_selection_audit_2026-11-24/working/rg/model.py (read-only original).
# CONTENT (env var SX_CONTENT):
#   'B2' : Delta_R (10,1,3), Delta_L (10,3,1), Phi (1,2,2)               NX = 60+60+8   = 128 (identical to model.py)
#   'S2' : full H_R, H_L in Sym^2(C^8) = triplet + sextet each              NX = 72+72+8   = 152
#          coordinates of H_R: first 60 = triplet (same as model.py), next 12 = sextet (A_ab eps_ij)
#          Yukawa: per family fT_i on the triplet, fS_i on the sextet part of H (S2R: fS=fT ; S2R-0: fS=0)
#   'S1' : B2 + one complex sextet S (6,1,1) (4x4 antisymmetric), no Yukawa   NX = 60+60+8+12 = 140
# Normalisation: Tr H^dag H + Tr Phi^dag Phi + tr S^dag S = 1/2 |x|^2 (canonical kinetic terms).
import os, numpy as np, itertools

CONTENT = os.environ.get('SX_CONTENT', 'B2')
assert CONTENT in ('B2', 'S2', 'S1')
s2 = np.sqrt(2)

def sym_basis(n):
    out = []
    for a in range(n):
        for b in range(a, n):
            M = np.zeros((n, n))
            if a == b: M[a, a] = 1
            else: M[a, b] = M[b, a] = 1/s2
            out.append(M)
    return out
def asym_basis(n):
    out = []
    for a in range(n):
        for b in range(a+1, n):
            M = np.zeros((n, n)); M[a, b] = 1/s2; M[b, a] = -1/s2; out.append(M)
    return out
S4 = sym_basis(4); S2b = sym_basis(2); A4 = asym_basis(4)
EPSN = np.array([[0., 1.], [-1., 0.]])/s2
BD = np.array([np.einsum('ab,ij->aibj', S, t) for S in S4 for t in S2b])           # (30,4,2,4,2) triplet
BS6 = np.array([np.einsum('ab,ij->aibj', A, EPSN) for A in A4])                   # (6,4,2,4,2)  sextet inside H
BF = np.zeros((4, 2, 2))
for i in range(2):
    for j in range(2): BF[2*i+j, i, j] = 1

if CONTENT == 'B2':
    NH = 30; NS = 0
elif CONTENT == 'S2':
    NH = 36; NS = 0
else:
    NH = 30; NS = 6
BH = BD if NH == 30 else np.concatenate([BD, BS6])
OR, OL, OF, OS = 0, 2*NH, 4*NH, 4*NH+8
NX = 4*NH+8+2*NS
BR = np.zeros((NX, 4, 2, 4, 2), complex); BL = np.zeros((NX, 4, 2, 4, 2), complex)
BP = np.zeros((NX, 2, 2), complex); BSS = np.zeros((NX, 4, 4), complex)
for k in range(NH):
    BR[OR+2*k] = BH[k]/s2; BR[OR+2*k+1] = 1j*BH[k]/s2
    BL[OL+2*k] = BH[k]/s2; BL[OL+2*k+1] = 1j*BH[k]/s2
for k in range(4):
    BP[OF+2*k] = BF[k]/s2; BP[OF+2*k+1] = 1j*BF[k]/s2
for k in range(NS):
    BSS[OS+2*k] = A4[k]/s2; BSS[OS+2*k+1] = 1j*A4[k]/s2
BASIS = {'R': BR, 'Rc': BR.conj(), 'L': BL, 'Lc': BL.conj(), 'F': BP, 'Fc': BP.conj(), 'S': BSS, 'Sc': BSS.conj()}
SEXT_IDX = []   # coordinates belonging to sextets
if CONTENT == 'S2': SEXT_IDX = list(range(OR+60, OR+72))+list(range(OL+60, OL+72))
if CONTENT == 'S1': SEXT_IDX = list(range(OS, OS+12))

def fields(x):
    """x (...,NX) -> HR, HL (...,4,2,4,2), Phi (...,2,2), S (...,4,4)"""
    return (np.tensordot(x, BR, axes=([-1], [0])), np.tensordot(x, BL, axes=([-1], [0])),
            np.tensordot(x, BP, axes=([-1], [0])), np.tensordot(x, BSS, axes=([-1], [0])))
def coords(HR, HL, Phi, S=None):
    x = np.real(np.einsum('naibj,aibj->n', BR.conj(), HR)) + np.real(np.einsum('naibj,aibj->n', BL.conj(), HL)) \
        + np.real(np.einsum('nij,ij->n', BP.conj(), Phi))
    if S is not None: x = x+np.real(np.einsum('nab,ab->n', BSS.conj(), S))
    return 2*x
def split_TS(H):
    """triplet / sextet parts of a (..,4,2,4,2) tensor (colour symmetric / antisymmetric)."""
    Hs = np.swapaxes(H, -4, -2)
    return 0.5*(H+Hs), 0.5*(H-Hs)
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
def act(gen, grp, HR, HL, Phi, S):
    if grp == '4':
        dR = 1j*(np.einsum('ac,cibj->aibj', gen, HR)+np.einsum('bc,aicj->aibj', gen, HR))
        dL = 1j*(np.einsum('ac,cibj->aibj', gen, HL)+np.einsum('bc,aicj->aibj', gen, HL))
        dP = 0*Phi; dS = 1j*(gen @ S + S @ gen.T)
    elif grp == 'R':
        dR = 1j*(np.einsum('ik,akbj->aibj', gen, HR)+np.einsum('jk,aibk->aibj', gen, HR))
        dL = 0*HL; dP = -1j*Phi @ gen; dS = 0*S
    else:
        dL = 1j*(np.einsum('ik,akbj->aibj', gen, HL)+np.einsum('jk,aibk->aibj', gen, HL))
        dR = 0*HR; dP = 1j*gen @ Phi; dS = 0*S
    return dR, dL, dP, dS
GROUPS = ['4']*15+['L']*3+['R']*3
GENS = T4+T2+T2
EYE = np.eye(NX)
def build_thetas():
    ths = []
    for gen, grp in zip(GENS, GROUPS):
        th = np.zeros((NX, NX))
        for i in range(NX):
            th[:, i] = coords(*act(gen, grp, *fields(EYE[i])))
        assert np.allclose(th, -th.T, atol=1e-12)
        ths.append(th)
    return ths
THETAS = build_thetas()
# ---------------- fermions ----------------
# per family: psi_L (8: index 2a+i), psi^c (8).  48 Weyl.  Couplings: fT (3), fS (3), y.
def MF_blocks(x):
    """returns (AT, AS, B): 16x16 blocks; AT = triplet Majorana, AS = sextet Majorana (zero unless S2), B = Dirac."""
    HR, HL, Ph, S = fields(x)
    TR, SR = split_TS(HR); TL, SL = split_TS(HL)
    AT = np.zeros((16, 16), complex); AT[:8, :8] = TL.reshape(8, 8).conj(); AT[8:, 8:] = TR.reshape(8, 8)
    AS = np.zeros((16, 16), complex); AS[:8, :8] = SL.reshape(8, 8).conj(); AS[8:, 8:] = SR.reshape(8, 8)
    B = np.zeros((16, 16), complex); K = np.kron(np.eye(4), Ph.conj()); B[:8, 8:] = K; B[8:, :8] = K.T
    return AT, AS, B
def MF(x, fT, fS, y):
    AT, AS, B = MF_blocks(x)
    M = np.zeros((48, 48), complex)
    for i in range(3):
        M[16*i:16*i+16, 16*i:16*i+16] = fT[i]*AT + fS[i]*AS + (y*B if i == 2 else 0)
    return M
def Ys_of(fT, fS, y): return np.array([MF(EYE[i], fT, fS, y) for i in range(NX)])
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
# ---------------- discrete symmetries ----------------
def lin_map(fn):
    M = np.zeros((NX, NX))
    for i in range(NX):
        M[:, i] = coords(*fn(*fields(EYE[i])))
    return M
PMAT = lin_map(lambda R, L, P, S: (L, R, P.conj().T, S))
CPMAT = lin_map(lambda R, L, P, S: (R.conj(), L.conj(), P.conj(), S.conj()))
# ---------------- invariants ----------------
EPS = np.array([[0., 1.], [-1., 0.]])
SLOTS = {'R': [('c', 'u'), ('r', 'u'), ('c', 'u'), ('r', 'u')], 'Rc': [('c', 'd'), ('r', 'd'), ('c', 'd'), ('r', 'd')],
         'L': [('c', 'u'), ('l', 'u'), ('c', 'u'), ('l', 'u')], 'Lc': [('c', 'd'), ('l', 'd'), ('c', 'd'), ('l', 'd')],
         'F': [('l', 'u'), ('r', 'd')], 'Fc': [('l', 'd'), ('r', 'u')],
         'S': [('c', 'u'), ('c', 'u')], 'Sc': [('c', 'd'), ('c', 'd')]}
def apply_eps(T, axes, offset=1):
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
    slots = [(o, ax)+SLOTS[l][ax] for o, l in enumerate(letters) for ax in range(len(SLOTS[l]))]
    cu = [s for s in slots if s[2] == 'c' and s[3] == 'u']; cd = [s for s in slots if s[2] == 'c' and s[3] == 'd']
    if len(cu) != len(cd): return []
    out = []
    grp_match = {}
    for g in 'rl':
        gs = [s for s in slots if s[2] == g]
        if len(gs) % 2: return []
        grp_match[g] = [mm for mm in matchings(gs) if not any(a[0] == b[0] for a, b in mm)]
    pool = 'abcdefghijklmnopqrstuvwxyz'
    for perm in itertools.permutations(range(len(cd))):
        cpairs = [(cu[i], cd[perm[i]]) for i in range(len(cu))]
        for mr in grp_match['r']:
            for ml in grp_match['l']:
                idx = {}; eps_axes = [[] for _ in letters]; n = 0
                for a, b in cpairs+mr+ml:
                    ch = pool[n]; n += 1
                    idx[(a[0], a[1])] = ch; idx[(b[0], b[1])] = ch
                    if a[2] != 'c' and a[3] == b[3]:
                        eps_axes[b[0]].append(b[1])
                subs = [''.join(idx[(o, ax)] for ax in range(len(SLOTS[l]))) for o, l in enumerate(letters)]
                out.append((tuple(letters), tuple(tuple(e) for e in eps_axes), subs))
    return out
class Inv:
    def __init__(self, letters, epsaxes, subs, part):
        self.letters, self.epsaxes, self.subs, self.part = letters, epsaxes, subs, part
        self.bv = [basis_var(l, e) for l, e in zip(letters, epsaxes)]
        self.es_val = ','.join('Z'+s for s in subs)+'->Z'
        self.es_grad = []
        for s in range(4):
            rest = [('Z'+subs[k]) for k in range(4) if k != s]
            self.es_grad.append(','.join(rest)+'->Z'+subs[s])
    def ops(self, x):
        return [np.tensordot(x, b, axes=([-1], [0])) for b in self.bv]
    def _pp(self, v):
        return v.real if self.part == 're' else v.imag
    def val(self, x):
        x = np.atleast_2d(x)
        return self._pp(np.einsum(self.es_val, *self.ops(x)))
    def valgrad(self, x):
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
    def spec(self): return (self.letters, self.epsaxes, self.subs, self.part)

# gauge + U(1)_X + U(1)_PQ (+ U(1)_S for S1) neutral quartic types (one representative per conjugate pair)
TYPES = [('R', 'Rc', 'R', 'Rc'), ('L', 'Lc', 'L', 'Lc'), ('F', 'Fc', 'F', 'Fc'), ('R', 'Rc', 'L', 'Lc'),
         ('R', 'Rc', 'F', 'Fc'), ('L', 'Lc', 'F', 'Fc'), ('R', 'Lc', 'F', 'F')]
if CONTENT == 'S1':
    TYPES += [('S', 'Sc', 'S', 'Sc'), ('S', 'Sc', 'R', 'Rc'), ('S', 'Sc', 'L', 'Lc'), ('S', 'Sc', 'F', 'Fc')]

def build_basis(types=None, npts=None, seed=7, verbose=True):
    types = TYPES if types is None else types
    npts = npts or 60
    rng = np.random.default_rng(seed)
    xs = rng.normal(size=(npts, NX))
    basis = []; report = []
    for letters in types:
        cands = enumerate_type(letters)
        rows = []; meta = []; opc = {}
        for (lt, ea, subs) in cands:
            for l, e in zip(lt, ea):
                if (l, e) not in opc: opc[(l, e)] = np.tensordot(xs, basis_var(l, e), axes=([-1], [0]))
            ops = [opc[(l, e)] for l, e in zip(lt, ea)]
            v = np.einsum(','.join('Z'+s for s in subs)+'->Z', *ops)
            rows.append(v.real); meta.append((lt, ea, subs, 're'))
            rows.append(v.imag); meta.append((lt, ea, subs, 'im'))
        M = np.array(rows)
        sv = np.linalg.svd(M, compute_uv=False)
        rank = int(np.sum(sv > 1e-9*sv[0]))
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
