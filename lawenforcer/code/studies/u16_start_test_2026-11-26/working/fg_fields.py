"""U16 test copy of Test FG fg_fields.py (two sextets X = X_R, Y = X_L; charges from U(1)_A x U(1)_rel in U(16)).
Original: Test FG: field content with an optional complex sextet X (6,1,1), on W1's conventions (W1 fields.py generalised).

Fields (complex; real canonical coordinates phi, z = (x + i y)/sqrt2):
  R Delta_R (10,1,3), L Delta_L (10,3,1), P Phi (1,2,2), S Sigma (15,2,2)  -- exactly W1's bases and generators;
  X sextet (6,1,1): X[i,j] antisymmetric, basis EX_k = (e_i e_j - e_j e_i)/sqrt2 (i<j), X -> U X U^T.
Real coordinate order follows the order of `names` (blocks [x_F, y_F]).
W1's modules are imported read-only (sys.dont_write_bytecode), invariants' slot tables are extended in memory only.
"""
import sys, pathlib, itertools
sys.dont_write_bytecode = True
import numpy as np
NOTES = pathlib.Path(__file__).resolve().parents[2]
W1 = NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'
GLS = NOTES / 'gl_mechanisms_2026-11-06' / 'gls'
for p in (str(W1), str(GLS)):
    if p not in sys.path:
        sys.path.insert(0, p)
import fields as w1f                      # noqa: E402 (read-only)
import invariants as w1i                  # noqa: E402 (read-only)
SU4, SU2, B10T, EP, ES = w1f.SU4, w1f.SU2, w1f.B10T, w1f.EP, w1f.ES
EPS = w1i.EPS

PAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]
EX = np.zeros((6, 4, 4), complex)
for k, (i, j) in enumerate(PAIRS):
    EX[k, i, j] = 1 / np.sqrt(2); EX[k, j, i] = -1 / np.sqrt(2)

NC = {'R': 30, 'L': 30, 'P': 4, 'S': 60, 'X': 6, 'Y': 6}
BASIS = {'R': B10T, 'L': B10T, 'P': EP, 'S': ES, 'X': EX, 'Y': EX}
# slot index tables for the contraction enumerator (in-memory extension of W1's IDX)
w1i.IDX['X'] = [('c', 1), ('c', 1)]
w1i.XCH['X'] = 1
w1i.IDX['Y'] = [('c', 1), ('c', 1)]
w1i.XCH['Y'] = 1
PQ = {'R': 0, 'L': 2, 'P': 1, 'S': 1, 'X': 0, 'Y': 2}   # U16 test: X = X_R (in S_RR^*), Y = X_L (in S_LL)

class Content:
    def __init__(self, names=('R', 'L', 'P')):
        self.fields = [(nm, NC[nm]) for nm in names]
        self.off = {}; o = 0
        for name, nc in self.fields:
            self.off[name] = o; o += 2 * nc
        self.n = o
        self.basis = {nm: BASIS[nm] for nm in names}
        self.nc = dict(self.fields)
        self._gens()

    def z(self, phi, name):
        o = self.off[name]; nc = self.nc[name]
        return (phi[o:o + nc] + 1j * phi[o + nc:o + 2 * nc]) / np.sqrt(2)

    def tensor(self, phi, name):
        return np.tensordot(self.z(phi, name), self.basis[name], axes=1)

    def dtensor(self, name):
        B = self.basis[name]
        return np.concatenate([B / np.sqrt(2), 1j * B / np.sqrt(2)], axis=0)

    def coords_from_tensor(self, name, T):
        B = self.basis[name].reshape(self.nc[name], -1)
        z = B.conj() @ T.reshape(-1)
        return np.concatenate([np.sqrt(2) * z.real, np.sqrt(2) * z.imag])

    def assemble(self, parts):
        phi = np.zeros(self.n)
        for name, T in parts.items():
            o = self.off[name]; nc = self.nc[name]
            phi[o:o + 2 * nc] = self.coords_from_tensor(name, T)
        return phi

    def norm2(self, phi, name):
        """|X|^2 = sum |z|^2 over the field."""
        o = self.off[name]; nc = self.nc[name]
        return 0.5 * float(phi[o:o + 2 * nc] @ phi[o:o + 2 * nc])

    def mask(self, name):
        m = np.zeros(self.n, bool); o = self.off[name]; m[o:o + 2 * self.nc[name]] = True
        return m

    def _gens(self):
        I2 = np.eye(2); I4 = np.eye(4)
        gens = []; fac = []
        for A in range(15):
            gens.append(('4', SU4[A])); fac.append(0)
        for A in range(3):
            gens.append(('L', SU2[A])); fac.append(1)
        for A in range(3):
            gens.append(('R', SU2[A])); fac.append(2)
        self.factor = np.array(fac)
        t = np.zeros((21, self.n, self.n))
        for A, (kind, T) in enumerate(gens):
            for name, nc in self.fields:
                o = self.off[name]
                for col in range(2 * nc):
                    e = np.zeros(self.n); e[o + col] = 1.0
                    F = self.tensor(e, name)
                    if name in ('R', 'L'):
                        H = F.reshape(8, 8)
                        if kind == '4':
                            G = np.kron(T, I2)
                        elif (kind == 'R' and name == 'R') or (kind == 'L' and name == 'L'):
                            G = np.kron(I4, T)
                        else:
                            G = np.zeros((8, 8))
                        dF = (1j * (G @ H + H @ G.T)).reshape(4, 2, 4, 2)
                    elif name == 'P':
                        dF = 1j * (T @ F) if kind == 'L' else (-1j * (F @ T) if kind == 'R' else np.zeros_like(F))
                    elif name == 'S':
                        if kind == '4':
                            dF = 1j * (np.einsum('ik,kjab->ijab', T, F) - np.einsum('ikab,kj->ijab', F, T))
                        elif kind == 'L':
                            dF = 1j * np.einsum('ac,ijcb->ijab', T, F)
                        else:
                            dF = -1j * np.einsum('ijac,cb->ijab', F, T)
                    elif name in ('X', 'Y'):
                        dF = 1j * (T @ F + F @ T.T) if kind == '4' else np.zeros_like(F)
                    t[A][o:o + 2 * nc, o + col] = self.coords_from_tensor(name, dF)
        self.t = t
        assert np.allclose(t, -t.transpose(0, 2, 1), atol=1e-12)

    def mass2(self, phi, g):
        gv = np.array([g[f] for f in self.factor])
        U = (self.t @ phi).T * gv
        return U.T @ U

def pq_charge(slots):
    return sum((-1 if cj else 1) * PQ[f] for f, cj in slots)

def xnum(slots):
    return sum((-1 if cj else 1) for f, cj in slots if f == 'X')

def build_basis(content, names, npts=500, seed=1, tol=1e-9, verbose=True):
    """W1's per-type QR rank selection, restricted to X-, PQ- and sextet-number-neutral slot types."""
    import scipy.linalg as sla
    rng = np.random.default_rng(seed)
    tlist = [s for s in w1i.types_list(names) if pq_charge(s) == 0]   # U16 test: no separate sextet number
    pts = [rng.normal(size=content.n) for _ in range(npts)]
    stacks = {}
    for f in names:
        T = np.array([content.tensor(p, f) for p in pts])
        stacks[(f, False)] = T; stacks[(f, True)] = T.conj()
    Vtype = {}; gmax = 0.0
    for slots in tlist:
        pats = w1i.patterns_for(slots)
        if not pats:
            continue
        V = np.array([w1i.eval_pattern_batch(stacks, tuple(slots), spec, neps) for spec, neps in pats])
        Vtype[tuple(slots)] = (pats, V); gmax = max(gmax, np.abs(V).max())
    basis = []; vals_all = []
    for slots in tlist:
        if tuple(slots) not in Vtype:
            continue
        pats, V = Vtype[tuple(slots)]
        R = np.concatenate([V.real, V.imag], axis=0)
        meta = [(p, 're') for p in pats] + [(p, 'im') for p in pats]
        nrm = np.linalg.norm(R, axis=1); ok = nrm > 1e-9 * gmax
        if not ok.any():
            continue
        Rn = R[ok] / nrm[ok, None]; meta = [m for m, o in zip(meta, ok) if o]
        q, r, piv = sla.qr(Rn.T, pivoting=True, mode='economic')
        d = np.abs(np.diag(r)); rank = int((d > tol * d[0]).sum())
        for i in piv[:rank]:
            (spec, neps), part = meta[i]
            basis.append((tuple(slots), spec, neps, part))
            v = w1i.eval_pattern_batch(stacks, tuple(slots), spec, neps)
            vals_all.append(v.real if part == 're' else v.imag)
        if verbose:
            print(f'  type {"".join(f + ("~" if cj else "") for f, cj in slots):10s}: {len(pats):5d} patterns -> rank {rank}', flush=True)
    V = np.array(vals_all); Vn = V / np.linalg.norm(V, axis=1, keepdims=True)
    s = np.linalg.svd(Vn, compute_uv=False); grank = int((s > tol * s[0]).sum())
    if verbose:
        print(f'total selected {len(basis)}, global rank {grank}', flush=True)
    if grank < len(basis):
        q, r, piv = sla.qr(Vn.T, pivoting=True, mode='economic')
        basis = [basis[i] for i in sorted(piv[:grank])]
    return basis

# ---------------- exact Racah-Speiser / Weyl count (gls_count method, extra U(1) for sextet number) ----------------
from collections import Counter
from fractions import Fraction
XCHG = {'R': 1, 'L': 1, 'P': 0, 'S': 0, 'X': 1, 'Y': 1}   # U(1)_X as in W1 (only R, L charged; X-neutrality = equal R+L counts)

def _colour(occ):
    return (occ[0] - occ[3], occ[1] - occ[3], occ[2] - occ[3])

def rep_weights(content):
    W = []
    e = [tuple(1 if k == i else 0 for k in range(4)) for i in range(4)]
    for name in content:
        q = PQ[name]; xq = XCHG[name]; sx = 0
        if name in ('R', 'L'):
            for i in range(4):
                for j in range(i, 4):
                    occ = [a + b for a, b in zip(e[i], e[j])]
                    for m in (2, 0, -2):
                        wL, wR = (0, m) if name == 'R' else (m, 0)
                        W.append((*_colour(occ), wL, wR, xq, q, sx))
        if name == 'P':
            for a in (1, -1):
                for b in (1, -1):
                    W.append((0, 0, 0, a, -b, xq, q, sx))
        if name == 'S':
            adj = [_colour([x - y for x, y in zip(e[i], e[j])]) for i in range(4) for j in range(4) if i != j] + [(0, 0, 0)] * 3
            for c in adj:
                for a in (1, -1):
                    for b in (1, -1):
                        W.append((*c, a, -b, xq, q, sx))
        if name in ('X', 'Y'):
            for i, j in PAIRS:
                occ = [a + b for a, b in zip(e[i], e[j])]
                W.append((*_colour(occ), 0, 0, xq, q, sx))
    return W + [tuple(-x for x in w) for w in W]

def count(content):
    def scale(D, k): return Counter({tuple(k * x for x in w): m for w, m in D.items()})
    def conv(A, B):
        out = Counter()
        for a, ma in A.items():
            for b, mb in B.items():
                out[tuple(x + y for x, y in zip(a, b))] += ma * mb
        return out
    def at(A, B, mu):
        s = 0
        for a, ma in A.items():
            b = tuple(m - x for m, x in zip(mu, a))
            if b in B: s += ma * B[b]
        return s
    D1 = Counter(rep_weights(content)); D2 = scale(D1, 2); D3 = scale(D1, 3); D4 = scale(D1, 4); D11 = conv(D1, D1)
    def sym4(mu):
        return Fraction(at(D11, D11, mu) + 6 * at(D11, D2, mu) + 3 * at(D2, D2, mu) + 8 * at(D1, D3, mu) + 6 * D4.get(mu, 0), 24)
    rho4 = (3, 2, 1, 0); total = Fraction(0)
    for perm in itertools.permutations(range(4)):
        sgn = 1; p = list(perm)
        for i in range(4):
            for j in range(i + 1, 4):
                if p[i] > p[j]: sgn = -sgn
        srho = [rho4[p[i]] for i in range(4)]
        dc = _colour([rho4[i] - srho[i] for i in range(4)])
        for sL in (1, -1):
            for sR in (1, -1):
                total += sgn * sL * sR * sym4((*dc, 1 - sL, 1 - sR, 0, 0, 0))
    return total
