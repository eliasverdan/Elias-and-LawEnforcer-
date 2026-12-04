"""rr4_engine.py - reduced-arena engine for RR4 (Test HG-1, residue run-down, 12 Nov 2026). Import-safe.

Arena RA (PROTOCOL_RR4.txt s.3): SU(4) x SU(2)_R; D = Delta (10,1,3); E = phi2 = conj(Delta-bar), also (10,1,3);
Y = complex singlet; n_f families of psi^c (4bar,1,2) with the Majorana coupling f to Delta only.
Real coordinates z: each complex field v = (x + i y)/sqrt2, coordinates [x, y].
Bases and normalisations of the (10,1,3) are those of heterotic_gate_2026-10-28/working/hg_checks.py (rebuilt here).
The one-loop beta functional is the record's betacore.Model (copied unchanged); only the basis/content are new.
"""
import numpy as np
from betacore import Model, yukawa_beta_matrices

PI16 = 16 * np.pi ** 2


# ---------------------------------------------------------------- algebra (as hg_checks.py)
def su_n_generators(n):
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; gens.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; gens.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for i in range(k):
            m[i, i] = 1
        m[k, k] = -k
        gens.append(m / np.sqrt(2 * k * (k + 1)))
    return gens


T4 = su_n_generators(4)
E10 = []
for i in range(4):
    for j in range(i, 4):
        m = np.zeros((4, 4), complex)
        if i == j:
            m[i, i] = 1
        else:
            m[i, j] = m[j, i] = 1 / np.sqrt(2)
        E10.append(m)
E10 = np.array(E10)


def rep10(T):
    return np.array([[np.trace(E10[k].conj().T @ (T @ E10[l] + E10[l] @ T.T)) for l in range(10)] for k in range(10)])


T10 = [rep10(T) for T in T4]
eps3 = np.zeros((3, 3, 3))
for (i, j, k), s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
    eps3[i, j, k] = s
L3 = [-1j * eps3[k] for k in range(3)]
I10, I3, I30 = np.eye(10), np.eye(3), np.eye(30)
G4 = [np.kron(t, I3) for t in T10]
G2 = [np.kron(I10, l) for l in L3]
GEN = G4 + G2
GEN_FACTOR = ['4'] * 15 + ['R'] * 3


def vec_from_S(Slist):
    c = np.array([[np.trace(E10[k].conj().T @ Slist[m]) for m in range(3)] for k in range(10)])
    v = c.reshape(-1)
    return v / np.linalg.norm(v)


def S_from_vec(v):
    c = v.reshape(10, 3)
    return [np.einsum('k,kij->ij', c[:, m], E10) for m in range(3)]


e4 = np.zeros(4); e4[3] = 1
t_iso = np.array([1, 1j, 0]) / np.sqrt(2)
t_real = np.array([0, 0, 1.0])
A_rank1 = np.outer(e4, e4).astype(complex)
A_rank4 = np.eye(4, dtype=complex) / 2
A_rank2 = (np.diag([0, 0, 1, 1]) / np.sqrt(2)).astype(complex)
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
epsm = np.array([[0, 1], [-1, 0]], complex)


def factorised(A, t):
    return vec_from_S([A * t[m] for m in range(3)])


def block34(M2):
    M = np.zeros((4, 4), complex)
    M[2:, 2:] = M2
    return M


ORBITS = {
    'D5': factorised(A_rank1, t_iso), 'CB': factorised(A_rank1, t_real), 'KB': factorised(A_rank4, t_iso),
    'KB-real': factorised(A_rank4, t_real), 'rank-2': factorised(A_rank2, t_iso),
    'rank-2-real': factorised(A_rank2, t_real), 'LK': vec_from_S([block34(sig[m] @ epsm) for m in range(3)]),
}


def stabiliser_dim(v):
    cols = np.array([g @ v for g in GEN]).T
    s = np.linalg.svd(np.vstack([cols.real, cols.imag]), compute_uv=False)
    return int(np.sum(s < 1e-6 * max(s.max(), 1e-300)))


def moment(v):
    mu4 = np.array([np.real(np.vdot(v, g @ v)) for g in G4])
    mu2 = np.array([np.real(np.vdot(v, g @ v)) for g in G2])
    return mu4, mu2


def dterm(v, g4sq=1.0, gRsq=1.0):
    mu4, mu2 = moment(v)
    return 0.5 * (g4sq * mu4 @ mu4 + gRsq * mu2 @ mu2)


# ---------------------------------------------------------------- projectors on (10,1,3) x (10,1,3)
def _joint_projectors():
    GA = [np.kron(g, I30) + np.kron(I30, g) for g in G4]
    GB = [np.kron(g, I30) + np.kron(I30, g) for g in G2]
    C4 = sum(g @ g for g in GA); C2 = sum(g @ g for g in GB)
    Hm = C4 + np.pi * C2
    Hm = 0.5 * (Hm + Hm.conj().T)
    w, U = np.linalg.eigh(Hm)
    keys = {}
    for idx in range(len(w)):
        u = U[:, idx]
        key = (round(float(np.real(np.vdot(u, C4 @ u))), 5), round(float(np.real(np.vdot(u, C2 @ u))), 5))
        keys.setdefault(key, []).append(idx)
    SWAP = np.zeros((900, 900))
    for i in range(30):
        for j in range(30):
            SWAP[i * 30 + j, j * 30 + i] = 1
    out = []
    name4 = {6.0: "20'", 8.0: "45", 12.0: "35"}
    for key in sorted(keys):
        Q = U[:, keys[key]].conj().T                      # d x 900, orthonormal rows; P = Q^dag Q
        P = Q.conj().T @ Q
        sgn = float(np.real(np.trace(P @ SWAP)) / len(keys[key]))
        assert abs(abs(sgn) - 1) < 1e-8, sgn
        j = {0.0: 0, 2.0: 1, 6.0: 2}[key[1]]
        d = len(keys[key])
        lab = f"({name4[key[0]]},1,{2 * j + 1})"
        assert d == {"20'": 20, "45": 45, "35": 35}[name4[key[0]]] * (2 * j + 1), (lab, d)
        out.append(dict(label=lab, c4=key[0], c2=key[1], dim=d, sym=int(round(sgn)), Q=Q, P=P))
    return out


IRREPS = _joint_projectors()                 # 9 parts, sorted by (c4, c2)
SYM = [r for r in IRREPS if r['sym'] == 1]   # 5 parts: (20',1,1), (20',1,5), (45,1,3), (35,1,1), (35,1,5)
SYM_LABELS = [r['label'] for r in SYM]
assert SYM_LABELS == ["(20',1,1)", "(20',1,5)", "(45,1,3)", "(35,1,1)", "(35,1,5)"], SYM_LABELS
I_CARTAN = SYM_LABELS.index("(35,1,5)")
I_20 = SYM_LABELS.index("(20',1,1)")
PSYM = np.array([r['P'] for r in SYM])       # (5, 900, 900)


def fvec(v):
    """weights of v (x) v in the five symmetric parts (sum = |v|^4)."""
    w = np.kron(v, v)
    return np.array([np.real(np.vdot(w, P @ w)) for P in PSYM])


# ---------------------------------------------------------------- content and basis
class Content:
    """fields: list of names from 'D', 'E' (30 complex each) and 'Y' (1 complex)."""
    def __init__(self, fields):
        self.fields = list(fields)
        self.nc = {f: (1 if f == 'Y' else 30) for f in self.fields}
        self.off = {}; o = 0
        for f in self.fields:
            self.off[f] = o; o += 2 * self.nc[f]
        self.n = o
        self.sl = {f: slice(self.off[f], self.off[f] + 2 * self.nc[f]) for f in self.fields}
        # linear maps z -> complex field
        self.A = {}
        for f in self.fields:
            A = np.zeros((self.nc[f], self.n), complex)
            o = self.off[f]; nc = self.nc[f]
            A[:, o:o + nc] = np.eye(nc) / np.sqrt(2)
            A[:, o + nc:o + 2 * nc] = 1j * np.eye(nc) / np.sqrt(2)
            self.A[f] = A
        # real antisymmetric gauge generators: delta v = i G v on D and on E; Y neutral
        t = np.zeros((18, self.n, self.n))
        for a, G in enumerate(GEN):
            Gr, Gi = G.real, G.imag
            blk = np.block([[-Gi, -Gr], [Gr, -Gi]])
            for f in self.fields:
                if f != 'Y':
                    t[a][self.sl[f], self.sl[f]] = blk
        assert np.allclose(t, -t.transpose(0, 2, 1), atol=1e-12)
        self.t = t

    def cfield(self, z, f):
        return self.A[f] @ z

    def assemble(self, **parts):
        z = np.zeros(self.n)
        for f, v in parts.items():
            v = np.atleast_1d(np.asarray(v, complex))
            o = self.off[f]; nc = self.nc[f]
            z[o:o + nc] = np.sqrt(2) * v.real; z[o + nc:o + 2 * nc] = np.sqrt(2) * v.imag
        return z


class PBasis:
    """quartic invariants: ('PP', irrep index r, a, b) = |P_r(phi_a (x) phi_b)|^2; ('YN', a) = |Y|^2 |phi_a|^2;
    ('Y4',) = |Y|^4. Interface as betacore.Basis needs: K, groups, deg, val, hess."""
    def __init__(self, content):
        C = self.C = content
        self.groups = list(C.fields)
        terms = []; names = []
        dec = [f for f in C.fields if f != 'Y']
        for f in dec:
            for r, R in enumerate(IRREPS):
                if R['sym'] == 1:
                    terms.append(('PP', r, f, f)); names.append(f"{f}{f}:{R['label']}")
        if len(dec) == 2:
            for r, R in enumerate(IRREPS):
                terms.append(('PP', r, dec[0], dec[1])); names.append(f"{dec[0]}{dec[1]}:{R['label']}")
        if 'Y' in C.fields:
            for f in dec:
                terms.append(('YN', f)); names.append(f"|Y|^2|{f}|^2")
            terms.append(('Y4',)); names.append('|Y|^4')
        self.terms = terms; self.names = names; self.K = len(terms)
        self.deg = np.zeros((self.K, len(self.groups)), int)
        for m, tm in enumerate(terms):
            if tm[0] == 'PP':
                self.deg[m, self.groups.index(tm[2])] += 2; self.deg[m, self.groups.index(tm[3])] += 2
            elif tm[0] == 'YN':
                self.deg[m, self.groups.index('Y')] += 2; self.deg[m, self.groups.index(tm[1])] += 2
            else:
                self.deg[m, self.groups.index('Y')] += 4
        self.index = {nm: i for i, nm in enumerate(names)}

    def val(self, z):
        C = self.C
        out = np.zeros(self.K)
        cf = {f: C.cfield(z, f) for f in C.fields}
        for m, tm in enumerate(self.terms):
            if tm[0] == 'PP':
                u = IRREPS[tm[1]]['Q'] @ np.kron(cf[tm[2]], cf[tm[3]])
                out[m] = np.real(np.vdot(u, u))
            elif tm[0] == 'YN':
                out[m] = abs(cf['Y'][0]) ** 2 * np.real(np.vdot(cf[tm[1]], cf[tm[1]]))
            else:
                out[m] = abs(cf['Y'][0]) ** 4
        return out

    def hess(self, z):
        C = self.C; n = C.n
        H = np.zeros((self.K, n, n))
        cf = {f: C.cfield(z, f) for f in C.fields}
        for m, tm in enumerate(self.terms):
            if tm[0] == 'PP':
                R = IRREPS[tm[1]]; Q = R['Q']
                a, b = cf[tm[2]], cf[tm[3]]; A, B = C.A[tm[2]], C.A[tm[3]]
                Kmat = (np.einsum('ip,j->ijp', A, b) + np.einsum('i,jp->ijp', a, B)).reshape(900, n)
                QK = Q @ Kmat
                u = Q @ np.kron(a, b)
                M = (Q.conj().T @ u).reshape(30, 30)
                N = A.T @ M.conj() @ B
                H[m] = 2 * np.real(QK.conj().T @ QK) + 2 * np.real(N + N.T)
            elif tm[0] == 'YN':
                sY, sa = C.sl['Y'], C.sl[tm[1]]
                zY, za = z[sY], z[sa]
                nY, na = 0.5 * zY @ zY, 0.5 * za @ za
                H[m][sY, sY] = na * np.eye(2)
                H[m][sa, sa] = nY * np.eye(60)
                H[m][sY, sa] = np.outer(zY, za); H[m][sa, sY] = np.outer(za, zY)
            else:
                sY = C.sl['Y']; zY = z[sY]
                H[m][sY, sY] = (zY @ zY) * np.eye(2) + 2 * np.outer(zY, zY)
        return H


# ---------------------------------------------------------------- fermions
def majorana_unit(vD):
    """Majorana mass matrix of psi^c (8x8, one family) at unit f: (1/sqrt2) sum_m S_m (x) sigma_m eps.
    K10's convention: its singular value at D5 is |Delta| (m_N(D5) = f |Delta|)."""
    S = S_from_vec(vD)
    return sum(np.kron(S[m], sig[m] @ epsm) for m in range(3)) / np.sqrt(2)


def fermion_generators():
    """generators on psi^c making psi^T M_F(Delta) psi invariant; found by test among sign/conjugation choices."""
    rng = np.random.default_rng(3)
    v = rng.normal(size=30) + 1j * rng.normal(size=30)
    out = []
    for a, G in enumerate(GEN):
        dM = majorana_unit(1j * G @ v)                     # linear in v: M(i G v)
        M = majorana_unit(v)
        if a < 15:
            cands = [-np.kron(T4[a].conj(), np.eye(2)), np.kron(T4[a], np.eye(2))]
        else:
            k = a - 15
            cands = [s * np.kron(np.eye(4), h) for s in (1, -1) for h in (sig[k] / 2, sig[k].conj() / 2)]
        ok = [Gp for Gp in cands if np.allclose(dM + 1j * (Gp.T @ M + M @ Gp), 0, atol=1e-10)]
        assert ok, f'no fermion generator for gauge generator {a}'
        out.append((GEN_FACTOR[a], ok[0]))
    return out


FERM_GENS = fermion_generators()


def build_model(fields, npts=None, seed=11, verbose=False):
    C = Content(fields)
    B = PBasis(C)

    def M_f(z):
        if 'D' not in C.fields:
            return np.zeros((8, 8), complex)
        return majorana_unit(C.cfield(z, 'D'))
    M = Model(B, C.t, GEN_FACTOR, dict(C.sl), {'f': M_f}, FERM_GENS, ['4', 'R'])
    M.C = C
    M.fit(npts=npts, seed=seed, verbose=verbose)
    return M


def beta_parts(model, c, g, nf, f):
    """the four pieces of 16 pi^2 dc/dln(mu): scalar loop, gauge loop, fermion loop, anomalous dimensions."""
    sc = 0.5 * np.einsum('mkl,k,l->m', model.Gm, c, c)
    ga = np.zeros_like(c)
    for (f1, f2), T in model.Tm.items():
        ga = ga + 1.5 * g[f1] ** 2 * g[f2] ** 2 * T
    fe = -nf * f ** 4 * model.Fm.get(('f', 'f', 'f', 'f'), np.zeros_like(c))
    gam = np.zeros(len(model.B.groups))
    for i, gname in enumerate(model.B.groups):
        gam[i] = model.Y2[(gname, 'f')] * nf * f ** 2 - 3.0 * sum(model.C2[(gname, fa)] * g[fa] ** 2 for fa in ('4', 'R'))
    an = (model.B.deg @ gam) * c
    return sc, ga, fe, an


def gauge_b(model, active_scalar_fields=None):
    """one-loop b_a (16 pi^2 dg/dln mu = -b g^3): 11/3 C2(G) - 2/3 S2(Weyl) - 1/6 S2(real scalars); three families of
    psi_L (4,2,1) + psi^c (4bar,1,2) always; scalars = the model's fields."""
    out = {}
    for fa, C2G, ia in (('4', 4.0, 0), ('R', 2.0, 15)):
        S2s = -np.trace(model.t[ia] @ model.t[ia])
        Gp = FERM_GENS[ia][1]
        S2w = 3 * np.real(np.trace(Gp @ Gp))                      # psi^c, three families
        if fa == '4':
            S2w += 3 * np.real(np.trace(np.kron(T4[0], np.eye(2)) @ np.kron(T4[0], np.eye(2))))   # psi_L
        out[fa] = 11.0 / 3.0 * C2G - 2.0 / 3.0 * S2w - 1.0 / 6.0 * S2s
    return out


def ferm_C2(g):
    C2 = np.zeros((8, 8), complex)
    for fa, G in FERM_GENS:
        C2 += g[fa] ** 2 * G @ G
    return C2


class Flow:
    """state y = [c (K), g4, gR, f]; independent variable t = ln(M_s^2/mu^2), so d/dt = -(1/2) d/dln(mu)."""
    def __init__(self, model, nf):
        self.M = model; self.nf = nf; self.K = model.B.K
        self.b = gauge_b(model)
        self.has_f = 'D' in model.C.fields
        # v2 (speed only): the engine's Yukawa beta, betacore.yukawa_beta_matrices, is cubic in (f, g4, gR) for equal
        # families: 16 pi^2 beta_f = a f^3 - f (c4 g4^2 + cR gR^2). The three constants are read off the engine's own
        # function once per (model, n_f) and the form is checked against it at an unrelated point.
        key = (id(model), nf)
        if key not in Flow._ycache:
            def direct(f, g4, gR):
                out, res = yukawa_beta_matrices(model.Ya, [{'f': f}] * nf, ferm_C2({'4': g4, 'R': gR}))
                assert res < 1e-10, res
                return float(out[0]['f'])
            a = direct(1.0, 0.0, 0.0)
            c4 = a - direct(1.0, 1.0, 0.0); cR = a - direct(1.0, 0.0, 1.0)
            chk = direct(0.83, 0.7, 0.55)
            assert abs(chk - (a * 0.83 ** 3 - 0.83 * (c4 * 0.49 + cR * 0.3025))) < 1e-10
            Flow._ycache[key] = (a, c4, cR)
        self.ya, self.yc4, self.ycR = Flow._ycache[key]

    _ycache = {}

    def rhs(self, t, y):
        K = self.K
        c = y[:K]; g = {'4': y[K], 'R': y[K + 1]}; f = y[K + 2]
        bc = self.M.beta_c(c, g, {('f', 'f', 'f', 'f'): self.nf * f ** 4}, {'f': self.nf * f ** 2})
        bg4 = -self.b['4'] * g['4'] ** 3; bgR = -self.b['R'] * g['R'] ** 3
        bf = self.ya * f ** 3 - f * (self.yc4 * g['4'] ** 2 + self.ycR * g['R'] ** 2)
        return -0.5 * np.concatenate([bc, [bg4, bgR, bf]]) / PI16


# ---------------------------------------------------------------- boundary condition (supersymmetric form)
def casimir_e(R):
    """eigenvalues of sum_a G_a (x) G_a on the part R, per factor: (C(R) - 2 C(10,1,3))/2."""
    return 0.5 * (R['c4'] - 9.0), 0.5 * (R['c2'] - 4.0)


def boundary_full(basis, g2, y2, w20):
    """coefficients of V_D + V_F + V_20 on the full basis (fields D, E, Y); g2 = g^2 for both factors, y2 = |y|^2."""
    c = np.zeros(basis.K)
    for r, R in enumerate(IRREPS):
        e4, e2 = casimir_e(R)
        if R['sym'] == 1:
            for f in ('D', 'E'):
                c[basis.index[f"{f}{f}:{R['label']}"]] += 0.5 * g2 * (e4 + e2)
        c[basis.index[f"DE:{R['label']}"]] += -g2 * (e4 + e2) + y2 * R['sym']
    c[basis.index['|Y|^2|D|^2']] += y2; c[basis.index['|Y|^2|E|^2']] += y2
    for f in ('D', 'E'):
        c[basis.index[f"{f}{f}:(20',1,1)"]] += w20 * g2
    return c


def V_susy_direct(C, z, g2, y2, w20):
    """the same potential written from the fields: D-terms, F_Y, F_Delta, F_Delta-bar and the two 20' weights."""
    vD, vE, vY = C.cfield(z, 'D'), C.cfield(z, 'E'), C.cfield(z, 'Y')[0]
    VD = 0.0
    for G in GEN:
        mu = np.real(np.vdot(vD, G @ vD)) - np.real(np.vdot(vE, G @ vE))
        VD += 0.5 * g2 * mu ** 2
    dbar = vE.conj()                                             # Delta-bar
    FY = y2 * abs(np.sum(vD * dbar)) ** 2
    FD = y2 * abs(vY) ** 2 * (np.real(np.vdot(vD, vD)) + np.real(np.vdot(dbar, dbar)))
    P20 = SYM[I_20]['P']
    V20 = w20 * g2 * (np.real(np.vdot(np.kron(vD, vD), P20 @ np.kron(vD, vD)))
                      + np.real(np.vdot(np.kron(vE, vE), P20 @ np.kron(vE, vE))))
    return VD + FY + FD + V20


def light_map(full_basis, light_basis, cos2):
    """matrix L with c_light = L c_full: the full potential restricted to D = cos th chi, E = sin th e^{i a} chi."""
    sin2 = 1.0 - cos2
    L = np.zeros((light_basis.K, full_basis.K))
    for R in SYM:
        i = light_basis.index[f"DD:{R['label']}"]
        L[i, full_basis.index[f"DD:{R['label']}"]] = cos2 ** 2
        L[i, full_basis.index[f"EE:{R['label']}"]] = sin2 ** 2
        L[i, full_basis.index[f"DE:{R['label']}"]] = cos2 * sin2
    if '|Y|^4' in light_basis.index:
        L[light_basis.index['|Y|^2|D|^2'], full_basis.index['|Y|^2|D|^2']] = cos2
        L[light_basis.index['|Y|^2|D|^2'], full_basis.index['|Y|^2|E|^2']] = sin2
        L[light_basis.index['|Y|^4'], full_basis.index['|Y|^4']] = 1.0
    return L


# ---------------------------------------------------------------- minimisation over the chi sphere
# v2 (after DEV run 1, speed only): the quartic form is evaluated on Sym^2(C^30) (465-dim) instead of C^900.
_IU = [(i, j) for i in range(30) for j in range(i, 30)]
_II = np.array([i for i, j in _IU]); _JJ = np.array([j for i, j in _IU])
_WT = np.array([1.0 if i == j else np.sqrt(2.0) for i, j in _IU])
USYM = np.zeros((900, len(_IU)))
for k, (i, j) in enumerate(_IU):
    if i == j:
        USYM[i * 30 + j, k] = 1.0
    else:
        USYM[i * 30 + j, k] = USYM[j * 30 + i, k] = 1 / np.sqrt(2.0)
PSYM_S = np.array([USYM.T @ P @ USYM for P in PSYM])          # (5, 465, 465)
assert all(abs(np.trace(PSYM_S[r]).real - SYM[r]['dim']) < 1e-8 for r in range(5))


class SphereMin:
    def __init__(self, seed=20261112):
        self.rng = np.random.default_rng(seed)

    @staticmethod
    def _fun(zz, Cs):
        v = zz[:30] + 1j * zz[30:]
        n2 = np.real(np.vdot(v, v))
        ws = v[_II] * v[_JJ] * _WT
        Cw = Cs @ ws
        T = np.real(np.vdot(ws, Cw))
        M = np.zeros((30, 30), complex)
        cw = Cw / _WT
        M[_II, _JJ] = cw; M[_JJ, _II] = cw
        gv = 2 * (M @ v.conj())                                 # dT/d conj(v)
        grad = np.concatenate([2 * gv.real, 2 * gv.imag])
        F = T / n2 ** 2
        return F, grad / n2 ** 2 - 4 * T * zz / n2 ** 3

    def minimise(self, c5, starts=(), nrand=24, maxiter=400, all_minima=False):
        from scipy.optimize import minimize
        Cs = np.einsum('r,rij->ij', c5, PSYM_S)
        best = (np.inf, None); allm = []
        cand = [s + 0.05 * self._rand() for s in starts] + [self._rand() for _ in range(nrand)]
        for v0 in cand:
            v0 = v0 / np.linalg.norm(v0)
            res = minimize(self._fun, np.concatenate([v0.real, v0.imag]), args=(Cs,), jac=True, method='L-BFGS-B',
                           options={'maxiter': maxiter, 'gtol': 1e-10, 'ftol': 1e-15})
            v = res.x[:30] + 1j * res.x[30:]; v = v / np.linalg.norm(v)
            if all_minima:
                allm.append((float(res.fun), v))
            if res.fun < best[0]:
                best = (float(res.fun), v)
        return (best, allm) if all_minima else best

    def _rand(self):
        v = self.rng.normal(size=30) + 1j * self.rng.normal(size=30)
        return v / np.linalg.norm(v)
