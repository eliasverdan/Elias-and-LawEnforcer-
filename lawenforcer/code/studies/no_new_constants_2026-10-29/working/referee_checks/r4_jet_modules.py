"""r4_jet_modules.py -- referee check of Lemma 2, H1-H3 and further second-order modules, 29 Oct 2026.

G^2_4 = {(A, beta)}: phi(x) = A x + 1/2 beta(x, x), composition (A,beta)(B,gamma) = (AB, A gamma + beta(B., B.)).
A module: first-order blocks (as in rc_modules.FirstOrder) plus a link Lambda(tau) (a matrix on E) through the trace
tau(beta)_c = beta^a_{ac}; rho(I, beta) = exp(Lambda(tau(beta))), rho(A, beta) = rho(I, beta(A^-1., A^-1.)) rho(A, 0).
Validity is tested as a group homomorphism on random elements (both det signs), not assumed.
Reading (i): forms invariant under O(1,3) x| B_1 and sections fixed by SO+ x| B_1, imposed with group elements.
Run from this folder: python r4_jet_modules.py > r4_jet_modules_output.txt
"""
import itertools
import numpy as np
import sympy as sp
from rc_modules import (FirstOrder, P_REF, T_REF, lorentz_elements, gl4_elements, expm, inv_forms, fixed_vectors,
                        null_covectors, n3a, inertia, sample_sigs, nullspace, span_rank, alt_from, alt_coords)

LOR = lorentz_elements(4)
GLS = gl4_elements(4, seed=41)
KS = null_covectors(6)
S_SIGS = {(6, 4, 0), (4, 6, 0), (10, 0, 0), (0, 10, 0)}
FAILS = []
rng0 = np.random.default_rng(17)
BETAS = []
for _ in range(4):
    b = rng0.normal(size=(4, 4, 4))
    BETAS.append(b + b.transpose(0, 2, 1))


def report(tag, ok, msg):
    print(('PASS ' if ok else 'FAIL ') + tag + '  ' + msg)
    if not ok:
        FAILS.append(tag)


def tau_of(beta):
    return np.einsum('aac->c', beta)


def compose(g, h):
    A, b = g
    B, c = h
    return A @ B, np.einsum('ad,dbc->abc', A, c) + np.einsum('ade,db,ec->abc', b, B, B)


class G2Module:
    def __init__(self, name, blocks, link):
        self.name = name
        self.fo = FirstOrder(blocks)
        self.dim = self.fo.dim
        self.off = np.cumsum([0] + self.fo.dims)
        self.link = link          # link(mod, tau) -> dim x dim matrix

    def rho(self, g):
        A, beta = g
        Ai = np.linalg.inv(A)
        bt = np.einsum('ade,db,ec->abc', beta, Ai, Ai)
        return expm(self.link(self, tau_of(bt))) @ self.fo.rho(A)

    def lie(self, X):
        return self.fo.lie(X)

    def b1(self, tau):
        return self.link(self, tau)


def blk(mod, i):
    return slice(mod.off[i], mod.off[i + 1])


# ---- links (each a GL(4)-equivariant map T* (x) top -> bottom)
def L_to_Ts(i, j, coef):         # scalar block i -> covector block j:  rho -> coef * rho * tau
    def f(mod, t, out):
        out[blk(mod, j), mod.off[i]] += coef * t
    return f


def T_to_L(i, j):                # vector block i -> scalar block j: v -> tau(v)
    def f(mod, t, out):
        out[mod.off[j], blk(mod, i)] += t
    return f


def L2_to_T(i, j):               # bivector -> vector: omega -> tau_b omega^{bc}
    def f(mod, t, out):
        out[blk(mod, j), blk(mod, i)] += np.array([t @ alt_from(e) for e in np.eye(6)]).T
    return f


def Ts_to_L2s(i, j):             # covector -> 2-form: alpha -> tau ^ alpha
    def f(mod, t, out):
        out[blk(mod, j), blk(mod, i)] += np.array([alt_coords(np.outer(t, e) - np.outer(e, t)) for e in np.eye(4)]).T
    return f


TRIP = list(itertools.combinations(range(4), 3))


def L2s_to_L3s(i, j):            # 2-form -> 3-form: alpha -> tau ^ alpha
    def f(mod, t, out):
        cols = []
        for e in np.eye(6):
            a = alt_from(e)
            cols.append([t[p] * a[q, r] + t[q] * a[r, p] + t[r] * a[p, q] for p, q, r in TRIP])
        out[blk(mod, j), blk(mod, i)] += np.array(cols).T
    return f


def make(links):
    def link(mod, t):
        out = np.zeros((mod.dim, mod.dim))
        for f in links:
            f(mod, t, out)
        return out
    return link


w, w2 = 0.3, -0.4
MODS = {
    'H1  J1(L_w) + (T L_w2 -> L_w2)': G2Module('H1', [('triv', [[w]], 0), ('Ts', [[w]], 0), ('T', [[w2]], 0),
                                                     ('triv', [[w2]], 0)], make([L_to_Ts(0, 1, w), T_to_L(2, 3)])),
    'H2  L2T L_w -> T L_w': G2Module('H2', [('L2', [[w]], 0), ('T', [[w]], 0)], make([L2_to_T(0, 1)])),
    'H3  T* L_w -> L2T* L_w': G2Module('H3', [('Ts', [[w]], 0), ('L2s', [[w]], 0)], make([Ts_to_L2s(0, 1)])),
    'N1  L2T* L_w -> L3T* L_w (not in the note)': G2Module('N1', [('L2s', [[w]], 0), ('L3s', [[w]], 0)],
                                                          make([L2s_to_L3s(0, 1)])),
    'N2  J1(L_w) + J1(L_w2)': G2Module('N2', [('triv', [[w]], 0), ('Ts', [[w]], 0), ('triv', [[w2]], 0),
                                              ('Ts', [[w2]], 0)], make([L_to_Ts(0, 1, 1.0), L_to_Ts(2, 3, 1.0)])),
    'N3  (T L_w -> L_w) + (T L_w2 -> L_w2)': G2Module('N3', [('T', [[w]], 0), ('triv', [[w]], 0), ('T', [[w2]], 0),
                                                             ('triv', [[w2]], 0)], make([T_to_L(0, 1), T_to_L(2, 3)])),
    'N4  J1(L_w) + T L_u + L_v': G2Module('N4', [('triv', [[w]], 0), ('Ts', [[w]], 0), ('T', [[0.1]], 0),
                                                 ('triv', [[0.7]], 0)], make([L_to_Ts(0, 1, 1.0)])),
    'N5  (T L_w -> L_w) + T* L_u + L_v': G2Module('N5', [('T', [[w]], 0), ('triv', [[w]], 0), ('Ts', [[0.1]], 0),
                                                         ('triv', [[0.7]], 0)], make([T_to_L(0, 1)])),
    'N6  H1 with the J1 top twisted by sgn': G2Module('N6', [('triv', [[w]], 1), ('Ts', [[w]], 1), ('T', [[w2]], 0),
                                                            ('triv', [[w2]], 0)], make([L_to_Ts(0, 1, w), T_to_L(2, 3)])),
}


def glued_link(mod, t):            # blocks: T L_w (4) | L_w (x) Jordan W (2) | T* L_w (4)
    out = np.zeros((mod.dim, mod.dim))
    out[4, 0:4] += t               # T -> the eigenline e1 of the Jordan block
    out[6:10, 5] += t              # the e2 component -> T* (kills e1)
    return out


MODS['N7  glued H1 (equal weights, Jordan block on the scalar part)'] = G2Module(
    'N7', [('T', [[w]], 0), ('triv', [[w, 1.0], [0.0, w]], 0), ('Ts', [[w]], 0)], glued_link)
BAD = G2Module('BAD', [('T', [[w]], 0), ('triv', [[w]], 0), ('Ts', [[w]], 0)],
               make([T_to_L(0, 1), L_to_Ts(1, 2, 1.0)]))     # T -> L -> T*: links do not compose to zero


def rand_g2(i):
    return GLS[i % len(GLS)], BETAS[i % len(BETAS)] * (0.3 + 0.2 * i)


def hom_error(mod):
    """max relative error of rho(gh) = rho(g) rho(h) over 16 pairs of random G^2 elements."""
    err = 0.0
    for i, j in itertools.product(range(4), range(4)):
        g, h = rand_g2(i), rand_g2(j + 1)
        lhs, rhs = mod.rho(compose(g, h)), mod.rho(g) @ mod.rho(h)
        err = max(err, np.max(np.abs(lhs - rhs)) / max(np.max(np.abs(lhs)), np.max(np.abs(rhs))))
    return err


report('G0', hom_error(BAD) > 1e-3, f'negative control T -> L -> T*: homomorphism error {hom_error(BAD):.2e} '
                                    '(not a G^2-module, as expected)')


def analyse(mod, so_forms=False):
    lor = [mod.rho((G, np.zeros((4, 4, 4)))) for G in LOR]
    refl = [] if so_forms else [mod.rho((R, np.zeros((4, 4, 4)))) for R in (P_REF, T_REF)]
    b1g = [mod.rho((np.eye(4), b)) for b in BETAS]
    forms = inv_forms(lor + refl + b1g, mod.dim)
    secs = fixed_vectors(lor + b1g, mod.dim)
    s = np.array(secs).T @ np.random.default_rng(23).normal(size=len(secs)) if secs else None
    L = n3a(forms, mod.lie, s, KS) if s is not None else forms
    sig = sample_sigs(L, n=1500) if L else set()
    nondeg = {g for g in sig if g[2] == 0}
    verdict = 'DEGENERATE' if not nondeg else ('RIGID' if len(L) == 1 else 'FREE')
    img = np.hstack([mod.b1(t) for t in np.eye(4)])
    U, sv, _ = np.linalg.svd(img)
    rk = int(np.sum(sv > 1e-9 * max(sv[0], 1)))
    b1E = U[:, :rk]
    fixedB = nullspace(np.vstack([mod.b1(t) for t in np.eye(4)]))
    # intersection of b1E and E^{B1}
    inter = nullspace(np.hstack([b1E, -fixedB])) if rk and fixedB.size else np.zeros((0, 0))
    dint = inter.shape[1] if inter.size else 0
    iso = max((np.max(np.abs(b1E.T @ F @ fixedB)) for F in L), default=0.0) if rk and fixedB.size else 0.0
    dPk = max((span_rank([mod.lie(np.outer(np.eye(4)[i], k)) @ s for i in range(4)]) for k in KS), default=0) \
        if s is not None else 0
    return dict(forms=forms, secs=secs, s=s, L=L, nondeg=nondeg, verdict=verdict, b1E=b1E, rk=rk,
                fixed=fixedB, dint=dint, iso=iso, lor=lor, refl=refl, b1g=b1g, dPk=dPk)


print('\n-- second-order modules: validity, forms, sections, (N3a), signatures (reading (i))')
RES = {}
for name, mod in MODS.items():
    he = hom_error(mod)
    r = analyse(mod)
    RES[name[:2]] = (mod, r)
    print(f"  {name}\n     hom.err {he:.1e}  forms {len(r['forms'])}  B1-fixed sections {len(r['secs'])}  dim L "
          f"{len(r['L'])}  {r['verdict']}  nondeg {sorted(r['nondeg'])}  dim b1E {r['rk']}  "
          f"dim(b1E cap E^B1) {r['dint']}  max|B(b1E, E^B1)| {r['iso']:.0e}  dim P_k {r['dPk']}")
    report('M-' + name[:2], he < 1e-9 and r['iso'] < 1e-8 and r['verdict'] != 'RIGID' and not (r['nondeg'] & S_SIGS)
           and r['dPk'] <= 1,
           'valid G^2-module; b1E is B-orthogonal to E^B1 for every admissible B; not RIGID; no (6,4)/(4,6)/definite; '
           'gauge planes at most 1-dimensional')

r = RES['H1'][1]
report('H1r', len(r['L']) == 3 and r['nondeg'] == {(5, 5, 0)} and r['dint'] == 5,
       f'H1: dim L = {len(r["L"])}, nondegenerate members all (5,5), isotropic b1E cap E^B1 of dim {r["dint"]}')
report('H2r', RES['H2'][1]['verdict'] == 'DEGENERATE', 'H2: no nondegenerate admissible form')
report('H3r', RES['H3'][1]['verdict'] == 'DEGENERATE', 'H3: no nondegenerate admissible form')
r6 = analyse(MODS['N6  H1 with the J1 top twisted by sgn'], so_forms=True)
report('N6so', r6['nondeg'] == {(5, 5, 0)}, f'N6 with SO+ forms: nondegenerate members {sorted(r6["nondeg"])}')

# ---- Lemma 2's mechanism on H1, rebuilt: forms pulled back from E / b1E are admissible and degenerate
mod, r = RES['H1']
ann = nullspace(r['b1E'].T)                    # columns: functionals vanishing on b1E (= coordinates on Q)
pullbacks = []
for F in inv_forms([ann.T @ G @ np.linalg.pinv(ann.T) for G in r['lor'] + r['refl']], ann.shape[1]):
    pullbacks.append(ann @ F @ ann.T)
LA = np.array([F.ravel() for F in r['L']]).T
inL = all(np.linalg.norm(LA @ np.linalg.lstsq(LA, C.ravel(), rcond=None)[0] - C.ravel()) < 1e-8 for C in pullbacks)
degen = all(inertia(C)[2] >= r['rk'] for C in pullbacks)
report('L2r', len(pullbacks) == 2 and inL and degen,
       f'H1: {len(pullbacks)} O(1,3)-forms on Q = E/b1E pull back into L, each vanishing on b1E (rank <= 5)')

# ---- H1 modulo its G^2-automorphisms
def commutant_g2(mod):
    n = mod.dim
    rows = []
    for i in range(5):
        R = mod.rho(rand_g2(i))
        rows.append(np.kron(np.eye(n), R) - np.kron(R.T, np.eye(n)))
    for R in (P_REF, T_REF):
        Rm = mod.rho((R, np.zeros((4, 4, 4))))
        rows.append(np.kron(np.eye(n), Rm) - np.kron(Rm.T, np.eye(n)))
    ns = nullspace(np.vstack(rows), tol=1e-9)
    return [c.reshape(n, n, order='F') for c in ns.T]


for key in ('H1', 'N7'):
    mod, r = RES[key]
    aut = commutant_g2(mod)
    s = r['s']
    cs = nullspace(np.array([A @ s for A in aut]).T, tol=1e-9)
    aut_s = [sum(c * A for c, A in zip(col, aut)) for col in cs.T]
    B = (np.array([F.ravel() for F in r['L']]).T @ np.random.default_rng(5).normal(size=len(r['L']))).reshape(
        mod.dim, mod.dim)
    g = len(r['L']) - span_rank([A.T @ B + B @ A for A in aut_s] + [B])
    print(f'  {key}: dim Aut {len(aut)}, dim Aut_s {len(aut_s)}, dim L {len(r["L"])}, genuine constants mod Aut: {g}')

# ---- does g_3 act only through g_2?  [g_2, g_2] versus g_3 for polynomial vector fields on R^4
x = sp.symbols('x0:4')
quad = [(a, sp.Mul(*m)) for a in range(4) for m in itertools.combinations_with_replacement(x, 2)]
cubic_monos = [sp.Mul(*m) for m in itertools.combinations_with_replacement(x, 3)]


def bracket(X, Y):     # X, Y: lists of 4 component polynomials
    return [sp.expand(sum(X[b] * sp.diff(Y[a], x[b]) - Y[b] * sp.diff(X[a], x[b]) for b in range(4))) for a in range(4)]


def vf(a, mono):
    v = [0] * 4
    v[a] = mono
    return v


rows = []
for (a, m1), (b, m2) in itertools.combinations(quad, 2):
    Z = bracket(vf(a, m1), vf(b, m2))
    row = []
    for c in range(4):
        P = sp.Poly(Z[c], *x)
        row += [P.coeff_monomial(mono) for mono in cubic_monos]
    rows.append(row)
rk = int(np.linalg.matrix_rank(np.array(rows, dtype=float)))
report('G3', rk == 80, f'dim [g_2, g_2] = {rk} of dim g_3 = 80: an order-3 link needs a nonzero order-2 action')
print(f"\nSUMMARY: {len(FAILS)} FAIL" + (f" {sorted(set(FAILS))}" if FAILS else ''))
