"""sgl_tests.py -- controls C1-C5 and tests T1-T5 of the frozen protocol
RESULTS_2026-09-27_sigma2_gauss_lead.md: can a Gauss block B(M) = |H|^2 - |II|^2 of a submanifold natural to the
construction supply Reading A's Li term kappa (t^2 - q)?

Every part runs in its own guarded block (rule 4). numpy only (rule 3).
"""
import sys, pathlib, itertools, traceback, math
from fractions import Fraction as Fr
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sgl_common as sc
import numpy as np

sc.startup(__file__)
say = sc.say
REC = {'controls': {}, 'tests': {}, 'recorded': {}, 'candidates': {}, 'deviations': []}
STATUS = {}          # part -> 'PASS' / 'FAIL' / 'INCONCLUSIVE'


def check(tag, cond, detail=''):
    say(('  [PASS] ' if cond else '  [FAIL] ') + tag + (('   ' + detail) if detail else ''))
    return bool(cond)


def guarded(name):
    def deco(fn):
        def run():
            say('\n' + '=' * 100)
            say(name)
            say('=' * 100)
            try:
                ok = fn()
                STATUS[name] = 'PASS' if ok else 'FAIL'
            except Exception:
                traceback.print_exc(file=sys.stdout)
                STATUS[name] = 'INCONCLUSIVE'
            say('-> %s: %s' % (name, STATUS[name]))
        return run
    return deco


# =====================================================================================================================
# geometry helpers
# =====================================================================================================================
def riemann_from_jets(G, dG, ddG):
    """dG[c,a,b] = d_c G_ab, ddG[e,c,a,b] = d_e d_c G_ab.  Returns R^a_{bcd}, Gamma^a_{bc}, G^{-1}.
    R^a_{bcd} = d_c Gam^a_{db} - d_d Gam^a_{cb} + Gam^a_{ce} Gam^e_{db} - Gam^a_{de} Gam^e_{cb}."""
    Gi = np.linalg.inv(G)
    G1 = 0.5 * (dG.transpose(1, 0, 2) + dG.transpose(1, 2, 0) - dG)
    Gam = np.einsum('ad,dbc->abc', Gi, G1)
    dG1 = 0.5 * (ddG.transpose(0, 2, 1, 3) + ddG.transpose(0, 2, 3, 1) - ddG)
    dGi = -np.einsum('af,efg,gd->ead', Gi, dG, Gi)
    dGam = np.einsum('ead,dbc->eabc', dGi, G1) + np.einsum('ad,edbc->eabc', Gi, dG1)
    R = (np.einsum('cadb->abcd', dGam) - np.einsum('dacb->abcd', dGam)
         + np.einsum('ace,edb->abcd', Gam, Gam) - np.einsum('ade,ecb->abcd', Gam, Gam))
    return R, Gam, Gi


def jets_fd(metric_fn, z0, h=1e-4):
    n = len(z0)
    G = metric_fn(z0)
    I = np.eye(n)
    dG = np.array([(metric_fn(z0 + h * I[c]) - metric_fn(z0 - h * I[c])) / (2 * h) for c in range(n)])
    ddG = np.zeros((n, n, n, n))
    for c in range(n):
        for d in range(c, n):
            v = (metric_fn(z0 + h * I[c] + h * I[d]) - metric_fn(z0 + h * I[c] - h * I[d])
                 - metric_fn(z0 - h * I[c] + h * I[d]) + metric_fn(z0 - h * I[c] - h * I[d])) / (4 * h * h)
            ddG[c, d] = ddG[d, c] = v
    return G, dG, ddG


def scalar_curv(R, Gi):
    return float(np.einsum('bd,abad->', Gi, R))


def gauss_embedding(metric_fn, F, J, D2, x0, h=1e-4):
    """Submanifold x -> F(x) of (R^N, metric_fn). J(x): N x d Jacobian, D2(x): N x d x d Hessian (analytic).
    Returns intrinsic R_M (finite differences of the induced metric), R_N^tan, B = |H|^2 - |II|^2, |H|^2, |II|^2."""
    z0 = F(x0)
    G, dG, ddG = jets_fd(metric_fn, z0, h)
    R, Gam, Gi = riemann_from_jets(G, dG, ddG)
    T = J(x0).T                                   # d x N, rows = tangent vectors
    hm = T @ G @ T.T
    hi = np.linalg.inv(hm)
    nab = np.einsum('aij->ija', D2(x0)) + np.einsum('abc,ib,jc->ija', Gam, T, T)
    PT = T.T @ hi @ T @ G                          # G-orthogonal projector onto the tangent space
    II = nab - np.einsum('ab,ijb->ija', PT, nab)
    Hmc = np.einsum('ij,ija->a', hi, II)
    H2 = float(Hmc @ G @ Hmc)
    II2 = float(np.einsum('ik,jl,ija,ab,klb->', hi, hi, II, G, II))
    RT = np.einsum('abcd,lb,ic,jd->ijla', R, T, T, T)     # R(T_i, T_j) T_l
    Rtan = float(np.einsum('ik,jl,ijla,ae,ke->', hi, hi, RT, G, T))

    def hfun(x):
        Jx = J(x)
        return Jx.T @ metric_fn(F(x)) @ Jx
    g_, dg_, ddg_ = jets_fd(hfun, x0, h)
    Rm, _, gi_ = riemann_from_jets(g_, dg_, ddg_)
    return dict(RM=scalar_curv(Rm, gi_), Rtan=Rtan, B=H2 - II2, H2=H2, II2=II2)


def orbit_block(gens, w, tol=1e-10):
    """Gauss block B = |H|^2 - |II|^2 (= intrinsic scalar curvature, flat ambient) of the orbit through w of the
    linear vector fields p -> X p (X in gens), in Euclidean R^n. II(Xw, Yw) = P_perp(X Y w)."""
    A = np.array(gens)
    T = np.einsum('amn,n->am', A, w)
    h = T @ T.T
    ev, U = np.linalg.eigh(h)
    keep = ev > tol * ev.max()
    k = int(keep.sum())
    C = (U[:, keep] / np.sqrt(ev[keep])).T         # e_i = sum_a C_ia T_a (orthonormal)
    E = C @ T
    XXw = np.einsum('amn,bn->abm', A, T)            # X_a (X_b w)
    IIr = np.einsum('ia,jb,abm->ijm', C, C, XXw)
    IIs = 0.5 * (IIr + IIr.transpose(1, 0, 2))
    IIp = IIs - np.einsum('ijm,lm,ln->ijn', IIs, E, E)
    Hmc = np.einsum('iim->m', IIp)
    return float(Hmc @ Hmc - np.einsum('ijm,ijm->', IIp, IIp)), k


def sym(M):
    return 0.5 * (M + M.T)


rng = np.random.default_rng(20260927)

# =====================================================================================================================
# W = Sym^2(C^8), real orthonormal basis for Re tr(A B^dag); combined index (I, a) -> 2I + a
# =====================================================================================================================
WB = []
for i in range(8):
    for j in range(i, 8):
        E = np.zeros((8, 8), complex)
        if i == j:
            E[i, i] = 1.0
        else:
            E[i, j] = E[j, i] = 1.0 / np.sqrt(2)
        WB.append(E)
        WB.append(1j * E)
WB = np.array(WB)                                   # 72 x 8 x 8


def wcoords(H):
    return np.array([np.real(np.trace(H @ B.conj().T)) for B in WB])


def act_matrix(X):
    """72 x 72 real matrix of H -> X H + H X^T on W."""
    return np.array([wcoords(X @ B + B @ X.T) for B in WB]).T


def u_basis(n):
    out = []
    for j in range(n):
        m = np.zeros((n, n), complex); m[j, j] = 1j; out.append(m)
    for j in range(n):
        for k in range(j + 1, n):
            m = np.zeros((n, n), complex); m[j, k] = 1; m[k, j] = -1; out.append(m)
            m = np.zeros((n, n), complex); m[j, k] = 1j; m[k, j] = 1j; out.append(m)
    return out


def S_part(H):
    S = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    S[2 * I + a, 2 * J + b] = 0.5 * (H[2 * I + a, 2 * J + b] - H[2 * I + b, 2 * J + a])
    return S


def rand_sym_c(n=8):
    M = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return M + M.T


# =====================================================================================================================
# Cl(10)_C in a Jordan-Wigner Fock basis (5 oscillators; occupation |1> = second basis vector)
# =====================================================================================================================
Zp = np.diag([1.0, -1.0]); I2 = np.eye(2); bq = np.array([[0.0, 1.0], [0.0, 0.0]])


def kron_all(ms):
    out = np.array([[1.0]])
    for m in ms:
        out = np.kron(out, m)
    return out


b = [kron_all([Zp] * k + [bq] + [I2] * (4 - k)).astype(complex) for k in range(5)]
bd = [x.conj().T for x in b]
Gam = []
for k in range(5):
    Gam.append(b[k] + bd[k])
    Gam.append(1j * (b[k] - bd[k]))
Nk = [bd[k] @ b[k] for k in range(5)]
Hk = [Nk[k] - 0.5 * np.eye(32) for k in range(5)]
BL = (2.0 / 3.0) * (Hk[0] + Hk[1] + Hk[2])
T3L = 0.5 * (Hk[3] + Hk[4])
T3R = 0.5 * (Hk[3] - Hk[4])
NTOT = sum(Nk)


def occ_index(occ):
    return int(sum(n << (4 - k) for k, n in enumerate(occ)))


# =====================================================================================================================
# CONTROLS
# =====================================================================================================================
@guarded('C1 Gauss identity (random embeddings, curved ambients; sphere anchor)')
def C1():
    ok = True

    def sphere(z, r=2.0):
        return np.diag([r * r, (r * np.sin(z[0])) ** 2])
    G, dG, ddG = jets_fd(sphere, np.array([0.9, 0.3]))
    R, _, Gi = riemann_from_jets(G, dG, ddG)
    Rs = scalar_curv(R, Gi)
    ok &= check('anchor: round S^2 (r = 2) has R = +1/2', abs(Rs - 0.5) < 1e-6, 'R = %.8f' % Rs)

    def make_case(d, N, sig, xslots, scale=0.25, amb=0.25):
        G0 = np.diag(sig) + 0.08 * sym(rng.normal(size=(N, N)))
        A1 = [amb * sym(rng.normal(size=(N, N))) for _ in range(N)]
        A2 = [[amb * sym(rng.normal(size=(N, N))) for _ in range(N)] for _ in range(N)]

        def gfun(z):
            M = G0.copy()
            for k in range(N):
                M = M + z[k] * A1[k]
                for l in range(N):
                    M = M + 0.5 * z[k] * z[l] * A2[k][l]
            return M
        nslots = [s for s in range(N) if s not in xslots]
        Cq = [scale * sym(rng.normal(size=(d, d))) for _ in nslots]
        bl = [scale * rng.normal(size=d) for _ in nslots]

        def F(x):
            z = np.zeros(N)
            z[list(xslots)] = x
            for s, Cm, bv in zip(nslots, Cq, bl):
                z[s] = x @ Cm @ x + bv @ x
            return z

        def J(x):
            Jm = np.zeros((N, d))
            for i, s in enumerate(xslots):
                Jm[s, i] = 1.0
            for s, Cm, bv in zip(nslots, Cq, bl):
                Jm[s] = 2 * Cm @ x + bv
            return Jm

        def D2(x):
            Dm = np.zeros((N, d, d))
            for s, Cm, bv in zip(nslots, Cq, bl):
                Dm[s] = 2 * Cm
            return Dm
        return gfun, F, J, D2

    cases = [('(2,4) Riemannian', 2, 4, [1, 1, 1, 1], [0, 1]),
             ('(3,5) Riemannian', 3, 5, [1, 1, 1, 1, 1], [0, 1, 2]),
             ('(3,4) spacelike in Lorentzian', 3, 4, [-1, 1, 1, 1], [1, 2, 3]),
             ('(2,4) spacelike in Lorentzian', 2, 4, [-1, 1, 1, 1], [1, 2])]
    out = {}
    for name, d, N, sig, xs in cases:
        gfun, F, J, D2 = make_case(d, N, sig, xs)
        x0 = 0.2 * rng.normal(size=d)
        r = gauss_embedding(gfun, F, J, D2, x0)
        res = abs(r['RM'] - (r['Rtan'] + r['B']))
        tol = 1e-4 * max(1.0, abs(r['RM']))
        out[name] = r
        ok &= check('Gauss identity %s' % name, res <= tol,
                    'R_M = %.6f, R_tan + B = %.6f + %.6f, residual %.1e' % (r['RM'], r['Rtan'], r['B'], res))
        # the reversed sign (Austermann's eq. (6)) must fail wherever B != 0
        if abs(r['B']) > 1e-3:
            say('    reversed-sign residual |R_M - (R_tan - B)| = %.3e' % abs(r['RM'] - (r['Rtan'] - r['B'])))
    REC['controls']['C1'] = out
    return ok


@guarded('C2 orbit routine (known orbit curvatures)')
def C2():
    ok = True
    r = 1.7
    so3 = []
    for (i, j) in [(0, 1), (0, 2), (1, 2)]:
        m = np.zeros((3, 3)); m[i, j] = 1; m[j, i] = -1; so3.append(m)
    B, k = orbit_block(so3, np.array([r, 0, 0]))
    ok &= check('SO(3) on R^3: B = 2/r^2', abs(B - 2 / r ** 2) < 1e-8 * 2 / r ** 2 and k == 2, 'B = %.10f, k = %d' % (B, k))
    so4 = []
    for (i, j) in itertools.combinations(range(4), 2):
        m = np.zeros((4, 4)); m[i, j] = 1; m[j, i] = -1; so4.append(m)
    B, k = orbit_block(so4, np.array([r, 0, 0, 0]))
    ok &= check('SO(4) on R^4: B = 6/r^2', abs(B - 6 / r ** 2) < 1e-8 * 6 / r ** 2 and k == 3, 'B = %.10f, k = %d' % (B, k))

    def realify(X):
        return np.block([[X.real, -X.imag], [X.imag, X.real]])
    sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
    su2 = [realify(1j * s) for s in (sx, sy, sz)]
    B, k = orbit_block(su2, np.array([r, 0, 0, 0]))
    ok &= check('SU(2) on C^2: B = 6/r^2', abs(B - 6 / r ** 2) < 1e-8 * 6 / r ** 2 and k == 3, 'B = %.10f, k = %d' % (B, k))
    u1u1 = [realify(np.diag([1j, 0])), realify(np.diag([0, 1j]))]
    B, k = orbit_block(u1u1, np.array([1.0, 1.0, 0, 0]))
    ok &= check('U(1)^2 on C^2 at (1,1): B = 0 (flat torus)', abs(B) < 1e-10 and k == 2, 'B = %.2e, k = %d' % (B, k))
    return ok


@guarded('C3 identities (Cauchy-Binet; sextet part; S-projection rank)')
def C3():
    ok = True
    worst1 = worst2 = worst3 = 0.0
    for _ in range(20):
        H = rand_sym_c()
        G = H @ H.conj().T
        t = np.trace(G).real; q = np.trace(G @ G).real
        s = np.linalg.eigvalsh(G)
        s2 = sum(s[i] * s[j] for i in range(8) for j in range(i + 1, 8))
        mn = sum(abs(np.linalg.det(H[np.ix_([i, j], [k, l])])) ** 2
                 for i, j in itertools.combinations(range(8), 2) for k, l in itertools.combinations(range(8), 2))
        worst1 = max(worst1, abs((t * t - q) - 2 * s2) / (t * t), abs(s2 - mn) / (t * t))
    ok &= check('t^2 - q = 2 sigma_2(G_H) = 2 sum |2x2 minors of H|^2 (20 random H)', worst1 < 1e-10, 'max rel %.1e' % worst1)
    for _ in range(20):
        z = rng.normal(size=8) + 1j * rng.normal(size=8)
        Hz = np.outer(z, z)
        S = S_part(Hz)
        Z = z.reshape(4, 2)
        dt = np.linalg.det(Z.conj().T @ Z).real
        ev = np.linalg.eigvalsh(Z @ Z.conj().T)
        s2 = sum(ev[i] * ev[j] for i in range(4) for j in range(i + 1, 4))
        nS = np.sum(abs(S) ** 2)
        worst2 = max(worst2, abs(nS - s2) / abs(z @ z.conj()) ** 2, abs(s2 - dt) / abs(z @ z.conj()) ** 2)
    ok &= check('||S(z z^T)||^2 = sigma_2(Z Z^dag) = det(Z^dag Z) (20 random z)', worst2 < 1e-10, 'max rel %.1e' % worst2)
    # S-projection rank on Sym^2(C^8) (complex basis of 36 symmetric matrices)
    cb = []
    for i in range(8):
        for j in range(i, 8):
            E = np.zeros((8, 8), complex); E[i, j] = E[j, i] = 1; cb.append(E)
    Mimg = np.array([S_part(E).ravel() for E in cb]).T
    rk = np.linalg.matrix_rank(Mimg, tol=1e-10)
    ok &= check('S-projection of W has complex rank 6', rk == 6, 'rank %d' % rk)
    REC['controls']['C3'] = dict(worst_cb=worst1, worst_S=worst2, S_rank=rk)
    return ok


@guarded('C4 Schur: commutant of so(1,3) in gl(4)')
def C4():
    eta = np.diag([-1.0, 1, 1, 1])
    gens = []
    for (i, j) in itertools.combinations(range(4), 2):
        m = np.zeros((4, 4)); m[i, j] = 1; m[j, i] = -1
        gens.append(m @ eta)          # eta-antisymmetric generators: rotations and boosts
    Mstack = np.vstack([np.kron(L, np.eye(4)) - np.kron(np.eye(4), L.T) for L in gens])
    null = 16 - np.linalg.matrix_rank(Mstack, tol=1e-10)
    ok = check('dim commutant of so(1,3) on R^4 = 1', null == 1, 'dim = %d' % null)
    iso_ok = all(np.allclose(L.T @ eta + eta @ L, 0) for L in gens)
    ok &= check('generators preserve eta', iso_ok)
    REC['controls']['C4'] = dict(commutant_dim=null)
    return ok


@guarded('C5 Clifford construction and the content of the 16')
def C5():
    ok = True
    worst = 0.0
    for a in range(10):
        for c in range(10):
            ac = Gam[a] @ Gam[c] + Gam[c] @ Gam[a]
            worst = max(worst, np.max(abs(ac - 2 * (a == c) * np.eye(32))))
    ok &= check('{Gamma_a, Gamma_b} = 2 delta_ab', worst < 1e-12, 'max dev %.1e' % worst)
    herm = all(np.allclose(g, g.conj().T) for g in Gam)
    ok &= check('Gamma_a Hermitian', herm)
    diag = [np.real(np.diag(M)) for M in (BL, T3R, T3L, NTOT)]
    even = [i for i in range(32) if int(round(diag[3][i])) % 2 == 0]
    wts = sorted((Fr(diag[0][i]).limit_denominator(9), Fr(diag[1][i]).limit_denominator(9),
                  Fr(diag[2][i]).limit_denominator(9)) for i in even)
    exp = []
    for tl in (Fr(1, 2), Fr(-1, 2)):
        exp += [(Fr(1, 3), Fr(0), tl)] * 3 + [(Fr(-1), Fr(0), tl)]
    for tr in (Fr(1, 2), Fr(-1, 2)):
        exp += [(Fr(-1, 3), tr, Fr(0))] * 3 + [(Fr(1), tr, Fr(0))]
    ok &= check('even subspace = (4,2,1) + (4bar,1,2) in (B-L, T3R, T3L)', wts == sorted(exp), '%d states' % len(even))
    full = sorted(tuple(int(round(2 * np.real(Hk[k][i, i]))) for k in range(5)) for i in even)
    ok &= check('the 16 weights (2H_1..2H_5) are distinct (multiplicity one)', len(set(full)) == 16)
    Y = sorted(Fr(diag[0][i]).limit_denominator(9) / 2 + Fr(diag[1][i]).limit_denominator(9) for i in even)
    Yexp = sorted([Fr(1, 6)] * 6 + [Fr(-1, 2)] * 2 + [Fr(-2, 3)] * 3 + [Fr(1, 3)] * 3 + [Fr(1)] + [Fr(0)])
    ok &= check('Y = (B-L)/2 + T3R gives the charges of one SM family + nu^c', Y == Yexp)
    return ok


# =====================================================================================================================
# TESTS
# =====================================================================================================================
VW = [(Fr(2, 3), Fr(0), Fr(0)), (Fr(-2, 3), Fr(0), Fr(0))] + \
     [(Fr(0), s3r, s3l) for s3r in (Fr(1, 2), Fr(-1, 2)) for s3l in (Fr(1, 2), Fr(-1, 2))]
MAJ = (Fr(2), Fr(-1), Fr(0))


@guarded('T1 (S1, S2, S5; K-rep): charges of V, Clifford grade of the Majorana element, fibres geodesic')
def T1():
    ok = True
    # (i) weights of V and tensor powers
    no00 = all(not (w[0] == 0 and w[2] == 0) for w in VW)
    ok &= check('V has no weight with (B-L, T3L) = (0, 0)', no00)
    reach = {(Fr(0), Fr(0), Fr(0))}
    nmin = {}
    targets = {'Majorana (2,-1,0)': MAJ, 'Majorana (-2,1,0)': tuple(-x for x in MAJ), 'zero (0,0,0)': (Fr(0),) * 3}
    for n in range(1, 7):
        reach = {tuple(a + c for a, c in zip(r_, w)) for r_ in reach for w in VW}
        for name, tg in targets.items():
            if name not in nmin and tg in reach:
                nmin[name] = n
    say('    smallest n with the weight in V^(x)n:', {k: v for k, v in nmin.items()})
    ok &= check('Majorana weight first in V^(x)5', nmin.get('Majorana (2,-1,0)') == 5 and nmin.get('Majorana (-2,1,0)') == 5)
    ok &= check('zero weight (G_H-type) first in V^(x)2', nmin.get('zero (0,0,0)') == 2)
    # (ii) Clifford: ad-charges of the grade-1 span, and the Majorana matrix element
    Qs = (BL, T3R, T3L)
    ch = set()
    for O in b + bd:
        cvec = []
        for Q in Qs:
            Cm = Q @ O - O @ Q
            nz = np.argmax(abs(O).ravel())
            c = (Cm.ravel()[nz] / O.ravel()[nz]).real
            assert np.allclose(Cm, c * O, atol=1e-12)
            cvec.append(Fr(c).limit_denominator(9))
        ch.add(tuple(cvec))
    ok &= check('ad-charges of the grade-1 span = the V weights', ch == set(VW), '%d charges' % len(ch))
    nuc = occ_index((1, 1, 1, 0, 1)); part = occ_index((0, 0, 0, 1, 0))
    wn = tuple(Fr(np.real(Q[nuc, nuc])).limit_denominator(9) for Q in Qs)
    wp = tuple(Fr(np.real(Q[part, part])).limit_denominator(9) for Q in Qs)
    ok &= check('nu^c = |1,1,1,0,1> has (B-L, T3R, T3L) = (1, -1/2, 0); partner (-1, 1/2, 0)',
                wn == (Fr(1), Fr(-1, 2), Fr(0)) and wp == (Fr(-1), Fr(1, 2), Fr(0)), 'nu^c %s, partner %s' % (wn, wp))
    mingrade = None
    counts = {}
    for k in range(1, 6):
        cnt = 0
        for S in itertools.combinations(range(10), k):
            M = np.eye(32, dtype=complex)
            for a in S:
                M = M @ Gam[a]
            if abs(M[part, nuc]) > 1e-12:
                cnt += 1
        counts[k] = cnt
        if cnt and mingrade is None:
            mingrade = k
    say('    Clifford monomials with <partner|Gamma_S|nu^c> != 0, by grade:', counts)
    ok &= check('grade-1 elements have zero Majorana matrix element', counts[1] == 0)
    ok &= check('smallest grade with a non-zero element = 5', mingrade == 5, 'min grade %s' % mingrade)
    # (iii) fibres of the tautological metric are totally geodesic (Gamma^mu_{mn} = 0)
    def taut_metric(n, S0, lam):
        pairs = [(i, j) for i in range(n) for j in range(i, n)]
        basis = []
        for (i, j) in pairs:
            E = np.zeros((n, n))
            if i == j:
                E[i, i] = 1
            else:
                E[i, j] = E[j, i] = 1 / np.sqrt(2)
            basis.append(E)
        nv = len(basis)

        def gfun(z):
            y = z[n:]
            S = S0 + np.einsum('m,mij->ij', y, np.array(basis))
            W_ = np.linalg.inv(S)
            M = np.zeros((n + nv, n + nv))
            M[:n, :n] = S
            for m in range(nv):
                for p in range(nv):
                    M[n + m, n + p] = (np.trace(W_ @ basis[m] @ W_ @ basis[p])
                                       + lam * np.trace(W_ @ basis[m]) * np.trace(W_ @ basis[p]))
            return M
        return gfun, n, nv
    fib_ok = True
    fib = {}
    for label, n, S0, lam in (('Met(R^4), lambda = -1/2, S0 near eta', 4,
                               np.diag([-1.0, 1, 1, 1]) + 0.1 * sym(rng.normal(size=(4, 4))), -0.5),
                              ('Met(R^2), lambda = -0.3, S0 near delta', 2,
                               np.eye(2) + 0.1 * sym(rng.normal(size=(2, 2))), -0.3)):
        gfun, nb, nv = taut_metric(n, S0, lam)
        z0 = np.concatenate([rng.normal(size=nb), 0.05 * rng.normal(size=nv)])
        G, dG, ddG = jets_fd(gfun, z0)
        Gi = np.linalg.inv(G)
        G1 = 0.5 * (dG.transpose(1, 0, 2) + dG.transpose(1, 2, 0) - dG)
        Gm = np.einsum('ad,dbc->abc', Gi, G1)
        mx = float(np.max(abs(Gm[:nb, nb:, nb:])))
        fib[label] = mx
        fib_ok &= check('fibre Christoffels Gamma^mu_{mn} = 0: %s' % label, mx < 1e-9, 'max %.1e' % mx)
    ok &= fib_ok
    REC['deviations'].append('T1(iii): Met(R^2) at lambda = -1/2 is degenerate (lambda = -1/n), so Met(R^2) was run '
                             'at lambda = -0.3 and the physical Met(R^4) at lambda = -1/2 was added.')
    REC['tests']['T1'] = dict(nmin=nmin, grade_counts=counts, min_grade=mingrade, fibre_christoffel_max=fib)
    REC['candidates']['S1'] = 'KILLED K-rep' if ok else 'not killed'
    REC['candidates']['S2'] = 'KILLED K-rep (II = 0)' if fib_ok else 'not killed'
    REC['candidates']['S5'] = 'KILLED K-rep' if ok else 'not killed'
    return ok


@guarded('T2 (S1 Lorentz-invariant vacuum; X1): umbilicity and the warped Gauss block')
def T2():
    ok = True
    ok &= check('(i) Schur: commutant of so(1,3) = scalars (C4)', STATUS.get('C4 Schur: commutant of so(1,3) in gl(4)') == 'PASS')
    # (ii) warped metrics f(y) g0 + G_W(y) on R^4 x R^3, constant section
    res = {}
    for label, g0 in (('Euclidean g0', np.eye(4)), ('Lorentzian g0', np.diag([-1.0, 1, 1, 1]))):
        al = rng.normal(size=3); Q = 0.3 * sym(rng.normal(size=(3, 3)))
        A0 = np.eye(3) + 0.1 * sym(rng.normal(size=(3, 3)))
        A1 = [0.2 * sym(rng.normal(size=(3, 3))) for _ in range(3)]

        def lnf(y):
            return al @ y + y @ Q @ y

        def GW(y):
            return A0 + sum(y[k] * A1[k] for k in range(3))

        def gfun(z):
            y = z[4:]
            M = np.zeros((7, 7))
            M[:4, :4] = np.exp(lnf(y)) * g0
            M[4:, 4:] = GW(y)
            return M
        y0 = 0.3 * rng.normal(size=3)

        def F(x):
            return np.concatenate([x, y0])

        def J(x):
            Jm = np.zeros((7, 4)); Jm[:4, :4] = np.eye(4); return Jm

        def D2(x):
            return np.zeros((7, 4, 4))
        r = gauss_embedding(gfun, F, J, D2, np.zeros(4))
        grad = al + 2 * Q @ y0
        expB = 3 * grad @ np.linalg.inv(GW(y0)) @ grad
        rel = abs(r['B'] - expB) / abs(expB)
        res[label] = dict(B=r['B'], expected=expB, RM=r['RM'], Rtan=r['Rtan'])
        ok &= check('(ii) %s: B = 3 |grad ln f|^2' % label, rel < 1e-5,
                    'B = %.8f, 3|grad ln f|^2 = %.8f, R_M = %.1e, R_tan = %.6f' % (r['B'], expB, r['RM'], r['Rtan']))
    # (iii) f = 1 - a t on W: |grad t|^2 = 4t, B shape-blind at fixed t
    a = 0.1
    Bs = []
    for _ in range(200):
        H = rand_sym_c()
        H = H / np.sqrt(np.trace(H @ H.conj().T).real)          # t = 1
        gt = 2 * H
        gt2 = np.real(np.trace(gt @ gt.conj().T))
        t = np.trace(H @ H.conj().T).real
        f = 1 - a * t
        Bs.append(3 * a * a * gt2 / f ** 2)
    spread = (max(Bs) - min(Bs)) / np.mean(Bs)
    ok &= check('(iii) f = 1 - a t: B equal on the t = 1 shell (200 shapes)', spread <= 1e-12, 'rel spread %.1e' % spread)
    # (iv) recorded: f = 1 - a t - b' q, sign of E(rank one) - E(uniform), E = 3 |grad ln f|^2
    def E_of(H, a_, b_):
        G = H @ H.conj().T
        t = np.trace(G).real; q = np.trace(G @ G).real
        f = 1 - a_ * t - b_ * q
        g = -(a_ * 2 * H + b_ * 4 * G @ H) / f
        return 3 * np.real(np.trace(g @ g.conj().T))
    z1 = np.zeros(8); z1[6] = 1
    Hr1 = np.outer(z1, z1).astype(complex)
    Hun = np.eye(8, dtype=complex) / np.sqrt(8)
    rec = {}
    signs_ok = True
    for a_ in (0.1, -0.1):
        for b_ in (0.01, -0.01):
            dE = E_of(Hr1, a_, b_) - E_of(Hun, a_, b_)
            rec['a=%+.2f b=%+.3f' % (a_, b_)] = dE
            signs_ok &= (np.sign(dE) == np.sign(a_ * b_))
            say('    (iv) a = %+.2f, b\' = %+.3f: E(rank one) - E(uniform) = %+.6f (sign(a b\') = %+d)'
                % (a_, b_, dE, int(np.sign(a_ * b_))))
    say('    (iv) recorded: sign(E(rank one) - E(uniform)) = sign(a b\') in all four cases: %s' % signs_ok)
    REC['tests']['T2'] = dict(warped=res, shape_spread=spread)
    REC['recorded']['T2_iv'] = dict(dE=rec, sign_rule_holds=bool(signs_ok))
    return ok


@guarded('T3 (S4; K-form): orbits and cones in W, homogeneity and near-rank-one behaviour')
def T3():
    ok = True
    u8 = [act_matrix(X) for X in u_basis(8)]
    u4 = u_basis(4); u2 = u_basis(2)
    ps = [act_matrix(np.kron(A, np.eye(2))) for A in u4] + [act_matrix(np.kron(np.eye(4), B_)) for B_ in u2]
    dil = [np.eye(72)]
    groups = {'U(8) orbit': u8, 'U(8) cone': u8 + dil, 'U(4)xU(2)_R orbit': ps, 'U(4)xU(2)_R cone': ps + dil}
    e = np.eye(8)
    z1, z2 = e[6], e[7]
    pts = {'rank-one product': np.outer(e[6], e[6]),
           'rank-one entangled': np.outer((e[0] + e[3]) / np.sqrt(2), (e[0] + e[3]) / np.sqrt(2))}
    for eps in (0.3, 0.1, 0.03, 0.01):
        pts['near rank one eps=%g' % eps] = np.sqrt(1 - eps ** 2) * np.outer(z1, z1) + eps * np.outer(z2, z2)
    pts['rank two'] = (np.outer(z1, z1) + np.outer(z2, z2)) / np.sqrt(2)
    pts['uniform'] = np.eye(8) / np.sqrt(8)
    Hr = rand_sym_c(); pts['random generic'] = Hr / np.sqrt(np.trace(Hr @ Hr.conj().T).real)
    table = {}
    hom_ok = True
    for gname, gens in groups.items():
        say('  %s' % gname)
        for pname, H in pts.items():
            H = H.astype(complex)
            t = np.trace(H @ H.conj().T).real
            w = wcoords(H)
            B1, k1 = orbit_block(gens, w)
            B2, k2 = orbit_block(gens, 2 * w)
            rel = abs(B2 - B1 / 4) / max(abs(B1 / 4), 1e-300)
            hom = rel < 1e-8 and k1 == k2
            hom_ok &= hom
            table[(gname, pname)] = dict(t=t, B=B1, dim=k1, B2=B2, hom_rel=rel)
            say('    %-26s t = %.3f  dim = %2d  B = %+14.6f  B(2H)/B(H) = %.10f' % (pname, t, k1, B1, B2 / B1 if B1 else float('nan')))
    ok &= check('homogeneity B(2H) = B(H)/4 at every point (all four families)', hom_ok)
    # recorded: epsilon exponent near rank one, and the minimizing shape of c*B at t = 1
    fits = {}
    for gname in groups:
        es = [0.3, 0.1, 0.03, 0.01]
        Bs = [table[(gname, 'near rank one eps=%g' % x)]['B'] for x in es]
        if all(abs(v) > 0 for v in Bs):
            p = np.polyfit(np.log(es), np.log(np.abs(Bs)), 1)[0]
        else:
            p = float('nan')
        fits[gname] = dict(exponent=p, B=Bs)
        shapes = [pn for pn in pts]
        best = min(shapes, key=lambda pn: table[(gname, pn)]['B'])
        say('    recorded %-20s: |B| ~ eps^%.3f near rank one; minimal B at t = 1: %s (B = %.4f)'
            % (gname, p, best, table[(gname, best)]['B']))
        fits[gname]['argmin_B'] = best
    REC['tests']['T3'] = {'%s | %s' % k: v for k, v in table.items()}
    REC['recorded']['T3_fits'] = fits
    REC['candidates']['S4'] = 'KILLED K-form (degree -2)' if hom_ok else 'not killed'
    return ok


@guarded('T4 (S3; K-sign): observer slices have the anti-Li sign (timelike normal)')
def T4():
    Hh = 0.7

    def gfun(z):
        return np.diag([-1.0, np.exp(2 * Hh * z[0]), np.exp(2 * Hh * z[0]), np.exp(2 * Hh * z[0])])

    def F(x):
        return np.concatenate([[0.0], x])

    def J(x):
        Jm = np.zeros((4, 3)); Jm[1:, :] = np.eye(3); return Jm

    def D2(x):
        return np.zeros((4, 3, 3))
    r = gauss_embedding(gfun, F, J, D2, np.zeros(3))
    ok = check('de Sitter flat slice: R_M = 0', abs(r['RM']) < 1e-6, 'R_M = %.1e' % r['RM'])
    ok &= check('R_N^tan = 6 H^2', abs(r['Rtan'] - 6 * Hh ** 2) < 1e-5 * 6 * Hh ** 2, 'R_tan = %.8f vs %.8f' % (r['Rtan'], 6 * Hh ** 2))
    ok &= check('B = -[(tr K)^2 - tr K^2] = -6 H^2 (timelike normal: anti-Li)', abs(r['B'] + 6 * Hh ** 2) < 1e-5 * 6 * Hh ** 2,
                'B = %.8f vs %.8f' % (r['B'], -6 * Hh ** 2))
    REC['tests']['T4'] = r
    REC['candidates']['S3'] = 'KILLED K-scope (identified reading, SYNTHESIS 2.4); K-sign anti-Li confirmed' if ok else 'not killed'
    return ok


@guarded('T5 (residue; recorded): the Li term and the sextet term are squared norms of the minimal-orbit equations')
def T5():
    ok = check('C3 identities hold (t^2 - q = 2||Lambda^2 H||^2; ||S||^2 = sigma_2(Z Z^dag); rank 6)',
               STATUS.get('C3 identities (Cauchy-Binet; sextet part; S-projection rank)') == 'PASS')
    # the rank-one product vacuum annihilates both; the entangled rank-one only the first
    e = np.eye(8)
    zp = e[6]; ze = (e[0] + e[3]) / np.sqrt(2)
    for name, z in (('product', zp), ('entangled', ze)):
        Hz = np.outer(z, z)
        G = Hz @ Hz.conj().T
        t = np.trace(G).real; q = np.trace(G @ G).real
        say('    rank-one %-9s: t^2 - q = %.2e, ||S||^2 = %.4f' % (name, t * t - q, np.sum(abs(S_part(Hz)) ** 2)))
    return ok


for part in (C1, C2, C3, C4, C5, T1, T2, T3, T4, T5):
    part()

# =====================================================================================================================
# VERDICT (protocol 0.5)
# =====================================================================================================================
say('\n' + '=' * 100)
say('VERDICT')
say('=' * 100)
ctrl = [k for k in STATUS if k.startswith('C')]
ctrl_ok = all(STATUS[k] == 'PASS' for k in ctrl)
for k in STATUS:
    say('  %-110s %s' % (k, STATUS[k]))
cand = REC['candidates']
for s in ('S1', 'S2', 'S3', 'S4', 'S5'):
    say('  candidate %s: %s' % (s, cand.get(s, 'undecided')))
say('  X1 (recorded): shape-blind at the a4 order (T2 iii); q-sign set by a*b\' (T2 iv)')
killed = all(cand.get(s, '').startswith('KILLED') for s in ('S1', 'S2', 'S3', 'S4', 'S5'))
if not ctrl_ok:
    verdict = 'INCONCLUSIVE (a control failed)'
elif killed:
    verdict = 'LEAD CLOSED'
else:
    verdict = 'INCONCLUSIVE (a candidate was not decided by the frozen tests)'
say('\n  VERDICT: %s' % verdict)
REC['status'] = STATUS
REC['verdict'] = verdict
sc.save_json('sgl_tests.json', REC)
