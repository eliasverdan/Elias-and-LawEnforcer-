"""theory_scalars.py -- agent "theory", 28 Sep 2026 (declared-input predictions scoping; not a frozen test).

Heavy scalar spectrum of the Majorana carrier at the declared (D5) vacuum H0 = (w/sqrt2) e_nu e_nu^T.
 (A) Delta_R in (10,1,3) alone, general renormalisable U(1)_F-invariant potential (all H^dag H H^dag H invariants):
     count the independent quartics, the Goldstones, the physical multiplets, and search for quartic-independent
     mass sum rules.
 (B) The same with the (6,1,1) partner, H in Sym^2(C^8) = (10,1,3) + (6,1,1) (the CCvS second-order field).
 (C) The spectral-form potential a Tr((H^dag H)^2) + gamma (Tr H^dag H)^2 - mu^2 Tr H^dag H (accidental U(8)):
     spectrum for a > 0 (the spectral sign, lock theorem) and a < 0 (the Li regime).
 (D) D5 as a hard constraint (H restricted to squares of product vectors, the Segre cone): physical count.
 (E) The Mohapatra-Marshak holomorphic quartic eps eps Delta^4: gauge invariant, nonzero, F-charge 4 x charge(Delta).
Conventions: C^8 = C^4 (x) C^2_R, index 2*i + a; colour i = 0,1,2 quarks, 3 lepton; a = 0 is T3R = +1/2.
Canonical complex coordinates z_k on an orthonormal basis (Re Tr A^dag B); real coordinates x with z = (x1+i x2)/sqrt2,
so the Hessian of V in x is the mass-squared matrix.
"""
import sys, math, pathlib, itertools
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / 'scripts' / '_deps'))
import numpy as np
from theory_gauge import su_n_gens, sym_basis_103, sym_basis_61

rng = np.random.default_rng(20260928)
np.set_printoptions(precision=5, suppress=True, linewidth=160)
T4 = su_n_gens(4); T2 = su_n_gens(2); I4 = np.eye(4); I2 = np.eye(2)
GENS = [np.kron(t, I2) for t in T4] + [np.kron(I4, t) for t in T2]          # su4 + su2_R on C^8


def quartic_patterns():
    """All delta-contractions of H H Hbar Hbar (SU(4) and SU(2) slots separately), as einsum strings."""
    pats = []
    for p4 in itertools.permutations('ABCD'):
        for p2 in itertools.permutations('pqrs'):
            s = 'ApBq,CrDs,%s%s%s%s,%s%s%s%s->' % (p4[0], p2[0], p4[1], p2[1], p4[2], p2[2], p4[3], p2[3])
            pats.append(s)
    return pats


def eval_pattern(s, h):
    return np.einsum(s, h, h, h.conj(), h.conj(), optimize=True)


def independent_invariants(basis, nsamp=40):
    """Return a list of einsum patterns whose real parts span the space of U(1)-type quartic invariants on span(basis)."""
    pats = quartic_patterns()
    # dedupe by values on samples
    samples = []
    for _ in range(nsamp):
        c = rng.normal(size=len(basis)) + 1j * rng.normal(size=len(basis))
        H = sum(ck * Bk for ck, Bk in zip(c, basis))
        samples.append(H.reshape(4, 2, 4, 2))
    rows, keep = [], []
    for s in pats:
        vals = np.array([eval_pattern(s, h) for h in samples])
        for part, v in (('re', vals.real), ('im', vals.imag)):
            if np.linalg.norm(v) < 1e-9:
                continue
            cand = rows + [v]
            if np.linalg.matrix_rank(np.array(cand), tol=1e-8 * max(1, np.abs(np.array(cand)).max())) > len(rows):
                rows.append(v); keep.append((s, part))
    return keep


def make_V(basis, invs, lam, mu2):
    def V(x):
        z = (x[0::2] + 1j * x[1::2]) / math.sqrt(2)
        H = sum(zk * Bk for zk, Bk in zip(z, basis))
        h = H.reshape(4, 2, 4, 2)
        v = -mu2 * np.real(np.vdot(H, H))
        for (s, part), l in zip(invs, lam):
            val = eval_pattern(s, h)
            v += l * (val.real if part == 're' else val.imag)
        return v
    return V


def hessian_quartic(f, x0, h=1e-2):
    """Exact Hessian of a polynomial of degree <= 4 by Richardson-extrapolated central differences."""
    n = len(x0)
    def H_at(step):
        Hm = np.zeros((n, n))
        f0 = f(x0)
        fp = np.zeros(n); fm = np.zeros(n)
        E = np.eye(n) * step
        for i in range(n):
            fp[i] = f(x0 + E[i]); fm[i] = f(x0 - E[i])
            Hm[i, i] = (fp[i] - 2 * f0 + fm[i]) / step ** 2
        for i in range(n):
            for j in range(i + 1, n):
                v = (f(x0 + E[i] + E[j]) - f(x0 + E[i] - E[j]) - f(x0 - E[i] + E[j]) + f(x0 - E[i] - E[j])) / (4 * step ** 2)
                Hm[i, j] = Hm[j, i] = v
        return Hm
    H1 = H_at(h); H2 = H_at(h / 2)
    return (4 * H2 - H1) / 3


def labels_for(basis, which):
    """SM labels (colour class, Y) of each complex basis element (basis elements are SM weight vectors)."""
    labs = []
    for B in basis:
        idx = np.argwhere(np.abs(B) > 1e-12)
        (r, c) = idx[0]
        i, a, j, b = r // 2, r % 2, c // 2, c % 2
        t3 = (0.5 if a == 0 else -0.5) + (0.5 if b == 0 else -0.5)
        bl = (1 / 3 if i < 3 else -1.0) + (1 / 3 if j < 3 else -1.0)
        Y = t3 + bl / 2
        nq = int(i < 3) + int(j < 3)
        cls = {2: 'col2', 1: 'col1', 0: 'col0'}[nq]
        labs.append((which, cls, round(Y * 3) / 3))
    return labs


def spectrum_by_block(M2, labs, tol=1e-7):
    ev, U = np.linalg.eigh(M2)
    out = {}
    for k in range(len(ev)):
        w = U[:, k] ** 2
        wz = w[0::2] + w[1::2]
        blocks = {}
        for lab, ww in zip(labs, wz):
            key = (lab[1], lab[2])
            blocks[key] = blocks.get(key, 0) + ww
        key = max(blocks, key=blocks.get)
        comp = {lab[0] for lab, ww in zip(labs, wz) if ww > 1e-3}
        out.setdefault((key, tuple(sorted(comp))), []).append(ev[k])
    return out


NAMES = {('col2', 4 / 3): 'sextet Y=4/3', ('col2', 1 / 3): 'sextet/antitriplet Y=1/3', ('col2', -2 / 3): 'sextet Y=-2/3',
         ('col1', 2 / 3): 'triplet Y=2/3', ('col1', -1 / 3): 'triplet Y=-1/3', ('col1', -4 / 3): 'triplet Y=-4/3',
         ('col0', 0.0): 'singlet Y=0', ('col0', -1.0): 'singlet Y=-1', ('col0', -2.0): 'singlet Y=-2'}


def name(key):
    k = (key[0], round(key[1] * 3) / 3)
    for kk, v in NAMES.items():
        if kk[0] == k[0] and abs(kk[1] - k[1]) < 1e-6:
            return v
    return str(key)


def analyse(basis, labs, invs, title, lam_sets, w=1.0, show=True):
    Enu = np.zeros((8, 8), complex); Enu[6, 6] = 1.0
    # coordinate of the vacuum
    coords = np.array([np.trace(B.conj().T @ Enu) for B in basis])
    kv = int(np.argmax(np.abs(coords)))
    x0 = np.zeros(2 * len(basis)); x0[2 * kv] = w          # z = w/sqrt2 real
    # per-invariant data: value on E_nu and Hessian at x0 (mu2 = 0)
    Ivals, Hs = [], []
    for (s, part) in invs:
        val = eval_pattern(s, Enu.reshape(4, 2, 4, 2))
        Ivals.append(val.real if part == 're' else val.imag)
        f = make_V(basis, [(s, part)], [1.0], 0.0)
        Hs.append(hessian_quartic(f, x0))
    results = []
    for lam in lam_sets:
        L4 = sum(l * I for l, I in zip(lam, Ivals))      # V(t E_nu) = -mu2 t^2 + L4 t^4, t = w/sqrt2
        mu2 = L4 * w * w
        M2 = -mu2 * np.eye(len(x0)) + sum(l * Hk for l, Hk in zip(lam, Hs))
        results.append(spectrum_by_block(M2, labs))
    return Ivals, Hs, results


def block_masses(res, ngold_tol=1e-8):
    rows = {}
    for key, evs in res.items():
        evs = np.array(evs)
        rows[key] = evs
    return rows


def report_linear(results, lam_sets, title):
    """Masses per SM block as linear functions of the quartics; blocks with several nonzero values (mixing) are
    represented by the sum of their distinct nonzero eigenvalues (trace, linear). Then the left null space = sum rules."""
    keys = sorted(results[0].keys(), key=lambda k: (k[0][0], -k[0][1]))
    print('    %s blocks at the first random point, mass^2 (units w^2):' % title)
    for key in keys:
        evs = np.array(results[0][key])
        print('     %-26s %-12s dim %2d  distinct m^2: %s' % (name(key[0]), key[1], len(evs), np.unique(np.round(evs, 7))))
    Lm = np.array(lam_sets)
    funcs = []
    for key in keys:
        ys, nvals = [], []
        for res in results:
            evs = np.array(res.get(key, []))
            u = np.unique(np.round(evs, 8))
            nz = u[np.abs(u) > 1e-7]
            ys.append(np.sum(nz)); nvals.append(len(nz))
        ys = np.array(ys)
        coef = np.linalg.lstsq(Lm, ys, rcond=None)[0]
        err = np.max(np.abs(Lm @ coef - ys))
        tag = 'GOLDSTONE' if max(nvals) == 0 else ('trace of %d mixed values' % max(nvals) if max(nvals) > 1 else '')
        print('     linear fit %-26s %-12s c = %s  resid %.1e %s' % (name(key[0]), key[1], np.round(coef, 5), err, tag))
        if max(nvals) > 0:
            funcs.append((key, coef, max(nvals)))
    A = np.array([c for _, c, _ in funcs])
    rk = np.linalg.matrix_rank(A, tol=1e-7)
    print('    %s: %d physical mass functions, rank %d -> %d quartic-independent linear relation(s)' % (title, len(funcs), rk, len(funcs) - rk))
    U_, S_, Vt_ = np.linalg.svd(A.T)
    ns = Vt_[np.sum(S_ > 1e-7):]
    # rationalise by row reduction on the null space
    if len(ns):
        from fractions import Fraction
        import sympy
        Msym = sympy.Matrix([[sympy.nsimplify(round(float(x), 6), rational=True) for x in row] for row in A.T.tolist()])
        nsp = Msym.nullspace()
        for v in nsp:
            v = v / max(abs(x) for x in v)
            terms = ['%s*m2[%s %s]' % (sympy.nsimplify(c), name(k[0]), '+'.join(k[1])) for (k, _, _), c in zip(funcs, v) if c != 0]
            print('    SUM RULE: 0 = ' + ' + '.join(terms))
    ng = sum(int(np.sum(np.abs(np.array(results[0][k])) < 1e-7)) for k in keys)
    print('    massless real directions at a generic point: %d (expect 9 = 6 X + 2 W_R + 1 Zp)' % ng)
    return funcs


def main():
    print('theory_scalars.py  (agent theory, 28 Sep 2026)')
    B103, _ = sym_basis_103()
    B61, _ = sym_basis_61()
    lab103 = labels_for(B103, '103')
    lab61 = labels_for(B61, '61')
    # ------------------------------------------------------------------ (A)
    invs = independent_invariants(B103)
    print('\n(A) Delta_R in (10,1,3) alone: independent real U(1)_F-invariant quartic invariants found:', len(invs))
    for s in invs:
        print('    ', s)
    nI = len(invs)
    lam_sets = [rng.normal(size=nI) for _ in range(nI + 4)]
    Ivals, Hs, results = analyse(B103, lab103, invs, 'A', lam_sets)
    report_linear(results, lam_sets, '(A)')
    # ------------------------------------------------------------------ (B)
    Ball = B103 + B61
    laball = lab103 + lab61
    invsB = independent_invariants(Ball)
    print('\n(B) H in Sym^2(C^8) = (10,1,3) + (6,1,1): independent real U(1)_F-invariant quartics:', len(invsB))
    nB = len(invsB)
    lamB = [rng.normal(size=nB) for _ in range(nB + 4)]
    IvB, HsB, resB = analyse(Ball, laball, invsB, 'B', lamB)
    report_linear(resB, lamB, '(B)')

    # ------------------------------------------------------------------ (C) spectral-form, accidental U(8)
    print('\n(C) spectral-form potential a Tr((H^dag H)^2) + gamma (Tr H^dag H)^2 - mu^2 Tr H^dag H on Sym^2(C^8):')
    s_single = 'ApBq,CrDs,CrBq,ApDs->'    # placeholder, replaced by explicit function below
    def Vspec(a, gam):
        def V(x, basis=Ball):
            z = (x[0::2] + 1j * x[1::2]) / math.sqrt(2)
            H = sum(zk * Bk for zk, Bk in zip(z, basis))
            HH = H.conj().T @ H
            t = np.real(np.trace(HH))
            return a * np.real(np.trace(HH @ HH)) + gam * t * t
        return V
    Enu = np.zeros((8, 8), complex); Enu[6, 6] = 1.0
    coords = np.array([np.trace(B.conj().T @ Enu) for B in Ball]); kv = int(np.argmax(np.abs(coords)))
    x0 = np.zeros(2 * len(Ball)); x0[2 * kv] = 1.0
    for (a, gam) in ((1.0, 0.0), (1.0, 0.5), (-1.0, 2.0), (-0.3, 1.0)):
        L4 = a + gam                     # V(t E) = (a+gam) t^4
        mu2 = L4
        Hm = hessian_quartic(Vspec(a, gam), x0)
        M2 = -mu2 * np.eye(len(x0)) + Hm
        res = spectrum_by_block(M2, laball)
        print('   a = %+.2f, gamma = %.2f (vacuum exists iff a+gamma>0):' % (a, gam))
        for key in sorted(res.keys(), key=lambda k: (k[0][0], -k[0][1])):
            evs = np.array(res[key])
            print('     %-26s %-12s dim %2d  m^2: %s' % (name(key[0]), key[1], len(evs), np.unique(np.round(evs, 6))))

    # ------------------------------------------------------------------ (D) D5 as a hard constraint
    print('\n(D) D5 as a hard constraint: field space = {(c x r)(c x r)^T}, c in C^4, r in C^2 (Segre cone).')
    c0 = np.zeros(4, complex); c0[3] = 1.0; r0 = np.zeros(2, complex); r0[0] = 1.0
    def Hof(p):
        c = c0 + p[0:4] + 1j * p[4:8]; r = r0 + p[8:10] + 1j * p[10:12]
        z = np.kron(c, r); return np.outer(z, z)
    J = []
    h = 1e-6
    for k in range(12):
        e = np.zeros(12); e[k] = h
        d = (Hof(e) - Hof(-e)) / (2 * h)
        J.append(np.concatenate([d.real.ravel(), d.imag.ravel()]))
    tan_dim = np.linalg.matrix_rank(np.array(J), tol=1e-6)
    Hv = np.outer(np.kron(c0, r0), np.kron(c0, r0))
    orb = [np.concatenate([(T @ Hv + Hv @ T.T).real.ravel(), (T @ Hv + Hv @ T.T).imag.ravel()]) for T in GENS]
    orb_dim = np.linalg.matrix_rank(np.array(orb), tol=1e-8)
    both = np.linalg.matrix_rank(np.array(J + orb), tol=1e-6)
    print('    real tangent dimension of the cone at the vacuum: %d ; gauge-orbit dimension: %d ; orbit inside tangent: %s'
          % (tan_dim, orb_dim, both == tan_dim))
    print('    physical Majorana-sector scalars under D5-hard: %d real (the radial mode s)' % (tan_dim - orb_dim))

    # ------------------------------------------------------------------ (E) Mohapatra-Marshak quartic
    print('\n(E) the holomorphic quartic I_MM = eps_ijkl eps_mnpq tr2(D_im D_jn D_kp D_lq), D = Delta eps (SU(2)_R):')
    eps4 = np.zeros((4, 4, 4, 4))
    for p in itertools.permutations(range(4)):
        sgn = np.linalg.det(np.eye(4)[list(p)])
        eps4[p] = sgn
    eps2 = np.array([[0, 1], [-1, 0]], complex)
    def IMM(H):
        h = H.reshape(4, 2, 4, 2)                      # h[i,a,m,b]
        D = np.einsum('iamb,bc->imac', h, eps2)       # D[i,m] 2x2 matrix
        return np.einsum('ijkl,mnpq,imab,jnbc,kpcd,lqda->', eps4, eps4, D, D, D, D, optimize=True)
    # gauge invariance on random (10,3) element
    c = rng.normal(size=30) + 1j * rng.normal(size=30)
    Hr = sum(ck * Bk for ck, Bk in zip(c, B103))
    from scipy.linalg import expm
    G = sum(rng.normal() * T for T in GENS)
    Ug = expm(1j * G)
    Hg = Ug @ Hr @ Ug.T
    print('    |I_MM(g.H) - I_MM(H)| / |I_MM(H)| = %.1e (gauge invariance), |I_MM(H)| = %.3e' %
          (abs(IMM(Hg) - IMM(Hr)) / abs(IMM(Hr)), abs(IMM(Hr))))
    th = 0.37
    print('    I_MM(e^{i th} H)/I_MM(H) = e^{i %.3f th}  -> charge 4 x charge(H): violates U(1)_F' %
          (np.angle(IMM(np.exp(1j * th) * Hr) / IMM(Hr)) / th))
    # vertex relevant for n-nbar: coefficient of <nu nu> x (uu)(dd)(dd)-type sextet components
    def comp(i, a, j, b):
        v1 = np.zeros(8, complex); v1[2 * i + a] = 1; v2 = np.zeros(8, complex); v2[2 * j + b] = 1
        M = np.outer(v1, v2) + np.outer(v2, v1); return M / np.linalg.norm(M)
    Hnu = comp(3, 0, 3, 0); Huu = comp(0, 0, 1, 0); Hdd1 = comp(1, 1, 2, 1); Hdd2 = comp(0, 1, 2, 1)
    # polarisation: coefficient of x1 x2 x3 x4 in I(x1 Hnu + x2 Huu + x3 Hdd1 + x4 Hdd2)
    def pol(Hs):
        tot = 0
        for signs in itertools.product((1, -1), repeat=4):
            tot += np.prod(signs) * IMM(sum(s * Hk for s, Hk in zip(signs, Hs)))
        return tot / (16 * 24) * 24
    print('    multilinear coefficient <nu_R nu_R> (u_R u_R)(d_R d_R)(d_R d_R) [colours 01,12,02]: %.4f (nonzero -> the'
          ' Mohapatra-Marshak n-nbar vertex exists iff I_MM is allowed)' % abs(pol([Hnu, Huu, Hdd1, Hdd2])))
    print('\ndone')


if __name__ == '__main__':
    main()
