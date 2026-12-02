"""cen_extra.py -- independent cross-checks.

  su2   : dual formulation for SU(2).  tr M^2 = max over unit symmetric Q of (tr Q M)^2, hence
            F_max(j) = max_{|q| = 1} || q1 Jx^2 + q2 Jy^2 + q3 Jz^2 ||_op^2      (asymmetric-top Hamiltonian),
          a two-parameter global search (grid + refinement), compared with F(hw) = j^4 + j^2/2  (generators J, not sqrt2 J).
  alt   : second optimiser for the cases whose status is NUMERICAL: alternating maximisation
            H -> top eigenvector of A(H) = sum_ab M_ab(H) T_a T_b      (F never decreases: F(H') >= <H'|A(H)|H'>^2 / F(H) >= F(H)),
          from random starts; different basins of attraction from L-BFGS.
  sm75  : SU(5) 75, F on the Standard-Model-invariant direction against the maximum (real field).
"""
import glob, json, os, sys, time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cen_lie import group, build_rep
from cen_core import Engine, spectrum_string, stabiliser, real_structure

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cen_results')


def su2_ops(twoj):
    j = twoj / 2
    m = np.arange(j, -j - 1, -1)
    Jz = np.diag(m)
    cp = np.sqrt(j * (j + 1) - m[1:] * (m[1:] + 1))
    Jp = np.diag(cp, 1)
    Jx = (Jp + Jp.T) / 2
    Jy = (Jp - Jp.T) / (2j)
    return [np.real(Jx @ Jx), np.real(Jy @ Jy), np.real(Jz @ Jz)]


def su2_dual(twoj, ngrid=60):
    S = su2_ops(twoj)
    j = twoj / 2

    def val(q):
        q = np.asarray(q) / np.linalg.norm(q)
        w = np.linalg.eigvalsh(q[0] * S[0] + q[1] * S[1] + q[2] * S[2])
        return max(w[-1], -w[0]) ** 2
    best = []
    th = np.linspace(0, np.pi, ngrid + 1)
    ph = np.linspace(0, np.pi, ngrid + 1)                   # q -> -q symmetry handled by |.|; phi in [0, pi)
    for t in th:
        for p in ph:
            q = [np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)]
            best.append((val(q), q))
    best.sort(key=lambda z: -z[0])
    top = 0.0
    for v, q in best[:12]:
        r = minimize(lambda x: -val(x), q, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-13, 'maxiter': 4000})
        top = max(top, -r.fun)
    Fhw = j ** 4 + j ** 2 / 2
    return top, Fhw


def alt_max(eng, H0, iters=400, tol=1e-13):
    d = eng.d
    H = H0 / np.linalg.norm(H0)
    Fold = eng.F(H)
    Td = [T.toarray() for T in eng.Ts] if d <= 260 else None
    for it in range(iters):
        M = eng.M(H)
        if Td is not None:
            Tarr = np.array(Td)
            B = np.tensordot(M, Tarr, axes=(1, 0))                        # B_a = sum_b M_ab T_b
            A = np.einsum('aij,ajk->ik', Tarr, B, optimize=True)
            A = 0.5 * (A + A.conj().T)
            w, U = np.linalg.eigh(A)
            Hn = U[:, -1]
        else:
            from scipy.sparse.linalg import eigsh, LinearOperator
            Ts = eng.Ts

            def mv(x):
                V = np.array([T @ x for T in Ts])
                W = M @ V
                return sum(T @ wv for T, wv in zip(Ts, W))
            w, U = eigsh(LinearOperator((d, d), matvec=mv, dtype=complex), k=1, which='LA', v0=H)
            Hn = U[:, 0]
        Fn = eng.F(Hn)
        H = Hn
        if abs(Fn - Fold) < tol * max(1.0, abs(Fn)):
            break
        Fold = Fn
    return eng.F(H), H


if __name__ == '__main__':
    which = sys.argv[1:] or ['su2', 'alt']
    res = {}
    if 'su2' in which:
        print('== SU(2) dual check: F_max(j) = max_q ||q.J^2||^2 against F(hw) = j^4 + j^2/2', flush=True)
        rows = []
        for twoj in list(range(1, 25)) + [30, 40]:
            top, Fhw = su2_dual(twoj)
            rows.append((twoj, top, Fhw))
            print(f'   2j = {twoj:2d}: dual max = {top:.8f}   F(hw) = {Fhw:.8f}   ratio = {top / Fhw:.10f}', flush=True)
        res['su2'] = rows
    if 'alt' in which:
        print('== alternating maximisation for the NUMERICAL cases', flush=True)
        rng = np.random.default_rng(23)
        rows = []
        for fn in sorted(glob.glob(os.path.join(OUT, '*.json'))):
            r = json.load(open(fn))
            if not isinstance(r, dict) or 'complex' not in r or r['complex'].get('status') != 'NUMERICAL':
                continue
            if r['dim'] > 460:
                continue
            rep = build_rep(group(r['typ'], r['n']), tuple(r['lam']))
            eng = Engine(rep['Ts'])
            Fh = eng.F(rep['hw'])
            nst = 30 if r['dim'] <= 60 else (12 if r['dim'] <= 150 else 6)
            t0 = time.time()
            vals = []
            for s in range(nst):
                H0 = rng.normal(size=eng.d) + 1j * rng.normal(size=eng.d)
                vals.append(alt_max(eng, H0)[0])
            vals = np.array(vals)
            rows.append((r['label'], r['dim'], float(vals.max() / Fh), int(np.sum(vals > Fh * (1 - 1e-7))), nst))
            print(f'   {r["label"]:12s} dim {r["dim"]:4d}: best/F(hw) = {vals.max() / Fh:.9f}; {rows[-1][3]}/{nst} starts reach F(hw); '
                  f'lowest end {vals.min() / Fh:.5f}  [{time.time() - t0:.0f}s]', flush=True)
        res['alt'] = rows
    if 'sm75' in which:
        print('== SU(5) 75: F on the SM-invariant direction', flush=True)
        rs = group('A', 4)
        fund = build_rep(rs, (1, 0, 0, 0))
        rep = build_rep(rs, (0, 1, 1, 0))
        eng = Engine(rep['Ts'])
        # hypercharge direction in the generator basis: Y = diag over the weights of the fundamental (first three equal)
        # fundamental basis order is by depth: e1, e2, ..., e5
        Y = np.diag([2, 2, 2, -3, -3]).astype(complex)
        y = np.array([np.real((sp.csr_matrix(Y).multiply(T.T)).sum()) / fund['kappa'] for T in fund['Ts']])
        # SM subalgebra: generators X = sum c_a T_a with [Y, X] = 0 (in the fundamental)
        Tf = [T.toarray() for T in fund['Ts']]
        C = np.array([(Y @ T - T @ Y).ravel() for T in Tf])            # (24, 25)
        u, s, vt = np.linalg.svd(C)
        null = u[:, s < 1e-9] if len(s) == 24 else None
        coeffs = np.array([row for row in np.linalg.svd(C.T)[2][np.linalg.matrix_rank(C):]])   # left null space of C
        print('   dim of the centraliser of Y:', len(coeffs))
        K = sum((sum(c[a] * rep['Ts'][a] for a in range(24)) @ sum(c[a] * rep['Ts'][a] for a in range(24))) for c in coeffs)
        w, U = np.linalg.eigh(K.toarray())
        print('   lowest eigenvalues of sum K_i^2 on the 75:', np.round(w[:3], 8))
        sm = U[:, 0]
        spec, nz = spectrum_string(eng.M(sm))
        Fh = eng.F(rep['hw'])
        print(f'   SM singlet: F = {eng.F(sm):.6f}  F/F(hw) = {eng.F(sm) / Fh:.6f}  unbroken {nz}  masses {spec}')
        res['sm75'] = dict(F=eng.F(sm), ratio=eng.F(sm) / Fh, unbroken=nz, spec=spec)
    with open(os.path.join(OUT, 'extra_' + '_'.join(which) + '.json'), 'w') as fh:
        json.dump(res, fh, indent=1, default=str)
