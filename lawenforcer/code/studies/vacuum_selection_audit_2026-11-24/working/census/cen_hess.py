"""cen_hess.py -- second-order (local) test at the highest-weight vector v.

For u orthogonal to v:  F((v + eps u)/|.|) = k_top + eps^2 Q(u) + O(eps^3),
   Q(u) = <s_u| K - k_top |s_u>,   s_u = v (x) u + u (x) v,   K = Omega^2 + (C_A/4) Omega   on Sym^2 V.
Q is a Hermitian form on v-perp; it vanishes on the tangent space of the orbit (u = X v).  Reported: the largest eigenvalue,
the numbers of positive / zero / negative eigenvalues, and N_+ = complex dimension of the tangent space (number of positive
roots not orthogonal to lambda).  positive > 0: the highest-weight orbit is NOT a local maximum (rigorous refutation direction);
zero - N_+ > 0: flat non-orbit directions at second order.
"""
import json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cen_lie import group, build_rep
from cen_core import Engine
from cen_run import LISTS

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cen_results')


def hessian(typ, n, lam, dmax=700):
    rs = group(typ, n)
    rep = build_rep(rs, lam)
    d = rep['d']
    if d > dmax:
        return None
    eng = Engine(rep['Ts'])
    CA = float(rs.CA)
    lam2 = float(rep['lam2'])
    ktop = lam2 ** 2 + CA * lam2 / 4
    Qm = np.zeros((d - 1, d - 1), complex)
    wv = rep['wvec']
    for j in range(1, d):
        s = np.zeros((d, d), complex)
        s[0, j] = 1.0; s[j, 0] = 1.0
        O1 = eng.op_s(s)
        Ks = eng.op_s(O1) + 0.25 * CA * O1
        Qm[:, j - 1] = 2 * Ks[0, 1:]
    Qm = Qm - 2 * ktop * np.eye(d - 1)
    Qm = 0.5 * (Qm + Qm.conj().T)
    w, U = np.linalg.eigh(Qm)
    tol = 1e-8 * max(1.0, abs(w).max())
    npos, nzero, nneg = int((w > tol).sum()), int((abs(w) <= tol).sum()), int((w < -tol).sum())
    # N_+: positive roots with (lam, alpha) != 0
    Nplus = sum(1 for b in rs.posroots if sum(lam[i] * b[i] * rs.D[i] for i in range(rs.n)) != 0)
    # weights (relative to lambda, in simple-root coordinates) of the most unstable direction
    info = dict(d=d, ktop=ktop, hess_max=float(w.max()), hess_min=float(w.min()), npos=npos, nzero=nzero, nneg=nneg, Nplus=Nplus,
                flat_extra=nzero - Nplus)
    # "A-test": at a global maximiser H must be a top eigenvector of A(H) = sum_ab M_ab(H) T_a T_b  (F(H') >= <H'|A(H)|H'>^2/F(H))
    Mhw = eng.M(rep['hw'])
    Ts = rep['Ts']
    Amat = np.zeros((d, d), complex)
    for a in range(len(Ts)):
        nzb = np.nonzero(np.abs(Mhw[a]) > 1e-13)[0]
        if len(nzb) == 0:
            continue
        Ba = sum(Mhw[a, b] * Ts[b] for b in nzb)
        Amat += (Ts[a] @ Ba).toarray()
    Amat = 0.5 * (Amat + Amat.conj().T)
    aw = np.linalg.eigvalsh(Amat)
    info['A_top'] = float(aw[-1])
    info['A_gap'] = float(aw[-1] - ktop)
    info['A_top_mult'] = int(np.sum(aw > aw[-1] - 1e-8 * max(1.0, abs(aw[-1]))))
    if npos:
        j = int(np.argmax(np.abs(U[:, -1]))) + 1
        diff = np.array(lam) - wv[j]
        coef = np.linalg.solve(np.array(rs.A, float).T, diff.astype(float))
        info['unstable_weight_depth'] = [int(round(x)) for x in coef]
    if nzero - Nplus > 0:
        zs = U[:, abs(w) <= tol]
        # weights carrying the flat directions that are not tangent: list depths of the support
        depths = set()
        for col in zs.T:
            j = int(np.argmax(np.abs(col))) + 1
            diff = np.array(lam) - wv[j]
            coef = np.linalg.solve(np.array(rs.A, float).T, diff.astype(float))
            depths.add(tuple(int(round(x)) for x in coef))
        info['zero_weight_depths'] = sorted(depths)[:12]
    return info


if __name__ == '__main__':
    names = sys.argv[1:] or ['A', 'A2', 'B', 'B2']
    fn = os.path.join(OUT, 'hessian.json')
    res = json.load(open(fn)) if os.path.exists(fn) else {}
    for nm in names:
        for typ, n, lam, label in LISTS[nm]:
            if label in res:
                continue
            t0 = time.time()
            try:
                info = hessian(typ, n, lam)
            except Exception as e:
                print('!!!', label, e, flush=True)
                continue
            if info is None:
                print(f'{label}: skipped (too large)', flush=True)
                continue
            res[label] = info
            print(f'{label:12s} dim {info["d"]:4d}: hess max {info["hess_max"]:+.5f}  (+{info["npos"]}, 0:{info["nzero"]}, -{info["nneg"]})  '
                  f'N+ = {info["Nplus"]}  extra flat = {info["flat_extra"]}  A-gap {info["A_gap"]:+.4f} (mult {info["A_top_mult"]})  unstable depth {info.get("unstable_weight_depth")}  '
                  f'[{time.time() - t0:.1f}s]', flush=True)
            json.dump(res, open(fn, 'w'), indent=1)
    print('HESS DONE')
