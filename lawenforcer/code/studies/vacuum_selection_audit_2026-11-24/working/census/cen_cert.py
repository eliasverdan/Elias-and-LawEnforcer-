"""cen_cert.py -- exact (rational) dual certificates for the cases in which the crossing LP is tight.

Complex field with a crossing matrix (q = X p):  for every unit H
     L - F(H) = sum_R alpha_R p_R(H) + sum_S beta_S q_S(H),   alpha, beta >= 0,
which holds identically iff   L - k_R = alpha_R + sum_S beta_S X[S][R]   for every s-channel component R
(using sum_R p_R = 1).  L is the LP optimum = the proved maximum of F; k, X, alpha, beta are rationalised from the floating-point
run and the identity is then checked in exact rational arithmetic.  (X itself comes from a least-squares fit with residual
~1e-15 and is reconstructed as rationals whose columns sum to 1 exactly; that reconstruction is the computer-assisted step.)
"""
import glob, json, os, sys
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cen_results')


def rat(x, maxden=10 ** 6, tol=1e-9):
    f = Fraction(float(x)).limit_denominator(maxden)
    return f if abs(float(f) - x) <= tol * max(1.0, abs(x)) else None


def certify(c):
    k = [rat(x, 5000) for x in c['k']]
    X = [[rat(x) for x in row] for row in c['X']]
    if any(x is None for x in k) or any(x is None for row in X for x in row):
        return None, 'rationalisation of k or X failed'
    ns, nt = len(k), len(X)
    if not all(sum(X[S][R] for S in range(nt)) == 1 for R in range(ns)):
        return None, 'columns of X do not sum to 1'
    # exact-friendly dual: minimise L s.t. L - k_R - sum_S beta_S X[S][R] >= 0, beta >= 0   (alpha = slack)
    A = np.array([[-1.0] + [float(X[S][R]) for S in range(nt)] for R in range(ns)])
    b = np.array([-float(k[R]) for R in range(ns)])
    cobj = np.zeros(nt + 1); cobj[0] = 1.0
    res = linprog(cobj, A_ub=A, b_ub=b, bounds=[(None, None)] + [(0, None)] * nt, method='highs')
    if res.status != 0:
        return None, 'dual LP failed'
    for maxden in (1, 2, 3, 4, 6, 8, 12, 16, 24, 48, 96, 1000, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 8):
        beta = [max(Fraction(0), Fraction(float(v)).limit_denominator(maxden)) for v in res.x[1:]]
        # L := smallest value making all alpha >= 0
        L = max(k[R] + sum(beta[S] * X[S][R] for S in range(nt)) for R in range(ns))
        alpha = [L - k[R] - sum(beta[S] * X[S][R] for S in range(nt)) for R in range(ns)]
        if abs(float(L) - res.fun) < 1e-9 * max(1.0, abs(res.fun)):
            return dict(L=L, beta=beta, alpha=alpha, k=k, X=X), 'ok'
    return None, 'no exact dual at the LP value'


if __name__ == '__main__':
    lines = []
    for fn in sorted(glob.glob(os.path.join(OUT, '*.json'))):
        r = json.load(open(fn))
        if not isinstance(r, dict) or 'complex' not in r:
            continue
        c = r['complex']
        if not c.get('crossing_exists') or not (c.get('max_proved_lp') or c['status'] == 'PROVED-LP'):
            continue
        if c['status'] == 'PROVED-CASIMIR':
            continue
        cert, msg = certify(c)
        if cert is None:
            lines.append(f'{r["label"]}: {msg}')
            continue
        Fh = Fraction(r['F_hw_exact'])
        ok_attained = abs(float(cert['L']) - c['ms_max']) < 1e-7 * c['ms_max']
        lines.append(f'{r["label"]} ({r["typ"]}{r["n"]} {tuple(r["lam"])}, complex field): F <= L = {cert["L"]} = {float(cert["L"]):.6f}  '
                     f'[F(hw) = {Fh}; L/F(hw) = {cert["L"] / Fh}]; attained by the multistart maximiser: {ok_attained}')
        lines.append(f'    w_R   = {[str(Fraction(float(x)).limit_denominator(5000)) for x in c["es"]]}')
        lines.append(f'    k_R   = {[str(x) for x in cert["k"]]}')
        lines.append(f'    t-channel eigenvalues = {[str(Fraction(float(x)).limit_denominator(5000)) for x in c["et"]]}')
        lines.append(f'    X     = {[[str(x) for x in row] for row in cert["X"]]}')
        lines.append(f'    beta  = {[str(x) for x in cert["beta"]]}')
        lines.append(f'    alpha = {[str(x) for x in cert["alpha"]]}   (identity L - k_R = alpha_R + sum_S beta_S X_SR verified exactly; all >= 0)')
    txt = '\n'.join(lines)
    print(txt)
    open(os.path.join(os.path.dirname(OUT), 'cen_certificates.txt'), 'w').write(txt + '\n')
