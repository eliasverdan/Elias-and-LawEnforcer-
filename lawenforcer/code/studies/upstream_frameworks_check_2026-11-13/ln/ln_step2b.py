"""Check LN, Step 2 supplement (after ln_step2 run 1):
 (a) the pole-type three- and five-loop O(248) truncations started at lambda_N = 1e4 (run 1 failed inside LSODA's
     dense output; here RK45, and as a cross-check a start at lambda_N = 50 placed T_K(1e4 -> 50) below Lambda_b, with
     T_K from the pure-norm K-loop flow by quadrature);
 (b) the combination with the largest stored reach, (0.5681, D) F:0.8, at its window centre: at its lower edge pt_LO
     (mu* = m_R by construction) any slower running puts the D5 zero below m_R, where the record's convention has no
     method-1 point (run 1).
Usage: python -E ln_step2b.py > ln_step2b_run<N>_output.txt"""
import sys, math, json, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.integrate import quad
import ln_common as C
L = C.L

t0 = time.time()
W = L.GLW('sigma'); F = C.Flow(W)
st = C.stored()


def TK(K, hi, lo):
    """pure-norm K-loop time from lambda = hi down to lo (e-folds); valid only without a zero of beta in between."""
    bk = C.BREC[:K]
    beta = lambda x: sum(b * x ** (j + 2) for j, b in enumerate(bk))
    # substitute u = 1/x for accuracy at large x: dt = dx/beta = -du / (u^2 beta(1/u))
    f = lambda u: 1.0 / (u * u * beta(1.0 / u))
    return quad(f, 1.0 / hi, 1.0 / lo, epsabs=1e-13, epsrel=1e-12, limit=400)[0]


PTS = C.POINTS + [((0.5681, 'D'), 'F:0.8', 'pt_Lc')]
out = []
for case, fit, key in PTS:
    w = st[(case, fit)]; Lb = w[key]['Lb']
    su, info = W.up(case[0], case[1], L.fit_by_label(fit), 3e16)
    base = F.gw(F.down(su, 1e4, Lb, K=1), su, Lb); L0 = base['Lrec']
    print(f'\n{case} {fit} {key}: Lambda_b {Lb:.6e}; one loop: ratio {base["ratio"]:.4f} (stored '
          f'{w[key]["Lb_over_MWR"]:.4f}), L0 = {L0:.4f}', flush=True)
    rec = dict(case=list(case), fit=fit, key=key, L0=L0, runs=[])

    def show(label, g):
        if g is None:
            print(f'  {label}: no D5 zero above m_R with B > 0', flush=True); rec['runs'].append(dict(label=label, L=None)); return
        dL = g['Lrec'] - L0
        print(f'  {label}: ratio {g["ratio"]:.4f}  L {g["Lrec"]:.4f}  dL {dL:+.4f}  dL/L0 {100 * dL / L0:+.2f} %', flush=True)
        rec['runs'].append(dict(label=label, L=g['Lrec'], dL=dL, pct=100 * dL / L0))

    if key == 'pt_Lc' and fit == 'F:0.8':
        for proj in ('P', 'D'):
            for lam1 in (0.5, 1.0, 2.0, 4.0, 8.0):
                show(f'two loops below lambda_1 = {lam1:g} [{proj}]', F.gw(F.down(su, 1e4, Lb, K=2, lam1=lam1, proj=proj), su, Lb))
            show(f'leading large-n norm rate (n+8 -> n), one loop [{proj}]',
                 F.gw(F.down(su, 1e4, Lb, K=1, proj=proj, db1=-16 / C.K16), su, Lb))
    for K in (1, 3, 5):
        # start at lambda = 50 placed T_K(1e4 -> 50) below Lambda_b (K = 1: control, must give back L0)
        T = TK(K, 1e4, 50.0); Lb2 = Lb * math.exp(-T)
        sd = F.down(su, 50.0, Lb2, K=K, lam1=None, proj='P')
        g = F.gw(sd, su, Lb2)
        if g is not None:
            g = dict(g); g['ratio'] = Lb / g['MWR']; g['Lrec'] = math.log(Lb / g['MWR'])
        show(f'{K}-loop O(248) norm series, pole-type, start lambda_N = 50 at Lambda_b exp(-{T:.6f}) [P]', g)
    for K in (3, 5):
        try:
            sd = F.down(su, 1e4, Lb, K=K, lam1=None, proj='P', method='RK45')
            show(f'{K}-loop O(248) norm series from lambda_N = 1e4, RK45 [P] (steps {sd.nfev // 6}, success {sd.success})',
                 F.gw(sd, su, Lb) if sd.success else None)
        except Exception as e:
            print(f'  {K}-loop from 1e4, RK45: error {type(e).__name__}: {e}', flush=True)
    out.append(rec)
    json.dump(out, open(C.HERE / 'ln_step2b_output.json', 'w'), indent=1)
print(f'\ndone in {time.time() - t0:.0f} s')
