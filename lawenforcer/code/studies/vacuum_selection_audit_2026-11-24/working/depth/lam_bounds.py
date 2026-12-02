# Boundaries in lambda_N (fine log grid + bisection) at a few (Lambda_b, pattern):
#   lam_int(c)  : below it the D5 radial minimum of the RG-improved potential lies at phi > Lambda_b
#   lam_deep(c) : below it a non-D5 library direction has a deeper interior minimum than D5 (phi <= 3 Lambda_b)
#   lam_FO      : same at fixed order mu = mu* (unrestricted phi)
#   lam_tach(c) : below it the tangent Hessian of W_c at the D5 radial minimum has a negative eigenvalue (D5 is a saddle)
# usage: py -3.11 lam_bounds.py <tag> <mode: lib|tach> <combo indices...> [found.pkl]
import sys, time, pickle, numpy as np
import dlib as D, vfull as VF
from dlib import rge
COMBOS = [(1e16, 'D', 0.3), (1e16, 'D', 0.5681), (1e16, 'S', 1e-5), (1e16, 'H', 0.5681), (1e17, 'D', 0.3), (2.435e18, 'D', 0.3),
          (2.435e18, 'D', 0.5681), (2.435e18, 'S', 1e-5), (1e18, 'H', 0.5681), (3e16, 'S', 0.5681), (3e17, 'D', 0.1), (1e17, 'S', 0.5681)]
LAMS = np.exp(np.linspace(np.log(0.004), np.log(0.08), 28))

def tach(Lb, pat, fm, lam, c):
    fl = D.Flow(Lb, lam, D.pattern(pat, fm), t_lo=-4.0); V = VF.VRG(fl, c)
    s_hi = min(np.log(6.0/max(c, 1.0)), fl.t_top-0.05-fl.tb-np.log(c))
    if lam >= 0.1: s_hi = min(s_hi, np.log(0.5))      # avoid the strong-coupling region next to Lambda_b (scheme artefact for c>=1)
    rm = V.radial_min(rge.XD5, -6.0, s_hi, ns=120)
    if rm is None: return None
    sD, VD = rm
    H, W0, g0 = V.tangent_hessian(rge.XD5, V.t_of(sD))
    w = np.sort(np.linalg.eigvalsh(H))
    return dict(s=sD, V=VD, wmin=w[0], nneg=int(np.sum(w < -1e-7*w[-1])), wpos=w[w > 1e-7*w[-1]][0], w=w)

if __name__ == '__main__':
    tag, mode = sys.argv[1], sys.argv[2]
    CS = (1.0, 0.5, 2.0)
    if mode.startswith('tach:'): CS = tuple(float(a) for a in mode.split(':')[1].split(',')); mode = 'tach'
    args = sys.argv[3:]; extra = None
    if args and args[-1].endswith('.pkl'): extra = pickle.load(open(args[-1], 'rb')); args = args[:-1]
    idx = [int(a) for a in args]
    res = {}
    if mode == 'lib':
        import scanfull as S
        lib = S.Library(extra); print("library %d directions" % len(lib.names), flush=True)
        for j in idx:
            Lb, pat, fm = COMBOS[j]; rows = []
            print("=== %s" % (COMBOS[j],), flush=True)
            for lam in LAMS:
                o = S.analyse(Lb, lam, pat, fm, lib)
                row = dict(lam=lam, first_D5=o['first_D5'], fo_D5=o['fo']['win_D5'], fo_win=o['fo']['win'], fo_ratio=o['fo']['V_non']/o['fo']['V_D5'], fo_lnphi=o['fo']['lnphi_D5'])
                s = "  lam=%.5f first=%s | FO: D5 deepest=%s (non/D5=%.3f, %s) phi_D5/Lb=%.3f |" % (lam, 'D5' if o['first_D5'] else o['first'], row['fo_D5'], row['fo_ratio'], o['fo']['best_non'][:28], np.exp(o['fo']['lnphi_D5']))
                for sch in S.SCHEMES:
                    r = o['rg'][(sch, 'R3')]['imin']; r1 = o['rg'][(sch, 'R1')]
                    row[sch] = dict(lnphi_D5=r['lnphi_D5'], V_D5=r['V_D5'], win_D5=r['win_D5'], win=r['win'], V_win=r['V_win'], non=r['non'], V_non=r['V_non'], R1_win_D5=r1['win_D5'], R1_int=r1['int_D5'], R1_win=r1['win'])
                    s += " c=%s: phiD5/Lb=%.3f intR3 win=%s (%.3f) R1:%s%s |" % (sch, np.exp(r['lnphi_D5']) if np.isfinite(r['V_D5']) else np.nan, 'D5' if r['win_D5'] else str(r['win'])[:22], r['V_non']/r['V_D5'] if np.isfinite(r['V_D5']) else np.nan, 'D5' if r1['win_D5'] else r1['win'][:14], '(int)' if r1['int_D5'] else '(bdry)')
                print(s, flush=True); rows.append(row)
            res[COMBOS[j]] = rows
            pickle.dump(res, open('lamb_%s.pkl' % tag, 'wb'))
    else:
        for j in idx:
            Lb, pat, fm = COMBOS[j]
            for c in CS:
                print("=== %s c=%g" % (COMBOS[j], c), flush=True)
                pts = {}
                def f(lam):
                    if lam not in pts:
                        pts[lam] = tach(Lb, pat, fm, lam, c); r = pts[lam]
                        print("   lam=%.5f: %s" % (lam, "no interior D5 minimum" if r is None else "phi_D5/Lb=%.4f tangent Hessian of W at D5: min %.3e, #neg %d, smallest positive %.3e" % (np.exp(r['s']), r['wmin'], r['nneg'], r['wpos'])), flush=True)
                    return pts[lam]
                for lam in [0.003, 0.01, 0.03, 0.1, 0.3, 1.0]: f(lam)
                good = sorted(l for l, r in pts.items() if r is not None)
                neg = [l for l in good if pts[l]['nneg'] > 0]; pos = [l for l in good if pts[l]['nneg'] == 0]
                if neg and pos and max(neg) < min(pos):
                    lo, hi = max(neg), min(pos)
                    while hi/lo > 1.08:
                        mid = np.sqrt(lo*hi); r = f(mid)
                        if r is None or r['nneg'] > 0: lo = mid
                        else: hi = mid
                    print("   lam_tach in [%.5f, %.5f]" % (lo, hi), flush=True)
                    res[(COMBOS[j], c)] = dict(bracket=(lo, hi), pts={l: (None if r is None else (r['s'], r['wmin'], r['nneg'], r['wpos'])) for l, r in pts.items()})
                else:
                    print("   no clean sign change: neg at %s, pos at %s" % (neg, pos), flush=True)
                    res[(COMBOS[j], c)] = dict(bracket=None, pts={l: (None if r is None else (r['s'], r['wmin'], r['nneg'], r['wpos'])) for l, r in pts.items()})
                pickle.dump(res, open('lamb_%s.pkl' % tag, 'wb'))
    print("DONE", flush=True)
