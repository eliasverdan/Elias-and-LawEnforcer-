"""Referee check 2 (BEYOND THE FROZEN PROTOCOL): is "the outcome is the start's" a property of the dynamics?
Two families of starts, full flow from Lambda_c = 1e16 GeV, (0.5, D):
  mode 'small'  : the verdict-set starts of (W, isig) scaled by a small R (gauge terms matter);
  mode 'deep'   : starts close to cN (the protocol's draw with a small sigma, no acceptance needed), any R.
For each: x_D5 = first zero of V(D5_R), V(D5_L) on the trajectory (exact values). Then the referee's search for a
negative direction at 0.98 x_D5 (or at the end of the trajectory if D5 never crosses).
  'not-D5'   : a negative direction exists before D5 crosses (CERTIFIED by the vector found);
  'D5-first' : none found at 0.98 x_D5 by the search (NUMERICAL; a missed direction would overturn it);
  'NO-GW'    : D5 does not cross and no negative direction is found at m_R.
Usage: python ref_fair.py small <W> <isig> <R> <n>      |      python ref_fair.py deep <W> <sigma> <R> <n>"""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import orth
from ref_common import Ref, verdict_starts, HERE
sys.stdout.reconfigure(encoding='utf-8')
mode = sys.argv[1]; W = sys.argv[2]; R = float(sys.argv[4]); n = int(sys.argv[5])
u = Ref(); Lc = 1e16; su = u.gauge_yukawa(Lc); L = math.log(Lc / 4.518e13)
iD5 = [u.spnames.index('D5_R'), u.spnames.index('D5_L')]; ID5 = u.LibI[iD5]
if mode == 'small':
    isig = int(sys.argv[3]); starts, _ = verdict_starts(W, isig); starts = starts[:n]; tag = f'small_{W}_{isig}_R{R:g}'
    rng = np.random.default_rng(1000 + isig)
elif mode == 'partB':                      # the accepted starts of a Part B ensemble (read from partB_<W>_<isig>.jsonl)
    isig = int(sys.argv[3]); tag = f'partB_{W}_{isig}_R{R:g}'; rng = np.random.default_rng(3000 + isig)
    from ref_common import IRU
    starts = [np.array(json.loads(l)['c0']) for l in open(IRU / f'partB_{W}_{isig}.jsonl', encoding='utf-8') if '"c0"' in l][:n]
elif mode == 'metric':                     # another measure: Gaussian ball around cN in the natural metric M, accepted iff bounded
    sigma = float(sys.argv[3]); tag = f'metric_{W}_s{sigma:g}_R{R:g}'; rng = np.random.default_rng(int(4000 + 1e3 * sigma))
    mv = np.load(HERE / 'ref_metric_nullspace.npy')[0]; M = np.zeros((u.K, u.K)); kk = 0
    for a in range(u.K):
        for b in range(a, u.K):
            M[a, b] = M[b, a] = mv[kk]; kk += 1
    if np.linalg.eigvalsh(M).max() < 0:
        M = -M
    Q = u.Q[W]; MW = Q.T @ M @ Q; Lch = np.linalg.cholesky(MW); nNM = float(np.sqrt(u.cN @ M @ u.cN))
    starts = []; ndraw = npre = 0
    while len(starts) < n and ndraw < 4000:
        z = rng.normal(size=Q.shape[1]); z /= np.linalg.norm(z); d = Q @ np.linalg.solve(Lch.T, z)      # unit M-norm
        c0 = u.cN + sigma * nNM * d; ndraw += 1
        if (u.LibI @ c0).min() <= 0:
            continue
        npre += 1
        cn = u.norm_c(c0); S0 = np.vstack([u.lib_starts(cn, 24), u.spS, rng.normal(size=(29, u.n))])
        v0, _, _ = u.neg_search(cn, S0, iters=150, stop=0.0)
        if v0 <= 0:
            continue
        starts.append(c0)
    print(f'{tag}: draws {ndraw}, library-prescreen pass {npre}, accepted {len(starts)}', flush=True)
else:
    sigma = float(sys.argv[3]); tag = f'deep_{W}_s{sigma:g}_R{R:g}'
    rng = np.random.default_rng(int(2000 + 1e4 * sigma))
    Qy = orth(u.s[:, None] * u.Q[W]); yN = u.s * u.cN; nyN = np.linalg.norm(yN); starts = []
    for k in range(n):
        eta = rng.normal(size=Qy.shape[1]); eta /= np.linalg.norm(eta)
        y0 = yN / nyN + sigma * (Qy @ eta); y0 *= nyN / np.linalg.norm(y0)
        starts.append(y0 / u.s)
out = []
for i, c0 in enumerate(starts):
    t0 = time.time()
    c00 = u.norm_c(c0); m0 = float((u.LibI @ c00).min())          # library minimum / library mean at the start
    sol = u.flow_full(R * c0, Lc, su)
    xend = float(sol.t[-1]); cf = lambda x: sol.sol(x)
    xs = np.unique(np.concatenate([np.geomspace(1e-9 * xend, xend, 3000), np.linspace(0, xend, 3000)]))
    vD = np.array([(ID5 @ cf(x)).min() for x in xs]); k = np.nonzero(vD <= 0)[0]
    xD5 = brentq(lambda x: (ID5 @ cf(x)).min(), xs[k[0] - 1], xs[k[0]], xtol=1e-13 * xend) if (len(k) and k[0] > 0) else math.inf
    xc = 0.98 * xD5 if math.isfinite(xD5) else xend
    c = u.norm_c(cf(xc))
    S = np.vstack([u.lib_starts(c, 24), u.spS, rng.normal(size=(29, u.n))])
    v, x, _ = u.neg_search(c, S, iters=220, stop=-1e-6)
    res = dict(i=i, R=R, cnorm0=float(np.linalg.norm(R * c0)), libmin0=m0, x_D5=xD5, mu_D5=(Lc * math.exp(-xD5) if math.isfinite(xD5) else None),
               xend=xend, reached_mR=bool(xend >= L * (1 - 1e-9)), V_at_check=v, VD5_at_check=float((ID5 @ c).min()),
               cnorm_check=float(np.linalg.norm(cf(xc))))
    if v < -1e-6:
        lab, sig, _ = u.label(u.polish(c, x)[1]); res.update(cls='not-D5', label_found=lab, sig_found=sig)
    elif math.isfinite(xD5):
        # second look, added 10:22 (a direction below D5 but still positive at 0.98 x_D5 may cross first): 0.999 x_D5
        c2 = u.norm_c(cf(0.999 * xD5))
        S2 = np.vstack([x[None, :], u.lib_starts(c2, 24), u.spS, rng.normal(size=(29, u.n))])
        v2, x2, _ = u.neg_search(c2, S2, iters=220, stop=-1e-6)
        res.update(V_at_0999=v2, VD5_at_0999=float((ID5 @ c2).min()))
        if v2 < -1e-6:
            lab, sig, _ = u.label(u.polish(c2, x2)[1]); res.update(cls='not-D5', label_found=lab, sig_found=sig, late_find=True)
        else:
            res.update(cls='D5-first')
    else:
        res.update(cls='NO-GW' if res['reached_mR'] else 'UNRESOLVED')
    res['sec'] = round(time.time() - t0, 1); out.append(res)
    print(f"{tag} #{i}: |c0| {res['cnorm0']:.3g} libmin0 {m0:.3f} | x_D5 {xD5:.4g} (xend {xend:.4g}, L {L:.3f}) | at check: minV {v:.2e}, V(D5) {res['VD5_at_check']:.2e}, |c| {res['cnorm_check']:.3g} "
          f"| {res['cls']} {res.get('label_found', '')} {res.get('sig_found', '')} | sec {res['sec']}", flush=True)
json.dump(out, open(HERE / f'ref_fair_{tag}.json', 'w'))
import collections
print('SUMMARY', tag, dict(collections.Counter(o['cls'] for o in out)), 'not-D5 signatures', dict(collections.Counter(o.get('sig_found') for o in out if o['cls'] == 'not-D5')))
