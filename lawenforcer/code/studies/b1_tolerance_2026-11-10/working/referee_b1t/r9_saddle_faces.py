"""Referee check 2, closing the blind spot for the minimum: could a SADDLE face (D5 no longer a local minimum at its own flat
point) lie nearer to B1 than the bidoublet faces (2.9e-3)?
(1) Saddle check at the last passes along the two nearest face normals (r5) and along R6's two estimated normals.
(2) Linearised saddle faces at W: for the 2100 neighbours y of D5 (angles 0.03, 0.1, 0.3; r2_linear_W.npz),
    Q_y(a) = V_{c(x_D5(a))}(y) at x = x_D5 EXACTLY (V(D5) = 0 there). Q_y(0) > 0 on B1; dQ_y/da from 40 flows; the
    linearised distance of the face Q_y = 0 is Q_y(0)/|dQ_y/da|.
Usage: python r9_saddle_faces.py"""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from ref_lib import Ref, SETS, LB, RH, T
from iru_lib import fmin
sys.stdout.reconfigure(encoding='utf-8')
R = Ref(certs=False); b = R.b; u = R.u; n = u.n; K = u.K
lamN, fm, pat = SETS['W']; basis = np.array(b.basis)
rng = np.random.default_rng(909)
D5R = u.spS[b.names.index('D5_R')]; D5L = u.spS[b.names.index('D5_L')]
blocks = {'all': np.arange(n), 'P': np.arange(120, 128), 'R': np.arange(0, 60), 'L': np.arange(60, 120)}


def saddle(c0):
    sol, L = R.flow(c0, fm, pat); xD = R.xD5(sol); c = sol.sol(xD); starts = []
    for base, other in ((D5R, 'L'), (D5L, 'R')):
        for blk in ('all', 'P', other, 'P'):
            k = np.zeros(n); k[blocks[blk]] = rng.normal(size=len(blocks[blk])); k -= (k @ base) * base
            starts.append(base + 1e-2 * k / np.linalg.norm(k))
    val, x = fmin(u, c, np.array(starts), gtol=1e-10, ftol=1e-15)[0]; lab, sig, info = u.label(x)
    return float(val), lab, sig


m5 = json.load(open(RH / 'r5_mindir.json')); wd = json.load(open(T / 'b1t' / 'worstdir_W.json'))
cases = [('nearest face normal 1', np.array(m5['A1']['faces'][0]['a']), 2.8977e-3), ('nearest face normal 2', np.array(m5['A1']['faces'][1]['a']), 2.8977e-3),
         ('R6 bidoublet +', np.array(wd['bidoublet +']['coeffs']), wd['bidoublet +']['eps_star']), ('R6 all kinds +', np.array(wd['all kinds +']['coeffs']), wd['all kinds +']['eps_star'])]
for tag, a, eps in cases:
    a = a / np.linalg.norm(a); v, lab, sig = saddle(lamN * (b.cN + eps * b.nNM * (a @ basis)))
    print(f'(1) {tag} at its last pass {eps:.4e}: lowest value near D5 at x_D5 {v:+.3e} ({lab} {sig}) -> {"D5 a local minimum" if v >= -1e-9 and lab == "D5" else "*** SADDLE ***"}', flush=True)

z = np.load(RH / 'r2_linear_W.npz', allow_pickle=True); sel = z['fam'] == 'nearD5'; YX = z['YX'][sel]; YI = z['YI'][sel]
ang = np.round(np.arccos(np.clip(YX @ D5R, -1, 1)), 2)
nP = np.linalg.norm(YX[:, 120:128], axis=1); nL = np.linalg.norm(YX[:, 60:120], axis=1)


def cexit(a):
    sol, L = R.flow(lamN * (b.cN + b.nNM * (a @ basis)), fm, pat); xD = R.xD5(sol); return sol.sol(xD)


c0 = cexit(np.zeros(20)); sc = np.abs(u.LibI @ c0).mean(); Q0 = YI @ c0 / sc
h = 2e-4; CD = np.zeros((20, K))
for i in range(20):
    a = np.zeros(20); a[i] = h; CD[i] = (cexit(a) - cexit(-a)) / (2 * h)
g = YI @ CD.T / sc; gn = np.linalg.norm(g, axis=1); el = Q0 / gn
print(f'(2) neighbours of D5 at x_D5 exactly: smallest Q_y(0) {Q0.min():.3e} (must be >= 0: D5 is a minimum on B1)')
for th in (0.03, 0.1, 0.3):
    m = np.abs(ang - th) < 0.006; j = np.argmin(np.where(m, el, np.inf))
    kind = 'bidoublet admixture' if nP[j] > 0.9 * math.sin(th) else ('Delta_L admixture' if nL[j] > 0.9 * math.sin(th) else 'Delta_R or mixed admixture')
    a = -g[j] / gn[j]; top = sorted(range(20), key=lambda i: -abs(a[i]))[:4]
    print(f'    angle {th}: {int(m.sum())} neighbours; smallest linearised saddle-face distance {el[j]:.4e} ({kind}; Q0/theta^2 {Q0[j] / th ** 2:.3e}); 5% quantile {np.percentile(el[m], 5):.3e}; '
          f'normal ' + ', '.join(f'{"+" if a[i] > 0 else "-"}e{i + 1} {abs(a[i]):.2f}' for i in top), flush=True)
print(f'    smallest over all 2100: {el.min():.4e}; number below 2.9e-3: {int((el < 2.9e-3).sum())}; below 1e-2: {int((el < 1e-2).sum())}')
