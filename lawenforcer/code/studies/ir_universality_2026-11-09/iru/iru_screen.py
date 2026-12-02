"""Test IRU, added diagnostic (D5 below the protocol's marker): a one-sided library screen.
For a start c0 and a flow c(t), let t_D5 be the first time V(D5) <= 0 and t_oth the first time any other library
direction (W1's special starts and 20000 random unit vectors) has V <= 0. If t_oth < t_D5, the first flat direction
is certainly not D5: the cone is left no later than t_oth, where V(D5) > 0, and V is constant on orbits. So the
fraction of starts with t_D5 <= t_oth is an upper bound on the D5 fraction, given the flow. No minimisation is used.
Starts: Part B's seeded draws that pass the library prescreen on the whole library (a superset of the accepted
starts); where a starts_<W>_<isig>.json or partB file exists, the confirmed-accepted subset is reported too.
Usage: python iru_screen.py scalar            (angular scalar flow; all eight ensembles)
       python iru_screen.py full <R> [Lc fm pat]   (W1's full one-loop flow from Lambda_c)"""
import sys, json, math, time, os
import numpy as np
from scipy.integrate import solve_ivp
from iru_lib import IRU, A0, HERE

sys.stdout.reconfigure(encoding='utf-8')
mode = sys.argv[1]
u = IRU(); w = u.w
names = list(u.sp); iD5 = [names.index('D5_R'), names.index('D5_L')]
oth = np.ones(len(u.LibI), bool); oth[iD5] = False
ID5 = u.LibI[iD5]; IO = u.LibI[oth]; idxO = np.nonzero(oth)[0]
yN = u.S * u.cN; nyN = np.linalg.norm(yN)
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}

def first_cross(vals, ts):
    """first t with min over rows <= 0, linear interpolation; vals: (T, J). Returns (t, argmin index) or (inf, -1)."""
    m = vals.min(axis=1); k = np.nonzero(m <= 0)[0]
    if not len(k):
        return math.inf, -1
    k = k[0]; j = int(np.argmin(vals[k]))
    if k == 0:
        return float(ts[0]), j
    t = ts[k - 1] + (ts[k] - ts[k - 1]) * m[k - 1] / (m[k - 1] - m[k])
    return float(t), j

def accepted_draws(W, isig):
    out = None
    fs = HERE / f'starts_{W}_{isig}.json'
    if fs.exists():
        d = json.load(open(fs)); out = (set(s['draw'] for s in d['starts']), d['draws'])
    fb = HERE / f'partB_{W}_{isig}.jsonl'
    if out is None and fb.exists():
        L = [json.loads(l) for l in open(fb, encoding='utf-8')]
        dr = [r['draw'] for r in L if not r.get('header')]
        if dr:
            out = (set(dr), max(dr))
    return out

def draws(W, isig, nmax=3000):
    SIG = [0.1, 0.3, 1.0, 3.0][isig]; iW = {'E0': 0, 'E': 1}[W]
    rng = np.random.default_rng(20261109 + 1000 * iW + 100 * isig); Qy = u.Qy(W)
    for k in range(1, nmax + 1):
        eta = rng.normal(size=Qy.shape[1]); eta /= np.linalg.norm(eta)
        y0 = yN / nyN + SIG * (Qy @ eta); y0 *= nyN / np.linalg.norm(y0)
        yield k, u.Sinv * y0

if mode == 'full':
    R = float(sys.argv[2]); Lc = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0e16
    fm = float(sys.argv[4]) if len(sys.argv) > 4 else 0.5; pat = sys.argv[5] if len(sys.argv) > 5 else 'D'
    fam0 = [{'f': fm * PATS[pat][i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
    su = w.run_up(MR, G0, fam0, Lc); tL = math.log(Lc); LL = tL - math.log(MR)
    tag = f'full_R{R:g}_Lc{Lc:.3g}_{fm}{pat}'
else:
    tag = 'scalar'
res = {}; t00 = time.time()
ENSEL = os.environ.get('IRU_ENS'); NPP = int(os.environ.get('IRU_NPP', '250'))
if ENSEL:
    tag += '_' + ENSEL.replace(',', '+') + f'_n{NPP}'
for W in ('E0', 'E'):
    for isig in range(4):
        if ENSEL and f'{W}_{isig}' not in ENSEL.split(','):
            continue
        acc = accepted_draws(W, isig)
        rows = []; npp = 0
        for k, c0 in draws(W, isig):
            if (u.LibI @ c0).min() <= 0:
                continue
            npp += 1
            if npp > NPP:
                break
            if mode == 'scalar':
                def rhs(tau, ch):
                    b = u.beta(ch); return -(b - (ch @ b) * ch) / A0
                ts = np.unique(np.concatenate([np.linspace(0, 2, 81), np.geomspace(2, 400, 240)]))
                sol = solve_ivp(rhs, (0.0, 400.0), c0 / np.linalg.norm(c0), method='LSODA', rtol=1e-9, atol=1e-12, t_eval=ts)
                C = sol.y.T; tt = sol.t
            else:
                c00 = R * c0
                def rhs(x, c):
                    g, fam = w.unpack(su.sol(tL - x)); return -w.beta_c(c, g, fam)
                cap = lambda x, c: np.linalg.norm(c) - 1e9 * max(1.0, np.linalg.norm(c00))
                cap.terminal = True
                ts = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, LL, 400)]))
                sol = solve_ivp(rhs, (0.0, LL), c00, method='LSODA', rtol=1e-9, atol=1e-12 * np.linalg.norm(c00), t_eval=ts, events=cap)
                C = sol.y.T; tt = sol.t
            tD, _ = first_cross(C @ ID5.T, tt); tO, jO = first_cross(C @ IO.T, tt)
            who = 'none' if (math.isinf(tD) and math.isinf(tO)) else ('D5' if tD <= tO else 'other')
            jname = names[idxO[jO]] if (jO >= 0 and idxO[jO] < len(names)) else ('random' if jO >= 0 else '')
            rows.append(dict(draw=k, tD5=tD, toth=tO, first=who, other=jname, accepted=(None if acc is None or k > acc[1] else (k in acc[0]))))
        n = len(rows); nD = sum(r['first'] == 'D5' for r in rows); nN = sum(r['first'] == 'none' for r in rows)
        accr = [r for r in rows if r['accepted']]
        hist = {}
        for r in rows:
            if r['first'] == 'other':
                hist[r['other']] = hist.get(r['other'], 0) + 1
        res[f'{W}_{isig}'] = dict(n=n, D5_first=nD, none=nN, other_hist=hist, accepted_n=len(accr),
                                  accepted_D5_first=sum(r['first'] == 'D5' for r in accr), rows=rows)
        print(f"{tag} {W} sigma {[0.1, 0.3, 1.0, 3.0][isig]}: prescreen-pass starts {n}; D5 first {nD} ({100 * nD / max(n, 1):.1f} %), no crossing {nN}; "
              f"other first by direction {dict(sorted(hist.items(), key=lambda z: -z[1]))}; confirmed-accepted {len(accr)}, of which D5 first "
              f"{sum(r['first'] == 'D5' for r in accr)}; sec {time.time() - t00:.0f}", flush=True)
json.dump(res, open(HERE / f'screen_{tag}.json', 'w'))
