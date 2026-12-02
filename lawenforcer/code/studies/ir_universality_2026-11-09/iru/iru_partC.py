"""Test IRU Part C: the full one-loop flow (gauge and Yukawa terms on) from generic starts (protocol s.5).
Usage: python iru_partC.py <worker> <nworkers>      -> partC_w<worker>.jsonl
       python iru_partC.py control                    -> control K-B1
The exit search runs in u = ln(Lambda_c/mu), with relative tolerances (D3)."""
import sys, json, time, math
import numpy as np
from scipy.integrate import solve_ivp
from iru_lib import IRU, HERE, fmin
from iru_partB import Searcher, STOP

sys.stdout.reconfigure(encoding='utf-8')
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
ENS = [('E0', 1), ('E0', 2), ('E', 2)]
RS = [1.0, 30.0, 1.0e4]
CASES = [(1.0e16, 0.5, 'D'), (1.0e16, 0.3, 'H')]
VARIANT = (2.435e18, 0.5, 'D')

u = IRU(); w = u.w
_up = {}

def up(Lc, fm, pat):
    key = (Lc, fm, pat)
    if key not in _up:
        fam0 = [{'f': fm * PATS[pat][i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
        _up[key] = w.run_up(MR, G0, fam0, Lc)
    return _up[key]

def run(c0, Lc, fm, pat, S):
    su = up(Lc, fm, pat); tL = math.log(Lc); L = tL - math.log(MR)
    def rhs(x, c):                       # x = ln(Lambda_c/mu), increasing towards the infrared
        g, fam = w.unpack(su.sol(tL - x))
        return -w.beta_c(c, g, fam)
    cap = lambda x, c: np.linalg.norm(c) - 1e9 * max(1.0, np.linalg.norm(c0))
    cap.terminal = True
    sol = solve_ivp(rhs, (0.0, L), c0, method='LSODA', rtol=1e-9, atol=1e-12 * np.linalg.norm(c0), dense_output=True, events=cap)
    xend = float(sol.t[-1]); capped = sol.status == 1
    cfun = lambda x: sol.sol(x)
    grid = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, xend, 200)]))
    ex = S.exit_checked(cfun, grid, back=0.01, rel=True)
    rec = dict(xend=xend, capped=bool(capped), L=L)
    if ex is not None:
        lab, sig, info = u.label(ex['x'])
        g, fam = w.unpack(su.sol(tL - ex['t']))
        rec.update(stop='GW', x_exit=ex['t'], mustar=Lc * math.exp(-ex['t']), mustar_over_Lc=math.exp(-ex['t']), label=lab, sig=sig, info=info,
                   minV=ex['minV'], minV_before=ex['minV_before'], redo=ex['redo'], cnorm_exit=float(np.linalg.norm(cfun(ex['t']))),
                   g4=g['4'], gR=g['R'])
    elif capped:
        rec.update(stop='RUNAWAY-UNLABELLED', label='NONE', sig='')
    else:
        v, x = S.glob(cfun(L), 32, stop=None)
        v, x = fmin(u, cfun(L), [x], gtol=1e-10, ftol=1e-14)[0]
        lab, sig, info = u.label(x)
        rec.update(stop='NO-GW', label=lab, sig=sig, info=info, minV_mR=float(v), cnorm_mR=float(np.linalg.norm(cfun(L))))
    return rec

if sys.argv[1] == 'control':
    S = Searcher(u, np.random.default_rng(99))
    rec = run(1.0 * u.cN, 1.0e16, 0.5, 'D', S)
    ok = rec.get('label') == 'D5' and 3e13 < rec.get('mustar', 0) < 3e15
    print('K-B1:', 'PASS' if ok else 'FAIL', {k: rec[k] for k in ('stop', 'label', 'sig', 'mustar', 'minV', 'minV_before') if k in rec})
    json.dump(rec, open(HERE / 'partC_control.json', 'w'))
    sys.exit(0)

worker = int(sys.argv[1]); nworkers = int(sys.argv[2]); NT = int(sys.argv[3]) if len(sys.argv) > 3 else None
# D7: an ensemble with no accepted start in 3000 draws is not run
ENS = [e for e in ENS if not ((HERE / f'starts_{e[0]}_{e[1]}.json').exists() and
                              len(json.load(open(HERE / f'starts_{e[0]}_{e[1]}.json'))['starts']) == 0)]
starts = {}
for W, isig in ENS:
    fs = HERE / f'starts_{W}_{isig}.json'                      # D4: Part B's seeded draw and acceptance, run separately
    if fs.exists():
        L = json.load(open(fs))['starts'][:24]
    else:
        L = [json.loads(l) for l in open(HERE / f'partB_{W}_{isig}.jsonl', encoding='utf-8')]
        L = [r for r in L if not r.get('header')][:24]
    assert len(L) == 24, (W, isig, len(L))
    starts[(W, isig)] = [np.array(r['c0']) for r in L]
tasks = []
# order (D4): the verdict-defining set first (central case, R = 1e4), then R = 1, R = 30, the second pattern, the variant
ORDER = [(CASES[0], 1.0e4), (CASES[0], 1.0), (CASES[0], 30.0), (CASES[1], 1.0e4), (CASES[1], 1.0), (CASES[1], 30.0),
         (VARIANT, 1.0e4), (VARIANT, 1.0)]
for case, R in ORDER:
    for i in range(24):
        for (W, isig) in ENS:
            tasks.append((case, R, W, isig, i))
if NT is not None:
    tasks = tasks[:NT]
S = Searcher(u, np.random.default_rng(555 + worker))
fp = HERE / f'partC_w{worker}.jsonl'
done = set()
if fp.exists():
    for l in open(fp, encoding='utf-8'):
        r = json.loads(l); done.add((r['Lc'], r['fmax'], r['pattern'], r['R'], r['W'], r['isig'], r['i']))
fout = open(fp, 'a', encoding='utf-8')
for k, (case, R, W, isig, i) in enumerate(tasks):
    if k % nworkers != worker:
        continue
    Lc, fm, pat = case
    if (Lc, fm, pat, R, W, isig, i) in done:
        continue
    t0 = time.time()
    rec = run(R * starts[(W, isig)][i], Lc, fm, pat, S)
    rec.update(Lc=Lc, fmax=fm, pattern=pat, R=R, W=W, isig=isig, i=i, sec=round(time.time() - t0, 1))
    fout.write(json.dumps(rec) + '\n'); fout.flush()
    print(f"Lc {Lc:.3g} ({fm},{pat}) R {R:g} {W}/{isig} #{i}: {rec['stop']} {rec['label']} {rec['sig']} mu*/Lc {rec.get('mustar_over_Lc')} sec {rec['sec']}", flush=True)
print('worker', worker, 'done')
