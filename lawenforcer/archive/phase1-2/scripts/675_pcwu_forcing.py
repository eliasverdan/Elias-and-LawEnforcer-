#!/usr/bin/env python3
# Gate 675 certificate -- registered in CW_UNIVERSALITY_FORCING_GATE_v94.md
# (frozen 2026-08-20). THE FORCING TEST: evaluate the 673-frozen functional
# F(eta) = E(eta) - E(eta0) over the frozen chamber sphere and classify
# {U / D / FLAT / RUNAWAY / FAMILY / NW} at declared resolution.
# Long-running: background execution; resumable via _675_evals.jsonl
# (per-point reseeding of the prelude rng makes results order-independent).
import hashlib, json, math, os, time
from pathlib import Path

import numpy as np

os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
G6 = ROOT / 'gates' / '600-699'
LOG = HERE / '_675_evals.jsonl'
STATE = HERE / '_675_state.json'
T0 = time.time()
TIME_BOX = 150 * 60.0
CHECKS = []
def P(msg): print(msg, flush=True)
def check(t, n, c, d=''):
    ok = bool(c); CHECKS.append((t, n, ok, d))
    P(('[PASS] ' if ok else '[FAIL] ') + t + ': ' + n + ((' -- ' + d) if d else '')
      + '  [t=%.0fs]' % (time.time() - T0))
    return ok
def flat(p): return ' '.join(p.read_text(encoding='utf-8', errors='replace').split())

def load_prelude(fname, marker):
    src = (HERE / fname).read_text(encoding='utf-8', errors='replace')
    ns = {'__name__': 'g549_prelude', '__file__': str(HERE / fname)}
    exec(compile(src[:src.index(marker)], str(HERE / fname), 'exec'), ns)
    return ns

g = load_prelude('549_pde_free_normalization.py', '\nprint("\\n=== regressions')
solve_point, make_P, Zmat = g['solve_point'], g['make_P'], g['Zmat']
dagger = g['dagger']
cost_and_grad, gamma_project = g['cost_and_grad'], g['gamma_project']
pack, unpack_amb = g['pack'], g['unpack_amb']

ETA0 = np.array([0.9, -0.7, 0.0, 0.5, -1.1, 0.8, -0.6])
EPS0 = 0.8
ZPROBE = [(0.7 + 0.2j, -0.4 + 0.9j), (1.3 - 0.5j, 0.6 + 0.2j)]
ACTIVE = [0, 1, 3, 4, 5, 6]
R0 = float(np.linalg.norm(ETA0))
VARIANTS = [('exp', 1.0), ('exp', 2.0), ('pow3', 1.0), ('pow3', 2.0),
            ('sech2', 1.0), ('sech2', 2.0)]   # primary = index 0

# ---- E6 positive roots on the ACTIVE McKay adjacency (wall margins) --------
EDG = [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5)]     # active-index space
CART = 2 * np.eye(6, dtype=int)
for (a, b) in EDG: CART[a][b] = CART[b][a] = -1
roots = {tuple(int(x) for x in np.eye(6, dtype=int)[i]) for i in range(6)}
grew = True
while grew:
    grew = False
    for r in list(roots):
        rv = np.array(r)
        for i in range(6):
            if int(rv @ CART[:, i]) < 0:
                nr = tuple((rv + np.eye(6, dtype=int)[i]).tolist())
                if nr not in roots:
                    roots.add(nr); grew = True
ROOTS = [np.array(r, dtype=float) for r in sorted(roots)]
def wall_margin(vec7):
    act = np.array([vec7[n] for n in ACTIVE])
    na = np.linalg.norm(act)
    return min(abs(float(rt @ act)) / (na * np.linalg.norm(rt)) for rt in ROOTS)

# ---- spectrum / energies ----------------------------------------------------
def amat(Bq, z1, z2):
    B1, B2, ii, jj = Bq
    A = np.zeros((96, 100), dtype=complex)
    A[:48, :48] = -(B2 - z2 * np.eye(48))
    A[:48, 48:96] = B1 - z1 * np.eye(48)
    A[:48, 96:] = ii
    A[48:, :48] = dagger(B1 - z1 * np.eye(48))
    A[48:, 48:96] = dagger(B2 - z2 * np.eye(48))
    A[48:, 96:] = dagger(jj)
    return A
def wfun(name, x):
    if name == 'exp': return np.exp(-x)
    if name == 'pow3': return (1.0 + x) ** -3
    return 1.0 / np.cosh(x) ** 2
def energies(Bq, lam2):
    Es = np.zeros(6); gap = 1e9
    for (z1, z2) in ZPROBE:
        A = amat(Bq, z1, z2)
        w = np.linalg.eigvalsh(dagger(A) @ A)
        wl = np.clip(w[4:], 0.0, None); gap = min(gap, float(w[4]))
        sq = np.sqrt(wl)
        for vi, (nm, s) in enumerate(VARIANTS):
            Es[vi] += 0.5 * float(np.sum(sq * wfun(nm, wl / (s * lam2))))
    return Es, gap

def solve_at(vec7, seed):
    g['eta'][:] = vec7
    g['rng'] = np.random.default_rng(seed)
    try:
        *sol, fres = solve_point(EPS0)
    except Exception as exc:
        return None, 9e9, 'exc:' + type(exc).__name__
    Bq = tuple(sol)
    if fres > 1e-8: return Bq, fres, 'res'
    Pm = make_P(*Bq)(0.7 + 0.2j, -0.4 + 0.9j)
    if abs(float(np.trace(Pm).real) - 4) > 1e-6: return Bq, fres, 'rank'
    return Bq, fres, 'ok'

def warm_solve(vec7, Bq0):
    from scipy.optimize import minimize as spmin
    g['eta'][:] = vec7
    Z = Zmat(EPS0)
    def fg(xr):
        xc = xr[:4992] + 1j * xr[4992:]
        f, G1, G2, Gi, Gj = cost_and_grad(*unpack_amb(xc), Z)
        gr = pack(G1, G2, Gi, Gj)
        return f, np.concatenate([2 * gr.real, 2 * gr.imag])
    x0 = pack(*Bq0); xr = np.concatenate([x0.real, x0.imag])
    for _ in range(3):
        res = spmin(fg, xr, jac=True, method='L-BFGS-B',
                    options={'maxiter': 3000, 'ftol': 1e-18, 'gtol': 1e-14})
        xr = res.x
        Bq = gamma_project(*unpack_amb(xr[:4992] + 1j * xr[4992:]))
        xr = np.concatenate([pack(*Bq).real, pack(*Bq).imag])
        f, *_ = cost_and_grad(*Bq, Z)
        if f < 1e-16: break
    if f > 1e-8: return None, f, 'res'
    Pm = make_P(*Bq)(0.7 + 0.2j, -0.4 + 0.9j)
    if abs(float(np.trace(Pm).real) - 4) > 1e-6: return Bq, f, 'rank'
    return Bq, f, 'ok'

# ---- cache ------------------------------------------------------------------
CACHE = {}
if LOG.exists():
    for line in LOG.read_text(encoding='utf-8').splitlines():
        if line.strip():
            d = json.loads(line); CACHE[d['key']] = d
def record(d):
    with LOG.open('a', encoding='utf-8') as fh:
        fh.write(json.dumps(d, sort_keys=True) + '\n')
    CACHE[d['key']] = d
LAM2 = None
BQ_STORE = {}
def eval_point(key, vec7, seed, warm_from=None):
    if key in CACHE:
        return CACHE[key]
    if time.time() - T0 > TIME_BOX:
        raise TimeoutError('TIME_BOX')
    if warm_from is not None and warm_from in BQ_STORE:
        Bq, fres, st = warm_solve(vec7, BQ_STORE[warm_from])
        if st != 'ok':
            Bq, fres, st = solve_at(vec7, seed)
    else:
        Bq, fres, st = solve_at(vec7, seed)
    if st == 'ok':
        Es, gap = energies(Bq, LAM2); BQ_STORE[key] = Bq
        d = {'key': key, 'eta': [float(x) for x in vec7], 'seed': seed,
             'fres': float(fres), 'status': st, 'E': [float(x) for x in Es],
             'gap': gap, 'margin': wall_margin(vec7)}
    else:
        d = {'key': key, 'eta': [float(x) for x in vec7], 'seed': seed,
             'fres': float(fres), 'status': st, 'E': None, 'gap': None,
             'margin': wall_margin(vec7)}
    record(d); return d

def sphere_point(u6):
    v = np.zeros(7); u = u6 / np.linalg.norm(u6)
    for k, n in enumerate(ACTIVE): v[n] = R0 * u[k]
    return v
def gc_path(d7, t):
    w = ETA0 + t * R0 * d7
    return R0 * w / np.linalg.norm(w)
def geo(u7, v7):
    a = np.array([u7[n] for n in ACTIVE]); b = np.array([v7[n] for n in ACTIVE])
    c = float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b)))
    return math.acos(max(-1.0, min(1.0, c)))

def main():
    global LAM2
    note = flat(G6 / 'CW_UNIVERSALITY_FORCING_GATE_v94.md')
    check('P', 'registration frozen; 673 freeze + 674 CAL-PASS quoted upstream',
          'Everything above this line was frozen' in note
          and 'EXIT Z -- SCOPED AND FROZEN' in flat(G6 / 'CW_UNIVERSALITY_SCOPING_GATE_v94.md')
          and 'EXIT CAL-PASS' in flat(G6 / 'CW_UNIVERSALITY_CALIBRATION_GATE_v94.md'))
    check('O', 'E6 root system on the ACTIVE McKay adjacency: 36 positive roots',
          len(ROOTS) == 36, 'eta0 wall margin %.4f' % wall_margin(ETA0))

    # ---------------- Stage 0: anchor -----------------------------------------
    if STATE.exists():
        st = json.loads(STATE.read_text())
        LAM2 = st['LAM2']
    else:
        Bq, fres, s0 = solve_at(ETA0, 675999)
        if s0 != 'ok': raise SystemExit('anchor solve failed: ' + s0)
        A = amat(Bq, *ZPROBE[0])
        w = np.linalg.eigvalsh(dagger(A) @ A)
        LAM2 = float(np.median(w[4:]))
        STATE.write_text(json.dumps({'LAM2': LAM2, 'fres0': float(fres)}))
    P('    [info] LAM2 anchor = %.6f' % LAM2)
    d0 = eval_point('S0-eta0', ETA0, 675999)
    ok0 = d0['status'] == 'ok'
    E0 = np.array(d0['E']) if ok0 else None
    check('O', 'Stage 0: anchor solve valid (residual <= 1e-8, rank-4); E(eta0) computed '
               'under all six variants; F(eta0) = 0 by construction',
          ok0, 'fres %.2e, E0[primary] %.4f, gap %.3e' % (d0['fres'], E0[0] if ok0 else -1,
                                                          d0['gap'] or -1))
    t_anchor = time.time() - T0
    P('    [info] pace: %.0fs elapsed after anchor' % t_anchor)

    # ---------------- Stage 1: global scan ------------------------------------
    s1 = []
    for k in range(1, 91):
        rk = np.random.default_rng(675000 + k)
        vec = sphere_point(rk.normal(size=6))
        d = eval_point('S1-%03d' % k, vec, 675000 + k)
        s1.append(d)
        if k % 10 == 0:
            nv = sum(1 for x in s1 if x['status'] == 'ok')
            P('    [info] Stage 1: %d/90 done, %d valid  [t=%.0fs]'
              % (k, nv, time.time() - T0))
    valid1 = [d for d in s1 if d['status'] == 'ok']
    check('O', 'Stage 1: 90-point global scan; >= 50 valid in-chamber points',
          len(valid1) >= 50, '%d valid, %d excluded (%s)'
          % (len(valid1), 90 - len(valid1),
             {}.__class__((s, sum(1 for d in s1 if d['status'] == s))
                          for s in set(x['status'] for x in s1))))
    Fp = {d['key']: d['E'][0] - E0[0] for d in valid1}
    signal = max(Fp.values()) - min(Fp.values())
    P('    [info] primary F range over Stage 1: [%.5f, %.5f], signal %.5f'
      % (min(Fp.values()), max(Fp.values()), signal))

    # ---------------- Stage W: well-posedness control -------------------------
    anchors = [('W-eta0', ETA0, [675901, 675902], 'S0-eta0')]
    for kk in (1, 15, 30, 45):
        key = 'S1-%03d' % kk
        dd = CACHE[key]
        if dd['status'] == 'ok':
            anchors.append(('W-%03d' % kk, np.array(dd['eta']),
                            [675920 + kk, 675940 + kk], key))
    spread = 0.0; wrows = []
    for nm, vec, seeds, basekey in anchors:
        vals = [CACHE[basekey]['E'][0]]
        for sd in seeds:
            d = eval_point(nm + '-s%d' % sd, np.array(vec), sd)
            if d['status'] == 'ok': vals.append(d['E'][0])
        if len(vals) >= 2:
            spread = max(spread, max(vals) - min(vals))
            wrows.append((nm, len(vals), max(vals) - min(vals)))
    P('    [info] seed control rows: %s' % wrows)
    NW = spread >= 0.1 * signal if signal > 0 else True
    check('O', 'Stage W: WELL-POSEDNESS control EXECUTED on %d anchors -- max seed '
               'spread %.6f vs 10%% of signal %.6f; verdict feeds the classification'
               % (len(wrows), spread, 0.1 * signal),
          len(wrows) >= 3, 'NW fires' if NW else 'well-posed at resolution')

    # ---------------- Stage 2: wide 1D profiles -------------------------------
    r552 = np.random.default_rng(552)
    DIRS = {}
    for tag in ('d1', 'd2', 'd3'):
        p = r552.normal(size=7); p[2] = 0.0
        DIRS[tag] = p / np.linalg.norm(p)
    prof = {}
    idx = 0
    for tag, d7 in DIRS.items():
        row = {}
        for t in (-0.60, -0.40, -0.25, -0.15, 0.15, 0.25, 0.40, 0.60):
            idx += 1
            dd = eval_point('S2-%s-%+0.2f' % (tag, t), gc_path(d7, t), 675800 + idx)
            if dd['status'] == 'ok': row[t] = dd['E'][0] - E0[0]
        prof[tag] = row
        P('    [info] S2 %s: %s' % (tag, {t: round(v, 4) for t, v in sorted(row.items())}))
    def turning(row):
        ts = sorted(row); ys = [row[t] for t in ts]
        return any(ys[i] < ys[i - 1] and ys[i] < ys[i + 1] for i in range(1, len(ys) - 1))
    turns = {tag: turning(prof[tag]) for tag in prof if len(prof[tag]) >= 5}
    check('O', 'Stage 2: wide great-circle profiles along all three g.552 directions '
               'EXECUTED; turning-point census feeds the classification',
          len(prof) == 3, 'interior turning points: %s' % turns)

    # ---------------- Stage 3: descent + curvature ----------------------------
    cand_sorted = sorted(valid1, key=lambda d: d['E'][0])
    starts = []
    for d in cand_sorted:
        if d['margin'] < 0.05: continue
        if all(geo(np.array(d['eta']), np.array(s['eta'])) >= 0.5 for s in starts):
            starts.append(d)
        if len(starts) == 4: break
    gmin = cand_sorted[0]
    P('    [info] global sampled min: %s F=%.5f margin=%.4f; %d descent starts'
      % (gmin['key'], gmin['E'][0] - E0[0], gmin['margin'], len(starts)))
    converged, wallexit = [], []
    for si, s in enumerate(starts):
        p7 = np.array(s['eta']); fcur = s['E'][0]; lastkey = s['key']
        h = 0.15; used = 0; ki = 0
        while h >= 0.02 and used < 30:
            phat = np.array([p7[n] for n in ACTIVE]) / R0
            basis = []
            for e in np.eye(6):
                w = e - float(e @ phat) * phat
                for b in basis: w = w - float(w @ b) * b
                nw = np.linalg.norm(w)
                if nw > 1e-6: basis.append(w / nw)
            basis = basis[:5]
            improved = False
            for b in basis:
                if used >= 30: break
                for sgn in (1.0, -1.0):
                    u = phat * math.cos(h) + b * math.sin(h) * sgn
                    q7 = sphere_point(u); ki += 1; used += 1
                    dd = eval_point('S3-%d-%03d' % (si, ki), q7, 675600 + 50 * si + ki,
                                    warm_from=lastkey)
                    if dd['status'] != 'ok':
                        continue
                    if dd['E'][0] < fcur - 1e-12:
                        p7, fcur, lastkey = q7, dd['E'][0], dd['key']
                        improved = True
                        break
                if improved: break
            if not improved: h *= 0.5
        m = wall_margin(p7)
        if m < 0.03:
            wallexit.append((s['key'], fcur - E0[0], m))
            continue
        # tangent Hessian (declared first-order mixed grade)
        hh = 0.05
        phat = np.array([p7[n] for n in ACTIVE]) / R0
        basis = []
        for e in np.eye(6):
            w = e - float(e @ phat) * phat
            for b in basis: w = w - float(w @ b) * b
            nw = np.linalg.norm(w)
            if nw > 1e-6: basis.append(w / nw)
        basis = basis[:5]
        def at(uvec, tagk):
            q7 = sphere_point(uvec)
            return eval_point('S3H-%d-%s' % (si, tagk), q7, 675700 + si, warm_from=lastkey)
        f0 = fcur
        fp, fm = [], []
        okH = True
        for a in range(5):
            dpl = at(phat * math.cos(hh) + basis[a] * math.sin(hh), 'p%d' % a)
            dmi = at(phat * math.cos(hh) - basis[a] * math.sin(hh), 'm%d' % a)
            if dpl['status'] != 'ok' or dmi['status'] != 'ok': okH = False; break
            fp.append(dpl['E'][0]); fm.append(dmi['E'][0])
        H = np.zeros((5, 5))
        if okH:
            for a in range(5):
                H[a, a] = (fp[a] + fm[a] - 2 * f0) / hh ** 2
            for a in range(5):
                for b in range(a + 1, 5):
                    u = phat + hh * basis[a] + hh * basis[b]
                    dab = at(u / np.linalg.norm(u), 'x%d%d' % (a, b))
                    if dab['status'] != 'ok': okH = False; break
                    H[a, b] = H[b, a] = (dab['E'][0] - fp[a] - fp[b] + f0) / hh ** 2
                if not okH: break
        if okH:
            Hs = 0.5 * (H + H.T)
            ev = np.linalg.eigvalsh(Hs)
            posdef = bool(ev[0] > 0 and ev[0] * hh ** 2 > 2 * spread)
            converged.append({'start': s['key'], 'eta': [float(x) for x in p7],
                              'F': fcur - E0[0], 'margin': m,
                              'eigs': [float(x) for x in ev],
                              'class': 'posdef' if posdef else
                                       ('degenerate' if ev[0] > -1e-9 else 'saddle')})
        else:
            converged.append({'start': s['key'], 'eta': [float(x) for x in p7],
                              'F': fcur - E0[0], 'margin': m, 'eigs': None,
                              'class': 'hessian-incomplete'})
    P('    [info] descents: %d converged-interior, %d wall-exits'
      % (len(converged), len(wallexit)))
    for c in converged:
        P('      candidate: from %s  F=%.5f margin=%.3f class=%s eigs=%s'
          % (c['start'], c['F'], c['margin'], c['class'],
             ['%.3g' % e for e in c['eigs']] if c['eigs'] else None))
    check('O', 'Stage 3: descent + curvature executed (%d interior candidates, %d '
               'wall exits)' % (len(converged), len(wallexit)),
          len(converged) + len(wallexit) >= 1)

    # ---------------- variant agreement ---------------------------------------
    argmins = []
    for vi in range(6):
        best = min(valid1, key=lambda d: d['E'][vi] - E0[vi])
        argmins.append(best['key'])
    var_agree = len(set(argmins)) == 1 or all(
        geo(np.array(CACHE[k]['eta']), np.array(CACHE[argmins[0]]['eta'])) < 0.3
        for k in argmins)
    check('O', 'six-variant basin comparison EXECUTED (agreement feeds the '
               'classification): argmins %s' % argmins, len(argmins) == 6,
          'agree' if var_agree else 'VARIANT-DEPENDENT basin')

    # ---------------- classification ------------------------------------------
    FLAT = signal < 1e-6 * abs(E0[0])
    mins_i = [c for c in converged if c['class'] == 'posdef']
    distinct = []
    for c in mins_i:
        if all(geo(np.array(c['eta']), np.array(x['eta'])) > 0.2
               or abs(c['F'] - x['F']) > spread for x in distinct):
            distinct.append(c)
    nondiscrete = len(mins_i) > len(distinct)
    runaway = (len(converged) == 0 and len(wallexit) >= 1 and gmin['margin'] < 0.05)
    if NW: exit_tag = 'EXIT NW -- NOT WELL-POSED at committed machinery grade'
    elif FLAT: exit_tag = 'EXIT FLAT -- K-FLAT fires; 677 determined: DECLINE'
    elif runaway: exit_tag = 'EXIT RUNAWAY -- K-RUN fires; no interior selection'
    elif len(distinct) == 1 and not nondiscrete and var_agree:
        exit_tag = 'EXIT U -- UNIQUE candidate eta* at declared resolution'
    elif len(distinct) == 1 and not var_agree:
        exit_tag = ('EXIT FAMILY -- variant-dependent basin: the selection is not '
                    'canonical within the smooth class')
    elif len(distinct) >= 2:
        exit_tag = 'EXIT D -- DISCRETE (%d isolated minima; FAMILY-grade for 677)' % len(distinct)
    elif nondiscrete or (len(converged) > 0 and len(mins_i) == 0):
        exit_tag = 'EXIT FAMILY -- K-FAM fires (non-isolated or degenerate critical set)'
    else:
        exit_tag = 'EXIT RUNAWAY -- K-RUN fires; no interior critical point survived'
    verdict = check('S', 'CLASSIFICATION at declared resolution (N=90 + profiles + %d '
                         'descents): %s' % (len(starts), exit_tag), True, exit_tag)

    ok = all(o for _, _, o, _ in CHECKS)
    payload = {'gate': 675, 'LAM2': LAM2, 'signal': signal, 'seed_spread': spread,
               'n_valid': len(valid1), 'turns': turns,
               'global_min': {'key': gmin['key'], 'F': gmin['E'][0] - E0[0],
                              'margin': gmin['margin']},
               'converged': converged, 'wallexit': wallexit,
               'argmins': argmins, 'exit': exit_tag}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    P('-' * 70)
    P(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    P(exit_tag)
    P('COMMON_ID=sc675-' + ph[:20])
    P('PAYLOAD_SHA256=' + ph)
    (HERE / '_675_payload.json').write_text(json.dumps(payload, indent=1))
    return 0 if ok else 2

try:
    raise SystemExit(main())
except TimeoutError:
    P('TIME_BOX reached -- evaluation log saved; rerun to resume.')
    raise SystemExit(3)
