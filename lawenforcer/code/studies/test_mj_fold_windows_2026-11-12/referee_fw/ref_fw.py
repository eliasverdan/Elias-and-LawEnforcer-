# Referee of Check M-J-FW (12 November 2026): my own driver around the FROZEN engine of Test M-J.
# It imports scripts/msj_common.py, calls no startup() and no save(), and writes only into this folder.
# It never runs msj_run.py, msj_controls.py, msj_drive.py or fold_trace.py.
#
# Differences from the check's driver fold_trace.py (on purpose):
#   - every Q solve is a pure continuation from the previous state: NO fallback to the generic starting guess
#     (fold_trace passes the generic guess as fallback to every solve);
#   - roots are found in n at fixed k_tr and fixed target (fold_trace: in k_tr at fixed n), or in k_tr by a scan
#     that records lambda_s at every evaluation and never brackets across a change of its sign;
#   - starts are the stored grid fits of run 2 (results/msj_curve_<cell>_run2.json) unless a job says otherwise.
#
# usage: python ref_fw.py <jobfile.json> <outfile.jsonl>
# jobs (a list):
#   {"job": "path", "cell": "F5", "src": {"grid": "16.25"} | {"file": "out_B.jsonl", "mode": "T33", "n": 0.76}
#        | "last", "to": {"n": .., "lk": .., "target": ..}, "steps": 8}
#       straight line in (n, log10 k, target) from the source to "to", one Q solve per step.
#   {"job": "nroot", "cell": .., "lk": .., "target": .., "lo": .., "hi": .., "expect": {...}}
#       from the last state: M_h at n = hi, then at lo, then brentq in n, P._valid, the engine's point record.
#   {"job": "kscan", "cell": .., "n": .., "target": .., "lks": [...], "refine": true}
#       from the last state: M_h at each log10 k in the listed order; with refine, each sign change of M_h - 125.20
#       between neighbours with the same sign of lambda_s is refined by brentq in log10 k, validated and recorded.
#   {"job": "nscan", "cell": .., "lk": .., "target": .., "ns": [...], "refine": true}   the same in n.
import os, sys, json, math, time, hashlib

for _k in ('MSJ_DRY', 'MSJ_NO_SIGMA', 'MSJ_GRID', 'MSJ_THETA0_SIGMA', 'MSJ_FORCE_PATH', 'MSIG_DRY', 'MSIG_NO_SIGMA',
           'MSIG_GRID'):
    if os.environ.get(_k):
        sys.exit('development switch %s is set: refused' % _k)
for _k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[_k] = '1'

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.dirname(HERE)
SR = os.path.normpath(os.path.join(FW, '..', '..'))
SCR = os.path.join(SR, 'scripts')
RES = os.path.join(SR, 'results')
sys.dont_write_bytecode = True
sys.path.insert(0, SCR)
os.chdir(SCR)

import msj_common as MJ
import numpy as np
import scipy
from scipy.optimize import brentq

S, P, M, J = MJ.S, MJ.P, MJ.M, MJ.J
MH_T = MJ.MH_T
L10 = math.log(10.0)
FROZEN = {'msj_common.py': '015031b7dfc7564961b3185569ae05ca4460c2ecc96f8d82d732be4053f3bf5f',
          'msj_run.py': '997e398a535904469051e242e87da224c3db2b460b2e9b4427055c04afa5b7ad'}


def say(*a):
    print(*a, flush=True)


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.ndarray):
        return [jsonable(v) for v in o.tolist()]
    if isinstance(o, float) and not math.isfinite(o):
        return repr(o)
    if isinstance(o, (str, int, float, bool)) or o is None:
        return o
    return repr(o)[:200]


def integrity():
    out = {}
    for f, h in FROZEN.items():
        out[f] = (sha(os.path.join(SCR, f)) == h)
    out['prefix'] = (MJ.prefix_hash()[0] == MJ.EXPECTED_SHA)
    out['pins'] = all(sha(os.path.join(SCR, f)) == h for f, h in MJ.PINS.items())
    out['inputs'] = all(sha(os.path.join(SR, f)) == h for f, h in MJ.INPUT_PINS.items())
    out['rebindings_ok'] = bool(MJ.rebindings_ok(MJ.rebinding_status()))
    out['switches'] = dict(DRY=MJ.DRY, NO_SIGMA=MJ.NO_SIGMA, GRID=MJ.GRID_ENV, THETA0=MJ.THETA0_SIGMA,
                           FORCE=MJ.FORCE_PATH, S_DRY=S.DRY, S_NO_SIGMA=S.NO_SIGMA)
    out['content'] = MJ.member()['content']
    out['threads'] = {k: os.environ.get(k) for k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS')}
    out['versions'] = dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__)
    return out


_CUR = {}


def stored(cell):
    if cell not in _CUR:
        _CUR[cell] = json.load(open(os.path.join(RES, 'msj_curve_%s_run2.json' % cell)))
    return _CUR[cell]


def spec_of(cell):
    cur = stored(cell)
    spec = MJ.curve_spec(cell, bstar=cur['curve'].get('bstar'))
    for k in ('s2', 'fl', 'kappa_H', 'match', 'mpp', 'target'):
        if spec[k] != cur['curve'][k]:
            raise SystemExit('declaration mismatch for %s: %s' % (cell, k))
    if spec['target'] != MJ.T_33 or spec['s2'] != MJ.S_MIN:
        raise SystemExit('%s is not a map cell at s_min with the target T_33' % cell)
    return spec


def brief(pr):
    c = pr.get('consistency') or {}
    mj = pr.get('mj') or {}
    return dict(Mh=pr.get('Mh'), Mt=pr.get('Mt'), mR=pr.get('mR'), Lambda=pr.get('Lambda'),
                consistent=pr.get('consistent'), a=c.get('a'), b=c.get('b'), c=c.get('c'), d=c.get('d'),
                f_ktr=c.get('f_ktr'), lam_s=c.get('lam_s_removal'), PS_min_lam_h=c.get('PS_min_lam_h'),
                c_light=c.get('c_light'), lam_light=mj.get('lam_light'), lam_tree=mj.get('lam_tree'),
                lam_hs_eff=mj.get('lam_hs_eff'), gR_mR=mj.get('gR_mR'), phid=mj.get('phid_m2_over_mR2'),
                m_nu3_phys_eV=mj.get('m_nu3_phys_eV'), target_eV=mj.get('target_eV'), fl=mj.get('fl'),
                kappa_H=mj.get('kappa_H'), s2=mj.get('s2'))


MEM = None
LAST = dict(snap=None, n=None, lk=None, target=None, cell=None)
NSOLVE = [0]


class Run:
    """Q solves for one cell, each a continuation from self.st with no fallback."""

    def __init__(self, cell):
        self.cell = cell
        self.spec = spec_of(cell)
        self.st = None

    def start(self, snap):
        self.st = P.mkstate(snap)

    def _ctx(self, target):
        sp = self.spec
        return MJ.mj_ctx(sp['s2'], sp['fl'], sp['kappa_H'], sp.get('match'), sp.get('mpp'), float(target))

    def at(self, n, lk, target, record=True):
        """One Q solve at (n, log10 k, target) from the current state. Returns a row; raises on no solution."""
        kw = P.kw_of(10.0 ** float(lk))
        t0 = time.time()
        with self._ctx(target), S.member_ctx(MEM), S.q_guard():
            with J.swap_content(M.CONTENTS[MEM['content']]):
                s = M.q_at(float(n), kw, self.st, None)
                NSOLVE[0] += 1
                row = dict(n=float(n), lk=float(lk), target=float(target))
                if record:
                    row.update(brief(S.point_record_x(s, kw)))
                else:
                    row.update(Mh=s['point']['Mh'], Mt=s['point']['Mt'])
        u = self.st['u']
        row.update(log10_Lambda=float((u[0] + u[1]) / L10), log10_mR=float(u[0] / L10), wall_s=round(time.time() - t0, 1))
        return row

    def valid(self, n, lk, target):
        kw = P.kw_of(10.0 ** float(lk))
        with self._ctx(target), S.member_ctx(MEM), S.q_guard():
            with J.swap_content(M.CONTENTS[MEM['content']]):
                good, s = P._valid(kw, self.st, None, float(n))
                NSOLVE[0] += 4
                pr = brief(S.point_record_x(s, kw))
        u = self.st['u']
        pr.update(n=float(n), lk=float(lk), target=float(target), valid=bool(good),
                  log10_Lambda=float((u[0] + u[1]) / L10), log10_mR=float(u[0] / L10))
        return pr


def show(tag, r):
    if 'error' in r:
        say('    %-7s n = %.6f lk = %.5f tgt %.6f: NO SOLUTION (%s)' % (tag, r['n'], r['lk'], r['target'], r['error'][:110]))
        return
    say('    %-7s n = %.6f lk = %.5f tgt %.6f: M_h = %.5f, M_t = %.4f, cons %s (%s%s%s%s), lam_s %+.6f, lam_hs %s, '
        'lam_tree %s, f(k) %.3f, phid %s, cl %s, Lam %.4f%s  [%.0f s]'
        % (tag, r['n'], r['lk'], r['target'], r['Mh'], r['Mt'], r.get('consistent'),
           'T' if r.get('a') else 'F', 'T' if r.get('b') else 'F', 'T' if r.get('c') else 'F', 'T' if r.get('d') else 'F',
           r.get('lam_s', float('nan')), ('%+.5f' % r['lam_hs_eff']) if r.get('lam_hs_eff') is not None else '-',
           ('%+.5f' % r['lam_tree']) if r.get('lam_tree') is not None else '-', r.get('f_ktr', float('nan')),
           ('%+.4f' % r['phid']) if r.get('phid') is not None else '-', r.get('c_light'), r['log10_Lambda'],
           (', valid %s' % r['valid']) if 'valid' in r else '', r.get('wall_s', 0.0)))


def safe_at(run, n, lk, target, tag):
    try:
        r = run.at(n, lk, target)
    except Exception as ex:
        r = dict(n=float(n), lk=float(lk), target=float(target), error=str(ex)[:300])
    show(tag, r)
    return r


def get_run(j):
    """The Run of a job: a new one from its source, or the last one."""
    src = j.get('src', 'last')
    if src == 'last':
        if LAST.get('run') is None or LAST['run'].cell != j['cell']:
            raise RuntimeError('no last state for cell %s' % j['cell'])
        return LAST['run'], None
    run = Run(j['cell'])
    if 'grid' in src:
        p = stored(j['cell'])['points'][src['grid']]
        run.start(p['snap'])
        s0 = dict(n=float(p['n']), lk=float(src['grid']), target=float(run.spec['target']))
    else:
        s0 = None
        with open(os.path.join(FW, src['file']), encoding='ascii') as fh:
            for line in fh:
                d = json.loads(line)
                if d.get('job') == 'trace' and d['cell'] == j['cell'] and d['mode'] == src['mode']:
                    g = [q for q in d['samples'] if q.get('ok')]
                    q = min(g, key=lambda q: abs(q['n'] - float(src['n'])))
                    run.start(q['snap'])
                    s0 = dict(n=float(q['n']), lk=float(q['lk']), target=float(q['target_eV']))
        if s0 is None:
            raise RuntimeError('source not found')
    LAST['run'] = run
    return run, s0


def job_path(j):
    run, s0 = get_run(j)
    if s0 is None:
        s0 = dict(LAST['pos'])
    to = j['to']
    N = int(j.get('steps', 1))
    rows = []
    first = safe_at(run, s0['n'], s0['lk'], s0['target'], 'src')        # the source itself, re-solved
    rows.append(first)
    okall = 'error' not in first
    for i in range(1, N + 1):
        if not okall:
            break
        x = i / float(N)
        n = s0['n'] + x * (to['n'] - s0['n'])
        lk = s0['lk'] + x * (to['lk'] - s0['lk'])
        tg = s0['target'] + x * (to['target'] - s0['target'])
        r = safe_at(run, n, lk, tg, 'path')
        rows.append(r)
        if 'error' in r:
            okall = False
    if okall:
        LAST['pos'] = dict(n=to['n'], lk=to['lk'], target=to['target'])
    return dict(job='path', cell=j['cell'], source=s0, rows=rows, reached=okall)


def refine_generic(run, f_at, xa, xb, ra, rb, xtol, valid_at):
    """brentq between two solved rows with opposite signs of M_h - 125.20; returns the validated record."""
    run.start(dict(u=ra['_snap']['u'], Mt=ra['_snap']['Mt']))
    ev = []

    def hh(x):
        r = f_at(x)
        ev.append((float(x), float(r['Mh'] - MH_T)))
        return r['Mh'] - MH_T
    x = brentq(hh, xa, xb, xtol=xtol, rtol=1e-14)
    q = valid_at(x)
    q['evals'] = ev
    q['snap'] = P.snap(run.st)
    return q


def job_scan(j, var):
    """var = 'lk' (kscan: fixed n) or 'n' (nscan: fixed lk)."""
    run, s0 = get_run(j)
    tg = float(j['target'])
    xs = j['lks'] if var == 'lk' else j['ns']
    fixed = float(j['n']) if var == 'lk' else float(j['lk'])

    def at(x, tag='scan'):
        return safe_at(run, fixed if var == 'lk' else x, x if var == 'lk' else fixed, tg, tag)
    rows = []
    for x in xs:
        r = at(float(x))
        if 'error' not in r:
            r['_snap'] = P.snap(run.st)
        rows.append(r)
    roots = []
    if j.get('refine', True):
        ok = sorted([r for r in rows if 'error' not in r], key=lambda r: r[var])
        for ra, rb in zip(ok[:-1], ok[1:]):
            ha, hb = ra['Mh'] - MH_T, rb['Mh'] - MH_T
            if ha * hb > 0:
                continue
            if np.sign(ra['lam_s']) != np.sign(rb['lam_s']):
                say('    (sign change of M_h - 125.20 between %s = %.5f and %.5f with a change of sign of lambda_s: '
                    'a pole of the matching, not refined)' % (var, ra[var], rb[var]))
                roots.append(dict(bracket=[ra[var], rb[var]], pole=True))
                continue
            try:
                def f_at(x):
                    r = run.at(fixed if var == 'lk' else x, x if var == 'lk' else fixed, tg, record=False)
                    return r

                def valid_at(x):
                    return run.valid(fixed if var == 'lk' else x, x if var == 'lk' else fixed, tg)
                q = refine_generic(run, f_at, ra[var], rb[var], ra, rb, float(j.get('xtol', 1e-6)), valid_at)
                q['bracket'] = [ra[var], rb[var]]
                show('ROOT', q)
                roots.append(q)
            except Exception as ex:
                say('    refine failed between %.5f and %.5f: %s' % (ra[var], rb[var], str(ex)[:200]))
                roots.append(dict(bracket=[ra[var], rb[var]], error=str(ex)[:300]))
    good = [q for q in roots if 'snap' in q]
    keep = j.get('keep')
    if good and keep in ('first_root', 'last_root'):
        q = good[0] if keep == 'first_root' else good[-1]
        run.start(q['snap'])
        LAST['pos'] = dict(n=q['n'], lk=q['lk'], target=tg)
    else:
        solved = [r for r in rows if 'error' not in r]
        if solved:
            run.start(solved[-1]['_snap'])
            LAST['pos'] = dict(n=solved[-1]['n'], lk=solved[-1]['lk'], target=tg)
    for r in rows:
        r.pop('_snap', None)
    out = dict(job='kscan' if var == 'lk' else 'nscan', cell=j['cell'], rows=rows, roots=roots, target=tg)
    out['n' if var == 'lk' else 'lk'] = fixed
    if j.get('expect') and good:
        e = j['expect']
        q = min(good, key=lambda q: abs(q[var] - e[var]))
        out['compare'] = {k: (q[k] - e[k]) for k in e if k in q and isinstance(e[k], (int, float))}
        say('    COMPARE with the check\'s sample: %s' % json.dumps(out['compare']))
    return out


G0 = [None]


def job_jump(j):
    """Q7: one Q solve at (n, lk, target) straight from the source's state (a jump, as the frozen F3 job of the check
    did), with or without the engine's fallback to the generic starting guess; the solution vector u is recorded.
    Added after lanes A and B were started (they do not use it)."""
    run, s0 = get_run(j)
    kw = P.kw_of(10.0 ** float(j['lk']))
    fb = None
    if j.get('fallback'):
        if G0[0] is None:
            g0, note = S.start_guess(MEM, say)
            G0[0] = (np.array(g0['u'], float), g0['Mt'])
        fb = G0[0]
    u_before = [float(v) for v in run.st['u']]
    t0 = time.time()
    try:
        with run._ctx(j['target']), S.member_ctx(MEM), S.q_guard():
            with J.swap_content(M.CONTENTS[MEM['content']]):
                s = M.q_at(float(j['n']), kw, run.st, fb)
                NSOLVE[0] += 1
                row = dict(n=float(j['n']), lk=float(j['lk']), target=float(j['target']))
                row.update(brief(S.point_record_x(s, kw)))
        u = run.st['u']
        row.update(log10_Lambda=float((u[0] + u[1]) / L10), log10_mR=float(u[0] / L10), wall_s=round(time.time() - t0, 1),
                   u=[float(v) for v in u], u_source=u_before, res=[float(v) for v in s['res']],
                   message=str(s.get('message'))[:120], nfev=s.get('nfev'), Mt_iterations=s.get('Mt_iterations'),
                   y_ktr=[float(v) for v in s['point']['y_ktr']], y_mR=[float(v) for v in s['point']['y_mR']])
        show('jump', row)
        say('      u = %s ; max |res| = %.2e ; %s' % (['%.6f' % v for v in row['u']], max(abs(v) for v in row['res']),
                                                     row['message']))
        say('      y(k_tr) = %s' % ['%.5f' % v for v in row['y_ktr']])
        LAST['pos'] = dict(n=float(j['n']), lk=float(j['lk']), target=float(j['target']))
    except Exception as ex:
        row = dict(n=float(j['n']), lk=float(j['lk']), target=float(j['target']), error=str(ex)[:300], u_source=u_before)
        show('jump', row)
    return dict(job='jump', cell=j['cell'], source=s0, fallback=bool(j.get('fallback')), row=row)


_T33N = None


def t33n_table(n):
    """The check's frozen table, linear interpolation (my table check is t33n_check.py)."""
    global _T33N
    if _T33N is None:
        t = json.load(open(os.path.join(FW, 't33n_table.json')))['table']
        _T33N = ([a for a, _ in t], [b for _, b in t])
    return float(np.interp(n, _T33N[0], _T33N[1]))


def job_ktrace(j):
    """My own trace of the root set in n (steps listed in "ns"), the root in log10 k found on the side lambda_s > 0
    only: at each n, (1) from the guess step up in k until lambda_s > 0; (2) if M_h < 125.20 there, step up until
    M_h > 125.20; if M_h > 125.20, step down until M_h < 125.20 with lambda_s still > 0 (halving the step when the
    step lands on lambda_s <= 0 or fails); (3) brentq between the two, P._valid, the engine's record.
    Stops after two n without a root, or at the first root with M_t beyond "stop_above" / "stop_below"."""
    run, s0 = get_run(j)
    if s0 is None:
        s0 = dict(LAST['pos'])
    dk0 = float(j.get('dk', 0.01))
    maxsteps = int(j.get('maxsteps', 14))
    fixed_t = j.get('target')

    def tmode(x):
        # "tmode": "nT33" = n x T_33 (the engine's M_N kept at the pass's (3,3) seesaw scale); default: the check's
        # frozen T_33(n) table.  (Added after lanes A-C were started.)
        return float(x) * MJ.T_33 if j.get('tmode') == 'nT33' else t33n_table(x)
    roots = []
    allrows = []
    prev = [dict(n=s0['n'], lk=s0['lk'])]
    fails = 0
    for n in j['ns']:
        n = float(n)
        tg = float(fixed_t) if fixed_t is not None else tmode(n)
        guess = prev[-1]['lk']
        if len(prev) >= 2 and j.get('extrapolate', True):
            a, b = prev[-2], prev[-1]
            if abs(b['n'] - a['n']) > 1e-9:
                guess = b['lk'] + (b['lk'] - a['lk']) * (n - b['n']) / (b['n'] - a['n'])
        say('  n = %.5f, target %.6f, guess log10 k = %.5f' % (n, tg, guess))
        rows = []
        back = P.snap(run.st)

        def at(lk, tag):
            r = safe_at(run, n, lk, tg, tag)
            if 'error' not in r:
                r['_snap'] = P.snap(run.st)
            rows.append(r)
            return r
        lo = hi = None
        try:
            guess += float(j.get('guess_offset', 0.0))
            cur = at(guess, 'guess')
            steps = 0
            lk = guess
            while ('error' in cur or not (cur['lam_s'] > 0)) and steps < maxsteps:      # (1) up to lambda_s > 0
                lk += float(j.get('dk_up', dk0))
                if j.get('via_previous_n'):
                    # (added after lane B: a solve that has landed on the lambda_s < 0 solution stays on it, so
                    # never continue from it: go back to the previous root, raise k there, then change n)
                    run.start(back)
                    pn = prev[-1]['n']
                    ptg = float(fixed_t) if fixed_t is not None else tmode(pn)
                    rp = safe_at(run, pn, lk, ptg, 'prev-n')
                    rows.append(rp)
                    if 'error' in rp or not (rp['lam_s'] > 0):
                        steps += 1
                        continue
                cur = at(lk, 'up-pole')
                steps += 1
            if 'error' in cur or not (cur['lam_s'] > 0):
                raise RuntimeError('lambda_s > 0 not reached within %d steps up' % maxsteps)
            if cur['Mh'] < MH_T:                                                         # (2a) up to M_h > 125.20
                while steps < 2 * maxsteps:
                    lk += dk0
                    nxt = at(lk, 'up')
                    steps += 1
                    if 'error' in nxt:
                        raise RuntimeError('no Q solution while stepping up')
                    if nxt['Mh'] >= MH_T:
                        lo, hi = cur, nxt
                        break
                    cur = nxt
            else:                                                                        # (2b) down to M_h < 125.20
                dk = dk0
                halv = 0
                while steps < 3 * maxsteps and halv <= 7:
                    run.start(cur['_snap'])
                    nxt = at(cur['lk'] - dk, 'down')
                    steps += 1
                    if 'error' in nxt or not (nxt['lam_s'] > 0):
                        dk *= 0.5
                        halv += 1
                        continue
                    if nxt['Mh'] < MH_T:
                        lo, hi = nxt, cur
                        break
                    cur = nxt
            if lo is None:
                raise RuntimeError('no bracket with lambda_s > 0 on both sides')
            run.start(lo['_snap'])
            ev = []

            def hh(x):
                r = run.at(n, x, tg, record=False)
                ev.append((float(x), float(r['Mh'] - MH_T)))
                return r['Mh'] - MH_T
            x = brentq(hh, lo['lk'], hi['lk'], xtol=float(j.get('xtol', 1e-6)), rtol=1e-14)
            q = run.valid(n, x, tg)
            q['evals'] = ev
            q['snap'] = P.snap(run.st)
            q['bracket'] = [lo['lk'], hi['lk']]
            show('ROOT', q)
            roots.append(q)
            prev.append(dict(n=n, lk=q['lk']))
            LAST['pos'] = dict(n=n, lk=q['lk'], target=tg)
            fails = 0
        except Exception as ex:
            say('    n = %.5f: no root (%s)' % (n, str(ex)[:200]))
            roots.append(dict(n=n, target=tg, error=str(ex)[:300]))
            run.start(back)
            fails += 1
        for r in rows:
            r.pop('_snap', None)
        allrows.append(dict(n=n, target=tg, rows=rows))
        if fails >= 2:
            break
        if roots and 'Mt' in roots[-1]:
            if j.get('stop_above') is not None and roots[-1]['Mt'] > float(j['stop_above']):
                break
            if j.get('stop_below') is not None and roots[-1]['Mt'] < float(j['stop_below']):
                break
    return dict(job='ktrace', cell=j['cell'], roots=roots, scans=allrows)


def main():
    global MEM
    jobs = json.load(open(os.path.join(HERE, sys.argv[1])))
    outp = os.path.join(HERE, sys.argv[2])
    if os.path.exists(outp):
        sys.exit('output %s exists: refused (nothing is overwritten)' % outp)
    integ = integrity()
    say('integrity:', json.dumps(integ))
    if not (integ['prefix'] and integ['pins'] and integ['inputs'] and integ['rebindings_ok']
            and all(integ[f] for f in FROZEN) and integ['content'] == 'LRT+S'
            and not any(integ['switches'].values()) and all(v == '1' for v in integ['threads'].values())):
        sys.exit('integrity check failed')
    MEM = MJ.member()
    t0 = time.time()
    with open(outp, 'w', encoding='ascii', newline='\n') as f:
        f.write(json.dumps(jsonable(dict(job='header', integrity=integ, jobfile=sys.argv[1], fallback='none',
                                         started=time.strftime('%Y-%m-%d %H:%M:%S')))) + '\n')
        for j in jobs:
            say('\n=== %s' % json.dumps(j))
            t1 = time.time()
            n1 = NSOLVE[0]
            try:
                if j['job'] == 'path':
                    out = job_path(j)
                elif j['job'] == 'kscan':
                    out = job_scan(j, 'lk')
                elif j['job'] == 'nscan':
                    out = job_scan(j, 'n')
                elif j['job'] == 'ktrace':
                    out = job_ktrace(j)
                elif j['job'] == 'jump':
                    out = job_jump(j)
                else:
                    raise RuntimeError('unknown job')
            except Exception as ex:
                import traceback
                out = dict(job=j.get('job'), cell=j.get('cell'), exception=str(ex)[:300],
                           traceback=traceback.format_exc()[-1500:])
                say(out['traceback'])
            out['spec'] = j
            out['seconds'] = round(time.time() - t1, 1)
            out['q_solves'] = NSOLVE[0] - n1
            f.write(json.dumps(jsonable(out)) + '\n')
            f.flush()
            say('--- %s %s: %d Q solves, %.0f s' % (j.get('job'), j.get('cell'), out['q_solves'], out['seconds']))
    say('\nDONE in %.0f s ; %d Q solves' % (time.time() - t0, NSOLVE[0]))


if __name__ == '__main__':
    main()
