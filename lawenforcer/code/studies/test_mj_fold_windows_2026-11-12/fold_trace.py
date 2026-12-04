# Check M-J-FW (fold windows of Test M-J), 12 November 2026: the tracing driver.
# It imports the FROZEN engine of Test M-J (scripts/msj_common.py), calls no startup() and no save(), and writes only
# into this folder. It never runs msj_run.py, msj_controls.py or msj_drive.py.
#
# What it computes. For a map cell (kappa_H, f_L) the fit condition M_h(n, k_tr) = 125.20 GeV defines a curve in the
# (n, k_tr) plane, the "root set". Test M-J's run followed it on a grid of k_tr. Here it is followed in n: for each n
# on a ladder the k_tr with M_h = 125.20 GeV is found by bracketing and brentq, and the solution is validated with
# the engine's own P._valid and recorded with the engine's own point record ((a)-(d), M_t, ...). Near the fold
# k_tr(n) has a minimum, so both roots at a given k_tr lie on the one curve.
#
# usage:  python fold_trace.py <jobfile.json> <outfile.jsonl>
# A job: {"cell": "F5", "mode": "T33" | "T33n", "n0": 1.07, "lk0": 16.085, "from": "16.25", "dn": 0.02}
#   mode T33  : the map's frozen target T_33 (0.0323 eV) at every n.
#   mode T33n : the target T_33(n) of t33n_table.json at each n (caveat C-T0). Its start is the T33 job of the same
#               cell earlier in the same process (the solution at n0), unless "from" is given.
import os, sys, json, math, time, hashlib

for _k in ('MSJ_DRY', 'MSJ_NO_SIGMA', 'MSJ_GRID', 'MSJ_THETA0_SIGMA', 'MSJ_FORCE_PATH', 'MSIG_DRY', 'MSIG_NO_SIGMA',
           'MSIG_GRID'):
    if os.environ.get(_k):
        sys.exit('development switch %s is set: refused' % _k)
for _k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[_k] = '1'                         # before numpy is loaded; recorded in the header

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..'))
SCR = os.path.join(SR, 'scripts')
RES = os.path.join(SR, 'results')
sys.dont_write_bytecode = True
sys.path.insert(0, SCR)
os.chdir(SCR)                                    # the run was started from scripts/

import msj_common as MJ                          # frozen; installs R1-R13; imported first (scripts/_deps)
import numpy as np
import scipy
from scipy.optimize import brentq

S, P, M, J = MJ.S, MJ.P, MJ.M, MJ.J
MH_T = MJ.MH_T
MT0, HALF = 172.57, 0.58
EDGE_HI, EDGE_LO = MT0 + HALF, MT0 - HALF        # 173.15, 171.99
MARGIN = 0.15                                    # a walk stops at the first sample this far beyond an edge (GeV)
MAX_STEPS = 25                                   # per direction
XTOL_LK = 1e-6                                   # brentq tolerance in log10 k_tr
FROZEN = {'msj_common.py': '015031b7dfc7564961b3185569ae05ca4460c2ecc96f8d82d732be4053f3bf5f',
          'msj_run.py': '997e398a53590446' + '9051e242e87da224c3db2b460b2e9b4427055c04afa5b7ad'}
T33N = json.load(open(os.path.join(HERE, 't33n_table.json')))
_TN = [t[0] for t in T33N['table']]
_TV = [t[1] for t in T33N['table']]


def say(*a):
    print(*a, flush=True)


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def t33n(n):
    if not (_TN[0] <= n <= _TN[-1]):
        raise ValueError('n = %g outside the T_33(n) table' % n)
    return float(np.interp(n, _TN, _TV))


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
    out['this_script'] = sha(os.path.abspath(__file__))
    out['t33n_table'] = sha(os.path.join(HERE, 't33n_table.json'))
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
    return dict(Mh=pr.get('Mh'), Mt=pr.get('Mt'), mR=pr.get('mR'), consistent=pr.get('consistent'),
                a=c.get('a'), b=c.get('b'), c=c.get('c'), d=c.get('d'), f_ktr=c.get('f_ktr'),
                lam_s=c.get('lam_s_removal'), PS_min_lam_h=c.get('PS_min_lam_h'), c_light=c.get('c_light'),
                PS_min_lam_light_tree=c.get('PS_min_lam_light_tree'), gR_mR=mj.get('gR_mR'),
                pi2R=(mj.get('c22_m') or {}).get('pi2R'), phid=mj.get('phid_m2_over_mR2'),
                kHpos=mj.get('kappa_H_phid_positive'), PS_min_XL=mj.get('PS_min_XL'),
                m_nu3_phys_eV=mj.get('m_nu3_phys_eV'), target_eV=mj.get('target_eV'), fl=mj.get('fl'),
                kappa_H=mj.get('kappa_H'), s2=mj.get('s2'))


class Tracer:
    def __init__(self, mem, g0, job):
        self.mem, self.g0, self.job = mem, g0, job
        self.cell = job['cell']
        self.mode = job['mode']
        if self.mode not in ('T33', 'T33n'):
            raise SystemExit('unknown mode')
        self.spec = spec_of(self.cell)
        self.fb = (np.array(g0['u'], float), g0['Mt'])
        self.samples = []
        self.nsolve = 0

    def target(self, n):
        return MJ.T_33 if self.mode == 'T33' else t33n(n)

    def ctx(self, n):
        sp = self.spec
        return MJ.mj_ctx(sp['s2'], sp['fl'], sp['kappa_H'], sp.get('match'), sp.get('mpp'), self.target(n))

    def solve(self, n, lk_guess, snap, role):
        """The k_tr with M_h(n, k_tr) = 125.20 GeV nearest to lk_guess, from the state snap. Returns a sample dict."""
        t0 = time.time()
        out = dict(n=float(n), role=role, lk_guess=float(lk_guess), target_eV=self.target(n))
        st = P.mkstate(snap)
        evals = []

        def h(lk):
            s = M.q_at(float(n), P.kw_of(10.0 ** lk), st, self.fb)
            self.nsolve += 1
            v = s['point']['Mh'] - MH_T
            evals.append((float(lk), float(v)))
            return v
        try:
            with self.ctx(n), S.member_ctx(self.mem), S.q_guard():
                with J.swap_content(M.CONTENTS[self.mem['content']]):
                    a = float(lk_guess)
                    ha = h(a)
                    lo = hi = None
                    if ha == 0.0:
                        lo, hi = a - 1e-4, a + 1e-4
                    else:
                        step = 0.02 if ha < 0 else -0.02           # M_h rises with k_tr at fixed n near the fold
                        tries = 0
                        while tries < 40:
                            b = a + step
                            try:
                                hb = h(b)
                            except Exception as ex:
                                step *= 0.5
                                tries += 1
                                if abs(step) < 1e-3:
                                    raise RuntimeError('no Q solution while bracketing at log10 k = %.4f (%s)'
                                                       % (b, str(ex)[:80]))
                                continue
                            if ha * hb <= 0:
                                lo, hi = (a, b) if a < b else (b, a)
                                break
                            if abs(hb) > abs(ha) + 1e-6 and tries >= 3:
                                raise RuntimeError('M_h moves away from 125.20 while bracketing (%.4f at %.4f, '
                                                   '%.4f at %.4f)' % (ha + MH_T, a, hb + MH_T, b))
                            a, ha = b, hb
                            step = math.copysign(min(abs(step) * 1.5, 0.08), step)
                            tries += 1
                            if abs(a - lk_guess) > 0.9:
                                raise RuntimeError('no sign change within 0.9 decades of the guess')
                        if lo is None:
                            raise RuntimeError('bracketing did not finish')
                    lk = brentq(h, lo, hi, xtol=XTOL_LK, rtol=1e-12)
                    kw = P.kw_of(10.0 ** lk)
                    good, s = P._valid(kw, st, self.fb, float(n))
                    self.nsolve += 4
                    pr = S.point_record_x(s, kw)
                    out.update(ok=True, lk=float(lk), valid=bool(good), snap=P.snap(st), **brief(pr))
        except Exception as ex:
            out.update(ok=False, error=str(ex)[:300])
        out['evals'] = evals
        out['wall_s'] = round(time.time() - t0, 1)
        if out.get('ok'):
            say('  %-9s n = %.5f: log10 k = %.5f, M_h = %.5f, M_t = %.4f (%+.3f), valid %s, consistent %s (a %s b %s '
                'c %s d %s), lam_s %+.5f, f(k) %.3f, phid %+.3f, c_light %s, target %.5f  [%d evals, %.0f s]'
                % (role, n, out['lk'], out['Mh'], out['Mt'], out['Mt'] - MT0, out['valid'], out['consistent'],
                   out['a'], out['b'], out['c'], out['d'], out['lam_s'], out['f_ktr'],
                   out['phid'] if out['phid'] is not None else float('nan'), out['c_light'], out['target_eV'],
                   len(evals), out['wall_s']))
        else:
            say('  %-9s n = %.5f: FAILED (%s)  [%d evals, %.0f s]' % (role, n, out['error'], len(evals),
                                                                    out['wall_s']))
        self.samples.append(out)
        return out

    def good(self):
        return sorted([s for s in self.samples if s.get('ok')], key=lambda s: s['n'])

    def walk(self, start, direction, dn):
        """From the solved sample start, step n by direction * dn. Stop at the first sample MARGIN beyond the edge
        the walk heads for (M_t falls as n rises along the root set), after two failures in a row, or MAX_STEPS."""
        prev2, prev = None, start
        fails = 0
        for i in range(1, MAX_STEPS + 1):
            n = round(start['n'] + direction * dn * i, 6)
            guess = prev['lk']
            if prev2 is not None:
                guess = prev['lk'] + (prev['lk'] - prev2['lk']) * (n - prev['n']) / (prev['n'] - prev2['n'])
            try:
                self.target(n)
            except ValueError:
                break
            s = self.solve(n, guess, prev['snap'], 'walk%+d' % direction)
            if not s.get('ok'):
                fails += 1
                if fails >= 2:
                    break
                continue
            fails = 0
            prev2, prev = prev, s
            if direction > 0 and s['Mt'] < EDGE_LO - MARGIN:
                break
            if direction < 0 and s['Mt'] > EDGE_HI + MARGIN:
                break

    def nearest(self, n):
        g = self.good()
        return min(g, key=lambda s: abs(s['n'] - n))

    def refine(self):
        """Extra samples: at each M_t edge (linear interpolation in n between the bracketing samples), at each change
        of the consistency flag inside or next to the window (three bisections), and at the minimum of k_tr(n)."""
        g = self.good()
        for edge, name in ((EDGE_HI, 'edge_hi'), (EDGE_LO, 'edge_lo')):
            for sa, sb in zip(g[:-1], g[1:]):
                if (sa['Mt'] - edge) * (sb['Mt'] - edge) < 0:
                    n = sa['n'] + (edge - sa['Mt']) * (sb['n'] - sa['n']) / (sb['Mt'] - sa['Mt'])
                    lk = sa['lk'] + (sb['lk'] - sa['lk']) * (n - sa['n']) / (sb['n'] - sa['n'])
                    self.solve(round(n, 6), lk, sa['snap'], name)
        g = self.good()
        for sa, sb in zip(g[:-1], g[1:]):
            if sa['consistent'] != sb['consistent'] and max(sa['Mt'], sb['Mt']) > EDGE_LO - MARGIN \
                    and min(sa['Mt'], sb['Mt']) < EDGE_HI + MARGIN:
                lo, hi = sa, sb
                for _ in range(3):
                    n = round(0.5 * (lo['n'] + hi['n']), 6)
                    s = self.solve(n, 0.5 * (lo['lk'] + hi['lk']), lo['snap'], 'flag')
                    if not s.get('ok'):
                        break
                    if s['consistent'] == lo['consistent']:
                        lo = s
                    else:
                        hi = s
        g = self.good()
        if len(g) >= 3:
            i = min(range(len(g)), key=lambda j: g[j]['lk'])
            if 0 < i < len(g) - 1:
                x = [g[i - 1]['n'], g[i]['n'], g[i + 1]['n']]
                y = [g[i - 1]['lk'], g[i]['lk'], g[i + 1]['lk']]
                c = np.polyfit(x, y, 2)
                if c[0] > 0:
                    nf = float(-c[1] / (2 * c[0]))
                    if x[0] < nf < x[2] and min(abs(nf - v) for v in x) > 1e-4:
                        self.solve(round(nf, 6), float(np.polyval(c, nf)), g[i]['snap'], 'fold')

    def run(self, start_snap, start_lk):
        j = self.job
        dn = float(j.get('dn', 0.02))
        s0 = self.solve(float(j['n0']), start_lk, start_snap, 'start')
        if not s0.get('ok') or j.get('smoke'):   # "smoke": the start sample only (development, known points)
            return
        if s0['Mt'] >= EDGE_LO - MARGIN:
            self.walk(s0, +1, dn)
        if s0['Mt'] <= EDGE_HI + MARGIN:
            self.walk(s0, -1, dn)
        self.refine()


def main():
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
    mem = MJ.member()
    t0 = time.time()
    g0, note = S.start_guess(mem, say)           # outside the M-J context, as run_curve does
    ref = stored('Z1')['starting_guess']
    dg = max(abs(a - b) for a, b in zip(list(g0['u']) + [g0['Mt']], list(ref['u']) + [ref['Mt']]))
    say('starting guess: %s ; max |difference| from the stored one %.3e ; %.1f s' % (note, dg, time.time() - t0))
    done = {}
    with open(outp, 'w', encoding='ascii', newline='\n') as f:
        f.write(json.dumps(jsonable(dict(job='header', integrity=integ, start_guess_diff=dg, jobfile=sys.argv[1],
                                         started=time.strftime('%Y-%m-%d %H:%M:%S')))) + '\n')
        for j in jobs:
            say('\n=== %s' % json.dumps(j))
            t1 = time.time()
            tr = Tracer(mem, g0, j)
            try:
                if j.get('from') is not None:
                    src = stored(j['cell'])['points'][j['from']]
                    snap, lk0 = src['snap'], float(j['lk0'])
                else:
                    src = done[(j['cell'], 'T33')]
                    snap, lk0 = src['snap'], src['lk']
                tr.run(snap, lk0)
                err = None
            except Exception as ex:
                import traceback
                err = traceback.format_exc()[-1500:]
                say(err)
            g = tr.good()
            if g:
                done[(j['cell'], j['mode'])] = min(g, key=lambda s: abs(s['n'] - float(j['n0'])))
            sp = tr.spec
            f.write(json.dumps(jsonable(dict(job='trace', spec=j, cell=j['cell'], mode=j['mode'],
                                             declaration=dict(s2=sp['s2'], fl=sp['fl'], kappa_H=sp['kappa_H'],
                                                              match=sp.get('match'), mpp=sp.get('mpp'),
                                                              target=sp['target']),
                                             samples=tr.samples, q_solves=tr.nsolve, exception=err,
                                             seconds=round(time.time() - t1, 1)))) + '\n')
            f.flush()
            say('--- %s %s: %d samples (%d solved), %d Q solves, %.0f s'
                % (j['cell'], j['mode'], len(tr.samples), len(g), tr.nsolve, time.time() - t1))
    say('\nDONE in %.0f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
