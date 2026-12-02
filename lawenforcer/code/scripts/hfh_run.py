"""hfh_run.py -- the frozen protocol RESULTS_2026-09-27_finite_higgs_hybrid.md (frozen 27 Sep 2026): the finite-Higgs
hybrid, i.e. test A's spectral Pati-Salam model with Kaluza-Klein contributions to the gauge kinetic terms.

K0 (test A's central fit on the unmodified engine path), K1 (the new start code with the tie released reproduces test
A), K2 (tie residual and g_S >= max g_i at every solution), K3 (K_L = 0 at phi = 1, primary), H-T (M_t with n* fitted
to M_h over the phi grid, cutoffs 1/a and 1/b with Lambda <= Mbar), Delta_th (V1-V7 at the best point of each cutoff),
H-N (m_nu3^min), labels in the frozen precedence.
"""
import sys, pathlib, hashlib, json, time, math, traceback
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pt_engine as E                      # engine unchanged; its startup() is not called (test A's own prefix)
import numpy as np
from scipy.optimize import brentq

ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-27_finite_higgs_hybrid.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = 'ad42b096bbe61daf21a3a2bd4632275588c82c9c22fb1fa76e89e2658c841185'
ENGINE_SHA = '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777'
REC = dict(tests={}, status={}, labels={})
T0 = time.time()
PI = math.pi
I = E.INPUTS
MH_T, MT_EXP, SMT = I['Mh'], I['Mt'], I['sMt']
MPL = E.MPL_RED
S_MIN = 2.0 / PI
PHI_GRID = [0.02, 0.15, 0.3, 0.5, 0.7, 0.85, 0.98, 1.0]
N_GRID = [float(x) for x in np.linspace(0.0, 3.0, 13)]
UPPER_ORIG = E.upper_start                 # stored before any rebinding
VARS = [('V1', dict(ps_gl=1)), ('V2a', dict(match_c=1.0 / 3.0)), ('V2b', dict(match_c=3.0)), ('V3', dict(v3=True)),
        ('V4', dict(sm_loops=3)), ('V5a', dict(alphas=0.1171)), ('V5b', dict(alphas=0.1189)),
        ('V6a', dict(dlam=+0.00030, dyt=+0.00050)), ('V6b', dict(dlam=-0.00030, dyt=-0.00050)), ('V7', dict(v7=True))]


def say(*a):
    print(*a, flush=True)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def startup():
    data = PROTO.read_bytes()
    h = hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest()
    say('protocol', PROTO.name)
    say('frozen_prefix_sha256 =', h)
    if h != EXPECTED_SHA:
        say('ABORT: frozen prefix hash differs from', EXPECTED_SHA)
        sys.exit(2)
    say('frozen_prefix_check = PASS')
    es = sha_file(HERE / 'pt_engine.py')
    say('pt_engine.py sha256 = %s -> %s' % (es, 'PASS' if es == ENGINE_SHA else 'FAIL'))
    if es != ENGINE_SHA:
        sys.exit(3)
    say('source_sha256 hfh_run.py =', sha_file(__file__))
    import scipy
    say('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__)


def guarded(name):
    def deco(fn):
        def run():
            say('\n' + '=' * 100 + '\n' + name + '\n' + '=' * 100)
            try:
                ok = fn()
                REC['status'][name] = ok if isinstance(ok, str) else ('PASS' if ok else 'FAIL')
            except Exception:
                say(traceback.format_exc())
                REC['status'][name] = 'INCONCLUSIVE (crash)'
                ok = None
            say('-> %s: %s' % (name, REC['status'][name]))
            return ok
        run.__name__ = fn.__name__
        return run
    return deco


def check(label, cond, detail=''):
    say('  [%s] %s   %s' % ('PASS' if cond else 'FAIL', label, detail))
    return bool(cond)


# ----------------------------------------------------------------------------------------------------------------
# the hybrid start (rebound E.upper_start). cfg['_mode']:
#   'a'     primary, x = (tR, u, aL): gR = gL, 1/g4^2 = S + Mbar^2/(6 Lambda^2); S = cfg['_S'] (None: S = aL/4pi, K_L = 0)
#   'b'     variant, x = (tR, u, a4): 1/gL^2 = 1/gR^2 = S + Mbar^2/(4 Lambda^2)
#   'bcap'  variant at Lambda = Mbar: x = (tR, S, a4) (slot 2 carries S)
#   'free'  K1: x = (tR, a4, aL), Lambda = cfg['_L'] fixed, g_S from cfg['_S']
# ----------------------------------------------------------------------------------------------------------------
def spectral_bc(gS, n):
    yt = 2.0 * gS / math.sqrt(3.0 + n)
    return [yt, math.sqrt(n) * yt, 2.0 * gS, 4.0 * gS * gS * (3.0 + n * n) / (3.0 + n) ** 2,
            8.0 * gS * gS * n / (3.0 + n), 8.0 * gS * gS]


def couplings_at_start(x, cfg):
    mode = cfg['_mode']
    tR = x[0]
    if mode == 'a':
        tL = tR + x[1]; L = math.exp(tL)
        gL = math.sqrt(4 * PI / x[2])
        S = x[2] / (4 * PI) if cfg['_S'] is None else cfg['_S']
        g4 = 1.0 / math.sqrt(S + MPL ** 2 / (6 * L * L))
        return tL, g4, gL, gL, S
    if mode == 'b':
        tL = tR + x[1]; L = math.exp(tL)
        g4 = math.sqrt(4 * PI / x[2]); S = cfg['_S']
        gL = 1.0 / math.sqrt(S + MPL ** 2 / (4 * L * L))
        return tL, g4, gL, gL, S
    if mode == 'bcap':
        tL = math.log(MPL); S = x[1]
        g4 = math.sqrt(4 * PI / x[2]); gL = 1.0 / math.sqrt(S + 0.25)
        return tL, g4, gL, gL, S
    if mode == 'free':
        tL = math.log(cfg['_L'])
        g4 = math.sqrt(4 * PI / x[1]); gL = math.sqrt(4 * PI / x[2])
        return tL, g4, gL, gL, cfg['_S']
    raise ValueError(mode)


def hyb_upper_start(x, n, cfg):
    tL, g4, gL, gR, S = couplings_at_start(x, cfg)
    return tL, [g4, gL, gR] + spectral_bc(1.0 / math.sqrt(S), n), None


def eval_point(n, cfg, guess, full=False):
    """E.evaluate with the rebound start; adds the hybrid quantities."""
    r = E.evaluate(n, cfg, guess, full=full)
    x = r['x']
    tL, g4, gL, gR, S = couplings_at_start(x, cfg)
    L = math.exp(tL)
    K4, KL = 1 / g4 ** 2 - S, 1 / gL ** 2 - S
    a = math.sqrt(6 * K4) / MPL if K4 > 0 else float('nan')
    b = math.sqrt(4 * KL) / MPL if KL > 0 else (0.0 if abs(KL) < 1e-12 else float('nan'))
    r.update(dict(S=S, gS=1 / math.sqrt(S), g4L=g4, gLL=gL, Lambda_h=L, K4=K4, KL=KL, a=a, b=b,
                  ratio_ab=(a / b) if b and b == b and b > 0 else float('inf')))
    return r


def fit_n(cfg, guess, log=True):
    rows = []
    g = guess
    for n in N_GRID:
        try:
            r = eval_point(n, cfg, g)
            g = r['x']; rows.append(r)
            if log:
                say('      n %.3f: Lambda %.4e m_R %.4e g_S %.4f (g4, gL)(L) = (%.4f, %.4f) M_h %.3f M_t %.3f'
                    % (n, r['Lambda_h'], r['mR'], r['gS'], r['g4L'], r['gLL'], r['Mh'], r['Mt']))
        except Exception as ex:
            say('      n %.3f: failed (%s)' % (n, str(ex)[:140]))
    roots = []
    for i in range(len(rows) - 1):
        f0, f1 = rows[i]['Mh'] - MH_T, rows[i + 1]['Mh'] - MH_T
        if f0 * f1 < 0:
            cache = {'x': rows[i]['x']}
            def fun(n):
                r = eval_point(n, cfg, cache['x'])
                cache['x'] = r['x']
                return r['Mh'] - MH_T
            ns = brentq(fun, rows[i]['n'], rows[i + 1]['n'], xtol=1e-9)
            roots.append(eval_point(ns, cfg, cache['x'], full=True))
    return roots, rows


def cfg_for(mode, S, **kw):
    cfg = E.default_cfg(**kw)
    cfg['_mode'] = mode; cfg['_S'] = S
    return cfg


# ----------------------------------------------------------------------------------------------------------------
@guarded('K0 control: test A central fit on the unmodified engine path')
def K0():
    E.upper_start = UPPER_ORIG
    cfg = E.default_cfg()
    ra = E.evaluate(1.90, cfg)
    roots, _ = E.fit_n(cfg, bracket=(1.90, 2.05, ra['x']))
    C = roots[0]
    REC['tests']['K0'] = dict(n=C['n'], Mt=C['Mt'], Mh=C['Mh'], x=list(C['x']), Lambda=C['Lambda'], mR=C['mR'], g=C['g'])
    return check('test A central reproduced: n* = 1.9785, M_t = 181.74 GeV (to 0.01)', abs(C['n'] - 1.9785) < 5e-4
                 and abs(C['Mt'] - 181.74) < 0.01, 'n* %.6f, M_t %.4f, M_h %.4f, Lambda %.4e, m_R %.4e, g %.6f'
                 % (C['n'], C['Mt'], C['Mh'], C['Lambda'], C['mR'], C['g']))


@guarded('K1 the new start code with the tie released reproduces test A')
def K1():
    k0 = REC['tests']['K0']
    E.upper_start = hyb_upper_start
    gA = k0['g']
    cfg = cfg_for('free', 1.0 / gA ** 2)
    cfg['_L'] = k0['Lambda']
    aA = 4 * PI / gA ** 2
    guess = np.array([math.log(k0['mR']) + 0.01, aA * 1.01, aA * 0.99])
    r = E.evaluate(k0['n'], cfg, guess)
    x = r['x']
    g4, gL = math.sqrt(4 * PI / x[1]), math.sqrt(4 * PI / x[2])
    dg = max(abs(g4 - gA), abs(gL - gA)); dm = abs(math.exp(x[0]) / k0['mR'] - 1)
    dM = max(abs(r['Mt'] - k0['Mt']), abs(r['Mh'] - k0['Mh']))
    REC['tests']['K1'] = dict(g4=g4, gL=gL, mR=math.exp(x[0]), Mt=r['Mt'], Mh=r['Mh'], dg=dg, dm=dm, dM=dM)
    return check('fit (ln m_R, 4pi/g4^2, 4pi/gL^2) at Lambda_A, g_S = g_A: g4 = gL = g_A (1e-9), m_R (1e-9), M_t, M_h (1e-6)',
                 dg < 1e-9 and dm < 1e-9 and dM < 1e-6, 'g4 %.12f gL %.12f (g_A %.12f), m_R dev %.1e, M dev %.1e GeV'
                 % (g4, gL, gA, dm, dM))


def find_Smax_a(n=2.0):
    cfg = cfg_for('a', None)
    guess = np.array([math.log(2.8e13), math.log(1.2e18 / 2.8e13), 4 * PI / 0.513 ** 2])
    r = eval_point(n, cfg, guess)
    return r['S'], r


def find_Smax_b(n=2.0):
    cfg = cfg_for('bcap', None)
    guess = np.array([math.log(2.8e13), 3.5, 4 * PI / 0.47 ** 2])
    r = E.evaluate(n, cfg, guess)
    return r['x'][1], r


@guarded('H-T the top-Higgs relation over the phi grid (cutoffs 1/a and 1/b, Lambda <= Mbar)')
def HT():
    E.upper_start = hyb_upper_start
    table = {}
    Smax_a, ra = find_Smax_a()
    Smax_b, rb = find_Smax_b()
    say('    S_min = %.6f; S_max (1/a, K_L = 0, n = 2) = %.6f at Lambda = %.4e; S_max^b (Lambda = Mbar, n = 2) = %.6f'
        % (S_MIN, Smax_a, ra['Lambda_h'], Smax_b))
    REC['tests']['Smax'] = dict(a=Smax_a, Lambda_a=ra['Lambda_h'], b=Smax_b)
    k2 = []; k3 = []
    for cut, Smax, mode in (('a', Smax_a, 'a'), ('b', Smax_b, 'b')):
        table[cut] = []
        guess = None
        for phi in PHI_GRID:
            S = S_MIN + phi * (Smax - S_MIN)
            if cut == 'a' and phi == 1.0:
                cfg = cfg_for('a', None)                       # K_L = 0 exactly at every n
            elif cut == 'b' and phi == 1.0:
                cfg = cfg_for('b', Smax_b)
            else:
                cfg = cfg_for(mode, S)
            if guess is None:
                if cut == 'a':
                    guess = np.array([math.log(2.8e13), math.log(5.5e17 / 2.8e13), 4 * PI / 0.52 ** 2])
                else:
                    guess = np.array([math.log(2.8e13), math.log(7e17 / 2.8e13), 4 * PI / 0.48 ** 2])
            say('    cutoff 1/%s, phi = %.2f, S = %s' % (cut, phi, ('%.6f' % S) if cfg['_S'] is not None else '1/gL^2 (K_L = 0)'))
            try:
                roots, rows = fit_n(cfg, guess)
                if rows:
                    guess = rows[len(rows) // 2]['x']
                for r in roots:
                    # K2: tie residual and ordering; K3 at phi = 1 primary
                    tr = E.down_run(r['x'], r['n'], cfg, dense=True)      # run 2: dense output needed by ps_state
                    y = E.ps_state(tr, math.log(r['Lambda_h']))[0]
                    g4t, gLt = float(y[0]), float(y[1])
                    K4t, KLt = 1 / g4t ** 2 - r['S'], 1 / gLt ** 2 - r['S']
                    tie = (r['Lambda_h'] * math.sqrt(6 * K4t) / MPL - 1) if cut == 'a' else \
                        (r['Lambda_h'] * math.sqrt(4 * KLt) / MPL - 1)
                    k2.append(dict(cut=cut, phi=phi, tie=tie, gS=r['gS'], gmax=max(g4t, gLt)))
                    if cut == 'a' and phi == 1.0:
                        k3.append(KLt)
                    say('    -> n* = %.5f: M_t = %.3f GeV (M_h %.4f), Lambda %.4e, m_R %.4e, g_S %.4f, a/b %.4f %s, '
                        'm_nu3 %.4f eV, perturbative %s, bounded %s, tie %.1e'
                        % (r['n'], r['Mt'], r['Mh'], r['Lambda_h'], r['mR'], r['gS'], r['ratio_ab'],
                           '(< sqrt(5/3))' if r['ratio_ab'] < math.sqrt(5 / 3) else '', r['neutrino']['m_nu3_min_eV'],
                           r['perturbative'], r['PS_bounded'], tie))
                if not roots:
                    say('    -> no n* in [0, 3]' + ((' (M_h range %.2f .. %.2f)' % (min(q['Mh'] for q in rows),
                                                                             max(q['Mh'] for q in rows))) if rows else ''))
                table[cut].append(dict(phi=phi, S=S if cfg['_S'] is not None else None,
                                       roots=[{k: v for k, v in r.items() if k not in ('traj',)} for r in roots],
                                       scan=[dict(n=q['n'], Mh=q['Mh'], Mt=q['Mt'], Lambda=q['Lambda_h'], gS=q['gS'])
                                             for q in rows]))
            except Exception as ex:
                say('    phi %.2f failed: %s' % (phi, ex))
                table[cut].append(dict(phi=phi, error=str(ex)))
    k2ok = all(abs(d['tie']) < 1e-10 and d['gS'] >= d['gmax'] - 1e-12 for d in k2) if k2 else True
    k3ok = all(abs(v) < 1e-10 for v in k3) if k3 else True
    check('K2: tie residual < 1e-10 and g_S >= max g_i at every solution', k2ok,
          'max |tie| %.1e' % (max(abs(d['tie']) for d in k2) if k2 else 0.0))
    check('K3: K_L = 0 at phi = 1 (primary)', k3ok, str(['%.1e' % v for v in k3]))
    REC['tests']['K2'] = k2; REC['tests']['K3'] = k3
    REC['tests']['HT'] = table
    # refinement in phi on sign changes of M_t - 172.57 between adjacent points with n*
    refined = []
    for cut in table:
        pts = [(row['phi'], row['roots'][0]) for row in table[cut] if row.get('roots')]
        for (p0, r0), (p1, r1) in zip(pts, pts[1:]):
            if (r0['Mt'] - MT_EXP) * (r1['Mt'] - MT_EXP) < 0:
                refined.append((cut, p0, p1))
    say('    sign changes of M_t - 172.57 between adjacent grid points: %s' % (refined or 'none'))
    REC['tests']['refine'] = refined
    for cut in table:
        pts = [(row['phi'], row['roots'][0]['Mt']) for row in table[cut] if row.get('roots')]
        mono = all(b[1] < a[1] for a, b in zip(pts, pts[1:])) if len(pts) > 1 else None
        edge = min((row['phi'] for row in table[cut] if row.get('roots')), default=None)
        say('    cutoff 1/%s: M_t(phi) %s; decreasing in phi: %s; smallest phi with n*: %s'
            % (cut, ['%.2f: %.3f' % p for p in pts], mono, edge))
    return k2ok and k3ok


@guarded('Delta_th (V1-V7 at the best point of each cutoff) and the labels')
def labels():
    table = REC['tests']['HT']
    per_cut = {}
    for cut in table:
        pts = [(row['phi'], r) for row in table[cut] for r in row.get('roots', [])]
        if pts:
            per_cut[cut] = min(pts, key=lambda p: abs(p[1]['Mt'] - MT_EXP))
    if not per_cut:
        REC['labels'].update({'H-T': 'FAIL', 'H-N': 'n/a', 'overall': 'DEAD'})
        say('    no grid point has n* in [0, 3]: H-T FAIL')
        return True
    Smax = REC['tests']['Smax']
    res = {}
    for cut, (phi, best) in per_cut.items():
        say('    best point, cutoff 1/%s: phi = %.2f, n* = %.5f, M_t = %.3f GeV, m_nu3 = %.4f eV'
            % (cut, phi, best['n'], best['Mt'], best['neutrino']['m_nu3_min_eV']))
        shifts, mnus = {}, {}
        for vlab, kw in VARS:
            if cut == 'a':
                cfg = cfg_for('a', None if phi == 1.0 else S_MIN + phi * (Smax['a'] - S_MIN), **kw)
            else:
                cfg = cfg_for('b', S_MIN + phi * (Smax['b'] - S_MIN), **kw)
            try:
                lo, hi = max(0.0, best['n'] - 0.3), min(3.0, best['n'] + 0.3)
                ra = eval_point(lo, cfg, np.array(best['x'])); rb = eval_point(hi, cfg, ra['x'])
                if (ra['Mh'] - MH_T) * (rb['Mh'] - MH_T) < 0:
                    cache = {'x': ra['x']}
                    def fun(n):
                        r = eval_point(n, cfg, cache['x'])
                        cache['x'] = r['x']
                        return r['Mh'] - MH_T
                    ns = brentq(fun, lo, hi, xtol=1e-9)
                    rv = eval_point(ns, cfg, cache['x'], full=True)
                    shifts[vlab] = rv['Mt'] - best['Mt']; mnus[vlab] = rv['neutrino']['m_nu3_min_eV']
                    say('      %-4s n* %.5f M_t %.3f (shift %+.3f) m_nu3 %.4f' % (vlab, ns, rv['Mt'], shifts[vlab], mnus[vlab]))
                else:
                    say('      %-4s no sign change near n*' % vlab)
            except Exception as ex:
                say('      %-4s failed: %s' % (vlab, str(ex)[:140]))
        dth = max([abs(v) for v in shifts.values()] + [0.0])
        res[cut] = dict(phi=phi, n=best['n'], Mt=best['Mt'], dth=dth, bound=2 * SMT + dth, dev=abs(best['Mt'] - MT_EXP),
                        mnu=best['neutrino']['m_nu3_min_eV'], shifts=shifts, mnus=mnus)
    best_cut = min(res, key=lambda c: res[c]['dev'])
    B = res[best_cut]
    if B['dth'] > 5.0:
        ht = 'INCONCLUSIVE'
    else:
        ht = 'PASS' if any(res[c]['dev'] <= res[c]['bound'] for c in res) else 'FAIL'
    if B['mnu'] <= 0.20:
        hn = 'PASS'
    elif all(v > 0.20 for v in B['mnus'].values()) and len(B['mnus']) == len(VARS):
        hn = 'FAIL'
    else:
        hn = 'INCONCLUSIVE'
    overall = 'ALIVE' if (ht == 'PASS' and hn == 'PASS') else ('DEAD' if 'FAIL' in (ht, hn) else 'INCONCLUSIVE')
    for c in res:
        say('    cutoff 1/%s: Delta_th = %.3f GeV, bound = %.3f GeV, |M_t - 172.57| = %.3f GeV' % (c, res[c]['dth'],
                                                                                          res[c]['bound'], res[c]['dev']))
    say('    -> H-T %s; H-N %s (m_nu3^min %.4f eV at the H-T-best point); overall %s' % (ht, hn, B['mnu'], overall))
    REC['labels'].update({'H-T': ht, 'H-N': hn, 'overall': overall})
    REC['tests']['labels'] = res
    return True


if __name__ == '__main__':
    startup()
    for part in (K0, K1, HT, labels):
        part()
    say('\n' + '=' * 100 + '\nVERDICT\n' + '=' * 100)
    for k, v in REC['status'].items():
        say('  %-100s %s' % (k, v))
    for k, v in REC['labels'].items():
        say('  label %-10s %s' % (k, v))
    REC['seconds'] = round(time.time() - T0, 1)
    E.save_json('hfh_run.json', REC)
    say('record written: hfh_run.json; %.0f s' % (time.time() - T0))
