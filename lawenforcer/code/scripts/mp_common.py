"""mp_common.py -- shared code for the frozen test M, RESULTS_2026-09-25_mpp_parity_top_mass.md (frozen at creation on
25 Sep 2026, prefix sha256 b0f5356e...ba3f).

Every script that imports this module calls startup(__file__) first. It recomputes the sha256 of the frozen prefix,
prints it and aborts on mismatch; it also checks the engine (726a5fa3...) and pl_common (d3e794ce...) hashes (K-M0).

IMPORTED CODE (protocol rule 3).
- pt_engine.py and pl_common.py unchanged; pl_common's run-time rebinding E.upper_start = pl_upper_start is in force
  (it is how the Planck-scale protocol's Q driver starts the downward run at k_tr). Neither startup() is called.
- jl_common.py unchanged, for swap_content only (the run-time replacement of E.CONTENTS['composite'] by a copy with
  another scalar list, restored afterwards); its startup() is not called.

THE FIT (protocol section 1). For a content and a variant, n is fitted to M_h = 125.20 GeV by the bracket search of
the sibling check (pl_Q_nfit_check.py: [1.30, 1.65] widened by 0.15 up to six times), then, if needed, a grid
n = 0.25, 0.5, ..., 4.0; brentq with xtol 1e-6. Each evaluation is pl_common.solve_Q (Q's six conditions with M_t
self-consistency). Consistency (a)-(d) of protocol 1.1 is evaluated at n*.
"""
import sys, pathlib, hashlib, math, json, time
HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import jl_common as J                      # imports pt_engine (E) and pl_common (PLC) unchanged
import numpy as np
import scipy
from scipy.optimize import brentq

E, C = J.E, J.PLC
I = E.INPUTS
ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-25_mpp_parity_top_mass.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = 'b0f5356e117fc6dd175f61d63c27e41807f705c92892837dbe34b01e61edba3f'
ENGINE_SHA = '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777'
PLC_SHA = 'd3e794ce46bf3b920f6d3d2dbb8b891ccca57f5fdb1ef1b2c3b527a592e27c3e'
RT4PI = math.sqrt(4 * math.pi)
MH_T = I['Mh']                             # 125.20
MT_EXP, SMT = I['Mt'], I['sMt']            # 172.57, 0.29

SC_COMPOSITE = J.SC_COMPOSITE
SC_LRT = J.SC_COMPOSITE + [('4', '2', '1', 1), ('1', '1', '3', 0.5), ('1', '3', '1', 0.5)]
SC_LR0 = J.SC_LR0
SC_LR = J.SC_LR
CONTENTS = dict(composite=SC_COMPOSITE, LRT=SC_LRT, LR0=SC_LR0, LR=SC_LR)


def protocol_hash():
    data = PROTO.read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def startup(script_file):
    h = protocol_hash()
    print('protocol', PROTO.name, flush=True)
    print('frozen_prefix_sha256 =', h, flush=True)
    if h != EXPECTED_SHA:
        print('ABORT: frozen prefix hash differs from', EXPECTED_SHA, flush=True)
        sys.exit(2)
    print('frozen_prefix_check = PASS', flush=True)
    ok = True
    for (lab, f, exp) in (('engine', E.__file__, ENGINE_SHA), ('pl_common', C.__file__, PLC_SHA)):
        s = sha_file(f)
        print('%s_sha256 = %s -> %s' % (lab, s, 'PASS' if s == exp else 'FAIL'), flush=True)
        ok = ok and s == exp
    if not ok:
        sys.exit(3)
    for f in (script_file, __file__, J.__file__):
        p = pathlib.Path(f).resolve()
        print('source_sha256', p.name, '=', sha_file(p), flush=True)
    print('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__, flush=True)


def save_json(name, obj):
    (RESULTS / name).write_text(json.dumps(obj, indent=1, default=E.json_default), encoding='utf-8')


# ----------------------------------------------------------------------------------------------------------------
# starting guesses
# ----------------------------------------------------------------------------------------------------------------
def sibling_guess():
    """The solved composite n = 1.5 point of the frozen Q run (results/pl_Q_run.json)."""
    qj = json.loads((RESULTS / 'pl_Q_run.json').read_text(encoding='utf-8'))
    s = qj['S1']['scan']['1.5']
    return np.array(s['u'], float), float(s['Mt'])


def content_guess(content, log=print):
    """A guess for u = (ln m_R, ln(Lambda/m_R), 1/alpha_U, y_t, y_nu, f at Lambda) for another content: the gauge part
    from the engine's gauge fit with that content (spectral Yukawas at n = 1.5; the two-loop gauge running depends on
    the Yukawas only weakly), the Yukawa part from the sibling's n = 1.5 solution."""
    u15, Mt15 = sibling_guess()
    if content == 'composite':
        return u15, Mt15
    with J.swap_content(CONTENTS[content]):
        x, _ = E.gauge_fit(1.5, E.default_cfg())
    u = np.array([x[0], x[1], x[2], u15[3], u15[4], u15[5]], float)
    log('  guess for %s: m_R = %.4e, Lambda = %.4e, g = %.5f (engine gauge fit), Yukawas from the sibling'
        % (content, math.exp(x[0]), math.exp(x[0] + x[1]), math.sqrt(4 * math.pi / x[2])))
    return u, Mt15


# ----------------------------------------------------------------------------------------------------------------
# the Q solve at fixed n, and the n* fit
# ----------------------------------------------------------------------------------------------------------------
def q_at(n, kw, state, fallback):
    c = C.cfg_pl(n_target=float(n), **kw)
    c['Mt_in'] = state['Mt']
    s = C.solve_Q(c, state['u'])
    if not s['ok']:
        s = C.solve_Q(c, fallback[0]) if fallback is not None else s
    if not s['ok']:
        raise RuntimeError('no Q solution at n = %.6f (%s)' % (n, s['message']))
    state['u'], state['Mt'], state['s'] = s['u'], s['point']['Mt'], s
    return s


def consistency(s, kw):
    """Protocol 1.1 (a)-(d) at a solved point."""
    pt = s['point']; d = pt['diag']; tr = pt['tr']
    f_k = pt['y_ktr'][5]
    if tr.v3 is not None:
        f_def = tr.v3.get('f_used', float('nan')); f_where = 'M_N (W4)'
        ts = tr.v3.get('t_s')
        try:
            lam_s_rm = float(E.ps_state(tr, ts + 1e-7)[0][8])
        except Exception:
            lam_s_rm = float('nan')
        rm_where = 'M_s (W4)'
    else:
        f_def = pt['y_mR'][5]; f_where = 'm_R'
        lam_s_rm = float(tr.yps_m[8]); rm_where = 'matching scale'
    a = bool(s['ok']) and (0.0 < f_k < RT4PI) and (0.0 < f_def < RT4PI)
    b = bool(d['perturbative'])
    cc = d['PS_min_lam_h'] >= -1e-12
    dd = bool(np.isfinite(lam_s_rm) and lam_s_rm > 0.0)
    return dict(a=a, b=b, c=cc, d=dd, consistent=bool(a and b and cc and dd), f_ktr=f_k, f_defined=f_def,
                f_where=f_where, lam_s_removal=lam_s_rm, lam_s_where=rm_where, PS_min_lam_h=d['PS_min_lam_h'],
                PS_min_lam_s=d['PS_min_lam_s'], PS_bounded=bool(d['PS_bounded']),
                SM_zero_crossings_GeV=d['SM_lambda_zero_crossings_GeV'])


def summarize(s, nstar, label, kw, log):
    pt = s['point']; d = pt['diag']; tr = pt['tr']
    cons = consistency(s, kw)
    yk, yR = pt['y_ktr'], pt['y_mR']
    nk = yk[4] ** 2 / yk[3] ** 2
    gw = 0.5 * (yk[1] + yk[2])
    mpp_ident = gw * (3.0 / (6.0 + 2.0 * nk * nk)) ** 0.25
    out = dict(label=label, kw={k: v for k, v in kw.items()}, n=nstar, Mh=pt['Mh'], Mt=pt['Mt'], mR=pt['mR'],
               Lambda=pt['Lambda'], g=pt['g'], y_ktr=yk, y_mR=yR, yps_m=list(tr.yps_m), lam_match=float(tr.lam_match),
               M_N=d['neutrino']['M_N'], mnu=pt['mnu'], betacond=pt['betacond'], n_k=nk,
               gLgR_ktr=(yk[1], yk[2]), yt_ktr_mpp_identity=mpp_ident, consistency=cons, spectrum=d.get('spectrum'),
               Mt_iterations=s.get('Mt_iterations'))
    log('%-10s n* = %.5f  M_h = %.4f  M_t = %.4f GeV  m_R = %.4e  Lambda = %.4e  g = %.5f  f(%s) = %.4f  '
        'lam_s(%s) = %+.4f  lam(m_R) = %+.5f  |gL-gR|(k_tr) = %.1e  consistent %s (a %s b %s c %s d %s)'
        % (label, nstar, pt['Mh'], pt['Mt'], pt['mR'], pt['Lambda'], pt['g'], cons['f_where'], cons['f_defined'],
           cons['lam_s_where'], cons['lam_s_removal'], tr.lam_match, abs(yk[1] - yk[2]), cons['consistent'],
           cons['a'], cons['b'], cons['c'], cons['d']))
    return out


def fit(content, kw, label, log=print, guess=None):
    """n* with M_h(n*) = 125.20 GeV for a content and a variant (protocol section 1). Returns a summary dict, or a dict
    with 'error' if no n* exists in [0.25, 4.0]."""
    with J.swap_content(CONTENTS[content]):
        u0, Mt0 = guess if guess is not None else content_guess(content, log)
        state = dict(u=np.array(u0, float), Mt=Mt0, s=None)
        fallback = (np.array(u0, float), Mt0)
        cache = {}
        def h(n):
            n = float(n)
            if n not in cache:
                cache[n] = q_at(n, kw, state, fallback)['point']['Mh'] - MH_T
            return cache[n]
        br = None
        a, b = 1.30, 1.65
        try:
            ha, hb = h(a), h(b)
            k = 0
            while ha * hb > 0 and k < 6:
                a, b = a - 0.15, b + 0.15
                ha, hb = h(a), h(b)
                k += 1
            if ha * hb <= 0:
                br = (a, b)
        except Exception as ex:
            log('  %s: bracket search failed (%s); trying the grid' % (label, ex))
        if br is None:
            grid = [0.25 * k for k in range(1, 17)]
            vals = []
            for n in grid:
                try:
                    vals.append((n, h(n)))
                except Exception:
                    vals.append((n, float('nan')))
            fin = [(n, v) for (n, v) in vals if np.isfinite(v)]
            for (n1, v1), (n2, v2) in zip(fin[:-1], fin[1:]):
                if v1 * v2 <= 0:
                    br = (n1, n2)
                    break
            if br is None:
                log('%-10s NO FIT: M_h - 125.20 has no sign change on the grid; values %s'
                    % (label, [(n, round(v, 3)) for (n, v) in vals]))
                return dict(label=label, kw=kw, error='no n* in [0.25, 4.0]', grid=vals)
        nstar = brentq(h, br[0], br[1], xtol=1e-6)
        s = q_at(nstar, kw, state, fallback)
        return summarize(s, nstar, label, kw, log)


def scan(content, ngrid, log=print, guess=None):
    rows = []
    with J.swap_content(CONTENTS[content]):
        u0, Mt0 = guess if guess is not None else content_guess(content, log)
        state = dict(u=np.array(u0, float), Mt=Mt0, s=None)
        for n in ngrid:
            try:
                s = q_at(n, {}, state, (np.array(u0, float), Mt0))
                pt = s['point']
                rows.append(dict(n=n, Mh=pt['Mh'], Mt=pt['Mt'], mR=pt['mR'], Lambda=pt['Lambda']))
                log('  scan %-9s n = %.2f  M_h = %.3f  M_t = %.3f GeV' % (content, n, pt['Mh'], pt['Mt']))
            except Exception as ex:
                rows.append(dict(n=n, error=str(ex)))
                log('  scan %-9s n = %.2f  no solution (%s)' % (content, n, ex))
    return rows
