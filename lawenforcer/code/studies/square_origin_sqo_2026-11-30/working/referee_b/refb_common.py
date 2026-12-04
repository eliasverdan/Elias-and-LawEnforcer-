"""Referee B of REPORT_SQO.txt s.6 (30 Nov 2026): shared helpers. Read-only imports of Test PM's pm_run (which patches
wr_lib.pdict / wr_lib.setting in this process only). Nothing outside working/referee_b/ is written.
Own code: the three-equation solve, the eigenvector check of the light state, the record reader."""
import sys, os, json, time, math, pathlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
SQO = HERE.parent                                     # .../square_origin_sqo_2026-11-30/working
NOTES = HERE.parents[2]
PMW = NOTES / 'start_map_pm_2026-11-30' / 'working'
sys.path.insert(0, str(PMW))
_argv = sys.argv[:]; sys.argv = sys.argv[:1]
import pm_run as PM                                   # noqa: E402 (read-only)
sys.argv = _argv
import numpy as np                                    # noqa: E402
from scipy.optimize import root                       # noqa: E402
W = PM.W
HE = W.HE; EN = W.EN; E4 = W.E4

SPEC = {'AF095': (1.0, 0.3, 0.9, 0.95, 1.0, 1.0), 'FS095': (1.0, 0.3, 0.9, 1.0, 1.0, 0.95),
        'AS095': (1.0, 0.3, 0.9, 1.0, 0.95, 1.0), 'HB': (1.0, 0.3, 0.9, 1.0, 1.0, 1.0)}


def mklog(name):
    lf = open(HERE / name, 'a', encoding='utf-8')

    def log(*a):
        s = time.strftime('%H:%M:%S', time.gmtime()) + ' ' + ' '.join(str(q) for q in a)
        print(s, flush=True); lf.write(s + '\n'); lf.flush()
    W.log = log; PM.log = log
    return log


def start(log):
    t0 = time.time()
    W.load_engine(); PM.CUR_LN = 1.0; W.setting()
    log(f'engine loaded [{time.time() - t0:.0f} s]; HE.LN {HE.LN} HE.LB {HE.LB:.10e} setting {HE.ST.fm} {HE.ST.pat}')
    log(f'E_TGT {W.E_TGT!r} MH_HB {W.MH_HB!r} X_HB {W.X_HB}')


def state():
    return dict(LN=float(HE.LN), LB=float(HE.LB), fm=float(HE.ST.fm), pat=str(HE.ST.pat))


def resid(spec, x4):
    """wr_lib.res4 at (a, y, s, t84): [y_fit - y, s_fit - s, RG, E_ud - E_Hb]."""
    r = W.res4(spec, x4)
    return None if r is None else [float(q) for q in r]


def light(spec, x4):
    """the engine's evaluation at the point: M4 parts, the engine's light_fit, and MY check that light_fit's h is
    the lowest eigenvector of M4 (overlap 1) and not that eigenvector with the up-down relative sign flipped."""
    HE.LN = float(spec[0]); HE.LB = W.LB_B
    fb = W.boundary(spec, x4)
    r = HE.evaluate(W.R, E4.c0_of(W.R, fb), fb['y'], fb['s'], want_gw=False)
    if not r['adm']:
        return None
    Mu = np.real(np.asarray(r['Mu'])); Md = np.real(np.asarray(r['Md'])); E = np.real(np.asarray(r['E']))
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], W.SIG)
    M4 = np.block([[Mu, E], [E.T, Md]])
    w, U = np.linalg.eigh(M4)
    h = np.asarray(lf['h'], float)
    ov = [float(abs(U[:, k] @ h)) for k in range(4)]
    hf = h.copy(); hf[2:] = -hf[2:]
    ovf = [float(abs(U[:, k] @ hf)) for k in range(4)]
    return dict(Mu=Mu.tolist(), Md=Md.tolist(), E=E.tolist(), E_imag=float(np.abs(np.imag(np.asarray(r['E']))).max()),
                eig=w.tolist(), U0=U[:, 0].tolist(), U1=U[:, 1].tolist(), h_fit=h.tolist(),
                overlap_h_with_eigvecs=ov, overlap_flipped_h_with_eigvecs=ovf,
                rayleigh_h=float(h @ M4 @ h), y_fit=float(lf['y']), s_fit=float(lf['s']), RG=float(lf['RG']),
                tb=float(lf['tb']), gap=float(lf['gap']), u=[float(q) for q in lf['u']], d=[float(q) for q in lf['d']],
                c_m=np.asarray(r['c_m'], float))


def solve3(spec, t84, x0):
    """own three-equation solve at fixed t84 (y_fit = y, s_fit = s, RG = 0), least-squares-free Newton via hybr."""
    sc = np.array([1.0, 100.0, 1.0])

    def f(x):
        r = W.res4(spec, (x[0], x[1], x[2], t84))
        return np.array([1e3] * 3) if r is None else r[:3] * sc
    sol = root(f, np.array(x0, float), method='hybr', options=dict(xtol=1e-13, factor=0.1))
    r = W.res4(spec, (sol.x[0], sol.x[1], sol.x[2], t84))
    ok = bool(r is not None and np.abs(r[:3]).max() <= 1e-10)
    return tuple(float(q) for q in sol.x), ok, (None if r is None else [float(q) for q in r]), int(sol.nfev)


def record(spec, x4, log, tag):
    """Test PM's record and flags at the point (wr_lib.record_flags, with (iv)), plus the pieces of M_h."""
    fb = W.boundary(spec, x4)
    t1 = time.time()
    rec, flags = W.record_flags(spec, fb)
    lo = rec.get('lowE') or {}
    mt = (rec.get('base') or {}).get('match') or {}
    dk = rec.get('dk1') or {}
    ivf = rec.get('iv_full') or {}
    out = dict(tag=tag, x4=[float(q) for q in x4], flags=flags, Mh_dK1=rec.get('Mh_dK1'), Mh=rec.get('Mh'),
               k=rec.get('MWR_over_mR'), iv_CW=ivf.get('CW'), iv_full=ivf, conv=rec.get('conv'),
               E=lo.get('E'), E_ud=(float(lo['E'][0][1]) if lo.get('E') else None), tb=lo.get('tb'),
               second_doublet=rec.get('second_doublet'), long_lived=rec.get('N3_longlived'),
               N3_selfcons=rec.get('N3_selfcons'), N3_window=rec.get('N3_window'),
               match={k: mt.get(k) for k in ('Lam_h', 'K', 'K_lamh2', 'lD', 'two_field', 'dl_mf', 'dl_1loop',
                                              'dl_1loop_spread', 'lam_mR', 'Mh')},
               dk1={k: dk.get(k) for k in ('dK1', 'dK1_over_K', 'spread', 'dl_cubic', 'lam_dK1', 'Mh_dK1')},
               yuk={k: (rec.get('yuk') or {}).get(k) for k in ('y_fit', 's_fit', 'dy', 'ds', 'RG', 'tb')},
               state=state(), sec=round(time.time() - t1, 1))
    log(f"{tag}: M_h(dK1) {out['Mh_dK1']} (without dK1 {out['Mh']}) k {out['k']} iv {out['iv_CW']} E_ud {out['E_ud']} "
        f"flags {flags} second doublet {out['second_doublet']} [{out['sec']} s]")
    return out


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def dump(name, obj):
    (HERE / name).write_text(json.dumps(clean(obj), indent=1, default=float), encoding='utf-8')
