"""Test MPP library (protocol working/MPP_PROTOCOL.txt s.2-3), on GL-W's glw_lib (read-only)."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '2'
import sys, math, json, pathlib, hashlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
GLM = HERE.parent
sys.path.insert(0, str(GLM / 'glw'))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import glw_lib as L

FROZEN = '80b26b6c5af951bda02fc8913c7ac2b65adc20bec61b8859249b90d66ab6abd9'
PROTO = GLM / 'working' / 'MPP_PROTOCOL.txt'
WIT = GLM / 'working' / 'MPP_FREEZE_WITNESS.txt'
MARKER = b'----- marker: everything above this line is frozen -----'
MPL = 2.435e18
MR = L.MR
BAND = (0.6 * MR, 1.7 * MR)
NEAR = (0.3 * MR, 3.4 * MR)
FGRID = list(np.logspace(-3, math.log10(math.sqrt(4 * math.pi)), 40))


def assert_frozen():
    b = PROTO.read_bytes()
    h = hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()
    assert h == FROZEN, 'MPP protocol prefix changed'
    assert FROZEN in WIT.read_text(encoding='utf-8')
    return h


def beta0_proj(W, su, t, mode='D5'):
    b = W.FB.beta(np.zeros(W.S.K), su.sol(t))
    if mode == 'D5':
        return float(b @ W.vD5)
    cN = W.S.cN if W.with_sigma else W.S.cN_RLP
    return float(b @ cN / (cN @ cN))


def up(W, f, pat, fit, Ltop=MPL):
    su, info = W.up(f, pat, fit, Ltop)
    return su, W.admissible(info, Ltop)


def roots(W, pat, fit, mode='D5', Ltop=MPL, log=print):
    tP = math.log(Ltop)
    vals = []
    for f in FGRID:
        su, ok = up(W, f, pat, fit, Ltop)
        if not ok:
            break
        vals.append((float(f), beta0_proj(W, su, tP, mode)))
    fadm = vals[-1][0] if vals else None
    out = []
    for (f1, b1), (f2, b2) in zip(vals, vals[1:]):
        if b1 == 0 or b1 * b2 < 0:
            g = lambda lf: beta0_proj(W, up(W, math.exp(lf), pat, fit, Ltop)[0], tP, mode)
            out.append(math.exp(brentq(g, math.log(f1), math.log(f2), xtol=1e-10)))
    log('  grid beta(f): ' + ' '.join('%.3g:%.3e' % v for v in vals) + '  f_adm %s' % fadm, flush=True)
    return out, fadm, vals


def down(W, su, Ltop=MPL, c0=None, mend=MR):
    c0 = np.zeros(W.S.K) if c0 is None else c0
    ts = np.linspace(math.log(Ltop), math.log(mend), 400)
    return solve_ivp(lambda t, c: W.FB.beta(c, su.sol(t)), (ts[0], ts[-1]), c0, method='RK45', rtol=1e-9,
                     atol=1e-13, t_eval=ts, dense_output=True)


def crossing(W, sd, su, tcut, tmin=None):
    """largest mu in [m_R, e^tcut] with lambda_D5 > 0 above and < 0 below (s.3). GW dict or None."""
    tmin = math.log(MR) if tmin is None else tmin
    lam = lambda t: float(sd.sol(t) @ W.vD5)
    ts = [tcut] + [t for t in sd.t if t < tcut - 1e-12 and t >= tmin - 1e-12]
    for a, b in zip(ts, ts[1:]):
        if lam(a) > 0 and lam(b) < 0:
            t_ = brentq(lam, b, a, xtol=1e-8)
            c = sd.sol(t_)
            g, fam = W.S.unpack(su.sol(t_))
            A, B, parts = W.S.cw_AB(c, g, fam)
            r = dict(method=1, mustar=math.exp(t_), A=A, B=B, c=c, g=g, t=t_)
            if B > 0:
                v = math.exp(t_ - A / (2 * B) - 0.25)
                r.update(v=v, MWR=W.mwr_at(v, g))
            return r
    return None


def word_band(M):
    if BAND[0] <= M <= BAND[1]:
        return 'LANDS-IN-WINDOW'
    if NEAR[0] <= M <= NEAR[1]:
        return 'NEAR-MISS'
    return 'MISS-BELOW' if M < BAND[0] else 'MISS-ABOVE'


def evaluate(W, f, pat, fit, Ltop=MPL, log=print, full_kp=False):
    """s.3 for one root; per-combo word by s.5 precedence."""
    su, ok = up(W, f, pat, fit, Ltop)
    sd = down(W, su, Ltop)
    tP = math.log(Ltop)
    rec = dict(f=f, admissible=ok)
    kp = []
    for k in (1, 2, 3, 4):
        c = sd.sol(tP - k / 2)
        ff = L.flat_first(W, c)
        kp.append(dict(k=k, minV=ff['minV'], flat_first=ff['flat_first'], D5=ff.get('D5_up_to_doublets'),
                       info=ff.get('info'), lamD5=float(c @ W.vD5), cnorm=float(np.linalg.norm(c))))
        log('   K-P k=%d minV %.3e flat_first %s lamD5 %.3e |c| %.3e' % (k, ff['minV'], ff['flat_first'],
            kp[-1]['lamD5'], kp[-1]['cnorm']), flush=True)
        if not ff['flat_first'] and not full_kp:
            break
    rec['KP'] = kp
    lamE = float(sd.sol(tP - 1) @ W.vD5)
    rec['lamD5_at_MPl_over_e'] = lamE
    r = crossing(W, sd, su, tP - 1) if lamE >= 0 else None
    if r is not None and r.get('MWR') is None:
        rec['m1_noB'] = dict(mustar=r['mustar'], B=r['B'])
        r = None
    if r is None:
        r2 = W.method2(sd, su, math.log(MR))
        r2['method'] = 'ext'
        r = r2 if r2.get('MWR') else None
    if r is not None:
        rec.update(method=r['method'], mustar=r.get('mustar', r.get('mu')), B=r['B'], v=r['v'], MWR=r['MWR'],
                   MWR_over_mR=r['MWR'] / MR, MPl_over_MWR=Ltop / r['MWR'])
    if any(not x['flat_first'] for x in kp):
        w = 'PLANCK-DEEPER'
    elif lamE < 0:
        w = 'PLANCK-VACUUM'
    elif r is None:
        w = 'NO-GW'
    else:
        ff = L.flat_first(W, r['c'])
        sm = W.sph_mins(r['c'])[0]
        rec.update(gw_flat_first=ff['flat_first'], gw_minV=ff['minV'], sph_min=sm)
        w = 'D5-FAILS' if (not ff['flat_first'] or sm < -1e-9) else word_band(r['MWR'])
    rec['word'] = w
    return rec
