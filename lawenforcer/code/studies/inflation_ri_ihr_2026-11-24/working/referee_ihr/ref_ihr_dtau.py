"""Referee IH-R: the d_tau terms of the RG-improved R-part at k = 1/2 and 2, with the improved scale's derivatives taken
from V1h at couplings near the improved scale tau* (ESTIMATE; follow-up to ref_ihr_partA.py, which held the couplings
at x_k for them).

The RG-improved potential's scale is tau(y) = tau*(y) + ln k, with V1h(y; tau*) = 0 at couplings c(tau*). Its
derivatives tau_s = -d_s V1h / d_tau V1h and tau_hh = -d_h^2 V1h / d_tau V1h are taken here on Check VC's subspace X at
Check RI's point (ld_dir.json 'ri': s0, m_t^2, Check LD's r1) with the couplings at the cached x = 0.814851 (k = 1's
point), which lies 0.013 e-folds from tau* at k = 1/2 and 0.042 at k = 2; mu* is re-solved from V1h = 0 there. The
R-part's explicit scale dependence L_tau, and the light multiplet, are taken at x_k (the couplings of the vacuum's
scale), as in ref_ihr_partA.py. Then dc = L_tau [tau_hh - (K/2B)_F tau_s / s].
Nothing is written to the cache (load_G only; a cache miss stops the script).
Usage (VC_CACHE set):  py -3.11 ref_ihr_dtau.py   Output: stdout; out_ref/ref_ihr_dtau.json
"""
import sys
sys.dont_write_bytecode = True
import json   # noqa: E402
import math   # noqa: E402
import os   # noqa: E402
import pathlib   # noqa: E402
import time   # noqa: E402

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
CK = W.parent
NOTES = CK.parent
LDW = NOTES / 'light_direction_ld_2026-11-23' / 'working'
if not os.environ.get('VC_CACHE'):
    raise SystemExit('VC_CACHE not set')
sys.path.insert(0, str(LDW))
t00 = time.time()
import numpy as np   # noqa: E402
from scipy.optimize import brentq   # noqa: E402
import ld_x as LX   # noqa: E402  (read-only)

VC = LX.VC
DIM = VC.DIM
DBL = list(range(2, DIM))
K64 = 1.0 / (64 * math.pi ** 2)
OUTF = HERE / 'out_ref' / 'ref_ihr_dtau.json'
X1 = 0.8148505887946293


def log(m):
    print(f'[{time.time() - t00:6.0f} s] {m}', flush=True)


def jload(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def cwsum(m2, c, mu2):
    m2 = np.asarray(m2, float)
    m2 = m2[np.abs(m2) > 1e-30]
    return float(np.sum(m2 * m2 * (np.log(np.abs(m2) / mu2) - c)))


def V1h(sub, y, mu2):
    sp = sub._spectra(y, 'H', False)
    v = cwsum(sp['ws'], 1.5, mu2) + 3.0 * cwsum(sp['wv'], 5.0 / 6.0, mu2)
    for wf, _ in sp['fl']:
        v += -2.0 * cwsum(wf, 1.5, mu2)
    return K64 * v


def Lc(sub, y, mu2):
    sp = sub._spectra(y, 'H', False)
    wv = sp['wv']
    k = np.abs(wv) > 1e-30
    v = float(np.sum(wv[k] * (np.log(np.abs(wv[k]) / mu2) - 2.0 / 3.0)))
    for wf, _ in sp['fl']:
        kf = np.abs(wf) > 1e-30
        v -= float(np.sum(wf[kf] * (np.log(np.abs(wf[kf]) / mu2) - 1.0))) / 3.0
    return K64 * v


def hess_fd(f, y, idx, e):
    n = len(idx)
    M = np.zeros((n, n))
    f0 = f(y)
    for i, a in enumerate(idx):
        yp = y.copy(); yp[a] += e
        ym = y.copy(); ym[a] -= e
        M[i, i] = (f(yp) - 2.0 * f0 + f(ym)) / (e * e)
    for i, a in enumerate(idx):
        for j in range(i + 1, n):
            b = idx[j]
            acc = 0.0
            for sa, sb, w in ((1, 1, 1.0), (1, -1, -1.0), (-1, 1, -1.0), (-1, -1, 1.0)):
                yy = y.copy(); yy[a] += sa * e; yy[b] += sb * e
                acc += w * f(yy)
            M[i, j] = M[j, i] = acc / (4.0 * e * e)
    return M


def hess_rich(f, y, idx, e=2e-3):
    return (4.0 * hess_fd(f, y, idx, e) - hess_fd(f, y, idx, 2 * e)) / 3.0


def d1(f, y, a, e=1e-3):
    def d(ee):
        yp = y.copy(); yp[a] += ee
        ym = y.copy(); ym[a] -= ee
        return (f(yp) - f(ym)) / (2.0 * ee)
    return (4.0 * d(e) - d(2 * e)) / 3.0


def make_sub(x, s0, mt2):
    c = np.asarray(VC.RC.couplings(math.log(x))[0], float)
    G, src = LX.load_G(x, c, log=log)
    if G is None:
        raise SystemExit(f'cache miss at x = {x}; refusing to build')
    return LX.LDSub(x, s0, mt2, G=G, G_source=src, log=log), G, src


LDD = jload(LDW / 'out' / 'ld_dir.json')['ri']
out = dict(setup_sec=round(time.time() - t00, 1), k={})
# the k = 1 couplings, once
p1 = LDD['1']
sub1, G1, src1 = make_sub(X1, float(p1['s0']), float(p1['mt2']))
for k in ('1', '0.5', '2'):
    p = LDD[k]
    F = jload(LDW / 'out' / f'ld_ri_k{k}.json')['F']
    K2B_F = F['K'] / (2 * F['B'])
    x = float(p['x']); s0 = float(p['s0']); mt2 = float(p['mt2']); kk = float(k)
    r1 = np.asarray(p['r1'], float)
    y = np.zeros(DIM); y[0] = s0
    # light multiplet and L_tau at x_k (the vacuum's couplings)
    if k == '1':
        subk = sub1
    else:
        subk, Gk, srck = make_sub(x, s0, mt2)
    subk.mt2 = mt2
    subk.set_dir(r1)
    f0 = lambda yy: subk.V0(yy) + V1h(subk, yy, subk.mu2)
    w, U = np.linalg.eigh(hess_rich(f0, y, DBL))
    U4 = U[:, :4]
    eps = 1e-3
    Ltau = (Lc(subk, y, subk.mu2 * math.exp(2 * eps)) - Lc(subk, y, subk.mu2 * math.exp(-2 * eps))) / (2 * eps)
    # tau* derivatives with the couplings at x = 0.814851
    sub1.mt2 = mt2
    sub1.set_dir(r1)
    g = lambda lm: V1h(sub1, y, math.exp(2 * lm))
    lm0 = math.log(x / kk)
    lst = brentq(g, lm0 - 0.3, lm0 + 0.3, xtol=1e-12)
    mu2s = math.exp(2 * lst)
    Ft = (V1h(sub1, y, mu2s * math.exp(2 * eps)) - V1h(sub1, y, mu2s * math.exp(-2 * eps))) / (2 * eps)
    fs = lambda yy: V1h(sub1, yy, mu2s)
    Fs = d1(fs, y, 0)
    Hh = U4.T @ hess_rich(fs, y, DBL) @ U4
    Fhh_lv = np.linalg.eigvalsh(0.5 * (Hh + Hh.T))
    Fhh = float(np.mean(Fhh_lv))
    tau_s = -Fs / Ft; tau_hh = -Fhh / Ft
    dc = Ltau * (tau_hh - K2B_F * tau_s / s0)
    kap = p.get('kappa', {})
    ent = dict(k=kk, x_k=x, s0=s0, mt2=mt2, K2B_F=K2B_F, levels_xk=w[:6].tolist(), L_tau=Ltau, ln_mu_star=lst,
               mu_star=math.exp(lst), ld_tau_star=kap.get('tau_star'), F_tau=Ft, ld_dV1h_dtau=kap.get('dV1h_dtau_at_tau_star'),
               F_s=Fs, s_tau_s=s0 * tau_s, F_hh=Fhh, F_hh_levels=Fhh_lv.tolist(), tau_hh=tau_hh, dc_dtau=dc)
    out['k'][k] = ent
    log(f'k = {k}: mu* (V1h = 0 at couplings x = 0.814851) {math.exp(lst):.5f} (Check LD tau* -> x* '
        f'{math.exp(kap["tau_star"]) if kap.get("tau_star") is not None else float("nan"):.5f}); dV1h/dtau {Ft:+.4f} '
        f'(LD, running couplings: {kap.get("dV1h_dtau_at_tau_star")}); s tau_s {s0 * tau_s:+.4f}; tau_hh {tau_hh:+.5f} '
        f'(F_hh levels {Fhh_lv.min():+.5f} .. {Fhh_lv.max():+.5f}); L_tau {Ltau:+.5f}; dc {dc:+.6f} (F K/2B {K2B_F:.5f})')
    OUTF.write_text(json.dumps(out, indent=1), encoding='utf-8')
    if k != '1':
        del subk, Gk
VC.EN.restore_setting()
out['sec'] = round(time.time() - t00, 1)
OUTF.write_text(json.dumps(out, indent=1), encoding='utf-8')
log('done')
