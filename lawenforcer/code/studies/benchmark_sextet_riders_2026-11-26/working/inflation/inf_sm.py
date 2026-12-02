"""Rider INF, the SM side (PROTOCOL_INF s.2 S1, S2; s.3 INF-C2, INF-C4). Check IH's ih_sm_lib imported read-only and
unchanged (two-loop SM running, one-loop xi running, curved-space one-loop potential, Hawking-Moss B >= 3N, the frozen
H grid and bisection).

A matched M_h at central M_t, alpha_s is the same profile as way (ii) with that M_h (ih_sm_lib's lam(M_t) <-> M_h
conversion is one formula used both ways), so H_max(M_h, xi; x) is computed on way-(ii) profiles with xi fixed at x m_R.

Usage: py -3.11 -u inf_sm.py controls|tables|wayii|nu
EXPECTED (s.5): INF-C2 reproduces 3.1478848e9 GeV and IH-R k = 1 (1.22e10 GeV, M_h,req 125.6049 GeV); M_h,req at x = 1
within 0.1 GeV of 125.57 for xi in [-0.05, -0.035]; V1, V4 pass and V2, V3 fail for xi in [-0.08, -0.01].
Output: out/inf_sm_<mode>.json."""
import json
import math
import os
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
IHW = NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'
IHRW = NOTES / 'inflation_ri_ihr_2026-11-24' / 'working'
LDW = NOTES / 'light_direction_ld_2026-11-23' / 'working'
BSW = NOTES / 'benchmark_sextet_bs_2026-11-25' / 'working'
sys.path.insert(0, str(IHW))
t0 = time.time()
import ih_common as IC   # noqa: E402  (read-only)
import ih_sm_lib as SL   # noqa: E402  (read-only)
from scipy.optimize import brentq   # noqa: E402

MODE = sys.argv[1]
OUTD = HERE / 'out'; OUTD.mkdir(exist_ok=True)
fn = OUTD / f'inf_sm_{MODE}.json'
H_K1 = IC.H_K1


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def load(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def hmax(prof, kmu2=1.0, N=60):
    sc = SL.H_scan(prof, kmu2, True, 3 * N)
    h = sc['H_max'] if sc['H_max'] else (1e12 if 'H_max above grid' in sc['flags'] else 1e7)
    return h, sc


def prof_mh(x, xi, Mh, Mt=IC.MT0, als=IC.ALS0):
    return SL.Profile(x, xi, 'ii', Mt=Mt, als=als, Mh=Mh)


def mh_req(x, xi, lo=124.0, hi=127.5):
    f = lambda m: math.log(hmax(prof_mh(x, xi, m))[0] / H_K1)
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0:
        return None
    return brentq(f, lo, hi, xtol=1e-3)


out = dict(mode=MODE, H_K1=H_K1)
X_K1RI = {0.5: 0.402335, 1.0: 0.814851, 2.0: 1.698814}

if MODE == 'controls':
    ihxi = load(IHW / 'out' / 'ih_xi.json'); ihsm = load(IHW / 'out' / 'ih_sm.json')
    m = ihxi['xi_eff']['two_x1']
    h1, _ = hmax(SL.Profile(1.0, m['xi_eff'], 'i', lam_x=m['lam']))
    tgt = ihsm['cases']['central']['H_max']
    out['C2_IH'] = dict(H_max=h1, target=tgt, rel=abs(h1 / tgt - 1), PASS=bool(abs(h1 / tgt - 1) <= 1e-6))
    log(f'INF-C2 IH central: {h1:.7e} vs {tgt:.7e}: PASS {out["C2_IH"]["PASS"]}')
    ihrxi = load(IHRW / 'out' / 'ihr_xi.json'); ihrsm = load(IHRW / 'out' / 'ihr_sm.json')
    F = load(LDW / 'out' / 'ld_ri_k1.json')['F']
    xk = math.exp(float(F['tau'])); xe = ihrxi['k']['1']['xi_eff']
    p = SL.Profile(xk, xe, 'i', lam_x=float(F['lam']))
    h2, _ = hmax(p)
    tg2 = ihrsm['k']['1']['H_max']; mreq_t = ihrsm['k']['1']['readings']['Mh_req']['Mh_req']
    mr = mh_req(xk, xe)
    out['C2_IHR'] = dict(H_max=h2, target=tg2, rel=abs(h2 / tg2 - 1), Mh_req=mr, Mh_req_target=mreq_t,
                         Mh=p.Mh, PASS=bool(abs(h2 / tg2 - 1) <= 1e-4 and mr is not None and abs(mr - mreq_t) <= 1e-3))
    log(f'INF-C2 IH-R k=1: H_max {h2:.6e} vs {tg2:.6e}; M_h,req {mr} vs {mreq_t}: PASS {out["C2_IHR"]["PASS"]}')
    # INF-C4: the history
    c4 = {}
    for t in ('CTRL', 'H_b', 'H_a2'):
        d = load(BSW / 'out' / f'S3H_{t}.json'); b = d.get('best') or {}
        c4[t] = dict(N5=d.get('N5'), N6=d.get('N6'), m_phi=b.get('m_phi'), T_RH=b.get('T_RH'), BR=b.get('BR_adm'),
                     H_K1_new=(b.get('m_phi') / 2 if b.get('m_phi') else None),
                     rel_to_frozen=(b.get('m_phi') / IC.M_PHI - 1 if b.get('m_phi') else None))
        log(f'INF-C4 {t}: {c4[t]}')
    out['C4'] = c4

elif MODE == 'tables':
    XIS = (-0.07, -0.06, -0.05, -0.045, -0.042, -0.04, -0.035, -0.03)
    out['Mh_req'] = {}
    for lab, x in (('IH_x1', 1.0), ('IHR_k0.5', X_K1RI[0.5]), ('IHR_k1', X_K1RI[1.0]), ('IHR_k2', X_K1RI[2.0])):
        row = {}
        for xi in (XIS if lab in ('IH_x1', 'IHR_k1') else (-0.06, -0.05, -0.04)):
            row[f'{xi:g}'] = mh_req(x, xi)
            log(f'{lab} (x {x}): xi {xi:+.3f} -> M_h,req {row[f"{xi:g}"]}')
            out['Mh_req'][lab] = row
            IC.save(fn, out)
    out['H_max_grid_x1'] = {}
    for xi in (-0.06, -0.05, -0.042, -0.035):
        for Mh in (123.6, 124.0, 124.5, 125.0, 125.2, 125.4, 125.6, 125.8, 126.0, 126.5):
            h, sc = hmax(prof_mh(1.0, xi, Mh))
            out['H_max_grid_x1'][f'{xi:g}|{Mh:g}'] = dict(H_max=h, ratio=h / H_K1, flags=sc['flags'])
            log(f'x=1 xi {xi:+.3f} M_h {Mh}: H_max {h:.4e} ({h / H_K1:.3f} H_K1) {sc["flags"]}')
            IC.save(fn, out)

elif MODE == 'wayii':
    # PROTOCOL_IH V1-V5 (measured M_h 125.20 GeV) against xi(m_R): they depend on the point only through xi_eff(x=1)
    VS = dict(V1=dict(Mt=172.28), V2=dict(Mt=172.86), V3=dict(als=0.1171), V4=dict(als=0.1189), V5=dict())
    out['V'] = {}
    for xi in (-0.08, -0.06, -0.05, -0.045, -0.04, -0.035, -0.01):
        for nm, kw in VS.items():
            p = SL.Profile(1.0, xi, 'ii', Mh=IC.MH_OBS, **kw)
            h, sc = hmax(p)
            out['V'][f'{nm}|{xi:g}'] = dict(H_max=h, ratio=h / H_K1, passes=bool(h >= H_K1), flags=sc['flags'])
            log(f'{nm} xi {xi:+.3f}: H_max {h:.4e} ({h / H_K1:.3f} H_K1)')
            IC.save(fn, out)

out['provenance'] = IC.provenance(__file__, IHW / 'ih_sm_lib.py', IHW / 'ih_common.py', IC.GLH / 'glh_lib.py')
out['sec'] = round(time.time() - t0, 1)
IC.save(fn, out)
log('done')
