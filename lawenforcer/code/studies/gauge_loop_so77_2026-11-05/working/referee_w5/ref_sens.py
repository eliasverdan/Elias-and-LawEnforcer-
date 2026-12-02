"""Referee W5, items 1, 5, 6: sensitivity of the verdict to the threshold coefficient, the lower edge of the window
(where the D5 crossing reaches m_R), and a diagnostic continuation below m_R. Own code (ref_common). About 40 quartic runs.

(a) Delta b in {compact (14,21,21), 0, healthy-noncompact dimension-4 estimate (-2,-3,-3)} at S1-S4 for the two
    extreme cases (1e-5, H) (largest M_WR) and (0.5681, D) (smallest); and Delta b = k (14,21,21), k = 0.25, 0.5, 0.75
    at S3. S1-S4 are kept at the protocol's values (W4 would move S3, S4 with a different Delta b; see the report).
(b) The lower window edge at M_b = 8.6312e14 (S1, S2's boost mass): the Lambda_b at which lambda_D5(m_R) = 0, i.e.
    mu* = m_R, by brentq on lambda_D5(m_R) (W5's C3 grid only brackets it between 7.1e15 and 9.5e15).
(c) Diagnostic, not physics: the PS running continued below m_R (couplings fixed at m_R, same RGEs) to show where the
    'no crossing' cases at S2 and S4 would cross, and what M_WR that would give."""
import sys, json, math, time, pathlib
import numpy as np
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
t0 = time.time()
import ref_common as rc
OUT = {}; NRUN = [0]
def log(*a): print(f'[{time.time() - t0:6.1f} s]', *a, flush=True)
def run(case, Mb, Lb, db, lamN=300.0, t_end=rc.T0):
    NRUN[0] += 1
    up = rc.UpRun(rc.f0_of(*case), Mb=Mb, db=db, t_low=(t_end if t_end < rc.T0 else None))
    return rc.flow(up, Lb, lamN, t_end=t_end)
def fmt(r):
    if not r['crossing']: return f'no crossing (lambda_D5(m_R) = {r["lam_end"]:+.4f})'
    return f'{r["MWR"]["mu*"] / rc.MR:.4f}' + ('*' if rc.BAND[0] <= r['MWR']['mu*'] <= rc.BAND[1] else ' ')
CASES = [(1e-5, 'H'), (0.5681, 'D')]
PART = sys.argv[1] if len(sys.argv) > 1 else 'all'      # 'bc': only (b) and (c) (run 2, after run 1 crashed in (b))
DBS = {'compact (14,21,21)': rc.DB_COMPACT, 'zero': np.zeros(3), 'noncompact dim-4 (-2,-3,-3)': np.array([-2.0, -3.0, -3.0])}
# (a)
sens = {}
for name, db in (DBS.items() if PART == 'all' else []):
    for p, (Mb, Lam) in rc.S_POINTS.items():
        for case in CASES:
            r = run(case, Mb, Lam, db)
            sens[f'{name}|{p}|{case[0]:g}|{case[1]}'] = None if not r['crossing'] else r['MWR']['mu*'] / rc.MR
            log(f'(a) Delta b {name:28s} {p} {str(case):15s}: M_WR^inf/m_R = {fmt(r)}'
                + (f'  (mu* {r["mustar"]:.3e}; g(mu*) {np.round(r["g_mustar"], 4).tolist()})' if r['crossing'] else ''))
for k in ((0.25, 0.5, 0.75) if PART == 'all' else ()):
    Mb, Lam = rc.S_POINTS['S3']
    for case in CASES:
        r = run(case, Mb, Lam, k * rc.DB_COMPACT)
        sens[f'k={k}|S3|{case[0]:g}|{case[1]}'] = None if not r['crossing'] else r['MWR']['mu*'] / rc.MR
        log(f'(a) Delta b = {k} x (14,21,21) at S3 {str(case):15s}: M_WR^inf/m_R = {fmt(r)}')
OUT['sensitivity'] = sens
# critical k at S3 for the band's upper edge, by linear interpolation in k of ln M
for case in (CASES if PART == 'all' else []):
    ks = [0.0, 0.25, 0.5, 0.75, 1.0]
    key = lambda k: (f'zero|S3|{case[0]:g}|{case[1]}' if k == 0 else (f'compact (14,21,21)|S3|{case[0]:g}|{case[1]}' if k == 1
                     else f'k={k}|S3|{case[0]:g}|{case[1]}'))
    ms = [sens[key(k)] for k in ks]
    kc = None
    for (ka, ma), (kb, mb) in zip(zip(ks, ms), zip(ks[1:], ms[1:])):
        if ma is not None and mb is not None and (ma - 1.7) * (mb - 1.7) <= 0:
            kc = ka + (math.log(1.7) - math.log(ma)) * (kb - ka) / (math.log(mb) - math.log(ma))
    OUT[f'k_crit S3 {case}'] = kc
    log(f'    S3 {case}: M_WR/m_R vs k = ' + ', '.join(f'{k}: ' + ('none' if m is None else f'{m:.4f}') for k, m in zip(ks, ms))
        + (f'; in band only for k >= {kc:.3f}' if kc is not None else '; no crossing of 1.7 m_R in k = 0..1'))
# (b) lower window edge at M_b = 8.6312e14: lambda_D5(m_R) = 0
edges = {}
Mb = 8.6312e14
for case in CASES:
    up = rc.UpRun(rc.f0_of(*case), Mb=Mb)
    def lam_mR(lnLb):
        NRUN[0] += 1
        r = rc.flow(up, math.exp(lnLb), 300.0)
        if r['crossing']:
            # crossing above m_R: continue to m_R without the event to get lambda_D5(m_R) < 0
            return -1.0 * (math.log(r['mustar']) - rc.T0) - 1e-12
        return r['lam_end']
    lo, hi = math.log(7.0e15), math.log(1.3e16)       # run 1 used 9.6e15, too low for (0.5681, D) (C3: edge in 9.5e15-1.27e16)
    x = brentq(lam_mR, lo, hi, xtol=2e-4)
    Le = math.exp(x)
    r_hi = rc.flow(up, Le * 1.002, 300.0); NRUN[0] += 1
    edges[str(case)] = dict(Lb_edge=Le, MWR_just_above=r_hi['MWR']['mu*'] / rc.MR if r_hi['crossing'] else None,
                            mustar_just_above=r_hi.get('mustar'))
    log(f'(b) M_b 8.6312e14, {case}: mu* = m_R at Lambda_b = {Le:.4e} GeV; just above (x1.002): '
        f'M_WR = {edges[str(case)]["MWR_just_above"]:.4f} m_R, mu* = {r_hi["mustar"] / rc.MR:.4f} m_R; '
        f'S2 Lambda_* = 5.636e15 is a factor {Le / 5.636e15:.3f} below this edge')
OUT['lower_edge_Mb_8.6312e14'] = edges
# (c) diagnostic continuation below m_R
diag = {}
for p in ('S2', 'S4'):
    Mb, Lam = rc.S_POINTS[p]
    for case in CASES:
        r = run(case, Mb, Lam, rc.DB_COMPACT, t_end=math.log(0.2 * rc.MR))
        diag[f'{p}|{case[0]:g}|{case[1]}'] = None if not r['crossing'] else dict(mustar=r['mustar'] / rc.MR, MWR=r['MWR']['mu*'] / rc.MR)
        log(f'(c) {p} {case}, PS running continued below m_R (diagnostic): '
            + (f'mu* = {r["mustar"] / rc.MR:.4f} m_R, M_WR = {r["MWR"]["mu*"] / rc.MR:.4f} m_R' if r['crossing'] else 'no crossing above 0.2 m_R'))
OUT['below_mR_diagnostic'] = diag
OUT['n_quartic_runs'] = NRUN[0]
log(f'quartic runs in this script: {NRUN[0]}')
json.dump(OUT, open(HERE / ('ref_sens_output.json' if PART == 'all' else 'ref_sens_part_bc_output.json'), 'w'), indent=1, default=float)
log('done')
