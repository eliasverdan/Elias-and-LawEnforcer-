"""check_glnr_mustfix.py -- main-session re-check of the GL-NR referee's MUST-FIX items 1 and 2
(working/referee_glnr.txt), with GL-NR's own code (glnr/glnr_lib.py, glnr/glnr_analyze.py) and its stored outputs.

Item 1: P_F's boundary scale Lambda_beta at the window's Lambda_b (B1 makes the quartic shape-neutral there).
Item 2: the triplet mass each absolute-band window pass needs, against the window's scalar floor.

Not decisive; reads only (writes this script's output file).  Python 3.11, no SR/scripts/_deps on sys.path (glnr_lib
asserts it), no bytecode.  Own Lambda_b reader (linear interpolation in k, not the referee's log interpolation).
"""
import os
import sys
import json
import math
import time
import pathlib

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
G = HERE.parent.parent
sys.path.insert(0, str(G / 'glnr'))
import glnr_analyze as A          # noqa: E402  (imports glnr_lib, which loads the record's code read-only)

L = A.L
B, S, np = L.B, L.S, L.np
OUT = HERE / 'check_glnr_mustfix_output.txt'
sys.stdout = L.Tee(OUT)
D_ADD = S.DELTA_ADD
LU0, MP0 = S.LAMBDA_U, S.MBAR_PL
MR = L.MR0

print('check_glnr_mustfix.py  %s' % L.utc())
print('environment: %s' % json.dumps(L.environment(), default=str))
print('record band: Lambda_beta in [%.4e, %.4e] GeV' % (LU0, MP0))

# ---------------------------------------------------------------------------------------------------------------------
# 1. Lambda_b(k) and the scalar floor, from glw/glw_windows.json (own reader)
# ---------------------------------------------------------------------------------------------------------------------
GLW = json.loads((G / 'glw' / 'glw_windows.json').read_text(encoding='utf-8'))
rows = []
floor = []
for r in GLW['rows']:
    w = r['window']
    pts = []
    for p in ('pt_LO', 'pt_Lc', 'pt_HI'):
        q = w.get(p)
        if q and q.get('MWR') and q.get('Lb'):
            pts.append((q['MWR'] / MR, q['Lb']))
            if q.get('sph_min_nondoublet') is not None and q.get('v'):
                floor.append((math.sqrt(q['sph_min_nondoublet']) * q['v'] / q['MWR'],
                              math.sqrt(q['sph_min']) * q['v'] / q['MWR'], q['v'] / q['MWR'],
                              q['sph_min_nondoublet'], tuple(r['case']), r['fit'], p))
    for q in r.get('inside', []):
        pts.append((q['MWR'] / MR, q['Lb']))
    pts.sort()
    rows.append(dict(case=tuple(r['case']), fit=r['fit'], k=[x[0] for x in pts], lb=[x[1] for x in pts]))

LB_ALL = [x for r in rows for x in r['lb']]
LB_MIN_ALL, LB_MAX_ALL = min(LB_ALL), max(LB_ALL)
K_TOP_TOL = 2e-3


def lb_at(k):
    vals = []
    for r in rows:
        if r['k'][0] - 1e-9 <= k <= r['k'][-1] + K_TOP_TOL:
            kk = min(max(k, r['k'][0]), r['k'][-1])
            vals.append(float(np.interp(kk, r['k'], r['lb'])))
    return (min(vals), max(vals), len(vals)) if vals else None


print('\n1. GL-W windows: %d rows; k range %.4f-%.4f; Lambda_b over every row and point %.4e-%.4e GeV'
      % (len(rows), min(r['k'][0] for r in rows), max(r['k'][-1] for r in rows), LB_MIN_ALL, LB_MAX_ALL))
for k in (1.14, 1.25, 1.40, 1.55, 1.70):
    lo, hi, n = lb_at(k)
    print('   k = %.2f: Lambda_b in [%.4e, %.4e] GeV over %d rows; Lambda_b/M_WR %.2f-%.2f'
          % (k, lo, hi, n, lo / (k * MR), hi / (k * MR)))
fl = sorted(floor)
print('   scalar floor sqrt(sph_min_nondoublet) v / M_WR over %d window points: %.4f-%.4f (v/M_WR %.4f-%.4f; '
      'sph_min_nondoublet %.4f-%.4f; with sph_min (all directions) %.4f-%.4f)'
      % (len(fl), fl[0][0], fl[-1][0], min(x[2] for x in fl), max(x[2] for x in fl), min(x[3] for x in fl),
         max(x[3] for x in fl), min(x[1] for x in fl), max(x[1] for x in fl)))
FLOOR = fl[0][0]
print('   lowest floor at case %s fit %s %s' % (fl[0][4], fl[0][5], fl[0][6]))

# ---------------------------------------------------------------------------------------------------------------------
# 2. The window-pass evaluations (GL-NR's own reader and rules)
# ---------------------------------------------------------------------------------------------------------------------
t0 = time.time()
evs = A.evaluations()
wp = [ev for ev in evs if ev['window'] and ev['tail'] == 'mov']
cnt = {c: sum(1 for ev in wp if A.in_class(ev, c)) for c in ('H1', 'H2', 'P_F')}
print('\n2. %d evaluations read (%.1f s); %d window-pass evaluations (primary tail): %s'
      % (len(evs), time.time() - t0, len(wp), cnt))
print('   distinct points: %d' % len({(ev['src'] if 'job' in ev['src'] else '', L.point_key(ev['e1'])) for ev in wp}))


def vt_out(o):
    return o['sgn'] * o['avt'] if o.get('sgn') is not None else o['vt_used']


def window(Ls, Tb, w, md_lo, md_hi, lam_lo, lam_hi, vt):
    lo, hi = S.c_band(S.c_eff(Ls, lam_lo), S.c_eff(Ls, lam_hi))
    lo, hi = float(lo), float(hi)
    if vt > 0:
        cmin, cmax, sok = max(lo, 0.0), max(hi, 0.0), hi > 0
    else:
        cmin, cmax, sok = max(-hi, 0.0), max(-lo, 0.0), lo < 0
    wlo = 4 * cmin * w * Tb / md_hi ** 2
    whi = 4 * cmax * w * Tb / md_lo ** 2
    return wlo, whi, bool(sok and wlo <= abs(vt) <= whi), (lo, hi)


def lam_need(Ls, Tb, w, md_lo, vt):
    """The top of Lambda_beta's band at which the window's upper edge reaches |vt| (vt > 0)."""
    c = (abs(vt) * md_lo ** 2 / (4 * w * Tb) - D_ADD) / S.K_MULT
    return math.exp((32 * math.pi ** 2 * c + Ls) / 2)


rep_dev = 0.0
res = []
for ev in wp:
    o = ev['out']
    pf = o['pf']
    k = ev['k']
    w = k * L.W0
    mdc = k * MR if ev['band'] == 'mov' else MR
    md_lo, md_hi = mdc / 3.0, 3.0 * mdc
    vt = vt_out(o)
    # the carry-over records keep c_eff at the band's two ends, not L_s: recover L_s from c_eff(Mbar_Pl)
    Ls = pf['L_s'] if 'L_s' in pf else math.log(MP0 ** 2) - 32 * math.pi ** 2 * pf['c_eff_MPl']
    Ls_chk = math.log(LU0 ** 2) - 32 * math.pi ** 2 * pf['c_eff_Lambda']
    rep_dev = max(rep_dev, abs(Ls - Ls_chk) / abs(Ls))
    Tb = pf['T_b']
    wlo0, whi0, in0, _ = window(Ls, Tb, w, md_lo, md_hi, LU0, MP0, vt)
    st = pf['window_abs_vt']
    rep_dev = max(rep_dev, abs(wlo0 / st[0] - 1) if st[0] else abs(wlo0), abs(whi0 / st[1] - 1))
    lbl, lbh, _ = lb_at(k)
    wlo2, whi2, in2, cb2 = window(Ls, Tb, w, md_lo, md_hi, lbl, lbh, vt)
    wlo3, whi3, in3, _ = window(Ls, Tb, w, md_lo, md_hi, LU0, LB_MAX_ALL, vt)
    m0 = whi0 / abs(vt)
    res.append(dict(ev=ev, k=k, vt=vt, m0=m0, in0=in0, m2=whi2 / abs(vt), in2=in2, low2=abs(vt) < wlo2,
                    m3=whi3 / abs(vt), in3=in3, lbh=lbh, lneed=lam_need(Ls, Tb, w, md_lo, vt),
                    ceff_hi_rec=float(S.c_eff(Ls, MP0)), ceff_hi_lb=float(S.c_eff(Ls, lbh)),
                    mdmax=math.sqrt(m0) * md_lo / (k * MR), mF=m0 * (md_lo / (FLOOR * k * MR)) ** 2))

print('   reproduction of the stored P_F windows from (L_s, T_b, w, band): max relative deviation %.2e' % rep_dev)
print('   inside the record-band window as stored: %d of %d' % (sum(r['in0'] for r in res), len(res)))

print('\n3. Referee item 1: Lambda_beta in [Lambda_b,min(k), Lambda_b,max(k)] (own linear interpolation)')
n2 = sum(r['in2'] for r in res)
print('   window passes still inside their P_F size window: %d of %d; below the lower edge: %d'
      % (n2, len(res), sum(r['low2'] for r in res)))
m2 = [r['m2'] for r in res]
print('   margins whi/vt: %.3f-%.3f (record band: %.3f-%.3f)' % (min(m2), max(m2), min(r['m0'] for r in res),
                                                                max(r['m0'] for r in res)))
print('   c_eff at the band top: record %.4f-%.4f; at Lambda_b,max(k) %.4f-%.4f'
      % (min(r['ceff_hi_rec'] for r in res), max(r['ceff_hi_rec'] for r in res),
         min(r['ceff_hi_lb'] for r in res), max(r['ceff_hi_lb'] for r in res)))
n3 = sum(r['in3'] for r in res)
print('   conservative: lower edge at the record\'s Lambda %.3e, top at the largest Lambda_b of any window row and k '
      '(%.4e GeV): %d of %d inside; margins %.3f-%.3f'
      % (LU0, LB_MAX_ALL, n3, len(res), min(r['m3'] for r in res), max(r['m3'] for r in res)))
rn = sorted(res, key=lambda r: r['lneed'] / r['lbh'])
print('   band top needed to readmit: smallest %.1f x Lambda_b,max(k) (%.3e GeV; %s, k %.2f, %s)'
      % (rn[0]['lneed'] / rn[0]['lbh'], rn[0]['lneed'], rn[0]['ev']['src'], rn[0]['k'], rn[0]['ev']['hist']))
for r in res:
    if r['ev']['bf']:
        print('   best fit: %-22s %s k %.2f  M_3/m3max %.4f  margin record %.3f -> Lambda_b %.3f; readmit at %.1f x'
              % (r['ev']['src'], r['ev']['hist'], r['k'], r['ev']['M3'] / L.m3max(r['k']), r['m0'], r['m2'],
                 r['lneed'] / r['lbh']))

print('\n4. Referee item 2: the triplet mass each absolute-band window pass needs (record band)')
md = [r['mdmax'] for r in res if r['ev']['band'] == 'abs']
print('   M_Delta,max / M_WR = sqrt(margin)/(3k): %.3f-%.3f over %d evaluations; all below 1/3: %s'
      % (min(md), max(md), len(md), all(x < 1 / 3 for x in md)))
mf = [r['mF'] for r in res if r['ev']['band'] == 'abs']
print('   with M_Delta at the window\'s floor %.4f M_WR: largest margin %.3f (excluded by a factor %.2f or more)'
      % (FLOOR, max(mf), 1 / max(mf)))
print('   with a floor smaller by sqrt2 (%.4f M_WR; the referee\'s normalisation caveat): largest margin %.3f'
      % (FLOOR / math.sqrt(2), 2 * max(mf)))
for r in res:
    if r['ev']['bf']:
        print('   best fit: %-22s %s k %.2f  M_Delta,max %.3f M_WR' % (r['ev']['src'], r['ev']['hist'], r['k'],
                                                                     r['mdmax']))

# ---------------------------------------------------------------------------------------------------------------------
# 5. Direct re-evaluation with GL-NR's evaluator (eval_fixed under set_k) at the best-fit window passes
# ---------------------------------------------------------------------------------------------------------------------
print('\n5. Direct re-evaluation (glnr_lib.eval_fixed, cap = record) at the best-fit window passes')
for r in res:
    ev = r['ev']
    if not ev['bf']:
        continue
    k = ev['k']
    out = {}
    try:
        L.set_k(k, ev['band'], tail='mov', cap='record')
        for tag, (lu, lp) in (('record', (LU0, MP0)), ('Lambda_b', lb_at(k)[:2])):
            S.LAMBDA_U, S.MBAR_PL = lu, lp
            t1 = time.time()
            e = L.eval_fixed(ev['e1'], k, ev['hist'], with_pf=True)
            pf = e.get('pf') or {}
            out[tag] = (A._admitted_fields(dict(e, sgn=None)), pf.get('verdict'),
                        pf['window_abs_vt'][1] / abs(e['vt_used']) if pf else None, e.get('R_lo'), time.time() - t1)
    finally:
        S.LAMBDA_U, S.MBAR_PL = LU0, MP0
        L.restore_k()
    a, b = out['record'], out['Lambda_b']
    print('   %-22s %s k %.2f | record band: admitted %s (%s, margin %.4f; stored %.4f), R_lo %.5f | '
          'Lambda_b band: admitted %s (%s, margin %.4f) | %.1f s'
          % (ev['src'], ev['hist'], k, a[0], a[1], a[2], r['m0'], a[3], b[0], b[1], b[2], a[4] + b[4]))
print('   restored: %s; Lambda band restored: %s' % (L.is_restored(), (S.LAMBDA_U, S.MBAR_PL) == (LU0, MP0)))
print('\ndone %s' % L.utc())
