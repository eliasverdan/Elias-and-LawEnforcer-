"""Referee NP2, task 2 (S, B): the start-sensitivity slope from ../np2_start_sens_{0,1,2}.json and the budget
arithmetic of np2_budget.py, recomputed, plus the variants a referee needs: the record's linear combination (GL-C's
frozen F = exp(|ln M_abc/M_0| + u_3 + u_d); MP-SC R2a's ln F = u_d + two-loop gauge part), theory-only (without the
M_W input), the reduction factor k = 2..5, and the pole-definition term from ref_pole_scheme_{0,1,2}.json if present.

EXPECTED (written before the first run): slopes 0.438/0.459/0.468 at lambda_0 = 100 and 0.370/0.388/0.396 at 1, as
in np2_budget; quadrature (a) 0.0070-0.0087, (b) 0.0023-0.0039; linear (b) about 0.0042-0.0065, i.e. above 0.004.
"""
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ref_common import Out  # noqa: E402

o = Out('ref_budget')
K16 = 16 * math.pi ** 2
b1 = 2 * 256 / K16

# ------------------------------------------------------------------------------------------------ S
o(f'S  slope d ln rho\'/d t0, t0 = 1/(b1 lam0) - 1/(b1 1e4), b1 = {b1:.6f}')
for i in range(3):
    d = json.loads((HERE.parent / f'np2_start_sens_{i}.json').read_text(encoding='utf-8'))
    rows = d['rows']
    assert rows[0]['lam0'] == 1e4
    ln0 = math.log(rows[0]['rho_re'])
    t_prev, l_prev = 0.0, ln0
    parts, loc = [], []
    for r in rows[1:]:
        t0 = 1 / (b1 * r['lam0']) - 1 / (b1 * 1e4)
        lr = math.log(r['rho_re'])
        parts.append(f"{r['lam0']:g}: t0 {t0:.4f} dln {lr - ln0:+.5f} chord {(lr - ln0) / t0:.3f}")
        loc.append(f'{(lr - l_prev) / (t0 - t_prev):.3f}')
        t_prev, l_prev = t0, lr
    o(f"   {tuple(d['case'])}: control rel {d['control_rel']}; " + '; '.join(parts))
    o(f'      local slopes between successive points: ' + ', '.join(loc))
    mr = [r['mR_own'] for r in rows]
    o(f'      m_R(own) moves by {mr[-1] / mr[0] - 1:+.4%} over the run (so ln rho\' is not only ln M_WR\')')

# ------------------------------------------------------------------------------------------------ B
SL = 40.0
L_mpsc = math.log(1.0623e15 / 3.4006e13)
ud = (0.27, 0.33)
env = (0.02 * L_mpsc, 0.03 * L_mpsc)
mat = (0.016, 0.019)
mw = (0.00068 * SL, 0.00068 * SL)
o(f'B  L at the MP-SC point = {L_mpsc:.4f}; envelope {env[0]:.4f}-{env[1]:.4f}; M_W term {mw[0]:.4f} in ln rho\'')


def comb(terms, how):
    lo = [t[0] for t in terms]
    hi = [t[1] for t in terms]
    if how == 'quad':
        return math.sqrt(sum(x * x for x in lo)) / SL, math.sqrt(sum(x * x for x in hi)) / SL
    return sum(lo) / SL, sum(hi) / SL


for how in ('quad', 'linear'):
    a = comb([ud, env, mat, mw], how)
    a_t = comb([ud, env, mat], how)
    o(f'   {how}: (a) running only {a[0]:.4f}-{a[1]:.4f} (theory only {a_t[0]:.4f}-{a_t[1]:.4f})')
    for k_lo, k_hi in ((5, 3), (4, 4), (3, 3), (2, 2), (2, 1.5)):
        sv = (ud[0] / k_lo, ud[1] / k_hi)
        b = comb([sv, env, mat, mw], how)
        bt = comb([sv, env, mat], how)
        tag = 'NOTE' if (k_lo, k_hi) == (5, 3) else ''
        o(f'   {how}: (b) u_d/{k_lo}..u_d/{k_hi}: {b[0]:.4f}-{b[1]:.4f} (theory only {bt[0]:.4f}-{bt[1]:.4f}) {tag}')
o('   frozen labels: <= 0.002 GO-DECISIVE; 0.002-0.004 GO-CONDITIONAL; > 0.004 NO-GO')

# the pole's definition at fixed shape-blind start (ref_pole_lam0): the correct model for a scheme X whose pole lies
# t0 e-folds below the MS-bar one
o('B+ pole definition, shape-blind start kept at Lambda* (ref_pole_lam0 + NP2): d ln rho\' at t0, alpha_s (slope 40)')
lam0_by = {}
for i in range(3):
    p = HERE / f'ref_pole_lam0_{i}.json'
    if not p.exists():
        o(f'   case {i}: no run file')
        continue
    d = json.loads(p.read_text(encoding='utf-8'))
    r0 = d['rows'][0]['rho_re']
    for r in d['rows'][1:]:
        if r.get('rho_re'):
            lam0_by.setdefault(r['t0'], []).append(math.log(r['rho_re'] / r0))
for i in range(3):
    d = json.loads((HERE.parent / f'np2_start_sens_{i}.json').read_text(encoding='utf-8'))
    r0 = d['rows'][0]['rho_re']
    for r in d['rows'][1:]:
        t0 = round(1 / (b1 * r['lam0']) - 1 / (b1 * 1e4), 4)
        lam0_by.setdefault(t0, []).append(math.log(r['rho_re'] / r0))
for t0 in sorted(lam0_by):
    v = lam0_by[t0]
    o(f'   t0 {t0:6.4f}: d ln rho\' {min(v):+.4f} to {max(v):+.4f} ({len(v)} cases); d alpha_s^SC {-max(v) / SL:+.4f} '
      f'to {-min(v) / SL:+.4f}')

# whole boundary (shape-blind start and pole together) moved relative to Lambda* (ref_pole_scheme)
o('B++ whole boundary moved by delta e-folds relative to the gauge meeting point (ref_pole_scheme): d ln rho\', alpha_s')
dl_by = {}
for i in range(3):
    p = HERE / f'ref_pole_scheme_{i}.json'
    if not p.exists():
        o(f'   case {i}: no run file')
        continue
    d = json.loads(p.read_text(encoding='utf-8'))
    r0 = d['rows'][0]['rho_re']
    for r in d['rows'][1:]:
        if r.get('rho_re') and r['kind'] == 'delta':
            dl_by.setdefault(r['delta'], []).append(math.log(r['rho_re'] / r0))
for dlt in sorted(dl_by):
    v = dl_by[dlt]
    o(f'   delta {dlt:+.2f}: d ln rho\' {min(v):+.4f} to {max(v):+.4f}; d alpha_s^SC {-max(v) / SL:+.4f} to '
      f'{-min(v) / SL:+.4f}')
if dl_by:
    for dlt in (-0.35, 0.35):
        if dlt in dl_by:
            v = dl_by[dlt]
            o(f'   per e-fold at delta {dlt:+.2f}: {min(v) / dlt:.3f}-{max(v) / dlt:.3f} (MP-SC S3: 0.79-0.84 from 0.62-0.66 '
              f'over 0.785)')
    o('   equivalent offset of 1/alpha_L - 1/alpha_4 at the start: delta/0.785, e.g. delta 0.35 <-> 0.45')

# the band (b) with a pole-definition term added (the shape-blind start kept at Lambda*)
for lab, key in (('t0 = 0.31 (factor 1.36, about GL-C\'s 1.4-1.5)', 0.3084), ('t0 = 0.5 (sharp-cutoff size)', 0.5),
                 ('t0 = 0.75 (lattice pi/a)', 0.75)):
    if key in lam0_by:
        v = [abs(x) for x in lam0_by[key]]
        pol = (min(v), max(v))
        for how in ('quad', 'linear'):
            b = comb([(ud[0] / 5, ud[1] / 3), env, mat, mw, pol], how)
            o(f'   {how}: (b) plus a pole-definition term at {lab}, {pol[0]:.3f}-{pol[1]:.3f}: {b[0]:.4f}-{b[1]:.4f}')
# brief Q4: the band "including ... the spread over declared start choices" (0.1229/0.1237/0.1254: half-spread 0.00125)
half_spread = (0.1254 - 0.1229) / 2 * SL
for how in ('quad', 'linear'):
    b = comb([(ud[0] / 5, ud[1] / 3), env, mat, mw, (half_spread, half_spread)], how)
    bt = comb([(ud[0] / 5, ud[1] / 3), env, mat, (half_spread, half_spread)], how)
    o(f'   {how}: (b) with the declared-choice half-spread 0.00125 included (brief Q4): {b[0]:.4f}-{b[1]:.4f} '
      f'(theory only {bt[0]:.4f}-{bt[1]:.4f})')
o.save()
