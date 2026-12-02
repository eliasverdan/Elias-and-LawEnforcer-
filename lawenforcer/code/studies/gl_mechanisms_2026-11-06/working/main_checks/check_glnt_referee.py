"""Main-session check of the GL-NT referee's SHOULD-FIX numbers (9 Nov 2026).

Reads GL-NT's stored outputs (glnt/k0_out, glnt/h3_out) and GL-W's windows (glw/glw_windows.json) only.
Imports no GL-NT, GL-NR or referee code.  Pure python, no bytecode, writes nothing but its own output file.

Checks
  T1 (referee item 6)  ||m^(i)|| = Ktilde_i M_STAR for a rank-one term (THEOREM), so N_2's and N_3's contributions to the
                       light mass matrix follow from the stored K_p of the producer rows p = 1 and p = 2.
  T2 (C-c wording)     the type-II term's share ||vt G*|| / ||m_nu|| = vt (M_3/w) / m_3 at every K0 fit.
  T3 (item 1)          the PT reading: M_Delta = FLOOR M_WR must lie inside the stored MDelta_implied interval.
  T4 (item 2)          BR_req against z_p at the k = 1.40 angles-free best fit (job 07, candidate 4, producer N_2).
  T5 (item 4)          the R^2 reading: BR(3e13 GeV) = BR_adm x 3e13 / m_phi over every admitted row.
  T6 (item 5)          lambda_eff from Gamma = lam^2 m_phi beta^3 / (16 pi) = BR H(T_RH); the field value where
                       delta f = lam phi / v_R reaches 0.95.
  T7 (item 3)          GL-W's lowest window k per Majorana coupling f (MWR at L_cross / m_R).
"""
import sys
import json
import math
import glob
import os

sys.dont_write_bytecode = True

G = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
OUT = os.path.join(os.path.dirname(__file__), 'check_glnt_referee_output.txt')
M_STAR = 1.08e-12        # GeV, SR/scripts/bau_common.py l.371
DM21, DM31 = 7.49e-5, 2.513e-3   # eV^2, bau_common.py l.360 (NO)
FLOOR = 0.6348532        # X2's floor (GLNT protocol l.35)
MPL_RED = 2.435e18       # reduced Planck mass, GeV
GSTAR = 106.75

lines = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    lines.append(s)


def light(ml):
    return [ml, math.sqrt(ml ** 2 + DM21), math.sqrt(ml ** 2 + DM31)]


def fro(ms):
    return math.sqrt(sum(m * m for m in ms))


def load_jobs(sub, pat):
    jobs = []
    for p in sorted(glob.glob(os.path.join(G, 'glnt', sub, pat))):
        with open(p, encoding='utf-8') as f:
            jobs.append((os.path.basename(p), json.load(f)))
    return jobs


def find_fits(o, acc):
    """Every dict carrying 'fit': True and a 'pf' entry (a K0 point that fits)."""
    if isinstance(o, dict):
        if o.get('fit') is True and 'pf' in o and 'vt' in o:
            acc.append(o)
            return
        for v in o.values():
            find_fits(v, acc)
    elif isinstance(o, list):
        for v in o:
            find_fits(v, acc)


h3 = load_jobs('h3_out', 'h3_job_*_run1.json')
k0 = load_jobs('k0_out', 'k0_job_*_run1.json')
say('GL-NT referee check (main session), 9 Nov 2026. h3 jobs', len(h3), ' k0 jobs', len(k0))

# ---------------------------------------------------------------- T1: N_2 and N_3 contributions
say('\nT1 (item 6). ||m^(i)|| = K_i M_STAR (rank one: |u u^T| = |u|^2). Best admitted row per job, then N_3 of the same fit.')
t1 = []
for name, d in h3:
    job = d['job']
    best = None
    for ci, c in enumerate(d['candidates']):
        for r in c['h3']['rows']:
            if r.get('admitted') and (best is None or r['BR_adm'] < best[2]['BR_adm']):
                best = (ci, c, r)
    if best is None:
        say('  job %02d: no admitted row' % job['idx'])
        continue
    ci, c, r = best
    K2 = r['K_p'] if r['p'] == 1 else None
    K3s = [x['K_p'] for x in c['h3']['rows'] if x['p'] == 2]
    K1s = [x['K_p'] for x in c['h3']['rows'] if x['p'] == 0]
    K3 = K3s[0] if K3s else float('nan')
    K1 = K1s[0] if K1s else float('nan')
    mn = fro(light(c['k0']['ml']))
    m2t, m3t, m1t = K2 * M_STAR * 1e9, K3 * M_STAR * 1e9, K1 * M_STAR * 1e9
    t1.append((m2t, m3t, mn))
    say('  job %02d k %.4f %-4s cand %2d p %d M_p %.3e z_p %5.1f BR_adm %.3e | K_1 %.1f K_2 %.1f K_3 %.1f -> '
        '||m1|| %.3f ||m2|| %.3f ||m3|| %.3f eV ; ||m_nu||_F %.4f eV ; ||m2||/||m_nu|| %.1f'
        % (job['idx'], job['k'], job['ang'], ci, r['p'], r['M_p'], r['z_p'], r['BR_adm'], K1, K2, K3,
           m1t, m2t, m3t, mn, m2t / mn))
if t1:
    say('  range ||m^(2)|| %.2f-%.2f eV, ||m^(3)|| %.2f-%.2f eV, ||m_nu|| %.4f-%.4f eV, cancellation ||m2||/||m_nu|| %.0f-%.0f'
        % (min(x[0] for x in t1), max(x[0] for x in t1), min(x[1] for x in t1), max(x[1] for x in t1),
           min(x[2] for x in t1), max(x[2] for x in t1), min(x[0] / x[2] for x in t1), max(x[0] / x[2] for x in t1)))

# ---------------------------------------------------------------- T2: the type-II share at the K0 fits
say('\nT2 (C-c). Type-II share ||vt G*||_2 / m_3 = vt (M_3/w) / m_3 at every K0 fit (G = M/w in the heavy basis).')
shares = []
fits_all = []
for name, d in k0:
    w = d['frame']['w'] if 'frame' in d else None
    acc = []
    find_fits(d, acc)
    seen = set()
    for f in acc:
        key = (repr(f['vt']), repr(f['ml']), repr(f['M']))
        if key in seen:          # a summary entry repeating a fit
            continue
        seen.add(key)
        fits_all.append((d, f))
        if w:
            m3 = light(f['ml'])[2] * 1e-9   # GeV
            shares.append(f['vt'] * (max(f['M']) / w) / m3)
say('  K0 fits found', len(fits_all), '; share over fits: %.2e - %.2e (median %.2e)'
    % (min(shares), max(shares), sorted(shares)[len(shares) // 2]) if shares else '  no frame w in k0 files')

# ---------------------------------------------------------------- T3: the PT reading
say('\nT3 (item 1). PT reading: FLOOR M_WR inside the stored MDelta_implied interval.')
npt = 0
lo_edges = []
for d, f in fits_all:
    MWR = d['frame']['M_WR']
    lo, hi = f['pf']['MDelta_implied']
    lo_edges.append(lo / MWR)
    # the stored interval is clipped to the band [FLOOR, 3] M_WR, so a fit whose own lower edge lies below the floor
    # is stored with lo = FLOOR M_WR (to rounding)
    fl = d['frame']['MD_band'][0]          # the frame's own floor (FLOOR M_WR to all digits)
    if lo <= fl * (1 + 1e-12) and fl <= hi:
        npt += 1
say('  %d of %d fits keep FLOOR M_WR inside MDelta_implied (clipped at the floor); stored lower edge %.4f-%.3f M_WR'
    % (npt, len(fits_all), min(lo_edges), max(lo_edges)))

# ---------------------------------------------------------------- T4: BR_req against z_p
say('\nT4 (item 2). Job 07 (k 1.40 FREE), candidate 4, producer N_2: BR_req and BR_adm against z_p.')
d07 = [d for n, d in h3 if d['job']['idx'] == 7][0]
c4 = d07['candidates'][4]
for r in sorted((x for x in c4['h3']['rows'] if x['p'] == 1), key=lambda x: x['z_p']):
    say('  z_p %7.2f T_RH %.3e  BR_req %-12s BR_adm %-12s admitted %s'
        % (r['z_p'], r['T_RH'], ('%.3e' % r['BR_req']) if isinstance(r['BR_req'], float) else r['BR_req'],
           ('%.3e' % r['BR_adm']) if isinstance(r['BR_adm'], float) else r['BR_adm'], r['admitted']))

# ---------------------------------------------------------------- T5: the R^2 reading
say('\nT5 (item 4). BR at m_phi = 3e13 GeV = BR_adm x 3e13/m_phi over admitted rows; minimum per job.')
MPHI = 3e13
per_job = []
for name, d in h3:
    job = d['job']
    best = None
    for ci, c in enumerate(d['candidates']):
        for r in c['h3']['rows']:
            if r.get('admitted') and 2 * r['M_p'] < MPHI:
                b = r['BR_adm'] * MPHI / r['m_phi']
                if best is None or b < best[0]:
                    best = (b, ci, r['M_p'], r['z_p'], c['k0']['f_need'])
    per_job.append((job, best))
    if best:
        say('  job %02d k %.4f %-4s: BR(3e13) %.4f (cand %d, N_p %.3e GeV, z_p %.1f, f_need %.3f)'
            % (job['idx'], job['k'], job['ang'], best[0], best[1], best[2], best[3], best[4]))

# ---------------------------------------------------------------- T6: the threshold coupling
say('\nT6 (item 5). lambda_eff from BR_adm H(T_RH) = lam^2 m_phi beta^3/(16 pi); phi where lam phi/v_R = 0.95.')
for name, d in h3:
    job = d['job']
    w = d['frame']['w']
    vR = w / math.sqrt(2.0)
    best = None
    for ci, c in enumerate(d['candidates']):
        for r in c['h3']['rows']:
            if r.get('admitted') and (best is None or r['BR_adm'] < best['BR_adm']):
                best = r
    if best is None:
        continue
    r = best
    beta = math.sqrt(max(0.0, 1.0 - (2 * r['M_p'] / r['m_phi']) ** 2))
    H = math.sqrt(math.pi ** 2 * GSTAR / 90.0) * r['T_RH'] ** 2 / MPL_RED
    lam = math.sqrt(16 * math.pi * r['BR_adm'] * H / (r['m_phi'] * beta ** 3))
    phic = 0.95 * vR / lam
    say('  job %02d: beta^3 %.3e  lam_eff mine %.3e stored %.3e  phi(0.95) %.2e GeV  above-threshold lam %.3e'
        % (job['idx'], beta ** 3, lam, r.get('lam_eff', float('nan')), phic, lam * beta ** 1.5))

# ---------------------------------------------------------------- T7: GL-W's lowest window k per f
say('\nT7 (item 3). GL-W lowest window k = MWR_at_L_cross / m_R per Majorana coupling f (all cases and fits).')
with open(os.path.join(G, 'glw', 'glw_windows.json'), encoding='utf-8') as f:
    W = json.load(f)
mR = d07['frame']['M_WR'] / d07['job']['k']
byf = {}
for row in W['rows']:
    fv = row['case'][0]
    kl = row['window']['MWR_at_L_cross'] / mR
    byf.setdefault(fv, []).append(kl)
say('  m_R = %.6e GeV (from GL-NT frame)' % mR)
for fv in sorted(byf):
    say('  f = %-7g lowest k %.4f-%.4f over %d rows' % (fv, min(byf[fv]), max(byf[fv]), len(byf[fv])))

with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(lines) + '\n')

# ---------------------------------------------------------------- T2b: the type-II share over the H3 candidates
say('\nT2b (item 1 wording). Type-II share vt (M_3/w)/m_3 and vt over the H3 candidates (144) and the admitted fits.')
sh_all, sh_adm, vt_adm = [], [], []
for name, d in h3:
    w = d['frame']['w']
    for c in d['candidates']:
        f = c['k0']
        s = f['vt'] * (max(f['M']) / w) / (light(f['ml'])[2] * 1e-9)
        sh_all.append(s)
        if c['h3']['n_admitted'] > 0:
            sh_adm.append(s)
            vt_adm.append(f['vt'])
say('  all candidates: share %.2e - %.2e ; admitted fits (%d): share %.2e - %.2e (median %.2e), vt %.2e - %.2e GeV'
    % (min(sh_all), max(sh_all), len(sh_adm), min(sh_adm), max(sh_adm), sorted(sh_adm)[len(sh_adm) // 2],
       min(vt_adm), max(vt_adm)))

with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(lines) + '\n')
