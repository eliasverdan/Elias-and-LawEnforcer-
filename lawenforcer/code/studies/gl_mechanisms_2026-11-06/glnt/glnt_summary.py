"""glnt_summary.py -- Test GL-NT post-hoc read-out (written after the decisive runs; NOT decisive; it decides nothing and
changes no rule): tables for the report from k0_out/, h3_out/, thermal_out/ (run 1).  It reads stored outputs only.
- K0: per job the fits' spectra, vt, m_1 and f_need ranges.
- H3: per job and angle setting the best admitted row (producer, z_p, T_RH, BR_adm, R at BR = 0 and at BR_adm, the
  regime options, DL2, HIERARCHICAL, PROMPT, Lambda_5/m_phi), how many candidates are admitted (K0 fits vs search fits),
  the producers of admitted rows, the BR = 0 rows; the smallest BR_adm per k; the windows of z_p that admit.
- Reading: admitted fits at k >= 1.1408 (inside GL-W's window for every Majorana case of its grid).
Usage: py -3.11 -B glnt_summary.py RUN.  Output: glnt_summary_run<N>_output.txt.
"""
import sys
import json
import math

sys.dont_write_bytecode = True
import glnt_lib as L                                    # noqa: E402
import glnt_analyze as A                                # noqa: E402

run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
sys.stdout = L.Tee(L.out_path('glnt_summary_run%d_output.txt' % run))
print('GL-NT post-hoc read-out run %d %s (not decisive)' % (run, L.utc()))
k0 = sorted(A.load('k0_out', 'k0_job_*_run1.json'), key=lambda r: r['job']['idx'])
h3 = sorted(A.load('h3_out', 'h3_job_*_run1.json'), key=lambda r: r['job']['idx'])
th = sorted(A.load('thermal_out', 'thermal_job_*_run1.json'), key=lambda r: r['job']['idx'])

print('\nK0 fits per job (exact fits only)')
for r in k0:
    fits = [e for e in r['exact'] if e.get('fit')]
    if not fits:
        print('  job %2d: no fits' % r['job']['idx'])
        continue

    def rng(key, i=None):
        v = [e[key][i] if i is not None else e[key] for e in fits]
        return min(v), max(v)
    print('  job %2d k %.4f %-4s: %2d fits, classes %s ; M1 %.2e-%.2e M2 %.2e-%.2e M3 %.2e-%.2e GeV ; vt %.2e-%.2e GeV ; '
          'm1 %.2f-%.2f meV ; f_need %.4f-%.4f ; delta %.0f-%.0f deg ; s23 %.3f-%.3f'
          % ((r['job']['idx'], r['job']['k'], r['job']['ang'], len(fits), sorted({e['cls'] for e in fits}))
             + rng('M', 0) + rng('M', 1) + rng('M', 2) + rng('vt') + tuple(1e3 * x for x in rng('ml')) + rng('f_need')
             + tuple(math.degrees(x) for x in rng('delta')) + rng('s23')))

print('\nH3 per job')
best_by_k = {}
for r in h3:
    j = r['job']
    cand = r['candidates']
    n_adm_k0 = n_adm_s = 0
    prods = {}
    rows_adm = []
    for c in cand:
        rows = [x for x in (c.get('h3') or {}).get('rows', []) if 'BR_adm' in x]
        adm = [x for x in rows if x['constraints_ok'] and x['admitted']]
        if adm:
            if c['src'] == 'K0 fit':
                n_adm_k0 += 1
            else:
                n_adm_s += 1
        for x in adm:
            prods[x['p']] = prods.get(x['p'], 0) + 1
            rows_adm.append((x, c))
    print('  job %2d k %.4f %-4s: candidates %d (K0 fits %d, search %d) ; admitted fits: K0 %d, search %d ; admitted rows '
          '%d by producer %s ; BR_adm = 0 rows %d'
          % (j['idx'], j['k'], j['ang'], len(cand), sum(1 for c in cand if c['src'] == 'K0 fit'),
             sum(1 for c in cand if c['src'] != 'K0 fit'), n_adm_k0, n_adm_s, len(rows_adm), dict(sorted(prods.items())),
             sum(1 for x, c in rows_adm if x['BR_adm'] == 0.0)))
    if rows_adm:
        x, c = min(rows_adm, key=lambda q: q[0]['BR_adm'])
        e0 = c['k0']
        M = c['h3']['M']
        print('     best: %s cls %d M (%.3e, %.3e, %.3e) ; m_1 %.2f meV delta %.1f deg s23 %.3f vt %.2e ; producer %d '
              'M_p %.3e z_p %.3g T_RH %.3e m_phi %.3e N1 %.3g ; BR_adm %.4e BR_req %.4e ; R_lo(0) %.3e R_lo(BR_adm) %.4f '
              'R_core_lo %.4f R_hi %.3f ; regime options %s ; DL2_max %.3f ; relevant %s ; hier %s ; K_p %.3g prompt %.3g ; '
              'Lambda5/m_phi %.3g ; f_need %.4f'
              % (c['src'], c['cls'], M[0], M[1], M[2], 1e3 * e0['ml'], math.degrees(e0['delta']), e0['s23'], e0['vt'],
                 x['p'], x['M_p'], x['z_p'], x['T_RH'], x['m_phi'], x['N1'], x['BR_adm'], x['BR_req'],
                 x['at0']['R_lo'], x['at_adm']['R_lo'], x['at_adm']['R_core_lo'], x['at_adm']['R_hi'], x['r_opts'],
                 x['at_adm']['DL2_max'], x['at_adm']['relevant'], x['at_adm']['hierarchical'], x['K_p'], x['prompt'],
                 x['Lambda5_over_mphi'], L.GR_W1 * M[2] / (j['k'] * L.MR0)))
        zs = sorted({round(q[0]['z_p'], 3) for q in rows_adm if q[1] is c})
        print('     admitted z_p of that fit: %s' % zs)
        best_by_k.setdefault(j['k'], {})[j['ang']] = x['BR_adm']

print('\nSmallest BR_adm per k (BF / FREE)')
for kk in sorted(best_by_k):
    print('  k %.4f: BF %s ; FREE %s' % (kk, best_by_k[kk].get('BF'), best_by_k[kk].get('FREE')))
print('\nReading: admitted at k >= 1.1408 (every GL-W Majorana case in band): BF %s ; FREE %s'
      % (any(v.get('BF') is not None for kk, v in best_by_k.items() if kk >= 1.1408),
         any(v.get('FREE') is not None for kk, v in best_by_k.items() if kk >= 1.1408)))

print('\nThermal cross-check: largest R_lo and R_hi per history over all evaluated K0 fits')
for h in ('H1', 'H2'):
    vals = [x[h] for r in th for x in r['rows'] if 'R_lo' in x[h]]
    print('  %s: %d fits ; strict %d ; max R_lo %.4g ; max R_hi %.4g' % (h, len(vals), sum(1 for v in vals if v['strict']),
                                                                     max(v['R_lo'] for v in vals),
                                                                     max(v['R_hi'] for v in vals)))
print('\ndone %s' % L.utc())
