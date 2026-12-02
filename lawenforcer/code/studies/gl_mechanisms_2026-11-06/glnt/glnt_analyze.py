"""glnt_analyze.py -- Test GL-NT: the frozen decision rules (protocol s.5) applied to the decisive outputs (DECISIVE;
asserts the frozen prefix hash).  Reads k0_out/k0_job_XX_run<K0RUN>.json, h3_out/h3_job_XX_run<H3RUN>.json (if any) and
thermal_out/thermal_job_XX_run<THRUN>.json (if any).
Usage: py -3.11 -B glnt_analyze.py RUN K0RUN H3RUN THRUN.  Output: glnt_analyze_run<N>_output.txt, GLNT_RESULTS_run<N>.json.
"""
import sys
import json
import math

sys.dont_write_bytecode = True
import glnt_lib as L                                    # noqa: E402

B, np = L.B, L.np


def num(o):
    """Undo bau_common._jsonable's strings for non-finite floats ('inf', '-inf', 'nan'), recursively."""
    if isinstance(o, dict):
        return {k: num(v) for k, v in o.items()}
    if isinstance(o, list):
        return [num(v) for v in o]
    if isinstance(o, str) and o in ('inf', '-inf', 'nan'):
        return float(o)
    return o


def load(folder, pat):
    d = L.GLNT / folder
    if not d.exists():
        return []
    return [num(json.loads(p.read_text(encoding='utf-8'))) for p in sorted(d.glob(pat))]


def fmt(x, f='%.4g'):
    if x is None:
        return 'None'
    if isinstance(x, float) and not math.isfinite(x):
        return str(x)
    return f % x


def main():
    run, k0run, h3run, thrun = (int(a) for a in sys.argv[1:5])
    HASH = L.assert_frozen()
    sys.stdout = L.Tee(L.out_path('glnt_analyze_run%d_output.txt' % run))
    print('GL-NT analysis run %d (K0 run %d, H3 run %d, thermal run %d) %s ; prefix %s'
          % (run, k0run, h3run, thrun, L.utc(), HASH))
    k0 = load('k0_out', 'k0_job_*_run%d.json' % k0run)
    h3 = load('h3_out', 'h3_job_*_run%d.json' % h3run)
    th = load('thermal_out', 'thermal_job_*_run%d.json' % thrun)
    RES = dict(prefix=HASH, k0_run=k0run, h3_run=h3run, thermal_run=thrun)

    # -------------------------------------------------------------------------------------------------------- K0
    print('\n1. GATE K0: fits under X1 + X2 (window cap, vt > 0, Delta <= 10, P_F-consistent with Lambda_beta in '
          '[Lambda_b,min(k), Lambda_b,max(k)] and M_Delta in [%.5f, 3] M_WR)' % L.FLOOR)
    k0rows, failed = [], []
    for r in sorted(k0, key=lambda r: r['job']['idx']):
        j = r['job']
        if r.get('failed'):
            failed.append('K0 job %d' % j['idx'])
            print('  job %2d k %.4f %-4s FAILED: %s' % (j['idx'], j['k'], j['ang'], r['error'].strip().splitlines()[-1]))
            continue
        b = r.get('best') or {}
        parts = {'f_hi': b.get('f_hi'), 'f_lo': b.get('f_lo'), 'f_cap': b.get('f_cap')}
        fin = {kk: v for kk, v in parts.items() if v is not None and math.isfinite(v)}
        binding = min(fin, key=fin.get) if fin else None
        dg = r['diagnostics']
        qual = 'CERTIFIED-SEARCH' if (dg['seed_agreement'] and dg['prefix']) else 'SEARCH-LIMITED'
        lab = 'FITS' if r['n_fits'] > 0 else 'NO-FIT (%s)' % qual
        fits = [e for e in r['exact'] if e.get('fit')]
        row = dict(idx=j['idx'], k=j['k'], ang=j['ang'], n_fits=r['n_fits'], n_exact=r['n_exact'],
                   F_max=r['F_exact_max'], binding=binding, parts=parts, label=lab, qualifier=qual, diagnostics=dg,
                   best=dict(cls=b.get('cls'), M=b.get('M'), ratio=b.get('M3_over_m3max'), vt=b.get('vt'),
                             f_need=b.get('f_need'), delta_deg=math.degrees(b['delta']) if b.get('delta') else None,
                             s23=b.get('s23'), ml=b.get('ml')),
                   fit_classes=sorted({int(e['cls']) for e in fits}),
                   fit_ratio_range=((min(e['M3_over_m3max'] for e in fits), max(e['M3_over_m3max'] for e in fits))
                                    if fits else None))
        k0rows.append(row)
        print('  job %2d k %.4f %-4s: %-29s exact %3d fits %3d ; F_max %+.4f (binding %s: f_hi %s f_lo %s f_cap %s) ; '
              'best cls %s M_3 %s M_3/m3max %s vt %s ; seed best %s ; prefix %s'
              % (j['idx'], j['k'], j['ang'], lab, r['n_exact'], r['n_fits'], r['F_exact_max'], binding,
                 fmt(parts['f_hi']), fmt(parts['f_lo']), fmt(parts['f_cap']), b.get('cls'),
                 fmt(b['M'][2], '%.4e') if b.get('M') else None, fmt(b.get('M3_over_m3max')), fmt(b.get('vt'), '%.3e'),
                 {kk: round(v, 4) for kk, v in dg['seed_best'].items()}, dg['prefix']))
    k0_ang = {a: any(x['n_fits'] > 0 for x in k0rows if x['ang'] == a) for a in ('BF', 'FREE')}
    complete = (len(k0rows) == 12 and not failed)
    print('  K0 per angle setting: BF %s ; FREE %s ; %d of 12 jobs ; failed %s'
          % ('FITS' if k0_ang['BF'] else 'NO-FIT', 'FITS' if k0_ang['FREE'] else 'NO-FIT', len(k0rows), failed))
    RES['K0'] = dict(rows=k0rows, per_angle={a: ('FITS' if v else 'NO-FIT') for a, v in k0_ang.items()},
                     complete=complete)

    # -------------------------------------------------------------------------------------------------------- H3
    print('\n2. H3 (only where K0 found fits)')
    rows_all, adm = [], {'BF': [], 'FREE': []}
    fit_adm = {'BF': 0, 'FREE': 0}
    for r in sorted(h3, key=lambda r: r['job']['idx']):
        j = r['job']
        if r.get('failed'):
            failed.append('H3 job %d' % j['idx'])
            print('  H3 job %d FAILED: %s' % (j['idx'], r['error'].strip().splitlines()[-1]))
            continue
        nf = 0
        for c in r['candidates']:
            hr = c.get('h3') or {}
            e0 = c.get('k0') or {}
            any_adm = False
            for row in hr.get('rows', []):
                if 'BR_adm' not in row:
                    continue
                row = dict(row, job=j['idx'], k=j['k'], ang=j['ang'], src=c['src'], cls=c['cls'], M=hr.get('M'),
                           delta_deg=math.degrees(e0['delta']) if e0.get('delta') is not None else None,
                           s23=e0.get('s23'), ml=e0.get('ml'), vt=e0.get('vt'), F=e0.get('F'),
                           f_need=(L.GR_W1 * hr['M'][2] / (j['k'] * L.MR0)) if hr.get('M') else None)
                rows_all.append(row)
                if row['constraints_ok'] and row['admitted']:
                    adm[j['ang']].append(row)
                    any_adm = True
            nf += int(any_adm)
        fit_adm[j['ang']] += nf
        print('  H3 job %2d k %.4f %-4s: K0 fits %d ; candidates %d ; H3-ADMITTED candidate fits %d'
              % (j['idx'], j['k'], j['ang'], r['n_k0_fits'], len(r['candidates']), nf))

    def verdict(a):
        if not k0_ang[a]:
            return 'NO-FIT'
        if adm[a]:
            return 'READMITTED-BEST-FIT' if a == 'BF' else 'READMITTED-ANGLES-FREE'
        return 'EXCLUDED'
    v_bf, v_free = verdict('BF'), verdict('FREE')
    if not k0_ang['BF'] and not k0_ang['FREE']:
        overall = 'NO-FIT'
    elif adm['BF']:
        overall = 'READMITTED-BEST-FIT'
    elif adm['FREE']:
        overall = 'READMITTED-ANGLES-FREE'
    else:
        overall = 'EXCLUDED'
    if failed or not complete:
        overall += ' (INCOMPLETE: %s)' % failed
    print('\n3. VERDICT (frozen rules): overall %s ; best-fit angles: %s ; angles free: %s' % (overall, v_bf, v_free))
    mech = {}
    for a in ('BF', 'FREE'):
        rows = adm[a]
        mech[a] = dict(n_rows=len(rows), n_fits=fit_adm[a], n_BR0=sum(1 for x in rows if x['BR_adm'] == 0.0),
                       n_BRpos=sum(1 for x in rows if x['BR_adm'] > 0.0))
        if rows:
            print('  %s: admitted (fit, producer, T_RH) rows %d over %d fits ; BR_adm = 0 (zero-abundance thermal at that '
                  'T_RH): %d ; BR_adm > 0 (non-thermal needed): %d' % (a, len(rows), fit_adm[a], mech[a]['n_BR0'],
                                                                      mech[a]['n_BRpos']))
            for x in sorted(rows, key=lambda x: x['BR_adm'])[:15]:
                print('    k %.4f %s cls %d p %d M_p %.3e z_p %.3g T_RH %.3e m_phi %.3e BR_adm %.3e BR_req %.3e '
                      'R_lo %.3f delta %s s23 %s M %s f_need %.3f Lambda5/m_phi %.3g'
                      % (x['k'], x['src'], x['cls'], x['p'], x['M_p'], x['z_p'], x['T_RH'], x['m_phi'], x['BR_adm'],
                         x['BR_req'], x['at_adm']['R_lo'] if x.get('at_adm') else float('nan'), fmt(x['delta_deg']),
                         fmt(x['s23']), ['%.3e' % m for m in x['M']], x['f_need'], x['Lambda5_over_mphi']))
    RES['verdict'] = dict(overall=overall, BF=v_bf, FREE=v_free, mechanism=mech)

    # -------------------------------------------------------------------------------------------------------- per k
    print('\n4. Smallest BR per k (rows meeting every constraint; BR_req: R_lo >= R_thr alone; BR_adm: full admission)')
    perk = {}
    for kk in sorted({x['k'] for x in rows_all}):
        rk = [x for x in rows_all if x['k'] == kk and x['constraints_ok']]
        out = {}
        for a in ('BF', 'FREE', 'any'):
            ra = [x for x in rk if a == 'any' or x['ang'] == a]
            if not ra:
                continue
            bq = min(ra, key=lambda x: x['BR_req'])
            ba = min(ra, key=lambda x: x['BR_adm'])
            out[a] = dict(BR_req=bq['BR_req'], BR_req_row=dict(p=bq['p'], z_p=bq['z_p'], T_RH=bq['T_RH'], cls=bq['cls']),
                          BR_adm=ba['BR_adm'], BR_adm_row=dict(p=ba['p'], z_p=ba['z_p'], T_RH=ba['T_RH'], cls=ba['cls']))
            print('  k %.4f %-4s: min BR_req %s (p %d, z_p %.3g, T_RH %.3e) ; min BR_adm %s (p %d, z_p %.3g)'
                  % (kk, a, fmt(bq['BR_req'], '%.3e'), bq['p'], bq['z_p'], bq['T_RH'], fmt(ba['BR_adm'], '%.3e'),
                     ba['p'], ba['z_p']))
        perk[kk] = out
    RES['per_k'] = perk

    # -------------------------------------------------------------------------------------------------------- readings
    print('\n5. Readings (not verdicts)')
    bench = [x for x in rows_all if x['constraints_ok'] and x['m_phi'] <= L.M_PHI_R2]
    if bench:
        b = min(bench, key=lambda x: x['BR_req'] * L.M_PHI_R2 / x['m_phi'])
        ba = min(bench, key=lambda x: x['BR_adm'] * L.M_PHI_R2 / x['m_phi'])
        print('  (a) R^2 benchmark m_phi = %.1e GeV (producers with 1.001 x 2 M_p <= m_phi): min BR_req %s (k %.4f p %d '
              'z_p %.3g) ; min BR_adm %s' % (L.M_PHI_R2, fmt(b['BR_req'] * L.M_PHI_R2 / b['m_phi'], '%.3e'), b['k'],
                                             b['p'], b['z_p'], fmt(ba['BR_adm'] * L.M_PHI_R2 / ba['m_phi'], '%.3e')))
        RES['bench'] = dict(BR_req=b['BR_req'] * L.M_PHI_R2 / b['m_phi'], BR_adm=ba['BR_adm'] * L.M_PHI_R2 / ba['m_phi'])
    else:
        print('  (a) R^2 benchmark: no evaluated row has 1.001 x 2 M_p <= %.1e GeV' % L.M_PHI_R2)
    nocap = [x for x in rows_all if all(v for kk, v in x['constraints'].items() if kk != 'mphi_le_max')]
    na = [x for x in nocap if math.isfinite(x['BR_adm']) and x['BR_adm'] <= 1.0]
    print('  (b) without the cap m_phi <= %.1e GeV: admitted rows %d (with the cap %d)'
          % (L.M_PHI_MAX, len(na), len(adm['BF']) + len(adm['FREE'])))
    nt_t = [x for x in rows_all if x['constraints_ok'] and math.isfinite(x['BR_adm_nt_tail']) and x['BR_adm_nt_tail'] <= 1]
    print('  (c) non-thermal part counted as tail when M_p > M_WR/3: admitted rows %d' % len(nt_t))
    fn = sorted({round(x['f_need'], 4) for x in adm['BF'] + adm['FREE'] if x['f_need'] is not None})
    print('  (d) f_need = g_R M_3/M_WR of the admitted fits: %s (W1 grid cap %.4f ; GL-Z D5 limit ~%.2f)'
          % (fn[:20], L.FCAP, L.GZ_D5))
    RES['readings'] = dict(nocap_admitted=len(na), nt_tail_admitted=len(nt_t), f_need_admitted=fn)

    # -------------------------------------------------------------------------------------------------------- thermal
    print('\n6. Cross-check: the K0 fits under H1 and H2 (X1 + X2 frame)')
    tsum = {}
    for r in sorted(th, key=lambda r: r['job']['idx']):
        j = r['job']
        for h in ('H1', 'H2'):
            vals = [x[h] for x in r['rows'] if 'R_lo' in x[h]]
            ns = sum(1 for x in r['rows'] if x[h].get('strict'))
            mlo = max([v['R_lo'] for v in vals], default=None)
            mhi = max([v['R_hi'] for v in vals], default=None)
            tsum['%d %s' % (j['idx'], h)] = dict(n=len(vals), strict=ns, R_lo_max=mlo, R_hi_max=mhi)
            print('  job %2d k %.4f %-4s %s: fits evaluated %d ; strict passes %d ; largest R_lo %s ; largest R_hi %s'
                  % (j['idx'], j['k'], j['ang'], h, len(vals), ns, fmt(mlo), fmt(mhi)))
    if not th:
        print('  (no thermal cross-check outputs: no K0 fits, or not run)')
    RES['thermal'] = tsum
    (L.GLNT / ('GLNT_RESULTS_run%d.json' % run)).write_text(json.dumps(L.jsonable(RES), indent=1), encoding='utf-8')
    print('\ndone %s' % L.utc())


if __name__ == '__main__':
    main()
