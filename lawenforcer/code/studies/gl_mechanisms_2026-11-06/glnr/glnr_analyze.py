"""glnr_analyze.py -- Test GL-NR: the frozen decision rules (protocol s.5) applied to the decisive outputs
(search_out/job_*.json, carry_out/*.jsonl).  DECISIVE when run as a script: asserts the frozen prefix hash.
Output: glnr_analyze_run<N>_output.txt and GLNR_RESULTS_run<N>.json.

Classes (protocol s.4.1): H1 = history H1, absolute M_Delta band; H2 = history H2, absolute band; P_F = moving band,
either history.  Primary tail rule: tail stage iff z_start > 3 or M_i > M_WR/3 ('mov').
Admitted (the record's rule at k): accepted, R_lo >= R_thr, R_core_lo >= R_thr/2, not DL2, HIERARCHICAL, Delta <= 10,
vt > 0, P_F-consistent (sign and size window, the band in force).  Window pass: admitted at k in [1.14, 1.70] with
M_3 <= m3max(k).  Best fit: delta = 212 deg and s23^2 = 0.47 (cards at the NuFIT best fit).
"""
import sys
import json
import math
sys.dont_write_bytecode = True
import glnr_lib as L

B, np = L.B, L.np
R_THR = B.R_THR
K_LO, K_HI = 1.14, 1.70


def _admitted_fields(o):
    if not o or not o.get('accepted'):
        return False
    strict = (o['R_lo'] >= R_THR and o['R_core_lo'] >= R_THR / 2 and not o['DL2'] and o['hierarchical']
              and o['Delta'] <= B.TUNE)
    vt = o['sgn'] * o['avt'] if o.get('sgn') is not None else o.get('vt_used', 0.0)
    pf = o.get('pf') or {}
    return bool(strict and vt > 0 and pf.get('pf_consistent'))


def evaluations():
    """Every decisive evaluation as a flat dict: src, phase, hist, band, tail, k, bf, M3, admitted, window, out, e1."""
    out = []
    for p in sorted((L.GLNR / 'search_out').glob('job_*.json')):
        jb = json.loads(p.read_text(encoding='utf-8'))
        if jb.get('failed'):
            continue
        j = jb['job']
        for e in jb['res']['exact']:
            e = L.numeric(e)
            if 'M' not in e:
                continue
            M3 = max(e['M'])
            e2 = dict(e)
            e2['vt_used'] = e['sgn'] * e['avt']
            adm = _admitted_fields(e2)
            out.append(dict(src='search job %d' % j['idx'], phase='S', hist=j['hist'], band=j['band'], tail='mov',
                            k=j['k'], bf=(j['ang'] == 'BF'), M3=M3, admitted=adm,
                            window=bool(adm and M3 <= L.m3max(j['k']) and K_LO - 1e-12 <= j['k'] <= K_HI + 1e-12),
                            out=e2, e1=dict(e2, avt=e['avt'] / j['k']), job=j))
    for p in sorted((L.GLNR / 'carry_out').glob('*.jsonl')):
        for line in open(p, encoding='utf-8'):
            r = json.loads(line)
            if r.get('error'):
                out.append(dict(src=r['src'], phase=r['phase'], hist=r['hist'], band=r['band'], tail=r['tail'],
                                k=r['k'], bf=r['bf'], M3=None, admitted=False, window=False, out=None, e1=None,
                                error=r['error']))
                continue
            o = L.numeric(r['out'])
            M3 = max(o['M']) if o.get('M') else None
            adm = _admitted_fields(o)
            out.append(dict(src=r['src'], phase=r['phase'], hist=r['hist'], band=r['band'], tail=r['tail'], k=r['k'],
                            bf=r['bf'], M3=M3, admitted=adm,
                            window=bool(adm and M3 is not None and M3 <= L.m3max(r['k'])
                                        and K_LO - 1e-12 <= r['k'] <= K_HI + 1e-12),
                            out=o, e1=r['e1']))
    return out


def in_class(ev, c):
    if ev['tail'] != 'mov':
        return False
    if c == 'H1':
        return ev['hist'] == 'H1' and ev['band'] == 'abs'
    if c == 'H2':
        return ev['hist'] == 'H2' and ev['band'] == 'abs'
    return ev['band'] == 'mov'


def window_passes(primary_only=True, evs=None):
    evs = evaluations() if evs is None else evs
    out = []
    for ev in evs:
        if ev['window'] and (ev['tail'] == 'mov' or not primary_only):
            out.append(dict(ev, e1=ev['e1']))
    return out


def verdict_of(evs, c):
    wp = [ev for ev in evs if in_class(ev, c) and ev['window']]
    if any(ev['bf'] for ev in wp):
        return 'ADMITTED-BEST-FIT', wp
    if wp:
        return 'ADMITTED-ANGLES-FREE', wp
    return 'EXCLUDED', wp


def gap_of(evs, c, bf=None):
    """Smallest M_3 / m3max(k) over the admitted evaluations of class c (any M_3), with the minimiser."""
    best = None
    for ev in evs:
        if not (in_class(ev, c) and ev['admitted'] and ev['M3'] is not None):
            continue
        if bf is not None and ev['bf'] != bf:
            continue
        r = ev['M3'] / L.m3max(ev['k'])
        if best is None or r < best[0]:
            best = (r, ev)
    return best


def fmt_ev(ev):
    o = ev['out']
    return ('%s | %s %s k %.4f | M_3 %.4e (m3max %.4e, ratio %.4f, f_need %.4f) | M %s | R_lo %.3f R_core_lo %.3f | '
            'vt %.3e | delta %.1f deg s23 %.3f m_1 %.3f meV | P_F %s window %s' % (
                ev['src'], ev['hist'], ev['band'], ev['k'], ev['M3'], L.m3max(ev['k']), ev['M3'] / L.m3max(ev['k']),
                L.FCAP * ev['M3'] / L.m3max(ev['k']), ['%.3e' % x for x in o['M']], o['R_lo'], o['R_core_lo'],
                o['sgn'] * o['avt'], math.degrees(o['delta']), o['s23'], 1e3 * o['ml'],
                (o.get('pf') or {}).get('verdict'), ['%.3e' % x for x in (o.get('pf') or {}).get('window_abs_vt', [])]))


def main():
    H = L.assert_frozen()
    run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    sys.stdout = L.Tee(L.GLNR / ('glnr_analyze_run%d_output.txt' % run))
    print('GL-NR analysis run %d, %s, prefix %s' % (run, L.utc(), H))
    evs = evaluations()
    nerr = sum(1 for ev in evs if ev.get('error'))
    print('evaluations: %d (search exact points %d, carry-over %d) ; evaluation errors %d' % (
        len(evs), sum(1 for ev in evs if ev['phase'] == 'S'), sum(1 for ev in evs if ev['phase'] != 'S'), nerr))
    res = dict(prefix=H, n_evaluations=len(evs), n_errors=nerr, classes={})
    for c in ('H1', 'H2', 'P_F'):
        v, wp = verdict_of(evs, c)
        print('\nCLASS %s: %s (%d window passes)' % (c, v, len(wp)))
        for ev in sorted(wp, key=lambda x: (not x['bf'], x['M3']))[:40]:
            print('   ' + fmt_ev(ev))
        g_all, g_bf = gap_of(evs, c), gap_of(evs, c, bf=True)
        for tag, g in (('any angles', g_all), ('best fit', g_bf)):
            if g:
                print('   gap (%s): smallest admitted M_3 / m3max(k) = %.4f -> %s' % (tag, g[0], fmt_ev(g[1])))
            else:
                print('   gap (%s): no admitted evaluation' % tag)
        res['classes'][c] = dict(verdict=v, n_window=len(wp), gap_any=g_all[0] if g_all else None,
                                 gap_bf=g_bf[0] if g_bf else None,
                                 window_passes=[fmt_ev(ev) for ev in wp])
    order = ['ADMITTED-BEST-FIT', 'ADMITTED-ANGLES-FREE', 'EXCLUDED']
    overall = min((res['classes'][c]['verdict'] for c in res['classes']), key=order.index)
    print('\nOVERALL (union of the classes): %s' % overall)
    res['overall'] = overall
    absb = min((res['classes'][c]['verdict'] for c in ('H1', 'H2')), key=order.index)
    print('Readings: absolute band alone (H1, H2): %s ; moving band alone (P_F): %s' % (absb, res['classes']['P_F']['verdict']))
    res['reading_abs'] = absb
    # per k: smallest admitted M_3 per class and angle setting
    print('\nSmallest admitted M_3 at each k (any source), against m3max(k):')
    ks = sorted({round(ev['k'], 4) for ev in evs if ev['M3'] is not None})
    for c in ('H1', 'H2', 'P_F'):
        for bf in (True, False):
            row = []
            for k in (1.14, 1.25, 1.40, 1.55, 1.70):
                m = [ev['M3'] for ev in evs if in_class(ev, c) and ev['admitted'] and ev['bf'] == bf
                     and abs(ev['k'] - k) < 1e-9]
                row.append('%.2f: %s' % (k, ('%.3e' % min(m)) if m else '-'))
            print('   %-3s %-9s %s' % (c, 'best-fit' if bf else 'free', ' | '.join(row)))
    print('   m3max: ' + ' | '.join('%.2f: %.3e' % (k, L.m3max(k)) for k in (1.14, 1.25, 1.40, 1.55, 1.70)))
    # search jobs
    print('\nSearch jobs (label by the record\'s rule, counts):')
    for p in sorted((L.GLNR / 'search_out').glob('job_*.json')):
        jb = json.loads(p.read_text(encoding='utf-8'))
        j = jb['job']
        if jb.get('failed'):
            print('   job %2d FAILED' % j['idx'])
            continue
        ex = jb['extra']
        accw = [L.numeric(e) for e in jb['res']['exact'] if e.get('accepted')]
        best = max([e['R_lo'] for e in accw], default=float('nan'))
        besth = max([e['R_hi'] for e in accw], default=float('nan'))
        print('   job %2d k %.2f %s %s %-4s: %-15s %5.0f s | exact %3d acc %3d pass %3d strict %3d | best R_lo %.3g R_hi %.3g'
              % (j['idx'], j['k'], j['hist'], j['band'], j['ang'], jb['label'], jb['seconds'], ex['n_exact'],
                 ex['n_accepted'], ex['n_passing'], ex['n_strict'], best, besth))
    # tail-rule reading
    tl = [ev for ev in evs if ev['tail'] == 'abs']
    if tl:
        print('\nTail-rule reading (M_i > m_R/3): %d window passes re-evaluated, %d still window passes' % (
            len(tl), sum(1 for ev in tl if ev['window'])))
    # running margin
    wpall = [ev for ev in evs if ev['window'] and ev['tail'] == 'mov']
    if wpall:
        thin = [ev for ev in wpall if ev['M3'] > 0.975 * L.m3max(ev['k'])]
        print('Running margin: %d of %d window passes have M_3 > 0.975 m3max(k)' % (len(thin), len(wpall)))
    (L.GLNR / ('GLNR_RESULTS_run%d.json' % run)).write_text(json.dumps(L.jsonable(res), indent=1), encoding='utf-8')
    print('done %s' % L.utc())


if __name__ == '__main__':
    main()
