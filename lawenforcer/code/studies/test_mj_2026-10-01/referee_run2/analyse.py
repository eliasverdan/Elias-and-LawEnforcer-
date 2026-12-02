# Referee of Test M-J run 2: tables from my engine outputs (out*.jsonl). No engine import.
# For every n scan: the rows, the refined roots, and -- where a scan was not refined -- the roots by linear
# interpolation between adjacent rows (marked "interp"; error of order 1e-3 in n).
import json, glob, os

HERE = os.path.dirname(os.path.abspath(__file__))
MT0, HALF, KILL, MH = 172.57, 0.58, 0.961, 125.20


def tag(mt):
    d = abs(mt - MT0)
    return 'IN W_exp' if d <= HALF else ('in kill window' if d <= KILL else 'outside')


recs = []
for f in sorted(glob.glob(os.path.join(HERE, 'out*.jsonl'))):
    for ln in open(f):
        d = json.loads(ln)
        d['_file'] = os.path.basename(f)
        recs.append(d)

print('REPLAYS (the frozen fit rule from the stored snapshot of a neighbouring point; off-grid log10 k = POST HOC)')
for d in recs:
    if d.get('job') != 'replay':
        continue
    if d.get('exception'):
        print('  %s %s %s EXCEPTION %s' % (d['_file'], d.get('curve'), d.get('logk'), d['exception']))
        continue
    r, s, df = d.get('rec') or {}, d.get('stored') or {}, d.get('diff') or {}
    print('  %-12s %-4s log10 k %.4f from %s (item2 %s): status %s, %s, %s iterations, %.0f s' % (
        d['_file'], d['curve'], d['logk'], d['start_from'], d['item2'], d['status'], d['fit'], d['iterations'],
        d['wall_s']))
    if r:
        print('      mine   n* %.12f  M_h %.6f  M_t %.6f  consistent %s (a %s b %s c %s d %s)  lam_s %+.6f  f(k_tr) %.4f'
              '  min c_Phi1 %+.3e' % (d['n'], r['Mh'], r['Mt'], r['consistent'], r['a'], r['b'], r['c'], r['d'],
                                      r['lam_s'], r['f_ktr'], r['PS_min_lam_h']))
    if s.get('Mt') is not None:
        print('      stored n* %.12f  M_h %.6f  M_t %.6f  consistent %s (a %s b %s c %s d %s)  lam_s %+.6f' % (
            s['n'], s['Mh'], s['Mt'], s['consistent'], s['a'], s['b'], s['c'], s['d'], s['lam_s']))
        print('      differences: dn %.2e  dM_t %.2e  dM_h %.2e  dlam_s %.2e  same flags %s' % (
            df['dn'], df['dMt'], df['dMh'], df['dlam_s'], df['same_flags']))

print()
print('N SCANS (Q solves at fixed n; M_h target 125.20; roots: refined by brentq + the engine\'s validation, or interp)')
allroots = []
for d in recs:
    if d.get('job') == 'census' and not d.get('exception'):
        print('  %s  %s  log10 k = %.4f  CENSUS-STYLE (the engine census_scan; POST HOC): grid %s, solved %s, coverage %s, '
              'largest consistent M_h %.3f, %.0f s' % (d['_file'], d['curve'], d['logk'], d['n_grid'], d['n_grid_solved'],
                                                       json.dumps(d.get('coverage'))[:160], d['max_Mh_consistent_grid'],
                                                       d['wall_s']))
        ns = [g[0] for g in d['grid'] if g[1] is not None]
        print('      n solved from %.2f to %.2f ; brackets %s ; rejected %s' % (min(ns), max(ns), d['brackets'],
                                                                              d['rejected']))
        for q in d['roots']:
            print('      CENSUS ROOT n %.6f  M_h %.4f  M_t %.4f (%+.3f)  %s ; consistent %s ; failing %s ; f(k) %.3f' % (
                q['n'], q['Mh'], q['Mt'], q['Mt'] - MT0, tag(q['Mt']), q['consistent'], q['failing'], q['f_ktr']))
        continue
    if d.get('job') != 'nscan':
        continue
    if d.get('exception'):
        print('  %s %s %s EXCEPTION %s' % (d['_file'], d.get('curve'), d.get('logk'), d['exception']))
        continue
    tg = d.get('target_override')
    print('  %s  %s  log10 k = %.4f  %s%s' % (d['_file'], d['curve'], d['logk'], d.get('tag') or '',
                                             ('  [target %.5f eV: POST HOC]' % tg) if tg else ''))
    rows = sorted([r for r in d['rows'] if 'error' not in r], key=lambda r: r['n'])
    for r in sorted(d['rows'], key=lambda r: r['n']):
        if 'error' in r:
            print('      n %.4f  no Q solution (%s)' % (r['n'], r['error'][:70]))
        else:
            print('      n %.4f  M_h %8.4f  M_t %8.4f  cons %-5s %s lam_s %+.4f f(k) %.3f minPhi %+.2e phid %+.3f '
                  'kHpos %.2f lightmin %+.2e' % (
                      r['n'], r['Mh'], r['Mt'], r['consistent'],
                      ''.join(x for x in 'abcd' if r[x] is False) or '-', r['lam_s'], r['f_ktr'], r['PS_min_lam_h'],
                      r['phid'], r['kHpos'] if r['kHpos'] is not None else float('nan'),
                      r['PS_min_lam_light_tree']))
    if rows:
        mx = max(rows, key=lambda r: r['Mh'])
        print('      largest M_h on the scan: %.4f at n = %.2f' % (mx['Mh'], mx['n']))
    got = []
    for q in d['roots']:
        if 'error' in q:
            print('      ROOT bracket %s: error %s' % (q['bracket'], q['error'][:80]))
            continue
        got.append(tuple(q['bracket']))
        print('      ROOT (refined) n %.6f  M_h %.5f  M_t %.4f (%+.3f)  %s ; valid %s ; consistent %s ; phid %+.3f ; '
              'kHpos %.2f ; f(k) %.3f ; lam_s %+.4f ; c_light %s ; min c_Phi1 %+.2e' % (
                  q['n'], q['Mh'], q['Mt'], q['Mt'] - MT0, tag(q['Mt']), q['valid'], q['consistent'], q['phid'],
                  q['kHpos'], q['f_ktr'], q['lam_s'], q['c_light'], q['PS_min_lam_h']))
        allroots.append((d['curve'], d['logk'], tg, 'refined', q['n'], q['Mt'], q['consistent'] and q['valid'], q['phid']))
    for a, b in zip(rows[:-1], rows[1:]):
        if (a['Mh'] - MH) * (b['Mh'] - MH) <= 0 and (a['n'], b['n']) not in got and b['n'] - a['n'] < 0.11:
            t = (MH - a['Mh']) / (b['Mh'] - a['Mh'])
            n = a['n'] + t * (b['n'] - a['n'])
            mt = a['Mt'] + t * (b['Mt'] - a['Mt'])
            ph = a['phid'] + t * (b['phid'] - a['phid'])
            cons = bool(a['consistent'] and b['consistent'])
            print('      ROOT (interp)  n %.4f  M_t %.3f (%+.3f)  %s ; both neighbours consistent %s ; phid %+.3f' % (
                n, mt, mt - MT0, tag(mt), cons, ph))
            allroots.append((d['curve'], d['logk'], tg, 'interp', n, mt, cons, ph))

print()
print('SUMMARY OF ROOTS (curve, log10 k, target override, how, n, M_t, consistent, phid, where)')
for r in sorted(allroots, key=lambda r: (r[0], r[2] or 0, r[1], -r[4])):
    print('  %-4s %-8.4f %-8s %-7s n %.5f  M_t %.4f  consistent %-5s phid %+.3f  %s' % (
        r[0], r[1], ('%.5f' % r[2]) if r[2] else '-', r[3], r[4], r[5], r[6], r[7], tag(r[5])))
