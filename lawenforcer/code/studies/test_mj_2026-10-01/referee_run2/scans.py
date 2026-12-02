# Referee of Test M-J run 2: read-only summary of the stored n scans (no-fit points and item 2). Recomputes nothing.
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
RES = os.path.join(SR, 'results')
CURVES = ['Z1', 'Z2', 'Z3', 'Z4', 'Z5', 'Z6', 'F1', 'F2', 'F3', 'F4', 'F5', 'F6',
          'G0', 'V050', 'VM3', 'Vmix', 'VMPP-light', 'L1', 'L2', 'L3']
MT0 = 172.57
VERB = '--grid' in sys.argv
names = [a for a in sys.argv[1:] if not a.startswith('--')] or CURVES


def scan_of(p):
    if not isinstance(p, dict):
        return None, None
    if isinstance(p.get('item2'), dict):
        return p['item2'].get('scan'), 'item2'
    f = p.get('fit')
    if isinstance(f, dict) and f.get('method') == 'scan':
        return f, 'scan'
    return None, None


for name in names:
    d = json.load(open(os.path.join(RES, 'msj_curve_%s_run2.json' % name)))
    print('=' * 110)
    print(name, 'kappa_H', d['curve']['kappa_H'], 'fl', d['curve']['fl'])
    items = [('anchor', d['anchor'])] + sorted(d['points'].items(), key=lambda kv: float(kv[0]))
    for k, p in items:
        sc, kind = scan_of(p)
        if sc is None:
            continue
        g = sc.get('grid') or []
        solved = [r for r in g if r[1] is not None]
        ns = [r[0] for r in solved]
        cons = [r for r in solved if r[3]]
        # sign changes of h between adjacent solved points
        sgn = []
        for a, b in zip(solved[:-1], solved[1:]):
            if a[1] * b[1] <= 0:
                same = (a[2] > 0) == (b[2] > 0)
                sgn.append('%.2f-%.2f%s' % (a[0], b[0], '' if same else '(pole)'))
        roots = sc.get('roots')
        other = sc.get('other_roots')
        mx = max(solved, key=lambda r: r[1]) if solved else None
        mxc = max(cons, key=lambda r: r[1]) if cons else None
        print('%-7s %-5s status %-8s n %-8s grid %3d solved %3d n-range %s cons %3d (%s) maxMh %s maxMh_cons %s '
              'signchg %s brackets %s' % (
                  k, kind, p.get('status'), ('%.4f' % p['n']) if p.get('n') is not None else '-', len(g),
                  len(solved), ('%.2f-%.2f' % (min(ns), max(ns))) if ns else '-', len(cons),
                  ('%.2f-%.2f' % (min(r[0] for r in cons), max(r[0] for r in cons))) if cons else '-',
                  ('%.2f@n%.2f' % (mx[1] + 125.2, mx[0])) if mx else '-',
                  ('%.2f@n%.2f' % (mxc[1] + 125.2, mxc[0])) if mxc else '-', sgn, sc.get('brackets')))
        if roots is not None:
            for q in roots:
                print('          item2 root n %.5f Mt %.4f (%+.3f) consistent %s failing %s f_ktr %s' % (
                    q['n'], q['Mt'], q['Mt'] - MT0, q['consistent'], q.get('failing'),
                    ('%.3f' % q['f_ktr']) if q.get('f_ktr') is not None else None))
        if other:
            print('          other_roots', other)
        if VERB:
            for r in g:
                print('            n %.2f  Mh %s  lam_s %s  cons %s  %s' % (
                    r[0], ('%.3f' % (r[1] + 125.2)) if r[1] is not None else None,
                    ('%+.4f' % r[2]) if r[2] is not None else None, r[3], (r[4] or '')[:60]))
