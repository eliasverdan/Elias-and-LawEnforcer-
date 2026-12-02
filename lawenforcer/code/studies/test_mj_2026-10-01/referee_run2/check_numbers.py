# Referee of Test M-J run 2 (Q5, Q6, Q10): the numbers of "Results of run 2" recomputed from the stored curve records
# by my own code (no engine import, no fit). Prints what each sentence of the write-up needs.
import json, os, math

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
RES = os.path.join(SR, 'results')
MT0, HALF, KILL, LANCH = 172.57, 0.58, 0.961, 18.386498965550654
MAPC = ['Z1', 'Z2', 'Z3', 'Z4', 'Z5', 'Z6', 'F1', 'F2', 'F3', 'F4', 'F5', 'F6']
ST2 = ['G0', 'V050', 'VM3', 'Vmix', 'VMPP-light', 'L1', 'L2', 'L3']
S2 = 0.13169759452656368


def load(n):
    return json.load(open(os.path.join(RES, 'msj_curve_%s_run2.json' % n)))


def pts_of(d, anchor=False):
    out = []
    for k, p in d['points'].items():
        out.append((float(k), p))
    if anchor:
        out.append((LANCH, d['anchor']))
    return sorted(out, key=lambda t: t[0])


def good(p):
    return p.get('status') == 'fit' and bool(p.get('consistent'))


def cross(l0, m0, l1, m1, level):
    return l0 + (l1 - l0) * (level - m0) / (m1 - m0)


def window(d, half):
    """My own reading of sec. 1.4: maximal runs of adjacent consistent GRID fits; inside a run the set where the
    piecewise-linear M_t(log10 k) lies within MT0 +- half. Returns [(lo, hi, lo_kind, hi_kind)]."""
    g = pts_of(d)
    runs, cur = [], []
    for lk, p in g:
        if good(p):
            cur.append((lk, p['Mt']))
        else:
            if cur:
                runs.append(cur)
            cur = []
    if cur:
        runs.append(cur)
    out = []
    for run in runs:
        segs = []
        if len(run) == 1:
            if abs(run[0][1] - MT0) <= half:
                segs.append([run[0][0], run[0][0], 'edge', 'edge'])
        for (l0, m0), (l1, m1) in zip(run[:-1], run[1:]):
            lo_lv, hi_lv = MT0 - half, MT0 + half
            xs = [l0, l1]
            for lv in (lo_lv, hi_lv):
                if (m0 - lv) * (m1 - lv) < 0:
                    xs.append(cross(l0, m0, l1, m1, lv))
            xs = sorted(xs)
            for a, b in zip(xs[:-1], xs[1:]):
                mid = 0.5 * (a + b)
                mm = m0 + (m1 - m0) * (mid - l0) / (l1 - l0)
                if abs(mm - MT0) <= half and b > a:
                    ka = 'edge' if (a == run[0][0]) else ('grid' if a in (l0, l1) else 'M_t')
                    kb = 'edge' if (b == run[-1][0]) else ('grid' if b in (l0, l1) else 'M_t')
                    if segs and abs(segs[-1][1] - a) < 1e-12:
                        segs[-1][1], segs[-1][3] = b, kb
                    else:
                        segs.append([a, b, ka, kb])
        out += [tuple(s) for s in segs]
    return out


col = json.load(open(os.path.join(RES, 'msj_collect_run2.json')))
print('MAP TABLE (mine) -- W_exp, width, consistent grid fits inside, miss = min|M_t-172.57| over consistent fits - 0.58')
for n in MAPC + ST2:
    d = load(n)
    w = window(d, HALF)
    kw = window(d, KILL)
    cons = [(lk, p) for lk, p in pts_of(d, anchor=True) if good(p)]
    inside = [lk for lk, p in pts_of(d) if good(p) and any(a - 1e-9 <= lk <= b + 1e-9 for a, b, _, _ in w)]
    miss = (min(abs(p['Mt'] - MT0) for lk, p in cons) - HALF) if cons else None
    mts = [p['Mt'] for lk, p in cons]
    print('  %-10s kH %-6.4g W_exp %-34s width %.3f  grid fits inside %d %s  miss %s  kill %s  cons fits %d  M_t %s' % (
        n, d['curve']['kappa_H'], ', '.join('%.3f-%.3f(%s,%s)' % s for s in w) or 'none',
        sum(b - a for a, b, _, _ in w), len(inside), inside, ('%+.4f' % miss) if miss is not None else 'n/a',
        ', '.join('%.3f-%.3f' % (a, b) for a, b, _, _ in kw) or 'none', len(cons),
        ('%.3f-%.3f' % (min(mts), max(mts))) if mts else 'none'))

print()
print('B* = Z1 along its window (consistent grid fits inside W_exp)')
d = load('Z1')
w = window(d, HALF)
ins = [(lk, p) for lk, p in pts_of(d) if good(p) and any(a - 1e-9 <= lk <= b + 1e-9 for a, b, _, _ in w)]
print('  points', [lk for lk, p in ins])
for name, f in (('n*', lambda p: p['n']), ('M_t', lambda p: p['Mt']), ('f(k_tr)', lambda p: p['consistency']['f_ktr']),
                ('f/sqrt(4pi)', lambda p: p['consistency']['f_ktr'] / math.sqrt(4 * math.pi)),
                ('min c_Phi1', lambda p: p['consistency']['PS_min_lam_h']),
                ('phid', lambda p: p['mj']['phid_m2_over_mR2']), ('kHpos', lambda p: p['mj']['kappa_H_phid_positive']),
                ('light min', lambda p: p['mj']['PS_min_lam_light_tree']),
                ('dip/XL', lambda p: p['mj']['light_dip_over_XL_min']),
                ('XL min', lambda p: p['mj']['PS_min_XL']), ('lam_light(m_R)', lambda p: p['mj']['lam_light'])):
    v = [f(p) for lk, p in ins]
    print('  %-14s %.6g to %.6g' % (name, min(v), max(v)))
print('  first inconsistent fit and its failing condition:',
      [(lk, ''.join(x for x in 'abcd' if p['consistency'].get(x) is False)) for lk, p in pts_of(d, True)
       if p.get('status') == 'fit' and not p['consistent']][:3])

print()
print('Q4 per target cell: consistent grid fits inside W_exp: phid sign and kHpos range ; my formula from stored c_pi2R, g_R')
for n in MAPC[:6]:
    d = load(n)
    w = window(d, HALF)
    ins = [(lk, p) for lk, p in pts_of(d) if good(p) and any(a - 1e-9 <= lk <= b + 1e-9 for a, b, _, _ in w)]
    rows = []
    for lk, p in ins:
        mj = p['mj']
        mine = S2 * d['curve']['kappa_H'] - 2.0 * mj['c22_m']['pi2R'] / mj['gR_mR'] ** 2
        kpos = 2.0 * mj['c22_m']['pi2R'] / (S2 * mj['gR_mR'] ** 2)
        rows.append((lk, mine, kpos, mine - mj['phid_m2_over_mR2'], kpos - mj['kappa_H_phid_positive']))
    print('  %s kH %-6.4g: %s' % (n, d['curve']['kappa_H'],
                                 ' ; '.join('%.2f: phid %+.4f, kHpos %.3f (d %.1e, %.1e)' % r for r in rows)))
    al = [(lk, p['mj']['phid_m2_over_mR2']) for lk, p in pts_of(d, True) if good(p)]
    print('      every consistent fit: phid > 0 at', [lk for lk, v in al if v > 0], '; < 0 at', [lk for lk, v in al if v <= 0])

print()
print('Q6 / C-qL: f_L = 0 cells, the light-direction minimum and its ratio to the X_L minimum')
for n in MAPC[:6]:
    d = load(n)
    allf = [(lk, p) for lk, p in pts_of(d, True) if p.get('status') == 'fit']
    cons = [(lk, p) for lk, p in allf if p['consistent']]
    w = window(d, HALF)
    ins = [(lk, p) for lk, p in pts_of(d) if good(p) and any(a - 1e-9 <= lk <= b + 1e-9 for a, b, _, _ in w)]
    for nm, sel in (('all fits', allf), ('consistent', cons), ('window', ins)):
        lm = [p['mj']['PS_min_lam_light_tree'] for lk, p in sel]
        rt = [p['mj']['light_dip_over_XL_min'] for lk, p in sel]
        xl = [p['mj']['PS_min_XL'] for lk, p in sel]
        cl = [p['consistency']['c_light'] for lk, p in sel]
        print('  %s %-10s n %2d light min %.3e to %.3e ; ratio %.4f to %.4f ; X_L min %.4f to %.4f ; c_light true at %d' % (
            n, nm, len(sel), max(lm), min(lm), min(rt), max(rt), max(xl), min(xl), sum(1 for c in cl if c)))

print()
print('f_L = f cells')
for n in MAPC[6:]:
    d = load(n)
    cons = [(lk, p) for lk, p in pts_of(d, True) if good(p)]
    mts = [p['Mt'] for lk, p in cons]
    fk = [p['consistency']['f_ktr'] for lk, p in cons]
    best = min(cons, key=lambda t: abs(t[1]['Mt'] - MT0))
    inc = [(lk, round(p['Mt'], 3), ''.join(x for x in 'abcd' if p['consistency'].get(x) is False),
            round(p['consistency']['f_ktr'], 3)) for lk, p in pts_of(d, True)
           if p.get('status') == 'fit' and not p['consistent'] and abs(p['Mt'] - MT0) <= KILL]
    i2 = []
    for lk, p in pts_of(d, True):
        for q in (((p.get('item2') or {}).get('scan') or {}).get('roots') or []):
            if abs(q['Mt'] - MT0) <= KILL:
                i2.append((lk, round(q['n'], 4), round(q['Mt'], 3), q['consistent'], q.get('failing')))
    cl = [p['consistency']['c_light'] for lk, p in cons]
    print('  %s cons fits %d at %s: M_t %.1f-%.1f ; closest %.3f at %.2f (%.3f below) ; f(k_tr) %.2f-%.2f ; c_light true %d/%d'
          % (n, len(cons), '%.2f-%.2f' % (cons[0][0], cons[-1][0]), min(mts), max(mts), best[1]['Mt'], best[0],
             MT0 - best[1]['Mt'], min(fk), max(fk), sum(1 for c in cl if c), len(cl)))
    print('      inconsistent curve fits in the kill window:', inc)
    print('      item-2 roots in the kill window:', i2)

print()
print('ladder and variants')
for n in ('L1', 'L2', 'L3', 'V050', 'VM3'):
    d = load(n)
    fits = [(lk, p) for lk, p in pts_of(d, True) if p.get('status') == 'fit']
    gridfits = [(lk, p) for lk, p in pts_of(d) if p.get('status') == 'fit']
    fl = {}
    for lk, p in fits:
        k = ''.join(x for x in 'abcd' if p['consistency'].get(x) is False) or 'ok'
        fl.setdefault(k, []).append(lk)
    ls = [p['consistency']['lam_s_removal'] for lk, p in fits]
    mt = [p['Mt'] for lk, p in fits]
    fk = [p['consistency']['f_ktr'] for lk, p in fits]
    print('  %s s2 %.4f target %.5f: grid fits %d, anchor %s ; failing %s ; lam_s %.4f to %.4f ; M_t %.3f to %.3f ; '
          'f(k_tr) %.3f to %.3f' % (n, d['curve']['s2'], d['curve']['target'], len(gridfits), d['anchor'].get('status'),
                                  {k: len(v) for k, v in fl.items()}, min(ls), max(ls), min(mt), max(mt), min(fk), max(fk)))
    if n in ('L2', 'L3'):
        print('      nearest to 172.57:', min((abs(p['Mt'] - MT0), lk, p['Mt']) for lk, p in fits))
        print('      statuses:', {lk: p.get('status') for lk, p in pts_of(d, True)})

print()
print('collector fields used by the write-up')
q = col.get('qualifiers') or {}
for k, v in q.items():
    s = json.dumps(v)
    print('  %s: %s' % (k, s[:700]))
print('  baseline:', json.dumps(col.get('baseline'))[:900])
print('  ladder:', json.dumps(col.get('ladder'))[:600])
