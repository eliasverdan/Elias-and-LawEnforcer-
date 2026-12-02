# Test M-J, run 2: the main session's own check of the collector's map (12 Nov 2026).
# Standard library only. It reads the twenty curve records of run 2 and the collector's record, recomputes
# each curve's W_exp from the stored fits by its own code (consistent fits, |M_t - 172.57| <= 0.58 GeV,
# linear interpolation in log10 k between neighbouring grid points), and compares it with the collector's.
# It also prints the tables used in the results section. It recomputes no fit.
import json, os, sys, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
RES = os.path.join(SR, 'results')
PROTO = os.path.join(SR, 'RESULTS_2026-10-01_testMJ_joint_option1.md')
EXPECTED = '77c5efda31ad44d8ccc2ba67e56b2f7366536bcdc575444315abbf75473b7d00'
MARK = b'(Results follow below; nothing above this line was edited after the run.)'
MT0, HALF, KILL = 172.57, 0.58, 0.961
CURVES = ['Z1', 'Z2', 'Z3', 'Z4', 'Z5', 'Z6', 'F1', 'F2', 'F3', 'F4', 'F5', 'F6',
          'G0', 'V050', 'VM3', 'Vmix', 'VMPP-light', 'L1', 'L2', 'L3']
ok_all = True


def say(*a):
    print(*a)


def check(name, cond, detail=''):
    global ok_all
    ok_all = ok_all and bool(cond)
    say('  [%s] %s %s' % ('PASS' if cond else 'FAIL', name, detail))


def window(pts, half):
    """Intervals of log10 k on which the consistent fits have |M_t - MT0| <= half.
    pts: list of (logk, Mt or None, consistent) in grid order. A point without a consistent fit breaks the curve."""
    out = []
    cur = None
    prev = None
    for lk, mt, cons in pts:
        good = (mt is not None) and cons
        if not good:
            if cur is not None:
                out.append((cur, prev[0], 'edge'))
                cur = None
            prev = None
            continue
        inside = abs(mt - MT0) <= half
        if prev is None:
            if inside:
                cur = lk
        else:
            pin = abs(prev[1] - MT0) <= half
            if inside and not pin:
                # entering: interpolate the crossing
                tgt = MT0 + half if prev[1] > MT0 else MT0 - half
                cur = prev[0] + (lk - prev[0]) * (tgt - prev[1]) / (mt - prev[1])
            elif pin and not inside:
                tgt = MT0 + half if mt > MT0 else MT0 - half
                end = prev[0] + (lk - prev[0]) * (tgt - prev[1]) / (mt - prev[1])
                out.append((cur, end, 'M_t'))
                cur = None
            elif (not pin) and (not inside) and (prev[1] - MT0) * (mt - MT0) < 0:
                # the curve crosses the whole window between two grid points
                lo_t, hi_t = MT0 - half, MT0 + half
                a = prev[0] + (lk - prev[0]) * (lo_t - prev[1]) / (mt - prev[1])
                b = prev[0] + (lk - prev[0]) * (hi_t - prev[1]) / (mt - prev[1])
                out.append((min(a, b), max(a, b), 'M_t'))
        prev = (lk, mt)
    if cur is not None:
        out.append((cur, prev[0], 'edge'))
    return out


def load(name):
    with open(os.path.join(RES, 'msj_curve_%s_run2.json' % name)) as f:
        return json.load(f)


say('Test M-J, run 2: main-session check')
b = open(PROTO, 'rb').read()
i = b.find(MARK)
pre = hashlib.sha256(b[:i + len(MARK)]).hexdigest()
check('frozen prefix', pre == EXPECTED and b.count(MARK) == 1, pre[:16])
col = json.load(open(os.path.join(RES, 'msj_collect_run2.json')))
check('collector: prefix, run, mode', col['frozen_prefix_sha256'] == EXPECTED and col['run'] == 2
      and col['dry_run'] is False and not any(col['dev_switches'].values()))
check('collector: no deviation, nothing incomplete', col['deviations'] == [] and col['incomplete'] == [])
check('collector: controls of run 2 all pass', col['controls_ok'] is True and col['controls_run'] == 2)

rows = {}
for name in CURVES:
    d = load(name)
    good = (d['frozen_prefix_sha256'] == EXPECTED and d['run'] == 2 and d['dry_run'] is False
            and not any(d['dev_switches'].values()) and d['code_failures'] == []
            and all(v['ok'] for v in d['pins'].values()) and all(v['ok'] for v in d['inputs'].values()))
    check('record %-10s prefix, run 2, real mode, pins, inputs, no code failure' % name, good)
    pts = []
    keys = sorted(d['points'].keys(), key=lambda s: float(s) if s != 'anchor' else 18.3865)
    for k in keys:
        p = d['points'][k]
        lk = float(k) if k != 'anchor' else None
        if not isinstance(p, dict) or p.get('Mt') is None:
            pts.append((k, lk, None, False, None, None, None))
            continue
        c = p.get('consistency', {})
        fail = [x for x in 'abcd' if c.get(x) is False]
        mj = p.get('mj', {})
        pts.append((k, lk, p['Mt'], bool(p.get('consistent')), fail, c.get('f_ktr'), p.get('n', mj.get('n'))))
    rows[name] = (d, pts)

say('')
say('W_exp recomputed from the stored fits (grid points only; the anchor is left out of the interpolation)')
for name in CURVES:
    d, pts = rows[name]
    grid = [(lk, mt, cons) for (k, lk, mt, cons, fail, f, n) in pts if lk is not None]
    w = window(grid, HALF)
    kw = window(grid, KILL)
    say('  %-10s target %-5s  W_exp %s   kill window %s' % (
        name, d['has_target'],
        ', '.join('%.3f-%.3f' % (a, b2) for a, b2, t in w) or 'none',
        ', '.join('%.3f-%.3f' % (a, b2) for a, b2, t in kw) or 'none'))
    check('  %-10s has_target equals a non-empty recomputed W_exp' % name, bool(w) == bool(d['has_target']))

say('')
say('Per curve: consistent fits in the kill window (log10 k, M_t, f(k_tr))')
for name in CURVES:
    d, pts = rows[name]
    cons = [(k, mt, f) for (k, lk, mt, c, fail, f, n) in pts if mt is not None and c and abs(mt - MT0) <= KILL]
    inc = [(k, mt, ''.join(fail)) for (k, lk, mt, c, fail, f, n) in pts
           if mt is not None and (not c) and abs(mt - MT0) <= KILL]
    allc = [mt for (k, lk, mt, c, fail, f, n) in pts if mt is not None and c]
    say('  %-10s consistent fits %2d, M_t %s ; in kill window: %s ; inconsistent there: %s' % (
        name, len(allc), ('%.2f-%.2f' % (min(allc), max(allc))) if allc else 'none',
        ' '.join('%s:%.3f(f %.2f)' % (k, mt, f) for k, mt, f in cons) or 'none',
        ' '.join('%s:%.3f(%s)' % x for x in inc) or 'none'))

say('')
say('The f_L = f cells: the consistent fit closest to 172.57 GeV')
for name in ['F1', 'F2', 'F3', 'F4', 'F5', 'F6']:
    d, pts = rows[name]
    cons = [(abs(mt - MT0), k, mt) for (k, lk, mt, c, fail, f, n) in pts if mt is not None and c]
    cons.sort()
    say('  %s kappa_H %-7g closest consistent fit: log10 k %s, M_t %.3f (off by %+.3f)' % (
        name, d['curve']['kappa_H'], cons[0][1], cons[0][2], cons[0][2] - MT0))
    check('  %s: no consistent fit within 0.961 GeV' % name, cons[0][0] > KILL)

say('')
say('ALL CHECKS PASS' if ok_all else 'A CHECK FAILED')
sys.exit(0 if ok_all else 1)
