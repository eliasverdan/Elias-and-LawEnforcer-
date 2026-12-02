"""Referee's own application of GL-Z's frozen s.4 rules to GL-Z's records (read-only; glz/*.jsonl), written without
glz_verdict.py. Also: GL-M's continuity word under three readings of the frozen PARTIAL clause, and a check of the
run-end refinement rules D1/D1b (every unrefined run end, with M_WR at its grid point)."""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
GLZ = HERE.parents[1] / 'glz'
MR = 4.518e13; FB = 2.459737e15
A, B, SA, SB = 1.357 * FB, 2.507 * FB, 1.919 * FB, 3.545 * FB
H = '66e5a3d7b0ae2f0d6175cef14c4745d5bf101a7f63c5519d9a28ca7f51a5e41b'


def load(pat):
    out = []
    for f in sorted(GLZ.glob(pat)):
        for l in open(f, encoding='utf-8'):
            r = json.loads(l); assert r['protocol_sha256'] == H; out.append(r)
    return out


REF = load('glz_run_REF_w*.jsonl'); LAD = load('glz_run_LAD_w*.jsonl'); L20 = load('glz_run_L20_w*.jsonl')
RD = load('glz_run_RD_w*.jsonl'); FLAT = load('glz_flat_w*.jsonl')


def word(lo, hi):
    if lo <= B and hi >= A:
        return 'MEETS'
    if hi < A:
        return 'MISS-BELOW'
    if lo <= SB and hi >= SA:
        return 'MARGINAL'
    return 'MISS-ABOVE'


RANK = {'MEETS': 4, 'MARGINAL': 3, 'MISS-BELOW': 2, 'MISS-ABOVE': 2, 'NO-WINDOW': 0}


def best(ws):
    w = [word(x['L_lo'], x['L_hi']) for x in ws]
    return max(w, key=lambda z: RANK[z]) if w else 'NO-WINDOW'


def sid(r):
    return (r['variant'], r['pattern'], r['fit'])


print('Per start at the reference:')
ref = {}
for r in REF:
    ws = r['windows']['W1']
    mine = best(ws); theirs = max(r['words']['W1'], key=lambda z: RANK[z])
    fl = [x for x in FLAT if x['key'] == r['key']]
    z3 = 'NOT-EVALUATED' if not ws else ('D5-FIRST' if fl and all(x['flat_first'] for x in fl) else
                                          ('LOST' if fl and not any(x['flat_first'] for x in fl) else 'MIXED/NOT-CHECKED'))
    if r['variant'] == 'ZA':
        if ws:
            bad = [p for p in r['window_points'] if not (p.get('traj_ok') and p.get('consistent'))]
        else:
            bad = [g for g in r['grid'] if g['traj_ok'] and not g.get('consistent')]
        z1 = 'CONSISTENT' if not bad else 'BLOWS-UP-FIRST'
    else:
        z1 = '-'
    z5 = '-'
    if r['variant'] == 'ZF':
        v = [p['top']['exact'] for p in r['window_points'] if p.get('traj_ok')]
        z5 = 'TOP-ALLOWED' if v and all(v) else ('TOP-EXCLUDED' if v and not any(v) else 'TOP-MIXED')
    ref[sid(r)] = dict(Z1=z1, Z4=mine, Z3=z3, Z5=z5, windows=[(w['L_lo'], w['L_hi']) for w in ws])
    print(f"  {sid(r)}: Z-1 {z1}; windows {[(round(w['L_lo'] / 1e15, 4), round(w['L_hi'] / 1e15, 4)) for w in ws]}e15; "
          f"Z-4 {mine} (GL-Z {theirs}); Z-3 {z3} ({len(fl)} checks); Z-5 {z5}")


def wordset(r):
    return (bool(r['windows']['W1']), bool(r['windows']['ext']), best(r['windows']['W1']))


def edges(r):
    return [(w['L_lo'], w['L_hi']) for c in ('W1', 'ext') for w in r['windows'][c]]


z6 = {}
allr = REF + LAD + L20
for prim in [('ZA', 'D', 'F:0.5'), ('ZA', 'S', 'F:0.5'), ('ZF', 'S', None)]:
    tab = {(r['lN'], r['F_UV']): r for r in allr if sid(r) == prim}
    seq = [tab[(1e4, 40.0)], tab[(1e4, 100.0)], tab[(1e4, 400.0)]] + [tab[(l, 100.0)] for l in (1e5, 1e6, 1e7)]
    w0 = wordset(seq[0])
    wsame = all(wordset(x) == w0 for x in seq)
    ssame = all(x['status'] == seq[0]['status'] for x in seq)
    e0 = edges(seq[0])
    esame = all(len(edges(x)) == len(e0) and all(abs(a[0] / b[0] - 1) <= 0.02 and abs(a[1] / b[1] - 1) <= 0.02
                                                 for a, b in zip(edges(x), e0)) for x in seq)
    w = 'UNSTABLE' if not wsame else ('CONVERGED' if ssame and esame else 'SLOW')
    a, b = tab[(1e7, 100.0)], tab[(1e4, 1000.0)]
    comm = 'COMMUTE' if wordset(a) == wordset(b) else 'ORDER-DEPENDENT'
    z6[prim] = w
    print(f'  Z-6 {prim}: {w}; order {comm}; words along F_UV 40/100/400: '
          f'{[wordset(tab[(1e4, F)]) for F in (40.0, 100.0, 400.0)]}; (1e4, 1000): {wordset(b)}')
# first failing condition
print('First failing condition (s.4 order):')
for prim in z6:
    v = ref[prim]
    if prim[0] == 'ZA' and v['Z1'] != 'CONSISTENT':
        ff = '(1)'
    elif z6[prim] == 'UNSTABLE':
        ff = '(2) UNSTABLE'
    elif not v['windows']:
        ff = '(3)'
    elif v['Z3'] != 'D5-FIRST':
        ff = f"(4) {v['Z3']}"
    elif v['Z4'] != 'MEETS':
        ff = f"(5) {v['Z4']}"
    else:
        ff = 'none'
    print(f'  {prim}: {ff}')
# GL-M continuity word under three readings
meets_ref_conv = [p for p in z6 if z6[p] in ('CONVERGED', 'SLOW') and ref[p]['Z4'] == 'MEETS']
ladder_meets = [(sid(r), r['lN'], r['F_UV']) for r in LAD + L20 if best(r['windows']['W1']) == 'MEETS']
rd_meets = [(sid(r), r['F_UV'], tuple(r['ratios'])) for r in RD if best(r['windows']['W1']) == 'MEETS']
conv_ladder = [x for x in ladder_meets if z6.get(x[0]) in ('CONVERGED', 'SLOW')]
print(f'GL-M continuity: MEETS at the reference by a CONVERGED/SLOW start: {meets_ref_conv}')
print(f'   MEETS at ladder points (any start): {ladder_meets}')
print(f'   of which by a CONVERGED/SLOW start: {conv_ladder}')
print(f'   MEETS in the RD readings (not on P3\'s ladders): {rd_meets}')
print('   reading (i)  "one" = a CONVERGED or SLOW start:  ' + ('PARTIAL' if (meets_ref_conv or conv_ladder) else 'COINCIDENCE-FAILS'))
print('   reading (ii) any start, ladder points only:       ' + ('PARTIAL' if (meets_ref_conv or ladder_meets) else 'COINCIDENCE-FAILS'))
print('   reading (iii) any start, ladder + RD (glz_verdict): ' + ('PARTIAL' if (meets_ref_conv or ladder_meets or rd_meets) else 'COINCIDENCE-FAILS'))
# D1 / D1b: unrefined run ends
print('\nRun-end refinement (D1/D1b): unrefined run ends with M_WR at the end grid point (in units of m_R):')
nb = 0
for r in LAD + L20 + RD:
    if r['refine'] == 'all':
        continue
    lnx = [math.log(g['Lb']) for g in r['grid']]
    for conv in ('W1', 'ext'):
        for (ra, rb) in r['runs'][conv]:
            # a run end is unrefined if it coincides with a grid point (to 1e-9 in ln)
            for end, side in ((ra, 'lo'), (rb, 'hi')):
                k = min(range(len(lnx)), key=lambda i: abs(lnx[i] - math.log(end)))
                if abs(lnx[k] - math.log(end)) < 1e-9 and not (k == 0 and side == 'lo') and not (k == 40 and side == 'hi'):
                    g = r['grid'][k]; gw = g.get('gw', {})
                    m = gw.get('MWR') if gw.get('w1') else (gw.get('MWR_ext') if conv == 'ext' else None)
                    if m is None:
                        continue
                    flag = ''
                    if side == 'lo' and 0.6 <= m / MR <= 1.7 * 1.5:
                        flag = '  <-- inside D1b refine zone'
                    if side == 'hi' and 0.6 / 1.5 <= m / MR <= 1.7:
                        flag = '  <-- inside D1b refine zone'
                    nb += 1
                    if flag or 0.3 <= m / MR <= 3.4:
                        print(f"   {r['key']} {conv} run {side} end at {end:.4e}: M_WR/m_R {m / MR:.4f}{flag}")
print(f'   ({nb} unrefined run ends in total)')
