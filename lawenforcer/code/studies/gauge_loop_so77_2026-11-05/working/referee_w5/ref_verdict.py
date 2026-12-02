"""Referee W5, items 4 and 6: the frozen verdict words applied with own code to w5/w5_window_output.json (and the D1
equality run 1 vs run 2, the R2-R6 summary numbers). Reads JSON only; no physics run."""
import sys, json, math, pathlib, hashlib
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
b = (ROOT / 'working' / 'W5_PROTOCOL.txt').read_bytes(); mk = b'----- marker: everything above this line is frozen -----'
pre = b[:b.index(mk) + len(mk)]
print(f'W5 protocol prefix: {len(pre)} bytes, sha256 {hashlib.sha256(pre).hexdigest()}, CRLF {pre.count(bytes([13, 10]))}')
d = json.load(open(ROOT / 'w5' / 'w5_window_output.json'))
r1 = json.load(open(ROOT / 'w5' / 'w5_window_run1_partial_output.json'))
MR = 4.518e13; LO, HI = 0.6 * MR, 1.7 * MR
PTS = ['S1', 'S2', 'S3', 'S4']
FM = ['1e-05', '0.001', '0.03', '0.1', '0.2', '0.3', '0.4', '0.5', '0.5681']
CASES = [(f, p) for f in FM for p in 'SHD']
assert all(f'{q}|{f}|{p}' in d['C1'] for q in PTS for f, p in CASES), 'missing keys'
VAR = {'baseline': ('C1', 'mu*'), '(i) V-2L': ('C2', 'mu*'), '(ii) 2mu*': ('C1', '2mu*'), '(iii) e mu*': ('C1', 'e mu*'),
       '(iv) mu* e^-1/2': ('C1', 'mu* e^-1/2'), '(v) V-2L + 2mu*': ('C2', '2mu*')}
def M(src, key, mu):
    r = d['C1'][key]['MWR'] if src == 'C1' else d['C2'][key]['V2L']
    return None if r is None else r[mu]
dirfail = {q: any(d['C1_direction'][f'{q}|{f}|{p}']['isD5'] is False for f, p in [('1e-05', 'H'), ('0.3', 'H'), ('0.5681', 'S'),
           ('0.5681', 'H'), ('0.5681', 'D')]) for q in PTS}
print('direction rule fails at:', [q for q in PTS if dirfail[q]] or 'none', '; checks n/a at:',
      [q for q in PTS if all(d['C1_direction'][k]['isD5'] is None for k in d['C1_direction'] if k.startswith(q + '|'))])
order = {'MISSES': 0, 'OVERLAPS': 1, 'COVERS': 2}
mine = {}
for name, (src, mu) in VAR.items():
    per = {}
    for f, p in CASES:
        hits = [q for q in PTS if not dirfail[q] and (lambda m: m is not None and LO <= m <= HI)(M(src, f'{q}|{f}|{p}', mu))]
        per[f'{f}|{p}'] = (hits, 'COVERS' if len(hits) == 4 else ('OVERLAPS' if hits else 'MISSES'))
    overall = max((v[1] for v in per.values()), key=order.get)
    counts = {k: sum(v[1] == k for v in per.values()) for k in order}
    pts = sorted({q for v in per.values() for q in v[0]})
    same = overall == d['verdicts'][name]['overall'] and counts == d['verdicts'][name]['counts'] and all(
        per[k][1] == d['verdicts'][name]['per_case'][k]['verdict'] and per[k][0] == d['verdicts'][name]['per_case'][k]['points_in_band']
        for k in per)
    mine[name] = overall
    inb = [k for k, v in per.items() if v[0]]
    print(f'{name:18s}: overall {overall}; counts {counts}; points that ever hit {pts}; cases with a hit {len(inb)}/27'
          + ('' if len(inb) in (0, 27) else f' {inb}') + f'; equals W5: {same}')
robust = all(mine[x] == mine['baseline'] for x in ('(i) V-2L', '(ii) 2mu*', '(v) V-2L + 2mu*'))
print(f'ROBUST (frozen rule: overall verdict unchanged under (i), (ii), (v)): {robust}; W5: {d["robust"]}; meaning: '
      f'{"PARTIAL" if mine["baseline"] == "OVERLAPS" else mine["baseline"]} (W5: {d["meaning"]})')
# stricter readings, for information
for name in ('(i) V-2L', '(ii) 2mu*', '(v) V-2L + 2mu*', '(iii) e mu*'):
    src, mu = VAR[name]
    flips = [f'{f}|{p}' for f, p in CASES if (LO <= (M(src, f'S3|{f}|{p}', mu) or 0) <= HI) != (LO <= M('C1', f'S3|{f}|{p}', 'mu*') <= HI)]
    print(f'   per-case changes at S3 under {name}: {len(flips)} of 27 leave the band')
# P5 and summary numbers
lam = {v['lambdaN'] for v in d['C1'].values()}; convs = [v['conv'] for v in d['C1'].values() if v['conv'] is not None]
print(f'P5: lambda_N used {sorted(lam)}; |M(300)/M(100) - 1| in [{min(map(abs, convs)) * 100:.3f}, {max(map(abs, convs)) * 100:.3f}] % '
      f'over {len(convs)} cases with a crossing')
for q in PTS:
    ms = [M('C1', f'{q}|{f}|{p}', 'mu*') for f, p in CASES]; ms = [m / MR for m in ms if m is not None]
    rat = [d['C1'][f'{q}|{f}|{p}']['ratio_to_Lambda'] for f, p in CASES if d['C1'][f'{q}|{f}|{p}']['ratio_to_Lambda']]
    print(f'{q}: {len(ms)}/27 with a crossing' + (f'; M_WR^inf/m_R in [{min(ms):.3f}, {max(ms):.3f}]; M_WR/Lambda in '
          f'[{min(rat):.2e}, {max(rat):.2e}]' if ms else ''))
for name in ('(i) V-2L', '(ii) 2mu*', '(iii) e mu*', '(iv) mu* e^-1/2', '(v) V-2L + 2mu*'):
    src, mu = VAR[name]
    ms = [M(src, f'S3|{f}|{p}', mu) / MR for f, p in CASES]
    print(f'   S3 {name:16s}: [{min(ms):.3f}, {max(ms):.3f}], in band {sum(0.6 <= m <= 1.7 for m in ms)}/27')
# D1: run 2 S1 values equal run 1
worst = 0.0; n = 0
for k, v in r1['C1'].items():
    if not k.startswith('S1|'): continue
    for a, bb in ((v['MWR'], d['C1'][k]['MWR']), (r1['C2'][k]['V2L'], d['C2'][k]['V2L'])):
        assert (a is None) == (bb is None)
        if a is None: continue
        for mu in a:
            worst = max(worst, abs(bb[mu] / a[mu] - 1)); n += 1
print(f'D1: {n} S1 values, run 1 vs run 2, largest relative difference {worst:.1e}; run 1 C0 equals run 2 C0: '
      f'{json.dumps(r1["C0"], sort_keys=True) == json.dumps(d["C0"], sort_keys=True)}')
# C3 and C4 summary
slopes = {k: v['loglog_slope'] for k, v in d['C3']['grid'].items()}
print('C3 slopes: no threshold [%.3f, %.3f], with threshold [%.3f, %.3f]' % (
    min(v for k, v in slopes.items() if k.startswith('no')), max(v for k, v in slopes.items() if k.startswith('no')),
    min(v for k, v in slopes.items() if k.startswith('M_b')), max(v for k, v in slopes.items() if k.startswith('M_b'))))
for q in ('S5', 'S6'):
    ms = [v['MWR']['mu*'] / MR for k, v in d['C4'].items() if k.startswith(q) and v['MWR']]
    print(f'C4 {q}: {len(ms)}/27 with a crossing' + (f', [{min(ms):.3f}, {max(ms):.3f}]' if ms else ''))
print('done')
