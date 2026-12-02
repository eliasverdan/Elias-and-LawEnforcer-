"""Referee GL-M, check 6: read GL-M's output records (glm/*.jsonl, read-only) and recompute every range quoted in the
report from them; check the protocol hash in each record; compare the set-V records of worker 0 (started after the D2 edit
of glm_window.py) with those of workers 1 and 2 (started before it)."""
import json, glob, math, pathlib, collections
G = pathlib.Path(__file__).resolve().parents[2] / 'glm'
H = '10f54d63c4236aecefe942af736d518a696e4135be8209620bd971593cb04755'
MR = 4.518e13

def load(pat):
    out = []
    for f in sorted(G.glob(pat)):
        for l in open(f, encoding='utf-8'):
            r = json.loads(l); r['_file'] = f.name; out.append(r)
    return out

def rng(xs):
    xs = [x for x in xs if isinstance(x, (int, float))]
    return (min(xs), max(xs)) if xs else None

for SET in ('D', 'V', 'F', 'T', 'B'):
    R = load(f'glm_window_{SET}_w*.jsonl')
    keys = collections.Counter(r['key'] for r in R)
    print(f'\n=== set {SET}: {len(R)} records, {len(keys)} distinct keys, duplicates {sum(v > 1 for v in keys.values())}; '
          f'hash ok {all(r["protocol_sha256"] == H for r in R)}; admissible {all(r["admissible"] for r in R)}')
    groups = collections.defaultdict(list)
    for r in R:
        groups[(r['name'], r['c'], r['fit'])].append(r)
    for (nm, c, fit), rs in sorted(groups.items(), key=lambda x: (x[0][1], x[0][0], x[0][2])):
        f = rs[0]['f']; a, b = 1.357 * f, 2.507 * f
        lo = rng([r['window']['per_mu']['1.0']['L_lo'] for r in rs]); hi = rng([r['window']['per_mu']['1.0']['L_hi'] for r in rs])
        words = collections.Counter(r['word']['1.0'] for r in rs)
        line = (f'  {nm:6s} c {c:+.2f} {fit:6s} n={len(rs):2d} M_b {rs[0]["M_b"]:.5e} f {f:.5e}: L_lo {lo[0]:.5e}-{lo[1]:.5e}, '
                f'L_hi {hi[0]:.5e}-{hi[1]:.5e}; words {dict(words)}')
        if hi[1] < a:
            line += f'; factor 1.357f/L_hi {a / hi[1]:.4f}-{a / hi[0]:.4f}'
        if lo[0] > b:
            line += f'; L_lo/(2.507f) >= {lo[0] / b:.4f}, L_lo/(3.545f) >= {lo[0] / (3.545 * f):.4f}'
        line += f'; Lb/M_WR at L_hi {hi[0] / (1.7 * MR):.3f}-{hi[1] / (1.7 * MR):.3f}'
        bm = rng([r['window']['B_min'] for r in rs]); nm_ = sum(r['window']['nonmonotone_points'] for r in rs)
        me = rng([r['window']['per_mu']['1.0'].get('MWR_at_cross_edge', float('nan')) / MR for r in rs])
        gl = rng([r['window']['grid_lo'] for r in rs]); gh = rng([r['window']['grid_hi'] for r in rs])
        line += f'; B_min {bm[0]:.5f}-{bm[1]:.5f}; nonmonotone {nm_}; M_WR(edge)/m_R {me[0]:.4f}-{me[1]:.4f}; grid {gl[0]:.3e}..{gh[1]:.3e}'
        if '2.0' in rs[0]['window']['per_mu']:
            h2 = rng([r['window']['per_mu']['2.0']['L_hi'] for r in rs])
            w2 = collections.Counter(r['word'].get('2.0') for r in rs)
            line += f'; 2mu* L_hi {h2[0]:.5e}-{h2[1]:.5e} {dict(w2)}'
            if h2[1] < a:
                line += f' factor {a / h2[1]:.4f}-{a / h2[0]:.4f}'
        cv = [abs(v) for r in rs for v in (r.get('conv_1e4_1e3') or {}).values() if v is not None]
        if cv:
            line += f'; conv |1e4/1e3-1| {min(cv):.3e}-{max(cv):.3e} ({len(cv)})'
        print(line)
    if SET == 'V':
        for r in R:
            r['_mu'] = tuple(sorted(r['window']['per_mu'].keys()))
        print('  per_mu keys by file:', {f: collections.Counter(r['_mu'] for r in R if r['_file'] == f)
                                         for f in sorted({r['_file'] for r in R})})
        print('  window dict keys by file:', {f: sorted({tuple(sorted(r['window'].keys())) for r in R if r['_file'] == f})
                                             for f in sorted({r['_file'] for r in R})})

C = load('glm_window_C_w*.jsonl')
print(f'\n=== set C: {len(C)} records; hash ok {all(r["protocol_sha256"] == H for r in C)}')
grp = collections.defaultdict(list)
for r in C:
    grp[(r['name'], r['loops'])].append(r)
for (nm, lp), rs in sorted(grp.items()):
    m1 = rng([r['point']['MWR']['1.0'] / MR for r in rs if r['point'].get('MWR')])
    m2 = rng([r['point']['MWR']['2.0'] / MR for r in rs if r['point'].get('MWR')])
    nc = sum(1 for r in rs if not r['point'].get('cross'))
    inb = sum(1 for r in rs if r.get('in_band') and any(r['in_band'].values()))
    print(f'  {nm} loops {lp}: Lambda_* {rs[0]["Lambda_star"]:.4e}; M_WR/m_R mu* {m1}; 2mu* {m2}; no crossing {nc}/{len(rs)}; in band {inb}')

F = load('glm_flat_w*.jsonl')
print(f'\n=== flat: {len(F)} records; hash ok {all(r.get("protocol_sha256") == H for r in F)}')
for r in F:
    print(f"  {r['name']} {r['case']} at {r.get('where')} Lb {r.get('Lb'):.4e}: flat_first {r.get('flat_first')}, strict D5 "
          f"{r.get('isD5_strict')}, minV {r.get('minV'):+.2e}, second {r.get('second'):+.3e}, sph Hess min {r.get('sph_hess_min'):+.4f}, "
          f"stab {r['info']['stab']}, normS {r['info']['normS']:.1e}, normP {r['info']['normP']:.1e}, normL {r['info']['normL']:.1e}")
