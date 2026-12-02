"""GL-EB analysis (protocol ../working/GLEB_PROTOCOL.txt s.4): the verdicts by the frozen rules, from out/*.
Usage: python gleb_analyze.py -> gleb_analysis.json (+ printed summary, gleb_analyze_run<N>_output.txt)."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gleb_lib as EB
HASH = EB.assert_frozen()
OUT = HERE / 'out'
A = dict(protocol_sha256=HASH)


def jl(name):
    f = OUT / name
    return [json.loads(l) for l in open(f, encoding='utf-8')] if f.exists() else []


def mh(r):
    return ((r or {}).get('match') or {}).get('Mh')


def ivcw(r):
    return ((r or {}).get('iv') or ((r or {}).get('match') or {}).get('iv') or {}).get('Delta_iv_CW')


def stb(r):
    return ((r or {}).get('match') or {}).get('stability') or {}


# ------------------------------------------------------------------ E-1 (the declared-E reading)
A['E1'] = {}
for P in ('P1', 'P2'):
    rows = []
    for r in jl(f'E1_{P}.jsonl'):
        rows.append(dict(tb=r['tb_target'], y=r.get('y'), s=r.get('s'), S1=r.get('S1'), S3=r.get('S3'), E=r.get('Enorm'),
                         ORDER=(r.get('ORDER') or {}).get('ok'), band=r.get('band'), MWR=r.get('MWR_over_mR'), Mh=mh(r),
                         lam=(r.get('match') or {}).get('lam_mR'), margin=stb(r).get('margin_min'),
                         long_lived=stb(r).get('long_lived'), stable=stb(r).get('stable'), iv_CW=ivcw(r),
                         C13=r.get('C13'), all=r.get('all'), fail=r.get('fail')))
    dec = [x for x in rows if x['all']]
    out = dict(rows=rows, C1C4_tb=[x['tb'] for x in dec], C1C4_Mh=[x['Mh'] for x in dec], C1C4_E=[x['E'] for x in dec])
    seq = [x for x in rows if x['C13'] and x['Mh'] is not None]
    for key, thr, nm in (('Mh', EB.MH_TARGET, 'E_at_125.2'), ('margin', 0.0, 'E_at_long_lived')):
        val = None
        for a, b in zip(seq[:-1], seq[1:]):
            if a[key] is not None and b[key] is not None and (a[key] - thr) * (b[key] - thr) <= 0 and a[key] != b[key]:
                val = a['E'] + (thr - a[key]) * (b['E'] - a['E']) / (b[key] - a[key]); break
        out[nm] = val
    A['E1'][P] = out

# ------------------------------------------------------------------ controlled records (lambda_N = 1e4)
recs = []                                  # (source, tag, rec)
for P in ('P1', 'P2'):
    for r in jl(f'E2_{P}.jsonl'):
        recs.append(('E2', f'{P} {r["kind"]} tb {r["tb_target"]}', r['rec'], r))
for r in jl('E3_ONE.jsonl'):
    for q in r['recs']:
        recs.append(('E3c', f'j {r["j"]} sign {r["sign"]}', q, r))
for w in (0, 1):
    for r in jl(f'E4_w{w}.jsonl') + jl(f'E4F_w{w}.jsonl') + jl(f'E4C_w{w}.jsonl'):
        recs.append(('E4', f'{r["kind"]} {r["par"]} {r["step"]} Lb {r["Lb"]:.6e}', r['rec'], r))
    for r in jl(f'E4W_w{w}.jsonl'):
        for q in r['roots']:
            if 'rec' in q:
                recs.append(('E4W', f'{r["name"]} {r["label"]} y {q["y"]:.5f}', q['rec'], r))
feas = [x for x in recs if x[2].get('all')]
c13 = [x for x in recs if x[2].get('C13')]
A['n_records'] = len(recs); A['n_feasible'] = len(feas); A['n_C13'] = len(c13)
A['feasible'] = [dict(src=s, tag=t, **EB.summary(r)) for s, t, r, _ in feas]
A['C13_Mh_range'] = [min(mh(r) for _, _, r, _ in c13 if mh(r) is not None),
                     max(mh(r) for _, _, r, _ in c13 if mh(r) is not None)] if any(mh(r) is not None for _, _, r, _ in c13) else None
A['feasible_Mh_range'] = [min(mh(r) for _, _, r, _ in feas), max(mh(r) for _, _, r, _ in feas)] if feas else None
A['feasible_E_range'] = [min(r['Enorm'] for _, _, r, _ in feas), max(r['Enorm'] for _, _, r, _ in feas)] if feas else None

# ------------------------------------------------------------------ H* and the widths (s.3.4 c)
H = None
try:
    H = EB.headline(OUT)
except RuntimeError as e:
    A['headline_error'] = str(e)
widths = {}
if H is not None:
    A['headline'] = dict(point=H['point'], kind=H['kind'], tb_target=H['tb_target'], **EB.summary(H['rec']),
                         b_nonzero=H['rec'].get('b_nonzero'), b_maxabs=H['rec'].get('b_maxabs'))
    E4 = [x for x in recs if x[0] == 'E4']
    for j in [84, 85, 86, 93]:
        tried = sorted({abs(x[3]['step']) for x in E4 if x[3]['kind'] == 'pq' and x[3]['par'] == j}, reverse=True)
        w = None; bound = None
        for st_ in tried:
            side = {np.sign(x[3]['step']): x[2] for x in E4 if x[3]['kind'] == 'pq' and x[3]['par'] == j
                    and abs(abs(x[3]['step']) - st_) < 1e-12}
            if len(side) == 2 and side[1].get('all') and side[-1].get('all'):
                dM = (mh(side[1]) - mh(side[-1])) / (2 * st_)
                w = EB.DM_WINDOW / abs(dM) if dM != 0 else float('inf')
                widths[f'b{j}'] = dict(w=w, step=st_, Mh_plus=mh(side[1]), Mh_minus=mh(side[-1])); break
        if w is None:
            widths[f'b{j}'] = dict(w=None, bound=min(tried) if tried else None, tried=tried)
        bj = abs((H['rec'].get('b_nonzero') or {}).get(str(j), 0.0)); bm = H['rec'].get('b_maxabs') or 1.0
        if bj > 0:                         # a reading: the same width relative to the component's own size
            d_ = widths[f'b{j}']
            d_['b_j'] = bj; d_['own_scale_factor'] = bm / bj
            if d_.get('w') is not None:
                d_['w_own'] = d_['w'] * bm / bj
            if d_.get('bound') is not None:
                d_['bound_own'] = d_['bound'] * bm / bj
    lbs = {x[3]['par']: x[2] for x in E4 if x[3]['kind'] == 'lb'}
    widths['Lambda_b'] = dict(w=None, bound=None)
    for (kp, km, stp) in (('x1.01', 'x0.99', EB.LB_STEP), ('x1.001', 'x0.999', EB.LB_FINE)):
        if kp in lbs and km in lbs:
            widths['Lambda_b']['bound'] = stp
            if lbs[kp].get('all') and lbs[km].get('all'):
                dM = (mh(lbs[kp]) - mh(lbs[km])) / (2 * stp)
                widths['Lambda_b'] = dict(w=EB.DM_WINDOW / abs(dM) if dM != 0 else float('inf'), step=stp,
                                          Mh_plus=mh(lbs[kp]), Mh_minus=mh(lbs[km]))
                break
    A['window_points'] = {k_: EB.summary(v) for k_, v in lbs.items()}
A['widths'] = widths


def wok(d):
    return d.get('w') is not None and d['w'] >= EB.WIDTH_MIN


if feas:
    if H is not None and H['rec'].get('all') and widths and all(wok(d) for d in widths.values()):
        verdict = 'SURVIVES'
    else:
        verdict = 'SURVIVES-TUNED'
elif c13:
    verdict = 'SHIFTS'
else:
    verdict = 'FAILS'
A['verdict'] = verdict
if verdict == 'FAILS':
    A['fail_conditions'] = [dict(tag=t, S3=r.get('S3'), S4=r.get('S4'), ORDER=(r.get('ORDER') or {}).get('ok'),
                                 band=r.get('band'), fail=r.get('fail')) for s, t, r, _ in recs if s == 'E2']

# ------------------------------------------------------------------ (iv)
def ivword(xs):
    v = [ivcw(r) for _, _, r, _ in xs if ivcw(r) is not None]
    if not v:
        return None, v
    if all(x > 0 for x in v):
        return 'RIGHT', v
    if all(x < 0 for x in v):
        return 'WRONG', v
    return 'MIXED', v


w1, v1 = ivword(feas); w2, v2 = ivword(c13)
A['iv'] = dict(word=(w1 if feas else ((w2 + ' (over C1-C3 records)') if w2 else 'NOT-SELF-CONSISTENT')),
               feasible=dict(word=w1, range=[min(v1), max(v1)] if v1 else None),
               C13=dict(word=w2, range=[min(v2), max(v2)] if v2 else None))

# ------------------------------------------------------------------ E-3
att = json.load(open(OUT / 'E3_ATT.json')) if (OUT / 'E3_ATT.json').exists() else None
if att:
    A['attractor'] = dict(word='ATTRACTOR' if att['ATTRACTOR'] else 'NO-ATTRACTOR',
                          overlap_min_1e4=att['overlap_min_1e+04'], overlap_min_1e5=att['overlap_min_1e+05'],
                          overlap_min_1e3=att['overlap_min_1e+03'], overlap_median_1e4=att['overlap_median_1e+04'],
                          J108_sv=att['J108_sv'], n_feeding=len(att['feeding_singles']),
                          pattern_convergence=att['pattern_convergence'], linear_check=att['linear_check'])
ln = jl('E3_LN.jsonl')
if ln and H is not None:
    byl = {r['lN']: r['rec'] for r in ln}
    aH = H['rec']['a']; out = dict(a={'1e4': aH})
    for l_, r in byl.items():
        out['a'][f'{l_:.0e}'] = r.get('a')
    if byl.get(1e5, {}).get('a') and aH:
        out['p_1e5_1e4'] = math.log10(byl[1e5]['a'] / aH)
    if byl.get(1e3, {}).get('a') and aH:
        out['p_1e4_1e3'] = math.log10(aH / byl[1e3]['a'])
    r5 = byl.get(1e5, {})
    conv = bool(r5.get('a') is not None and mh(r5) is not None and mh(H['rec']) is not None
                and abs(mh(r5) - mh(H['rec'])) <= 0.5 and abs(r5['Enorm'] - H['rec']['Enorm']) / H['rec']['Enorm'] <= 1e-2
                and all(bool(r5.get(k_)) == bool(H['rec'].get(k_)) for k_ in ('S3', 'band', 'C4'))
                and bool((r5.get('ORDER') or {}).get('ok')) == bool((H['rec'].get('ORDER') or {}).get('ok')))
    out['word'] = 'CONVERGED' if conv else 'NOT-CONVERGED'
    out['records'] = {f'{l_:.0e}': EB.summary(r) for l_, r in byl.items()}
    out['records']['1e+04'] = EB.summary(H['rec'])
    A['lambda_N'] = out
one = jl('E3_ONE.jsonl')
A['one_number'] = [dict(j=r['j'], sign=r['sign'], n_screen_roots=len(r['roots_screen']),
                        recs=[EB.summary(q) for q in r['recs']]) for r in one]

# ------------------------------------------------------------------ tan b reading (s.3.4 d)
if H is not None:
    pts = sorted([(x[3]['tb_target'], mh(x[2])) for x in recs if x[0] == 'E2' and x[3]['point'] == H['point']
                  and x[2].get('C13') and mh(x[2]) is not None])
    near = sorted(pts, key=lambda p: abs(p[0] - H['tb_target']))[:3]
    if len(near) >= 2:
        near = sorted(near)
        (t1, m1), (t2, m2) = near[0], near[-1]
        if t2 != t1 and m2 != m1:
            d = (m2 - m1) / (t2 - t1)
            A['tb_reading'] = dict(dMh_dtb=d, w_tb=EB.DM_WINDOW / abs(d) / H['tb_target'],
                                   w_1mtb=EB.DM_WINDOW / abs(d) / (1 - H['tb_target']), points=near)

# ------------------------------------------------------------------ the declared widening (D4, WIDEDEC; a reading)
wd = []
for w in (0, 1):
    for r in jl(f'E4WD_w{w}.jsonl'):
        for q in r['roots']:
            dec = q.get('declared') or {}
            wd.append(dict(name=r['name'], label=r['label'], y=q.get('y'), s=q.get('s'), fail=q.get('fail'),
                           S1=dec.get('S1'), S3=dec.get('S3'), E=dec.get('Enorm'), C13=dec.get('C13'), Mh=mh(dec),
                           all=dec.get('all'), iv_CW=ivcw(dec), long_lived=stb(dec).get('long_lived')))
        if not r['roots']:
            wd.append(dict(name=r['name'], label=r['label'], fail='no bracket at this tan b'))
A['widening_declared'] = wd
A['widening_declared_summary'] = dict(points=len({(x['name'], x['label']) for x in wd}), roots=sum(1 for x in wd if x.get('y') is not None),
                                      C13=sum(1 for x in wd if x.get('C13')), C1C4=sum(1 for x in wd if x.get('all')))

A['PQ_count'] = dict(E2_E4=4, E3c=1)
A['R5'] = 'NOT MET (accommodation; generic to LR-symmetric Pati-Salam with this content)'
json.dump(EB.clean(A), open(HERE / 'gleb_analysis.json', 'w'), indent=1)
print(json.dumps(EB.clean({k_: A[k_] for k_ in A if k_ not in ('E1', 'feasible')}), indent=1)[:20000])
for P in ('P1', 'P2'):
    if P in A['E1']:
        e = A['E1'][P]
        print(P, 'declared C1-C4 tan b', e['C1C4_tb'], 'M_h', e['C1C4_Mh'], '|E| at 125.2', e['E_at_125.2'],
              '|E| at long-lived threshold', e['E_at_long_lived'])
print('feasible records:')
for f in A['feasible']:
    print('  ', f)
