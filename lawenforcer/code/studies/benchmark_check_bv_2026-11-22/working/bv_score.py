"""Check BV: the controls (PROTOCOL_BV s.3), the labels (s.4) and the predictions Q1-Q6 (s.5), scored as written, from
the outputs of bv_c1, bv_c2, bv_c35, bv_c4, bv_run (K1, K2) and bv_btreat (K1, K2); plus the readings of s.2.6.
Bookkeeping only: no physics is computed here.

Usage: py -3.11 bv_score.py    Output: out/bv_score.json; stdout to bv_score_run<N>_output.txt.
"""
import json
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
WIN = (122.2, 128.2)


def load(name):
    f = OUT / name
    return json.loads(f.read_text(encoding='utf-8')) if f.exists() else None


def inwin(m):
    return m is not None and WIN[0] <= m <= WIN[1]


def fmt(v, f='+.6f'):
    return 'None' if v is None else format(v, f)


c1, c2, c35, c4 = load('bv_c1.json'), load('bv_c2.json'), load('bv_c35.json'), load('bv_c4.json')
controls = dict(C1=c1 and c1['verdict'], C2=c2 and c2['verdict'], C3=c35 and c35['c3_verdict'], C4=c4 and c4['verdict'],
                C5=c35 and c35['c5_verdict'])
res = dict(window=WIN, controls=controls, cands={})
for cand in (1, 2):
    run, bt = load(f'bv_run_K{cand}.json'), load(f'bv_btreat_K{cand}.json')
    if run is None:
        continue
    controls_c6 = None if bt is None else bt['stage1']['c6']
    if cand == 1:
        controls['C6'] = controls_c6
    rows = {round(r['x'], 6): r for r in run['scales']}
    brows = {} if (bt is None or 'rows' not in bt) else {round(r['x'], 6): r for r in bt['rows']}
    print(f'=== K{cand}', flush=True)
    print('   x   | record M_h (B held / B(mu)) | direct 1-loop lambda, M_h | 2-loop (a) lambda, M_h | (b) lambda, M_h '
          '| V2/V1 at 1-loop vac | B 1-loop / 2-loop | s0 2-loop/1-loop', flush=True)
    table = []
    for x in sorted(rows):
        r = rows[x]; rec = r['record']; one = r['one']; two = r['two']
        b = brows.get(x)
        lam_b = two.get('lam') if x == 1.0 else (None if b is None else b.get('lam_b'))
        Mh_b = two.get('Mh') if x == 1.0 else (None if b is None else b.get('Mh_b'))
        vac_b = two.get('vacuum') if x == 1.0 else (None if b is None else b.get('vacuum'))
        line = dict(x=x, Mh_rec_Bheld=rec['Mh_B_held'], Mh_rec_Bmu=rec['Mh_B_mu'], lam_rec_Bheld=rec['lam_B_held'],
                    lam_rec_Bmu=rec['lam_B_mu'], lam_one=one['lam'], Mh_one=one['Mh'], lam_two=two.get('lam'),
                    Mh_two=two.get('Mh'), vac_two=two.get('vacuum'), lam_b=lam_b, Mh_b=Mh_b, vac_b=vac_b,
                    V2_over_V1=r['size_at_one_loop_vacuum']['V2_over_V1'], B_one=one['B_eff'], B_two=two.get('B_eff'),
                    s_ratio=two.get('s0_over_s1'), dl_tree_record=rec['dl_tree'], dl_mf_direct=r['dl_mf'],
                    B_rec_held=rec['B_held'], B_rec_mu=rec['B_mu'], K_rec=rec['K'], dK1_rec=rec['dK1'], Lh_rec=rec['Lh'],
                    K_one=one['K_eff'], Lam_one=one['Lam_eff'], K_two=two.get('K_eff'), Lam_two=two.get('Lam_eff'),
                    v_one_GeV=one['s0'] * r['mu'], v_two_GeV=None if two.get('s0') is None else two['s0'] * r['mu'],
                    m_scalon_one_GeV=(8 * one['B_eff']) ** 0.5 * one['s0'] * r['mu'],
                    m_scalon_two_GeV=None if two.get('s0') is None else (8 * two['B_eff']) ** 0.5 * two['s0'] * r['mu'],
                    v_b_GeV=None if (b is None or b.get('s0') is None) else b['s0'] * r['mu'],
                    B_b=None if b is None else b.get('B'))
        table.append(line)
        print(f' {x:4g}  | {rec["Mh_B_held"]:.4f} / {rec["Mh_B_mu"]:.4f} | {one["lam"]:+.6f}, {one["Mh"]:.4f} | '
              f'{fmt(two.get("lam"))}, {fmt(two.get("Mh"), ".4f")} | {fmt(lam_b)}, {fmt(Mh_b, ".4f")} | '
              f'{r["size_at_one_loop_vacuum"]["V2_over_V1"]:+.4f} | {one["B_eff"]:.6f} / {fmt(two.get("B_eff"), ".6f")} | '
              f'{fmt(two.get("s0_over_s1"), ".4f")}', flush=True)
    t = {round(l['x'], 6): l for l in table}
    for l in table:
        print(f'   x {l["x"]:g}: v (GeV) one loop {l["v_one_GeV"]:.4e}, two (a) {fmt(l["v_two_GeV"], ".4e")}, (b) '
              f'{fmt(l["v_b_GeV"], ".4e")}; scalon mass sqrt(8B) v (GeV) one loop {l["m_scalon_one_GeV"]:.4e}, two (a) '
              f'{fmt(l["m_scalon_two_GeV"], ".4e")}; dl_tree (record) {l["dl_tree_record"]:+.6f}, dl_mf (direct) '
              f'{l["dl_mf_direct"]:+.6f}', flush=True)
    l1 = t.get(1.0)
    if l1 is None:
        continue
    if not inwin(l1['Mh_one']) or not l1['vac_two'] or not inwin(l1['Mh_two']):
        label = 'BV-FAILS'
    elif all(t.get(x) is not None and t[x]['vac_b'] and inwin(t[x]['Mh_b']) for x in (0.5, 2.0)):
        label = 'BV-HOLDS'
    else:
        label = 'BV-SHIFTS'
    cbr = {}
    for tr, key, vk in (('a', 'lam_two', 'vac_two'), ('b', 'lam_b', 'vac_b')):
        lv = [t[x][key] for x in (1.0, 2.0, 4.0) if t.get(x) is not None and t[x][vk]]
        vac_all = all(t.get(x) is not None and bool(t[x][vk]) for x in (1.0, 2.0, 4.0))
        spread = (max(lv) - min(lv)) if len(lv) > 1 else None
        cbr[tr] = dict(vacuum_at_1_2_4=vac_all, spread_1_2_4=spread,
                       passes=bool(vac_all and spread is not None and spread <= 0.02))
    q = dict(Q2=dict(diff_vs_Bheld=l1['lam_one'] - l1['lam_rec_Bheld'], diff_vs_Bmu=l1['lam_one'] - l1['lam_rec_Bmu'],
                     holds=abs(l1['lam_one'] - l1['lam_rec_Bheld']) < 0.01),
             Q3=dict(V2_over_V1=l1['V2_over_V1'], holds=abs(l1['V2_over_V1']) < 0.10),
             Q4=dict(vacuum_a=[bool(t[x]['vac_two']) for x in sorted(t)], holds=all(bool(t[x]['vac_two']) for x in sorted(t))))
    e4 = load(f'bv_btreat_K{cand}_ext4.json')
    b2 = None if bt is None else bt['stage1'].get('beta2_plane')
    b4 = None if e4 is None else e4['stage1'].get('beta2_plane')
    ext_check = None
    if b2 is not None and b4 is not None:
        ext_check = {k: dict(ext2=b2[k], ext4=b4[k], ratio=b4[k] / b2[k] if b2[k] != 0 else None) for k in ('s4', 's2h2', 'h4')}
        print(f' (b) coefficients, extraction at x = 2 vs x = 4 (D2 check): '
              + '; '.join(f'{k} {v["ext2"]:+.4e} vs {v["ext4"]:+.4e}' for k, v in ext_check.items()), flush=True)
    readings = {}
    for x in (0.5, 2.0):
        rd = load(f'bv_btreat_readings_K{cand}_x{x:g}.json')
        if rd is not None:
            readings[x] = rd['readings']
    label_r = {}
    if len(readings) == 2:
        for name in ('r0', 'r1', 'r2'):
            okx = all(readings[x].get(name, {}).get('vacuum') and inwin(readings[x][name].get('Mh')) for x in (0.5, 2.0))
            if not inwin(l1['Mh_one']) or not l1['vac_two'] or not inwin(l1['Mh_two']):
                label_r[name] = 'BV-FAILS'
            else:
                label_r[name] = 'BV-HOLDS' if okx else 'BV-SHIFTS'
        for x in (0.5, 2.0):
            r0 = readings[x].get('r0', {}).get('lam'); lb = t[x]['lam_b'] if t.get(x) else None
            print(f' D3 readings at x {x:g}: ' + '; '.join(
                f'{nm} lambda {fmt(readings[x].get(nm, {}).get("lam"))} (M_h {fmt(readings[x].get(nm, {}).get("Mh"), ".4f")})'
                for nm in ('r0', 'r1', 'r2'))
                  + f'; r0 vs bv_btreat {"n/a" if (r0 is None or lb is None) else format(abs(r0 - lb), ".1e")}', flush=True)
        print(f' label under the D3 readings: {label_r}', flush=True)
    res['cands'][f'K{cand}'] = dict(table=table, label=label, cb_control_reading=cbr, predictions=q, beta2_plane=b2,
                                    d3_readings=readings, label_under_readings=label_r,
                                    beta2_plane_ext4=b4, extraction_check=ext_check, c6=controls_c6,
                                    c6_resid=None if bt is None else bt['stage1'].get('fit_resid_rel'),
                                    c6_resid_ext4=None if e4 is None else e4['stage1'].get('fit_resid_rel'))
    print(f' label (frozen rules): {label}', flush=True)
    print(f' CB control reading (two-loop vacuum at x = 1, 2, 4 and spread <= 0.02): (a) {cbr["a"]}; (b) {cbr["b"]}', flush=True)
    print(f' Q2: lambda_one - lambda_record(B held) {q["Q2"]["diff_vs_Bheld"]:+.6f} (vs B(mu) {q["Q2"]["diff_vs_Bmu"]:+.6f}) -> '
          f'{"holds" if q["Q2"]["holds"] else "fails"}; Q3: V2/V1 {q["Q3"]["V2_over_V1"]:+.4f} -> '
          f'{"holds" if q["Q3"]["holds"] else "fails"}; Q4: vacuum (a) at x {sorted(t)}: {q["Q4"]["vacuum_a"]} -> '
          f'{"holds" if q["Q4"]["holds"] else "fails"}', flush=True)
allpass = all(v == 'PASS' for v in controls.values())
res['Q1'] = dict(controls=controls, holds=allpass)
res['Q5'] = dict(label=res['cands'].get('K1', {}).get('label'))
res['Q6'] = dict(holds=True, note='a check of an existing candidate; no input is removed')
print(f'controls: {controls} -> Q1 {"holds" if allpass else "fails"}', flush=True)
print(f'Q5: K1 label {res["Q5"]["label"]}', flush=True)
(OUT / 'bv_score.json').write_text(json.dumps(res, indent=1), encoding='utf-8')
