"""Test GL-HS convergence check (protocol s.2.12; asserts the frozen prefix hash; reported, not decisive).
At (0.5681, D) L_c (GL-W's F(0.8) window), boundaries B1 and (0.3, 0.5): the blocks and M_WR at F(0.8)'s (y, |s|) at
lambda_N = 1e3 against 1e4; and every self-consistent solution recorded there (out/B1_w*.jsonl, out/NB_w*.jsonl)
re-solved at lambda_N = 1e3 from its lambda_N = 1e4 position (model G: brentq along its curve; model P: hybr).
Usage: python glhs_conv.py -> glhs_conv.json, glhs_conv_run<N>_output.txt"""
import sys, math, json, glob, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhs_lib as G
FROZEN = G.assert_frozen()
gr = G.gr
hs = G.HS(); ev = G.Evaluator(hs)
W = json.load(open(HERE.parent / 'glw' / 'glw_windows.json'))
Lc = [r for r in W['rows'] if r['case'] == [0.5681, 'D'] and r['fit'] == 'F:0.8'][0]['window']['L_c']
st = G.Setting(0.5681, 'D')
F8 = gr.fit_F(0.8); y8, s8 = F8['y'], abs(F8['s'])
out = dict(protocol_sha256=FROZEN, Lb=Lc, ref=[], solutions=[])
for cfg in ((1.0, 1.0), (0.3, 0.5)):
    r4 = ev.at(st, Lc, cfg, y8, s8, want_gw=True, lN=1e4); r3 = ev.at(st, Lc, cfg, y8, s8, want_gw=True, lN=1e3)
    e = float(np.abs(np.array(r4['Mu'] + r4['Md']) - np.array(r3['Mu'] + r3['Md'])).max() /
              np.abs(np.array(r4['Mu'] + r4['Md'])).max())
    m4, m3 = r4['gw']['MWR'], r3['gw']['MWR']
    rec = dict(cfg=list(cfg), blocks_rel=e, MWR_1e4=m4, MWR_1e3=m3, conv_1e4=r4['gw']['conv'], conv_1e3=r3['gw']['conv'],
               MWR_rel=(m4 / m3 - 1) if (m4 and m3) else None)
    out['ref'].append(rec)
    print(f'cfg {cfg}: blocks change {e:.2e} (relative), M_WR {m4} (1e4, {rec["conv_1e4"]}) vs {m3} (1e3, '
          f'{rec["conv_1e3"]})', flush=True)
recs = []
for f in glob.glob(str(HERE / 'out' / 'B1_w*.jsonl')) + glob.glob(str(HERE / 'out' / 'NB_w*.jsonl')):
    for line in open(f, encoding='utf-8'):
        r = json.loads(line)
        if r.get('kind') == 'solution' and r.get('self_consistent') and r['setting'] == '0.5681D_mR' and r['point'] == 'Lc':
            recs.append(r)
for r in recs:
    cfg = tuple(r['cfg']); sig = r['sig']
    if r['model'] == 'G':
        tb = r['tb_grid']
        XD, YD = G.branch_data(sig, st.yb, st.ytau)
        sb = tb / math.sqrt(1 + tb * tb)
        u = math.sqrt(max((r['y'] * sb / YD) ** 2 - 1, 1e-30))          # y = YD sqrt(1 + u^2) / sb
        yy = G.refine_G(ev, st, Lc, cfg, sig, tb, u * 0.98, u * 1.02, lN=1e3)
    else:
        yy = G.refine_P(ev, st, Lc, cfg, sig, r['y'], r['s'], lN=1e3)
    row = dict(cfg=list(cfg), sig=sig, model=r['model'], tb=r.get('tb_grid'), y_1e4=r['y'], s_1e4=r['s'],
               y_1e3=None if yy is None else yy[0], s_1e3=None if yy is None else yy[1])
    if yy is not None:
        r3 = ev.at(st, Lc, cfg, yy[0], yy[1], want_gw=True, lN=1e3)
        row['MWR_1e3'] = r3['gw']['MWR']; row['MWR_1e4'] = (r.get('GW') or {}).get('MWR')
    out['solutions'].append(row)
    print('solution', json.dumps(G.clean(row)), flush=True)
json.dump(G.clean(out), open(HERE / 'glhs_conv.json', 'w'), indent=1)
print('done', flush=True)
