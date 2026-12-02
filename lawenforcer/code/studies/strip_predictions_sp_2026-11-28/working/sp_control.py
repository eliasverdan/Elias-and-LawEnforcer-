"""Test SP control at H_b (PROTOCOL_SP s.4): this test's 'Hb' outputs against the riders' / Test BS's stored H_b files.
Usage: py -3.11 -B sp_control.py   Output: out/SP_control.json and stdout."""
import json, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sp_common as SC     # noqa: E402
RT = SC.RIDW / 'twoloop' / 'out'; RI = SC.RIDW / 'inflation' / 'out'
T = SC.TLOUT


def ld(p):
    p = pathlib.Path(p)
    return json.loads(p.read_text(encoding='utf-8')) if p.exists() else None


res = {}


def cmp(name, mine, ref, tol):
    ok = mine is not None and ref is not None and abs(mine - ref) <= tol
    res[name] = dict(mine=mine, ref=ref, diff=(None if mine is None or ref is None else mine - ref), tol=tol, PASS=ok)
    print(f'{name:36s} mine {mine} ref {ref} diff {res[name]["diff"]} -> {"PASS" if ok else "FAIL"}')


o1 = ld(SC.OUT / 'SP_Hb_O1.json')
cmp('C1 Mh_dK1', o1 and o1['Mh_dK1'], 124.94552479087167, 1e-6)
cmp('C1 MWR/mR', o1 and o1['k_rec'], 1.1442055449879422, 1e-9)
o4 = ld(SC.OUT / 'SP_Hb_O4.json')
st = ld(SC.BSW / 'out' / 'S3H_H_b.json')
if o4 and st:
    for i in range(3):
        cmp(f'C2 M_fit[{i}] rel', o4['M_fit'][i] / st['M_fit'][i] - 1, 0.0, 1e-6)
        cmp(f'C2 f_need[{i}] rel', o4['f_need'][i] / st['f_need'][i] - 1, 0.0, 1e-6)
    cmp('C2 BR rel', o4['best']['BR_adm'] / st['best']['BR_adm'] - 1, 0.0, 1e-6)
    cmp('C2 m_phi rel', o4['best']['m_phi'] / st['best']['m_phi'] - 1, 0.0, 1e-6)
    res['C2 N5 N6'] = dict(mine=[o4['N5'], o4['N6']], ref=[st['N5'], st['N6']], PASS=[o4['N5'], o4['N6']] == [st['N5'], st['N6']])
    print('C2 N5 N6', res['C2 N5 N6'])
b = ld(T / 'bv_run_Hb_x1.json'); br = ld(RT / 'bv_run_H_b_x1.json')
cmp('C3 BV x1 one', b and b['scales'][0]['one']['Mh'], br['scales'][0]['one']['Mh'], 1e-3)
cmp('C3 BV x1 two(a)', b and (b['scales'][0].get('two') or {}).get('Mh'), br['scales'][0]['two']['Mh'], 1e-3)
r = ld(T / 'ri_run_Hb_k1.json'); rr = ld(RT / 'ri_run_H_b_k1.json')
cmp('C3 RI k1 two', r and (r.get('two') or {}).get('Mh'), rr['two']['Mh'], 1e-3)
r = ld(T / 'ri_dir_Hb_k1.json'); rr = ld(RT / 'ri_dir_H_b_k1.json')
cmp('C3 RI k1 aligned', r and (r.get('F') or {}).get('Mh'), rr['F']['Mh'], 1e-3)
r = ld(T / 'ld_bv_Hb_x1.json'); rr = ld(RT / 'ld_bv_H_b_x1.json')
cmp('C3 LD x1 one', r and r['scales'][0]['one']['Mh'], rr['scales'][0]['one']['Mh'], 1e-3)
cmp('C3 LD x1 two(a)', r and (r['scales'][0].get('two') or {}).get('Mh'), rr['scales'][0]['two']['Mh'], 1e-3)
x = ld(HERE / 'inflation' / 'out' / 'inf_xi_Hb.json'); xr = ld(RI / 'inf_xi_H_b.json')
cmp('C3 VC-H K/2B', x and (x.get('VCH') or {}).get('K2B'), xr['VCH']['K2B'], 1e-5)
cmp('C3 VC-H m2/H2', x and (x.get('VCH') or {}).get('m2H2'), xr['VCH']['m2H2'], 1e-4)
cmp('C3 PartA K/2B x1', x and x['x']['1']['k2b']['K2B'] if x and '1' in x.get('x', {}) and 'k2b' in x['x']['1'] else None,
    xr['x']['1']['k2b']['K2B'], 1e-5)
cmp('C3 PartA delta_thr x1', x and x['x']['1'].get('delta_thr') if x and '1' in x.get('x', {}) else None,
    xr['x']['1']['delta_thr'], 1e-5)
t = ld(SC.OUT / 'SP_control_thm.json')
cmp('C4 THM2 M_t* K1', t and t['rows']['1']['Mt_star'], 172.6268460215937, 2e-3)
res['ALL_PASS'] = all(v['PASS'] if isinstance(v.get('PASS'), bool) else v['PASS'] for v in res.values() if isinstance(v, dict))
print('ALL PASS', res['ALL_PASS'])
(SC.OUT / 'SP_control.json').write_text(json.dumps(res, indent=1, default=str), encoding='utf-8')
