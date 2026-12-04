"""POST-RUN TABULATION (not scored): reads pix_output.json (or the part files) and prints the tables used in REPORT_PIX.
Usage: py -3.11 -B pix_summary.py > pix_summary_output.txt"""
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
MR = 4.518e13
f = HERE / 'pix_output.json'
if f.exists():
    W = json.loads(f.read_text(encoding='utf-8'))['workers']
else:
    W = {p.stem.replace('pix_part_', ''): json.loads(p.read_text(encoding='utf-8')) for p in HERE.glob('pix_part_*.json')
         if not (p.stem.startswith('pix_part_D_') or p.stem == 'pix_part_K1')}
    W.update({p.stem.replace('pix_run2_part_', ''): json.loads(p.read_text(encoding='utf-8')) for p in HERE.glob('pix_run2_part_*.json')})
print('==== X tables')
for k, v in sorted(W.items()):
    if k.startswith('X') and v:
        for vv in v.get('valleys', []):
            print(f'{k}: R {vv["R"]:g} T {vv["T"]:g}: a_sp {vv["a_sp"]:.4f} base s {vv["s_base"]:.4f}' +
                  (f' jump {vv.get("jump_to")}' if vv.get('jump_to') else ''))
        if v.get('F2_iii'):
            print(k, 'F2_iii', v['F2_iii'])
print('==== bg')
for r in (W.get('bg') or {}).get('rows', []):
    print(r)
print('==== ctl')
c = W.get('ctl') or {}
print(json.dumps(c.get('controls'), indent=0)[:3000])
for nm, q in (c.get('Q1') or {}).items():
    print(nm, {k: q[k] for k in ('xi', 'mu_m', 'Lambda_I', 'departure_a', 'A_X', 'B_X', 'C_X', 'dlam_inf', 'a_h', 'cT_X', 'cT_SM', 'cT_ratio')})
    print('   flat U', q['flat_U'], 'flat SM', q['flat_SM'])
    for p in q['profile']:
        print('   ', p)
    for p in q['curved_thermal']:
        print('   curved/thermal', p)
    print('   C3', q['C3']['PASS'], [(round(r['a'], 4), r['err'], r['scale']) for r in q['C3']['rows']])
    print('   a_sp', q['a_sp'])
print('==== dyn rows (central construction first)')
for k, v in sorted(W.items()):
    if not k.startswith('D_') or not v:
        continue
    print(f'--- {k}: xi {v.get("xi")}')
    for s, sp in v.get('spreads', {}).items():
        print(f'   spread {s}: xi_end {sp["xi_end"]:.5f} sigma_BD/H_end {sp["sigma_BD_over_Hend"]:.4f} S0 {sp["sigma_S0_over_Hend"]:.4f} g {sp["g"]:+.3f}')
    for r in v['rows']:
        sv = r['surv']
        print(f'   {r["kind"]} xi{r["xi_reading"]:>3} {r["therm"]} {"osc" if r["osc"] else "   "} {"OFF" if r["off"] else "   "} '
              f'T_RH {r["T_RH"]:.3e} T_peak {r["T_peak"]:.2e}: h_crit {r["hc"]["h_crit"]:.3e} ({r["h_crit_mR"]:.4f} m_R; '
              f'{r["hc"]["bound"]}; exit N {r["hc"].get("N_exit")}) N_obs {r["N_obs"]:.2f} | BD u {sv["BD"]["u"]:.4g} m {sv["BD"]["margin"]:+.1f}'
              + (f' | SH u {sv["SH"]["u"]:.4g} m {sv["SH"]["margin"]:+.1f}' if 'SH' in sv else '')
              + f' | S0 u {sv["S0"]["u"]:.4g} m {sv["S0"]["margin"]:+.1f} | {"SURVIVES" if r["survives"] else "fails"}')
print('==== K1')
for r in (W.get('K1') or {}).get('rows', []):
    sv = r['surv']
    print(f'{r["matching"]} {r["therm"]}: xi {r["xi_end"]:.4f} h_bar {r["flat"]["h_bar"]:.3e} h_crit {r["hc"]["h_crit"]:.3e} '
          f'({r["hc"]["bound"]}) sigma {sv["BD"]["sigma"]:.3e} u {sv["BD"]["u"]:.4g} margin {sv["BD"]["margin"]:+.1f}')
if f.exists():
    print('==== verdict', json.loads(f.read_text(encoding='utf-8'))['verdict'])
