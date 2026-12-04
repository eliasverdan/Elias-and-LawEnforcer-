"""Referee check: compare race_run1.json and race_run2.json (read-only)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import json, pathlib
R = pathlib.Path(str(_REPO / "code/studies/vacuum_su16_gw_race_2026-10/working"))
r1 = json.loads((R/'race_run1.json').read_text(encoding='utf-8'))
r2 = json.loads((R/'race_run2.json').read_text(encoding='utf-8'))
print('top keys run1', list(r1.keys()))
print('top keys run2', list(r2.keys()))
print('T2 keys run1', sorted(r1['T2'].keys()))
print('T2 keys run2', sorted(r2['T2'].keys()))
same = [k for k in r1['T2'] if json.dumps(r1['T2'][k], sort_keys=True) == json.dumps(r2['T2'][k], sort_keys=True)]
print('identical T2 entries', len(same), 'of', len(r1['T2']))
for k in ['verdict', 'missing_grid', 'failed_tasks', 'intervals', 'timing']:
    print(k, 'run1:', r1.get(k), '\n   run2:', r2.get(k))
print('checks run1', {k: v['detail'][-60:] for k, v in r1['checks'].items()})
print('checks run2', {k: v['detail'][-60:] for k, v in r2['checks'].items()})
# labels
for row in r2.get('labels', []):
    print(f"{row['kappa']:.6f} {row['label']:12s} reason={row['reason']} t1={row['t1']} vac={row['vacuum']} "
          f"E-D5={row['E_minus_D5_t1']} ku={row['k_u_t1']} kd={row['k_d_t1']} d5={row['d5']} tD5={row['t_D5']} rg1={row['rg_rel_t1']} rgD5={row['rg_rel_tD5']}")
# compare labels rows run1 vs run2 for shared kappas
l1 = {round(r['kappa'], 7): r for r in r1.get('labels', [])}
for row in r2.get('labels', []):
    k = round(row['kappa'], 7)
    if k in l1 and json.dumps(l1[k], sort_keys=True) != json.dumps(row, sort_keys=True):
        print('label row differs', k)
print('protocol_sha256', r1.get('protocol_sha256'), r2.get('protocol_sha256'))
