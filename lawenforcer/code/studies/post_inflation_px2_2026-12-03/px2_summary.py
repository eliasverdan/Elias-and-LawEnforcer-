"""PX2 summary tables (unscored): reads px2_output.json (or px2_run2_rows.json while running) and prints the cell tables.
Usage: py -3.11 -B px2_summary.py > px2_summary_output.txt"""
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
f = HERE / 'px2_output.json'
if f.exists() and '--rows' not in sys.argv:
    O = json.loads(f.read_text(encoding='utf-8')); rows = O['rows']
else:
    O = None; rows = json.loads((HERE / 'px2_run2_rows.json').read_text(encoding='utf-8'))
order = ['CTL12', 'C3', 'C4', 'T3C', 'T3P', 'AVG1', 'AVG0', 'T4T', 'T4I', 'T2V', 'T5']
for g in order:
    rr = [r for r in rows if r.get('grp') == g]
    if not rr:
        continue
    print(f'==== {g} ({len(rr)} rows)')
    for r in sorted(rr, key=lambda r: (r.get('nm', ''), r.get('hs', 0), r.get('T_RH', 0) if isinstance(r.get('T_RH'), float) else 0)):
        if g == 'CTL12':
            print(json.dumps({k: r[k] for k in ('C2_B', 'C1')})); continue
        if r.get('status') != 'done':
            print(f'  {r["id"]}: {r.get("status")}'); continue
        print(f'  {r["nm"]:8s} {r["kind"]} H* {r["hs"]:<6g} {r["rd"]:3s} a{r["alpha"]:<5g} {r["bg"]} T1 {int(r["t1"])} {r["mu"]:3s} {r["tm"]} '
              f'T_RH {r["T_RH"]:.3e}: h_crit {r["h_crit_mR"]:.4f} m_R ({r["hc"]["bound"][:9]}, exit {r["hc"].get("N_exit")}) '
              f'sig/H {r["sigma_over_Hend"]:.4f} u {r["u"]:8.1f} need {r["need"]:.1f} margin {r["margin"]:+8.1f} '
              f'{"S" if r["survives"] else "F"}' + (f' [run{r.get("from_run")}]' if r.get('from_run') else '') + f' {r["sec"]} s')
if O:
    print('==== verdict'); print(json.dumps(O['verdict'], indent=1))
    for k in ('edges_T4I',):
        print('====', k); print(json.dumps(O.get(k), indent=1))
    T = O.get('T1', {})
    print('==== T1: delta0', T.get('delta0'), 'parts (s, v, f)', T.get('delta0_parts'), 'C5 max rel', T.get('C5_max_rel'))
    print('dxi(R) nodes', list(zip(T.get('xR', []), T.get('xD', []))))
    print('env', json.dumps(T.get('env')))
    for R, d in T.get('dxi_eff_valley', {}).items():
        print(' dxi_valley R', R, {a: round(v, 6) for a, v in d.items()})
