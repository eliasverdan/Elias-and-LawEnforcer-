"""Referee PX2: tabulate the referee's direct cells (ref_cell_*.json) against the author's averaged / corrected rows
(px2_run3_rows.json, read-only). Writes ref_table_output.txt (stdout redirected by the caller)."""
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
rows = json.loads((HERE.parent / 'px2_run3_rows.json').read_text(encoding='utf-8'))
RHO = 0.9267835144323266


def author(hs, rd, alpha, trh, tm):
    for r in rows:
        if r.get('status') != 'done' or 'hs' not in r or r.get('bg') != 'avg' or not r.get('t1'):
            continue
        if abs(r['hs'] - hs) < 1e-9 and r['rd'] == rd and abs(r['alpha'] - alpha) < 1e-9 and r.get('tm') == tm \
                and str(r['trh']) == str(trh) and r.get('kind') == 'E':
            return r
    return None


print(f'{"tag":24s} {"bg":3s} {"mu":3s} {"tm":2s} {"T_RH":>10s} {"h_crit":>8s} {"u":>7s} {"margin":>8s} | '
      f'{"auth avg h":>10s} {"ratio":>6s} {"auth avg m":>10s} {"auth corr m":>11s}')
for f in sorted(HERE.glob('ref_cell_*.json')):
    d = json.loads(f.read_text(encoding='utf-8'))
    if 'margin' not in d:
        continue
    trh = 'ceil' if abs(d['T_RH'] - 2.4e11) < 4e10 and d['T_RH'] not in (2e11,) else d['T_RH']
    a = author(d['hs'], d['rd'], d['alpha'], trh if trh == 'ceil' else float(trh), d.get('tm', 'TD'))
    s = (f'{d["tag"]:24s} {d["bg"]:3s} {d.get("mu", "abs"):3s} {d.get("tm", "TD"):2s} {d["T_RH"]:10.3e} '
         f'{d["h_crit_mR"]:8.5f} {d["u"]:7.1f} {d["margin"]:+8.2f} | ')
    if a is not None:
        uc = a['u'] * RHO ** 2
        mc = uc - math.log1p(uc) - a['need']
        s += f'{a["h_crit_mR"]:10.5f} {d["h_crit_mR"] / a["h_crit_mR"]:6.4f} {a["margin"]:+10.2f} {mc:+11.2f}'
    print(s)
