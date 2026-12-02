"""U16: table of all RLPSXY runs (run_*.jsonl) -> table_U16.txt"""
import json, glob, pathlib
HERE = pathlib.Path(__file__).resolve().parent
MR = 4.518e13; BAND = (0.6 * MR, 1.7 * MR)
SAME = {'D5_R', 'D5_L', 'r1_uc', 'D5_R+D5_L'}
rows = {}
for f in sorted(glob.glob(str(HERE / 'run_*.jsonl'))):
    for l in open(f, encoding='utf-8'):
        r = json.loads(l)
        if r['tag'] != 'RLPSXY': continue
        key = (r['Lb'], r['lam'], r['pattern'], r['fmax'], r['r'], r['sig'])
        old = rows.get(key)
        if old is None or (r['glob'] and not old['glob']): rows[key] = r
out = []
hdr = f"{'Lb':>7} {'lam':>4} {'pat':>8} {'r':>6} sig glob {'first':>8} {'mu*':>10} {'M_WR':>10} {'M/mR':>5} band {'B':>8} {'hess_min':>9} zm  {'glob_rel':>9}  next non-D5 at mu* (value; D5_L value)"
out.append(hdr)
for key in sorted(rows):
    r = rows[key]; gw = r.get('GW') or {}
    m = gw.get('MWR'); hs = r.get('sph_hess') or [None, None]
    lv = r.get('lib_values_at_mustar', {})
    nxt = [(k, v) for k, v in lv.items() if k not in SAME]
    nx = f"{nxt[0][0]} {nxt[0][1]:.4f}" if nxt else '-'
    d5l = lv.get('D5_L')
    band = '-' if m is None else ('IN' if BAND[0] <= m <= BAND[1] else 'out')
    out.append(f"{r['Lb']:7.0e} {r['lam']:4g} {r['pattern']+str(r['fmax']):>8} {r['r']:6g} {int(r['sig']):+d}  {r['glob']}   "
               f"{str(r.get('lib_first')):>8} {r.get('lib_mustar', float('nan')):10.4e} {m if m else float('nan'):10.4e} "
               f"{(m / MR) if m else float('nan'):5.2f} {band:>4} {gw.get('B', float('nan')):8.2e} "
               f"{(hs[0] if hs[0] is not None else float('nan')):9.2e} {hs[1] if hs[1] is not None else '-':>2}  "
               f"{r.get('global_min_rel', float('nan')):+9.1e}  {nx}; D5_L {d5l if d5l is None else round(d5l, 5)}"
               + (f"  TRUE FIRST {r['true_first_mustar']:.3e}" if 'true_first_mustar' in r else ''))
open(HERE / 'table_U16.txt', 'w', encoding='utf-8').write('\n'.join(out) + '\n')
print('\n'.join(out))
