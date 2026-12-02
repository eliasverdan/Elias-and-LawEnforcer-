# Q3: collect the engine outputs into one table. Run: py -3.11 q3_collect.py > q3_summary.txt
import re, glob, os
rows = {}
for f in sorted(glob.glob('out/out_*.txt')) + sorted(glob.glob('out_quick/quick_*.txt')):
    s = open(f, encoding='utf-8', errors='replace').read()
    m = re.search(r'=== (\S+) at (\S+): raw parameters (\d+), hand count (\d+), observables used (\d+)', s)
    if not m: continue
    name, scale, raw, hand, nobs = m.groups()
    ls = re.search(r'least squares, (\d+) starts.*?best chi\^2 = ([\d.]+)', s)
    de = re.findall(r'differential evolution seed \d+: chi\^2 = ([\d.]+); after least-squares polish ([\d.]+)', s)
    fin = re.search(r'FINAL best chi\^2 = ([\d.]+)', s)
    rk = re.search(r'Jacobian rank of the residuals: (\d+) at the best point, (\d+)', s)
    mm = re.search(r'masses fitted/observed \(u c t d s b\): \[(.*?)\]', s, re.S)
    vv = re.search(r'\|V_us\| ([\d.]+)  \|V_cb\| ([\d.]+)  \|V_ub\| ([\d.]+)  J (\S+)', s)
    key = (name, scale); src = 'quick' if 'quick' in f else 'full'
    if key in rows and src == 'quick' and rows[key]['fin']: continue
    rows[key] = dict(raw=raw, hand=hand, nobs=nobs, ls=ls.groups() if ls else None, de=[x[1] for x in de], fin=fin.group(1) if fin else None,
                     rk=rk.groups() if rk else None, m=' '.join(mm.group(1).split()) if mm else '', v=vv.groups() if vv else None, src=src)
print('variant  scale     raw hand obs  rank(best,random)  LS starts  LS best      DE polished (per seed)                     final      source')
for (name, scale), r in sorted(rows.items(), key=lambda kv: (kv[0][1] != 'M_Z', kv[0][0])):
    print(f'{name:8s} {scale:8s} {r["raw"]:>3s} {r["hand"]:>4s} {r["nobs"]:>3s}  {str(r["rk"]):18s} {r["ls"][0] if r["ls"] else "-":>6s}  {r["ls"][1] if r["ls"] else "-":>12s}   {" ".join(r["de"]) if r["de"] else "(none: LS reached chi^2 < 1, or DE not run)":42s} {r["fin"] or "-":>10s}  {r["src"]}')
    print(f'            masses fitted/observed (u c t d s b): {r["m"]};  |V_us| |V_cb| |V_ub| J: {" ".join(r["v"]) if r["v"] else ""}')
