"""Item 2 (continued): the E-4 C1-C3 records and the two E-3 (a) records (lambda_N 1e3, 1e5) re-evaluated with the
referee's own code at their recorded b and (y, s): GL-HS's formula (as the record) and with dK1 and the tuned B.
Output rb3b_e4.jsonl and a printed summary.  Usage: python rb3b_e4.py"""
import sys, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import rb_lib as R
import rb_eval as EV

HERE = pathlib.Path(__file__).resolve().parent
OUT = R.GLMF / 'gleb' / 'out'
fo = HERE / 'rb3b_e4.jsonl'
done = set()
if fo.exists():
    for l in open(fo):
        done.add(json.loads(l)['tag'])
S = R.build_model(); ix = R.Idx(S.C); be = R.Beta(S)
st = dict(fm=0.4, pat='D', mend=R.MR, g0=R.G0)
jobs = []
for f in ('E4_w0.jsonl', 'E4_w1.jsonl', 'E4F_w0.jsonl', 'E4F_w1.jsonl'):
    for l in open(OUT / f):
        d = json.loads(l); r = d['rec']
        if r.get('C13'):
            jobs.append((f'{d["kind"]} {d["par"]} {d["step"]}', d['Lb'], 1e4, r))
for l in open(OUT / 'E3_LN.jsonl'):
    d = json.loads(l); r = d['rec']
    jobs.append((f'LN {d["lN"]:.0e}', 1.899131853457372e15, d['lN'], r))
for tag, Lb, lN, r in jobs:
    if tag in done:
        continue
    R.log(f'{tag}: record M_h {r["match"].get("Mh")} |E| {r["Enorm"]:.5f} a {r.get("a")} all {r.get("all")}')
    o = EV.evaluate(S, ix, be, st, Lb, r['y'], r['s'], r['sig'], r['b_nonzero'], lN=lN)
    o.update(tag=tag, Lb=Lb, lN=lN, record_Mh=r['match'].get('Mh'), record_all=r.get('all'), record_C13=r.get('C13'),
             record_Enorm=r['Enorm'], record_band=r.get('band'), record_ORDER=(r.get('ORDER') or {}).get('ok'))
    with open(fo, 'a') as f:
        f.write(json.dumps(o, default=lambda x: x.tolist() if hasattr(x, 'tolist') else str(x)) + '\n')
rows = [json.loads(l) for l in open(fo)]
print('\ntag                 |E|      M_h rec   own GLHS   +dK1      +dK1+B_t   dK1/K')
for d in rows:
    V = d['variants']
    f = lambda k: ('  none  ' if V[k]['Mh'] is None else f'{V[k]["Mh"]:8.2f}')
    print(f'{d["tag"]:18s} {d["Enorm"]:.5f} {d["record_Mh"] if d["record_Mh"] is None else round(d["record_Mh"], 2)!s:>9}  '
          f'{f("GLHS")}  {f("a")}  {f("ab")}  {d["dK1"] / d["K"]:+.4f}')
