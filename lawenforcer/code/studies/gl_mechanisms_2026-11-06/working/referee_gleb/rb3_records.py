"""Item 2: every E-2 controlled record of P1 and P2 re-evaluated with the referee's own code at its recorded b and
(y, s): GL-HS's matching formula (as the record), then with the one-loop cubic dK1 (a), the tuned-spectrum stiffness
(b), both, and variants. Output rb3_records.jsonl (one line per record), printed summary.
Usage: python rb3_records.py"""
import sys, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import rb_lib as R
import rb_eval as EV

HERE = pathlib.Path(__file__).resolve().parent
OUT = R.GLMF / 'gleb' / 'out'
fo = HERE / 'rb3_records.jsonl'
done = set()
if fo.exists():
    for l in open(fo):
        d = json.loads(l); done.add((d['P'], d['kind'], round(d['tb_target'], 8)))
S = R.build_model(); ix = R.Idx(S.C); be = R.Beta(S)
for P in ('P1', 'P2'):
    st = dict(fm=0.4, pat='D', mend=R.MR, g0=R.G0) if P == 'P1' else dict(fm=1e-5, pat='H', mend=R.MR, g0=R.G0)
    for l in open(OUT / f'E2_{P}.jsonl'):
        H = json.loads(l); rc = H['rec']
        key = (P, H['kind'], round(H['tb_target'], 8))
        if key in done:
            continue
        R.log(f'{P} {H["kind"]} target tb {H["tb_target"]:.6f}: record M_h {rc["match"]["Mh"]:.4f} |E| {rc["Enorm"]:.5f}')
        o = EV.evaluate(S, ix, be, st, H['Lb'], rc['y'], rc['s'], rc['sig'], rc['b_nonzero'])
        o.update(P=P, kind=H['kind'], tb_target=H['tb_target'], record_Mh=rc['match']['Mh'],
                 record_lam=rc['match']['lam_mR'], record_all=rc['all'], record_Enorm=rc['Enorm'],
                 record_long_lived=rc['match']['stability']['long_lived'], record_stable=rc['match']['stability']['stable'])
        with open(fo, 'a') as f:
            f.write(json.dumps(json.loads(json.dumps(o, default=lambda x: x.tolist() if hasattr(x, 'tolist') else str(x)))) + '\n')
R.log('all records done')
rows = [json.loads(l) for l in open(fo)]
print('\nP  kind  tb_t     |E|      M_h rec   own GLHS   (a) dK1    (b) B_t    (a)+(b)   strict    dK1/K    dB/B')
for d in rows:
    V = d['variants']
    f = lambda k: ('  none  ' if V[k]['Mh'] is None else f'{V[k]["Mh"]:8.2f}')
    print(f'{d["P"]} {d["kind"]:5s} {d["tb_target"]:.5f} {d["Enorm"]:.5f} {d["record_Mh"]:8.2f}  {f("GLHS")}  {f("a")}  '
          f'{f("b")}  {f("ab")}  {f("ab_strict")}  {d["dK1"] / d["K"]:+.4f}  {d["stiff_mR"]["dB"] / d["B"]:+.4f}')
