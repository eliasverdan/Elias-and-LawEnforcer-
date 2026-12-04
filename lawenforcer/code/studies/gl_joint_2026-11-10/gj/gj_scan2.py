"""Test GL-J1: the finer grid. Usage: python gj_scan2.py <worker 0|1>  -> scan2_w<k>.jsonl"""
import sys, json, math, time, hashlib
import numpy as np
from gj_lib import GJ, clusters, HERE, gr

sys.stdout.reconfigure(encoding='utf-8')
wk = int(sys.argv[1]); GRID = {0: (0.056, 0.052, 0.048), 1: (0.054, 0.050, 0.046)}[wk]
PROTO = HERE.parent / 'working' / 'GJ1_PROTOCOL.txt'; MARK = b'----- marker: everything above this line is frozen -----'
b_ = PROTO.read_bytes(); H = hashlib.sha256(b_[:b_.index(MARK) + len(MARK)]).hexdigest()
assert H in (HERE.parent / 'working' / 'GJ1_FREEZE_WITNESS.txt').read_text(), 'protocol prefix changed'
g = GJ(); S = g.S; t00 = time.time()
d = np.zeros(S.K); d[g.rrll] = -2.0 / 3.0                      # GL-J0 R1
assert g.rrll.tolist() == [5, 6, 7]


def clean(info):
    return {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in info.items()
            if isinstance(v, (int, float, np.floating, str, bool))}


def search(ce, extra):
    fv = gr.FastVS(S, ce); rng = np.random.default_rng(77)
    starts = list(S.sp.values()) + list(gr.sigma_starts(S).values()) + [rng.normal(size=S.C.n) for _ in range(32)] + list(extra)
    pol = gr.sphere_min_lbfgs(fv, np.array(starts), gtol=1e-10, ftol=1e-14)
    rows = []
    for v, x in pol:
        info = gr.orbit_info_S(S, x); rows.append((float(v), bool(gr.is_D5_S(info)), clean(info), np.asarray(x)))
    return rows, len(starts)


fout = open(HERE / f'scan2_w{wk}.jsonl', 'w', encoding='utf-8'); extra = []
for a in GRID:
    t0 = time.time(); o = g.run(g.cA + a * d, order=False); rec = dict(a=a, adm=o['adm'])
    if o['adm'] and o.get('MWR'):
        cl = clusters(np.array(o['L_eigs'])); six = [x for x, n in cl if n == 6]; m6 = six[0] if len(six) == 1 else None
        rows, ns = search(o['_ce'], extra)
        d5 = [r for r in rows if r[1]]; ot = [r for r in rows if not r[1]]
        sym = [r for r in ot if abs(r[2].get('normR', 0) - r[2].get('normL', 9)) < 0.05 and r[2].get('normR', 0) > 0.3 and r[2].get('normL', 0) > 0.3]
        VD5 = d5[0][0] if d5 else None; Vot = ot[0][0] if ot else None
        rec.update(B=o['B'], MWR_over_mR=o['MWR_over_mR'], band=o['band'], levels=cl, six=m6,
                   MDelta_over_MWR=(None if m6 is None else math.copysign(math.sqrt(abs(m6)), m6) * o['v_over_MWR']),
                   nstarts=ns, npolished=len(rows), V_D5=VD5, V_other=Vot, other_info=(ot[0][2] if ot else None),
                   V_sym=(sym[0][0] if sym else None), sym_info=(sym[0][2] if sym else None),
                   D5_first=bool(VD5 is not None and (Vot is None or VD5 < Vot - 1e-9) and m6 is not None and m6 > 0),
                   distinct=[(round(r[0], 9), r[1], r[2].get('normR'), r[2].get('normL'), r[2].get('stab')) for r in rows[:12]])
        extra = [r[3] for r in ot[:6]]
    else:
        rec.update(B=o.get('B'), note='no GW point or inadmissible')
    rec['sec'] = round(time.time() - t0, 1)
    fout.write(json.dumps(rec) + '\n'); fout.flush()
    print(json.dumps({k: v for k, v in rec.items() if k not in ('levels', 'distinct')}), flush=True)
print('total sec', round(time.time() - t00, 1))
