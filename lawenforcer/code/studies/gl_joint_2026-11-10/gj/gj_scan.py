"""Test GL-J0: the scan of protocol s.2-3. Usage: python gj_scan.py  -> scan.jsonl"""
import sys, json, math, time, hashlib, pathlib
import numpy as np
from gj_lib import GJ, clusters, HERE

sys.stdout.reconfigure(encoding='utf-8')
PROTO = HERE.parent / 'working' / 'GJ0_PROTOCOL.txt'; MARK = b'----- marker: everything above this line is frozen -----'
b_ = PROTO.read_bytes(); H = hashlib.sha256(b_[:b_.index(MARK) + len(MARK)]).hexdigest()
W = (HERE.parent / 'working' / 'GJ0_FREEZE_WITNESS.txt').read_text()
assert H in W, 'protocol prefix changed'
g = GJ(); S = g.S; t00 = time.time()


def levels(o):
    cl = clusters(np.array(o['L_eigs']))
    six = [a for a, n in cl if n == 6]
    return cl, (six[0] if len(six) == 1 else None)


o0 = g.run(g.cA, order=False); cl0, m6 = levels(o0)
U = o0['_U']; w = np.array(o0['L_eigs']); idx = [i for i in range(len(w)) if abs(w[i] - m6) < 1e-6]
assert len(idx) == 6
HL = S.H_D5[:, g.sl['L'], g.sl['L']]
grad = np.array([np.mean([U[:, i] @ HL[k] @ U[:, i] for i in idx]) for k in g.rrll])
d = np.zeros(S.K); d[g.rrll] = -grad
Pm = np.array(S.Pm); dp = Pm.T @ d
outside = float(np.linalg.norm(np.delete(dp, g.rrll)) / np.linalg.norm(dp))
print(f'gradient of the six-fold level on entries {g.rrll.tolist()}: {grad}; parity image outside the span: {outside:.2e}; '
      f'|Pm^T d - d|/|d| {np.linalg.norm(dp - d) / np.linalg.norm(d):.2e}', flush=True)
if outside > 1e-8:
    print('STOP: the parity image leaves the span of the three invariants'); sys.exit(1)
d = 0.5 * (d + dp); d = d / (-(d[g.rrll] @ grad))          # d.grad = -1
print('direction d on the three entries:', d[g.rrll], flush=True)
fout = open(HERE / 'scan.jsonl', 'w', encoding='utf-8')
for a in (0.0, 0.01, 0.02, 0.03, 0.045, 0.06, 0.08, 0.10, 0.13, 0.16):
    t0 = time.time(); o = g.run(g.cA + a * d, nrand=16)
    rec = dict(a=a, adm=o['adm'])
    if o['adm'] and o.get('MWR'):
        cl, m6a = levels(o)
        rec.update(B=o['B'], MWR_over_mR=o['MWR_over_mR'], band=o['band'], levels=cl, six=m6a,
                   MDelta_over_MWR=(None if m6a is None else (math.sqrt(m6a) * o['v_over_MWR'] if m6a > 0 else -math.sqrt(-m6a) * o['v_over_MWR'])),
                   lowest_L=cl[0], ORDER=o.get('ORDER'))
    else:
        rec.update(B=o.get('B'), note='no GW point or inadmissible', runaway=o.get('runaway'))
    rec['sec'] = round(time.time() - t0, 1)
    fout.write(json.dumps(rec) + '\n'); fout.flush()
    print(json.dumps({k: v for k, v in rec.items() if k != 'levels'}), flush=True)
    if not (o['adm'] and o.get('MWR')):
        break
print('total sec', round(time.time() - t00, 1))
