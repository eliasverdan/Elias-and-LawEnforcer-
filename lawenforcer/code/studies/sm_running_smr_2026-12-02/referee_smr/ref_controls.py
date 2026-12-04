"""Referee SMR: controls with own code. C1/C3 Check IH central; C2 IH-R k = 1; case-A Q1/Q2 readings; K1 low-scale B."""
import math, json, sys, time
sys.dont_write_bytecode = True
import numpy as np
import ref_sm as S

t0 = time.time()
out = {}
# record inputs (numbers, read once from the record's JSON by hand; see referee_smr.txt)
IH = dict(x=1.0, xi=-0.04167691416773288, lam=-0.008645780697902759)
RI = {0.5: dict(x=0.40233133114964303 * 0 + math.exp(-0.9104793229951481), lam=-0.007555023213383104, dvf=-0.02609771307897138, xirec=-0.05917072566527336),
      1.0: dict(x=math.exp(-0.2047775046027786), lam=-0.006169245586791085, dvf=-0.011872861486913591, xirec=-0.04919918764921524),
      2.0: dict(x=math.exp(0.5297822804963973), lam=-0.005699173443660301, dvf=-0.002900231378753849, xirec=-0.05887530661018497)}
P = S.Prof(IH['x'], IH['xi'], lam_x=IH['lam'])
hm = S.H_max(P)
fb = S.flat_barrier(P)
out['C1C3'] = dict(Mh=P.Mh, H_max=hm, Lambda_I=P.lambda_I(), flat_top=fb['h_bar'], target=dict(H_max=3.1478848e9, Lambda_I=2.9961e10, flat=1.3191e11))
print('C1/C3', out['C1C3'], f'{time.time()-t0:.0f}s', flush=True)
r = RI[1.0]
P2 = S.Prof(r['x'], r['xirec'], lam_x=r['lam'])
out['C2'] = dict(Mh=P2.Mh, H_max=S.H_max(P2), flat_top=S.flat_barrier(P2)['h_bar'], target=dict(H_max=1.2195451e10, flat=5.931e11))
print('C2', out['C2'], f'{time.time()-t0:.0f}s', flush=True)
# case A xi and K1 low-scale reading
dS = 1.643282e-4
HK1 = 1.3494253e10 / 2
rows = {}
for nm, (x, lam, dvf) in {'RI_k1': (RI[1.0]['x'], RI[1.0]['lam'], RI[1.0]['dvf']),
                          'RI_k0.5': (RI[0.5]['x'], RI[0.5]['lam'], RI[0.5]['dvf']),
                          'RI_k2': (RI[2.0]['x'], RI[2.0]['lam'], RI[2.0]['dvf']),
                          'IH_fixed': (1.0, IH['lam'], -0.008787348248752443)}.items():
    xiA = 1 / 6 + dvf + dS
    Pa = S.Prof(x, xiA, lam_x=lam)
    B1, st1 = S.B_of(HK1, Pa)
    B2, st2 = S.B_of(3e11, Pa)
    fl = S.flat_barrier(Pa)
    rows[nm] = dict(xiA=xiA, Mh=Pa.Mh, Lambda_I=Pa.lambda_I(), h_bar=fl['h_bar'], Vbar14=fl['V_bar'] ** 0.25,
                    B_HK1=B1, B_3e11=B2, xi_1e10=float(Pa.spx(math.log(1e10))))
    print(nm, rows[nm], f'{time.time()-t0:.0f}s', flush=True)
out['caseA'] = rows
json.dump(out, open('ref_controls_out.json', 'w'), indent=1, default=float)
