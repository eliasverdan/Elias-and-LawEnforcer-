"""Referee SMR: own Q3(c) runs. Usage: py -3.11 -B ref_q3.py TAG MATCHING HSTAR [dxi] [Tmax|TRH=...] [nothermal]
Writes ref_q3_<TAG>.json."""
import math, json, sys, time
sys.dont_write_bytecode = True
import numpy as np
import ref_sm as S

M = {'RI_k1': (math.exp(-0.2047775046027786), -0.006169245586791085, -0.011872861486913591),
     'RI_k0.5': (math.exp(-0.9104793229951481), -0.007555023213383104, -0.02609771307897138),
     'RI_k2': (math.exp(0.5297822804963973), -0.005699173443660301, -0.002900231378753849),
     'IH_fixed': (1.0, -0.008645780697902759, -0.008787348248752443)}
dS = 1.643282e-4
tag, nm, hs = sys.argv[1], sys.argv[2], float(sys.argv[3])
dxi = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
tsel = sys.argv[5] if len(sys.argv) > 5 else 'Tmax=1.1e12'
thermal = not (len(sys.argv) > 6 and sys.argv[6] == 'nothermal')
fhi = float(sys.argv[7]) if len(sys.argv) > 7 else 0.5
t0 = time.time()
x, lam, dvf = M[nm]
xiA = 1 / 6 + dvf + dS + dxi
P = S.Prof(x, xiA, lam_x=lam)
flat = S.flat_barrier(P)
th = S.Thermal()
Hs = hs * S.MR; He = Hs / 2
xi_end = float(P.spx(min(0.5 * math.log(12 * He * He), P.t1)))
sig = math.sqrt(3 * He ** 4 / (8 * math.pi ** 2 * 12 * xi_end * He * He))
k, v = tsel.split('=')
if k == 'Tmax':
    Tm = float(v)
    TRH = S.TRH_for_Tmax(He, Tm)
else:
    TRH = float(v); Tm = S.Tmax(He, TRH)
hc, how = S.h_crit(P, th, He, xi_end, TRH, flat, thermal=thermal, fhi=fhi)
u = (hc / sig) ** 2 / 2
res = dict(tag=tag, matching=nm, H_star=hs, dxi=dxi, xiA=xiA, xi_end=xi_end, sigma=sig, TRH=TRH, Tmax=Tm, thermal=thermal,
           h_crit=hc, how=how, fhi=fhi, u=u, edge=0.5 * P.mu1, flat_hbar=flat['h_bar'], clamped=P.clamped, sec=time.time() - t0)
print(json.dumps(res), flush=True)
json.dump(res, open(f'ref_q3_{tag}.json', 'w'), indent=1)
