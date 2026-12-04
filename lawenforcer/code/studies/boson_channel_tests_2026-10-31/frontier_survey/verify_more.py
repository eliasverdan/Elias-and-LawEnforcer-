"""Thorough B/G verification of one passer per family cited in REPORT.txt (31 Oct 2026). [C]
60 sphere starts (Phi sphere and 80-sphere), 150 tuned-global starts (depth_scan functions).
Families: G3 membership (singlets exempt) for h = ps and su4L+su4R+su2L+su2R; F3 monotone-decreasing Casimir function
(singlets exempt); F4 explicit odd WZW level (k4, k2) = (5, 5) (singlets exempt); G4 decreasing chain ps<so10<su16<u16
(singlets exempt). Output: verify_more_output.txt
"""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'depth'))
sys.path.insert(0, HERE)
from fast_scan import conds, CH, Q0, LIN
from followup import thorough, strata, MEM, IX
CAS = MEM['casimir']
C4 = dict(L15=4, L3=0, L153=4, R15=4, R3=0, R153=4, X6=2.5, X10=4.5, Sm=0, Sp=0)
C2s = dict(L15=0, L3=2, L153=2, R15=0, R3=2, R153=2, X6=1.5, X10=1.5, Sm=0, Sp=0)
rng = np.random.default_rng(2026)
out = []
def strictpass(C):
    W, O, R, ratio, q = conds(C)
    Q, Ku, Kd, du, VE, VS, VT, dun = q.T
    Ws = (Q > 1e-9) & (VE - Q > 1e-9) & (VS - Q > 1e-9) & (VT - Q > 1e-9)
    return W & Ws & O & R, ratio
def pick(C, m, ratio):
    idx = np.where(m)[0]
    return idx[np.argmin(np.abs(ratio[idx] - np.median(ratio[idx])))]   # a typical passer
cases = []
# G3 membership, singlets exempt
g = np.linspace(0, 3, 1201); ci, co = np.meshgrid(g, g, indexing='ij'); ci, co = ci.ravel(), co.ravel()
for h in ('ps', 'su4L+su4R+su2L+su2R'):
    fv = np.array([min(max(MEM['membership'][h][k], 0.0), 1.0) for k in CH])
    C = ci[:, None]*fv[None, :] + co[:, None]*(1 - fv[None, :]); C[:, IX['Sm']] = 0; C[:, IX['Sp']] = 0
    m, r = strictpass(C); i = pick(C, m, r)
    cases.append((f'G3 h={h} c_in={ci[i]:.4f} c_out={co[i]:.4f}', C[i]))
# F3 monotone-decreasing Casimir function, singlets exempt
n = 2_000_000
f = 10**rng.uniform(-0.3, 0.3, size=(n, 3)); f = -np.sort(-f, axis=1)        # f2 >= f4 >= f6
Fm = {2: f[:, 0], 4: f[:, 1], 6: f[:, 2], 0: np.zeros(n)}
C = np.stack([Fm[int(CAS[k])] for k in CH], axis=1); C[:, IX['Sm']] = 0; C[:, IX['Sp']] = 0
m, r = strictpass(C); i = pick(C, m, r)
cases.append((f'F3 decreasing f2,f4,f6 = {f[i,0]:.4f},{f[i,1]:.4f},{f[i,2]:.4f} (singlets exempt)', C[i]))
# F4 explicit level (5,5)
h4 = np.array([C4[k] for k in CH]); h2 = np.array([C2s[k] for k in CH]); hr = h4/9 + h2/7
D, S = np.meshgrid(np.logspace(-2, 1.5, 300), np.linspace(0.01, 8, 1600), indexing='ij'); D, S = D.ravel(), S.ravel()
C = S[:, None]/(D[:, None] + hr[None, :]); C[:, IX['Sm']] = 0; C[:, IX['Sp']] = 0
m, r = strictpass(C); i = pick(C, m, r)
cases.append((f'F4 WZW (k4,k2)=(5,5) delta={D[i]:.4f} s={S[i]:.4f} (singlets exempt)', C[i]))
# G4 decreasing chain ps<so10<su16<u16, singlets exempt
St = strata(['ps', 'so10', 'su16']); k = St.shape[0]
w = 10**rng.uniform(-0.5, 0.5, size=(n, k)); w = -np.sort(-w, axis=1)
C = w @ St; C[:, IX['Sm']] = 0; C[:, IX['Sp']] = 0
m, r = strictpass(C); i = pick(C, m, r)
cases.append((f'G4 chain ps<so10<su16<u16 decreasing w = {np.round(w[i], 4).tolist()} (singlets exempt)', C[i]))
for nm, cv in cases:
    c = dict(zip(CH, cv))
    res = thorough(c, rng)
    x = cv[IX['X10']]; rr = (cv[IX['R15']] + cv[IX['R3']] + cv[IX['R153']])/3
    out.append(nm + ' | c = ' + json.dumps({k: round(float(v), 4) for k, v in c.items()}) +
               f' | t = {x/rr - 1:.4f} | ' + json.dumps(res))
txt = '\n'.join(out); print(txt)
open(os.path.join(HERE, 'verify_more_output.txt'), 'w', newline='\n').write(txt + '\n')
