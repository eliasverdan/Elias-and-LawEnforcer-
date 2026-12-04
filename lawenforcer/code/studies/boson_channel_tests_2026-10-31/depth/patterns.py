"""Structured (strong-coupling-motivated) patterns c_r = s * f_r; scan the overall scale s.
Casimirs C2(SU4)+C2(SU2_L)+C2(SU2_R): adj4 = 4, 6 = 5/2, 10 = 9/2; adj2 = 2, doublet = 3/4.
"""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fast_scan import conds, CH
from depth_scan import evaluate

CAS = dict(L15=4, L3=2, L153=6, R15=4, R3=2, R153=6, X6=4, X10=6, Sm=0, Sp=0)
def pat(name):
    if name == 'uniform_su16': return {k: (0 if k == 'Sp' else 1) for k in CH}
    if name == 'uniform_u16': return {k: 1 for k in CH}
    if name == 'casimir': return {k: CAS[k]/4 for k in CH}
    if name == 'inv_casimir': return {k: (4/CAS[k] if CAS[k] else 0) for k in CH}
    if name == 'inv_casimir_singlets1': return {k: (4/CAS[k] if CAS[k] else 1) for k in CH}
    if name == 'largeN_adj_only': return {k: (0 if k in ('Sm', 'Sp') else 1) for k in CH}
    if name == 'sqrt_casimir': return {k: np.sqrt(CAS[k]/4) for k in CH}
    if name == 'inv_sqrt_casimir': return {k: (np.sqrt(4/CAS[k]) if CAS[k] else 0) for k in CH}
    # dimension-weighted (heavier = larger multiplet, VMD 1/m^2 with m^2 ~ dim)
    DIM = dict(L15=15, L3=3, L153=45, R15=15, R3=3, R153=45, X6=24, X10=40, Sm=1, Sp=1)
    if name == 'inv_dim': return {k: 15/DIM[k] for k in CH}
    if name == 'dim': return {k: DIM[k]/15 for k in CH}
NAMES = ['uniform_su16', 'uniform_u16', 'largeN_adj_only', 'casimir', 'sqrt_casimir', 'inv_casimir',
         'inv_sqrt_casimir', 'inv_casimir_singlets1', 'inv_dim', 'dim']
rng = np.random.default_rng(3)
s = np.linspace(0.2, 3.0, 28001)
for nm in NAMES:
    f = np.array([pat(nm)[k] for k in CH], float)
    C = s[:, None]*f[None, :]
    W, O, R, ratio, q = conds(C)
    out = dict(pattern=nm, f=dict(zip(CH, np.round(f, 3).tolist())))
    for lab, m in (('W', W), ('WO', W & O), ('WOR', W & O & R)):
        out[lab] = [float(s[m].min()), float(s[m].max())] if m.any() else None
    if out['WO']:
        m = W & O
        out['min_ratio_on_WO'] = float(np.nanmin(ratio[m]))
    if out['WOR']:
        i = np.where(W & O & R)[0]; mid = i[len(i)//2]
        r = evaluate(dict(zip(CH, C[mid])), rng)
        out['verify_mid'] = dict(s=float(s[mid]), B=r.get('B'), G=r.get('G'))
    print(json.dumps(out))
