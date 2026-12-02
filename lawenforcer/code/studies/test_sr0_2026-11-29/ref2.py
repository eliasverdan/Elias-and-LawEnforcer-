_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, math, json, itertools
sys.path.insert(0, str(_REPO / "code/scripts"))
import ty_common as T
import numpy as np
from scipy.optimize import differential_evolution, minimize, least_squares
R = str(_REPO / "code/studies")
# own x,y from H_b
st = json.load(open(R + r"\strip_predictions_sp_2026-11-28\working\out\rec_Hb.json"))['s2']['final']['lowE']
tb, u, d = st['tb'], st['u'], st['d']
cb = 1/math.hypot(1, tb); sb = tb*cb
kq = 1/math.sqrt(12)
# solve numerically: find x,y with b0 Y -3kq b1 S = x(a0 Y + kq a1 S) + y(b0 Y + kq b1 S) for independent Y,S
A = np.array([[cb*u[0], sb*d[0]], [cb*u[1], sb*d[1]]])  # columns: Mu, Md coefficients of (Y, kqS)
rhs = np.array([sb*d[0], -3*sb*d[1]])
x, y = np.linalg.solve(A, rhs)
print('tb', tb, 'x,y numeric', x, y, ' (mt,mb,mtau engine) x_pred', (1.700188+3*1.099884)/79.8232)
data = T.data_at(T.MR); val = dict(zip(T.OBS_NAMES, data['vals'])); sig = dict(zip(T.OBS_NAMES, data['sig']))
QK = ['u','c','t','d','s','b']; CK = ['ckm_s12','ckm_s23','ckm_s13','ckm_delta']; LK = ['e','mu','tau']
for k in QK+CK+LK: print(k, val[k], sig[k], sig[k]/abs(val[k]))
def ckm(s12, s23, s13, dl):
    c12, c23, c13 = [math.sqrt(1-z*z) for z in (s12, s23, s13)]
    R23 = np.array([[1,0,0],[0,c23,s23],[0,-s23,c23]], complex)
    U13 = np.array([[c13,0,s13*np.exp(-1j*dl)],[0,1,0],[-s13*np.exp(1j*dl),0,c13]], complex)
    R12 = np.array([[c12,s12,0],[-s12,c12,0],[0,0,1]], complex)
    return R23 @ U13 @ R12
V0 = ckm(*[val[k] for k in CK]); print('ckm check vs T', np.abs(V0 - T.ckm_standard(*[val[k] for k in CK])).max())
lep = np.array([val[k] for k in LK]); ls = np.array([sig[k] for k in LK])
qv = np.array([val[k] for k in QK]); qs = np.array([sig[k] for k in QK]); cv = np.array([val[k] for k in CK]); cs = np.array([sig[k] for k in CK])
def masses(q, c, sg, conv='VdagDV'):
    V = ckm(*c)
    Du = np.diag(sg[:3]*q[:3]); Dd = np.diag(sg[3:]*q[3:])
    Mu = V.conj().T @ Du @ V if conv == 'VdagDV' else V @ Du @ V.conj().T
    return np.sort(np.linalg.svd(x*Mu + y*Dd, compute_uv=False))
def chi2(z, sg, conv='VdagDV', l=lep, lsg=ls):
    q = qv + z[:6]*qs; c = cv + z[6:]*cs
    if np.any(q <= 0) or np.any(np.abs(c[:3]) >= 1): return 1e6
    m = masses(q, c, sg, conv)
    return float(np.sum(z**2) + np.sum(((m - l)/lsg)**2))
print('central predictions (no nuisance) per pattern:')
pats = [np.array([a,b,ct,c,d,1.0]) for a,b,ct,c,d in itertools.product((1,-1),repeat=5)]
for sg in pats:
    m = masses(qv, cv, sg); print(sg[[0,1,2,3,4]].astype(int), np.round(m*1e3,4), 'MeV; chi2_central %.1f' % chi2(np.zeros(10), sg))

def lsq_res(z, sg, conv, l=lep, lsg=ls):
    q = qv + z[:6]*qs; c = cv + z[6:]*cs
    q = np.abs(q); c = np.clip(c, -0.999, 0.999)
    m = masses(q, c, sg, conv)
    return np.concatenate([z, (m-l)/lsg])
rng = np.random.default_rng(1)
def fit(sg, conv='VdagDV', l=lep, lsg=ls, n=60):
    best = (1e9, None)
    for k in range(n):
        z0 = np.zeros(10) if k == 0 else rng.uniform(-5, 5, 10)
        r = least_squares(lsq_res, z0, args=(sg, conv, l, lsg), method='trf', x_scale=1.0, max_nfev=3000)
        c2 = float(np.sum(r.fun**2))
        if c2 < best[0]: best = (c2, r.x)
    return best
res = []
for conv in ('VdagDV', 'VDVdag'):
    for sg in pats:
        c2, z = fit(sg, conv)
        res.append((c2, conv, sg[:5].astype(int).tolist(), z))
    print(conv, 'sorted chi2 over 32 patterns:', sorted(round(t[0],2) for t in res if t[1]==conv), flush=True)
res.sort(key=lambda t: t[0])
for c2, conv, sg, z in res[:5]:
    print('%.3f %s %s pulls %s' % (c2, conv, sg, np.round(z,2).tolist()), flush=True)
c2, conv, sg, z = res[0]; sgb = np.array(sg+[1.0])
q = qv + z[:6]*qs; m = masses(q, cv+z[6:]*cs, sgb, conv)
print('best m_d(mR) %.4g vs %.4g ratio %.3f ; m_s ratio %.3f ; m_e/m_d %.3f ; data m_e/m_d %.3f ; m_mu/m_s pred %.3f data %.3f' % (q[3], qv[3], q[3]/qv[3], q[4]/qv[4], m[0]/q[3], lep[0]/qv[3], m[1]/q[4], lep[1]/qv[4]), flush=True)
# DE global check for top 4 patterns in VdagDV
for c2, conv, sg, z in [t for t in res if t[1]=='VdagDV'][:4]:
    sgg = np.array(sg+[1.0])
    r = differential_evolution(lambda w: chi2(w, sgg, conv), [(-5,5)]*10, seed=11, tol=1e-8, maxiter=250, popsize=12, polish=True)
    print('DE pattern', sg, 'chi2 %.3f (lsq %.3f)' % (r.fun, c2), flush=True)
# m_d profile
for zd in (0, -2, -4, -6, -6.94):
    def rr(w):
        zz = np.insert(w, 3, zd); return lsq_res(zz, sgb, 'VdagDV')
    best = min((least_squares(rr, np.delete(res[0][3],3) if k==0 else rng.uniform(-3,3,9), method='trf') for k in range(10)), key=lambda r: r.cost)
    zz = np.insert(best.x, 3, zd); m = masses(qv+zz[:6]*qs, cv+zz[6:]*cs, sgb)
    print('m_d pull fixed %+.2f: chi2 %.2f lepton pulls %s ; m_s pull %.2f' % (zd, 2*best.cost + zd*zd*0, np.round((m-lep)/ls,2).tolist(), zz[4]), flush=True)
for drop in (0, 1):
    w = np.ones(3); w[drop] = 1e6
    out = sorted(((*fit(sg, 'VdagDV', lep, ls*w, n=25), sg) for sg in pats), key=lambda t: t[0])
    c2, z, sg = out[0]; m = masses(qv+z[:6]*qs, cv+z[6:]*cs, sg)
    print('drop', LK[drop], 'chi2_min %.3f pattern %s masses MeV %s max|nuis| %.2f' % (c2, sg[:5].astype(int).tolist(), np.round(m*1e3,4).tolist(), np.abs(z).max()), flush=True)
