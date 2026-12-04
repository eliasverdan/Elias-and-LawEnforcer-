"""Non-uniform exchange scan: conditions per coupling vector c (units b = 1).
 W  H-sector window: D5 strict global min of V4 on |H| = 1 (ITER_05 theorem: beat E, S-dec, T) and Q > 0.
 O  ordering: the up-type doublet is the lightest Phi mode at D5 (Phi mass matrix at D5, min eigvec = up).
 B  boundedness: V4 > 0 on the 80-sphere (multi-start).
 R  depth ratio Ku^2 / (4 Q dPhi_min) < 1, with dPhi_min the min of V4 on the Phi 8-sphere; and d_eff > 0.
 G  tuned global check: m_H^2 = -2Q, m_phi^2 = -Ku (up doublet massless at D5): global min of V equals V(D5) = -Q.
Usage: python depth_scan.py N seed halfwidth_decades [noSp]
"""
import sys, json, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, __import__('os').path.dirname(__file__))
from depth_core import *

def Hstate(kind):
    Y = np.zeros((8, 8), complex)
    u = lambda a: np.eye(4)[a]; e = lambda r: np.eye(2)[r]
    if kind == 'D5':
        v = np.kron(u(3), e(0)); Y = np.outer(v, v)
    elif kind == 'E':
        v = (np.kron(u(3), e(0)) + np.kron(u(2), e(1)))/np.sqrt(2); Y = np.outer(v, v)
    elif kind == 'S':
        Y = np.kron(np.outer(u(3), u(3)), np.eye(2))/np.sqrt(2)
    elif kind == 'T':
        Y = np.kron(np.eye(4)[:, 2:4] @ np.eye(4)[2:4], np.outer(e(0), e(0)))/np.sqrt(2)
    M = np.zeros((16, 16), complex); M[8:, 8:] = Y
    return M

def V4M(M, w):
    P = M.conj().T @ M; return np.real(np.vdot(P, Wmap(P, w)))

def sphere_min(w, sub, starts, rng):
    """min of V4 on the unit sphere of the coordinates in sub (index array)."""
    best = np.inf
    def f(y):
        x = np.zeros(80); x[sub] = y
        n2 = y @ y
        v, g = V4grad(x, w)
        val = v/n2**2
        gr = g[sub]/n2**2 - 4*v*y/n2**3
        return val, gr
    for _ in range(starts):
        y0 = rng.standard_normal(len(sub))
        r = minimize(f, y0, jac=True, method='L-BFGS-B', options={'maxiter': 3000, 'gtol': 1e-11})
        best = min(best, r.fun)
    return best

def tuned_global(w, Q, Ku, starts, rng):
    mH, mP = -2*Q, -Ku
    def f(x):
        v, g = V4grad(x, w)
        val = v + mH*(x[:NH] @ x[:NH]) + mP*(x[NH:] @ x[NH:])
        g = g.copy(); g[:NH] += 2*mH*x[:NH]; g[NH:] += 2*mP*x[NH:]
        return val, g
    best = np.inf
    for i in range(starts):
        x0 = rng.standard_normal(80)*0.5
        if i % 3 == 1: x0[NH:] *= 0.05
        if i % 3 == 2: x0[:NH] *= 0.05
        r = minimize(f, x0, jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'gtol': 1e-12})
        best = min(best, r.fun)
    return best

def phi_mass_min_is_up(w):
    h = xD5(); Hs = np.zeros((NF, NF))
    for i in range(NF):
        for j in range(NF):
            ei = np.zeros(80); ei[NH+i] = 1; ej = np.zeros(80); ej[NH+j] = 1
            Hs[i, j] = (V4(h+ei+ej, w) - V4(h+ei-ej, w) - V4(h-ei+ej, w) + V4(h-ei-ej, w))/4
    # quadratic coefficient of V4(h + p) in p is p^T Hs p /? ; Hs_ii = K for unit vector up to quartic remainder
    # remove the quartic piece: use small eps instead
    eps = 1e-3
    for i in range(NF):
        for j in range(NF):
            ei = np.zeros(80); ei[NH+i] = eps; ej = np.zeros(80); ej[NH+j] = eps
            Hs[i, j] = (V4(h+ei+ej, w) - V4(h+ei-ej, w) - V4(h-ei+ej, w) + V4(h-ei-ej, w))/(4*eps**2)
    ev, U = np.linalg.eigh(Hs)
    # Phi_11 (re, im) = coords 0,1 form a degenerate pair; overlap of that plane with the two lowest modes
    # up-type doublet = column r = 1 of Phi: coords (w,r)=(0,0),(1,0) -> 0,1,4,5 (4 real modes)
    up_overlap = np.sum(U[[0, 1, 4, 5]][:, :4]**2)/4
    return ev, up_overlap

WEAK = False
def evaluate(c, rng, full=True):
    w = weights(c); co = coeffs(w); Q, Ku = co['Q'], co['Ku']
    hv = {k: V4M(Hstate(k), w) for k in ('D5', 'E', 'S', 'T')}
    res = dict(c=c, **co, **{'V_'+k: v for k, v in hv.items()})
    res['W'] = bool(Q > 0 and all(hv[k] > Q + 1e-12 for k in ('E', 'S', 'T')))
    res['Wweak'] = bool(Q > 0 and all(hv[k] > Q - 1e-12 for k in ('E', 'S', 'T')))
    if WEAK: res['W'] = res['Wweak']
    ev, ov = phi_mass_min_is_up(w)
    res['O'] = bool(ev[4] > ev[0] + 1e-9 and ov > 0.99 and Ku > 0)
    res['Kd_gt_Ku'] = bool(co['Kd'] > Ku)
    if not (res['W'] and res['O']):
        res['pass'] = False; return res
    dphi = sphere_min(w, np.arange(NH, 80), 6, rng)
    res['dPhi_min'] = dphi
    res['ratio'] = Ku**2/(4*Q*dphi) if dphi > 0 else np.inf
    res['d_eff'] = co['du'] - Ku**2/(4*Q)
    res['R'] = bool(dphi > 0 and res['ratio'] < 1 and res['d_eff'] > 0)
    if not res['R'] or not full:
        res['pass'] = False if not res['R'] else None; return res
    vb = sphere_min(w, np.arange(80), 12, rng)
    res['V4min_sphere'] = vb; res['B'] = bool(vb > 0)
    if not res['B']:
        res['pass'] = False; return res
    g = tuned_global(w, Q, Ku, 24, rng)
    res['Vglobal'] = g; res['G'] = bool(g > -Q*(1 + 1e-7))
    res['pass'] = res['G']
    return res

if __name__ == '__main__':
    N, seed, hw = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    noSp = len(sys.argv) > 4
    rng = np.random.default_rng(seed)
    out = []; counts = dict(W=0, O=0, WO=0, R=0, B=0, G=0)
    for n in range(N):
        c = {k: float(10**rng.uniform(-hw, hw)) for k in CH}
        if noSp: c['Sp'] = 0.0
        r = evaluate(c, rng)
        counts['W'] += r['W']; counts['O'] += r['O']; counts['WO'] += r['W'] and r['O']
        counts['R'] += bool(r.get('R')); counts['B'] += bool(r.get('B')); counts['G'] += bool(r.get('G'))
        if r.get('R'): out.append(r)
    print(json.dumps(dict(N=N, seed=seed, halfwidth=hw, noSp=noSp, counts=counts), indent=1))
    for r in out:
        print(json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items() if k != 'c'}),
              json.dumps({k: round(v, 4) for k, v in r['c'].items()}))
