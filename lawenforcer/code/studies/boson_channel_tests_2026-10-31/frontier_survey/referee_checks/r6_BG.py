"""Referee check 5/6 (31 Oct 2026): B (boundedness), G (tuned global minimum), the H-sphere minimum (W), and the Phi
mass spectrum at D5 (O) for cited passers, with OWN V4 (ref_model projectors), OWN analytic gradient (checked by
finite differences), BFGS (the author used L-BFGS-B), new seeds and more starts, including targeted starts.
Usage: python r6_BG.py [nsph] [nglob]
Output: r6_BG_output.txt
"""
import os, sys, time, json
import numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ref_model as R

OUT = []
def pr(*a):
    s = ' '.join(str(x) for x in a); OUT.append(s); print(s, flush=True)

# own 80-dim arena basis (|M|_HS = 1 per unit coordinate)
def arena_basis():
    B = []
    for i in range(8):
        for j in range(i, 8):
            for ph in (1.0, 1j):
                Y = np.zeros((8, 8), complex)
                if i == j: Y[i, i] = ph
                else: Y[i, j] = Y[j, i] = ph/np.sqrt(2)
                B.append(R.M_from(Y, np.zeros((2, 2))))
    for w in range(2):
        for r in range(2):
            for ph in (1.0, 1j):
                F = np.zeros((2, 2), complex); F[w, r] = ph/np.sqrt(8)
                B.append(R.M_from(np.zeros((8, 8), complex), F))
    return np.array(B)
AB = arena_basis(); NH = 72
ABf = AB.reshape(80, -1)
EB = {k: (lambda w, U: U[:, w > 0.5].T)(*np.linalg.eigh(R.PROJ[k])) for k in R.CH}

def Kmat(c):
    return sum((1.0 - c.get(k, 0.0))*R.PROJ[k] for k in R.CH)

def make(c):
    K = Kmat(c)
    def V(x):
        M = np.tensordot(x, AB, 1); P = M.conj().T @ M
        v = R.vec(P); Kv = K @ v
        val = float(v @ Kv)
        W = R.unvec(Kv)
        G = M @ W
        g = 4*np.real(ABf.conj() @ G.reshape(-1))
        return val, g
    return V

def sphere_min(V, sub, starts, rng, seeds=()):
    best = np.inf; bx = None
    def f(y):
        x = np.zeros(80); x[sub] = y; n2 = y @ y
        v, g = V(x)
        return v/n2**2, g[sub]/n2**2 - 4*v*y/n2**3
    inits = [s[sub] for s in seeds] + [rng.standard_normal(len(sub)) for _ in range(starts)]
    for y0 in inits:
        y0 = y0 + 1e-3*rng.standard_normal(len(sub))
        r = minimize(f, y0, jac=True, method='BFGS', options={'gtol': 1e-10, 'maxiter': 4000})
        if r.fun < best: best, bx = r.fun, r.x
    return best, bx

def tuned_min(V, Q, Ku, starts, rng, seeds=()):
    mH, mP = -2*Q, -Ku
    def f(x):
        v, g = V(x)
        val = v + mH*(x[:NH] @ x[:NH]) + mP*(x[NH:] @ x[NH:])
        g = g.copy(); g[:NH] += 2*mH*x[:NH]; g[NH:] += 2*mP*x[NH:]
        return val, g
    best = np.inf; bx = None
    inits = list(seeds)
    for i in range(starts):
        x0 = rng.standard_normal(80)*rng.choice([0.2, 0.5, 1.0, 2.0])
        if i % 4 == 1: x0[NH:] *= 0.02
        if i % 4 == 2: x0[:NH] *= 0.02
        inits.append(x0)
    for x0 in inits:
        x0 = x0 + 1e-3*rng.standard_normal(80)
        r = minimize(f, x0, jac=True, method='BFGS', options={'gtol': 1e-10, 'maxiter': 6000})
        if r.fun < best: best, bx = r.fun, r.x
    return best, bx

def coords(Y, F):
    M = R.M_from(Y, F)
    return np.real(ABf.conj() @ M.reshape(-1))/np.real(np.sum(np.abs(ABf)**2, axis=1))

def closed(c):
    g = lambda k: c.get(k, 0.0)
    c1, c3, c13, x, cm, cp, cL3 = g('R15'), g('R3'), g('R153'), g('X10'), g('Sm'), g('Sp'), g('L3')
    Q = 1 - 3/8*c1 - c3/8 - 3/8*c13 - (cm + cp)/16
    return Q, 0.5 - c3/8 - x/4 - cp/8, (c3 - cp)/8, 1/8 - (cL3 + c3)/32 - cp/16, (1 - cp)/16

def phi_mass(V, xd5):
    """Hessian of V4 in the 8 Phi directions at D5 (exact for the quadratic part: central differences of a quartic)."""
    H = np.zeros((8, 8)); e = 1e-3
    def v(x): return V(x)[0]
    for i in range(8):
        for j in range(8):
            ei = np.zeros(80); ei[NH + i] = e; ej = np.zeros(80); ej[NH + j] = e
            H[i, j] = (v(xd5 + ei + ej) - v(xd5 + ei - ej) - v(xd5 - ei + ej) + v(xd5 - ei - ej))/(4*e*e)
    return np.linalg.eigh(H)

def main():
    nsph = int(sys.argv[1]) if len(sys.argv) > 1 else 120
    nglob = int(sys.argv[2]) if len(sys.argv) > 2 else 240
    rng = np.random.default_rng(777)
    t0 = time.time()
    pr(f'R6 REFEREE: B/G/W/O re-verification, own V4 + gradient, BFGS, seeds 777; {nsph} sphere + {nglob} tuned starts')
    # gradient check
    c = dict(L15=1.1, L3=1.3, L153=0.9, R15=1.05, R3=1.2, R153=0.95, X6=1.1, X10=1.0, Sm=0.3, Sp=0.2)
    V = make(c); x = rng.standard_normal(80); v0, g0 = V(x)
    gfd = np.array([(V(x + 1e-6*np.eye(80)[k])[0] - V(x - 1e-6*np.eye(80)[k])[0])/2e-6 for k in range(80)])
    pr(f'  gradient check: max |analytic - FD| / max |g| = {np.abs(g0 - gfd).max()/np.abs(g0).max():.1e}')
    a5 = 1.295; e5 = 0.05
    F5 = {k: a5/(1 + e5*cas) for k, cas in zip(R.CH, [4, 2, 6, 4, 2, 6, 4, 6, 0, 0])}; F5['Sm'] = 0; F5['Sp'] = 0
    a10 = 1.5315; e10 = 0.1
    F10 = {k: a10/(1 + e10*cas) for k, cas in zip(R.CH, [4, 2, 6, 4, 2, 6, 4, 6, 0, 0])}; F10['Sm'] = 0; F10['Sp'] = 0
    cases = {
        'F3 decreasing (verify_more; t = -0.17)': dict(L15=1.0665, L3=1.3955, L153=0.9421, R15=1.0665, R3=1.3955,
                                                      R153=0.9421, X6=1.0665, X10=0.9421, Sm=0.0, Sp=0.0),
        'G3 h=ps (verify_more; t = -0.065)': dict(L15=1.0888, L3=1.16, L153=1.0175, R15=1.0888, R3=1.16, R153=1.0175,
                                                 X6=1.0175, X10=1.0175, Sm=0.0, Sp=0.0),
        'G4 chain ps<so10<su16 decreasing (verify_more; t = -0.062)': dict(L15=1.0981, L3=1.1664, L153=1.0297,
                                                 R15=1.0981, R3=1.1664, R153=1.0297, X6=1.0859, X10=1.0297, Sm=0.0, Sp=0.0),
        'F5 eps = 0.05 band centre a = 1.295 (Sm = Sp = 0)': F5,
        'F5 eps = 0.10 band centre a = 1.5315 (Sm = Sp = 0)': F10,
    }
    for nm, c in cases.items():
        V = make(c)
        Q, Ku, Kd, du, dun = closed(c)
        xd5 = coords(R.Y_state('D5'), np.zeros((2, 2)))
        seedsH = [coords(R.Y_state(k), np.zeros((2, 2))) for k in ('D5', 'E', 'S', 'T')]
        seedsP = [coords(np.zeros((8, 8), complex), R.F_state(k)) for k in ('u', 'd', 'unit')]
        vH, _ = sphere_min(V, np.arange(NH), nsph//2, rng, seeds=seedsH)
        vP, _ = sphere_min(V, np.arange(NH, 80), 30, rng, seeds=seedsP)
        mixed = [s1 + s2 for s1 in seedsH for s2 in seedsP]
        vB, xB = sphere_min(V, np.arange(80), nsph, rng, seeds=seedsH + seedsP + mixed)
        seedsG = [xd5, xd5*0.9] + [np.sqrt(Ku/(2*du))*s for s in seedsP] + [xd5 + 0.3*s for s in seedsP] + \
                 [s*1.0 for s in seedsH]
        vG, xG = tuned_min(V, Q, Ku, nglob, rng, seeds=seedsG)
        ev, U = phi_mass(V, xd5)
        upw = np.sum(U[[0, 1, 4, 5]][:, :4]**2)/4      # own basis: (w,r) = (0,0),(1,0) are the up-type column r = 0
        ratio = Ku**2/(4*Q*min(du, dun))
        res = dict(Q=round(Q, 6), Ku=round(Ku, 6), Kd=round(Kd, 6), Hsphere_min_minus_Q=float(f'{vH - Q:.2e}'),
                   Phisphere_min=round(vP, 6), min_du_dunit=round(min(du, dun), 6), ratio_true=round(Ku**2/(4*Q*vP), 4),
                   ratio_fast=round(ratio, 4), V4min_80sphere=round(vB, 6), B=bool(vB > 0),
                   tuned_global_over_minusQ=round(-vG/Q, 9), G=bool(vG > -Q*(1 + 1e-7)),
                   phi_mass_eigs=np.round(ev, 6).tolist(), up_overlap_lowest4=round(float(upw), 6))
        pr(f'  {nm}: ' + json.dumps(res) + f'  [{time.time() - t0:.0f} s]')
    with open(os.path.join(HERE, 'r6_BG_output.txt'), 'w', newline='\n') as fh:
        fh.write('\n'.join(OUT) + '\n')

if __name__ == '__main__':
    main()
