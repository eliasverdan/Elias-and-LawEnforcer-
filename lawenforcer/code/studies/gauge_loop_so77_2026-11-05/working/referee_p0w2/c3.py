"""Claim 3: spot-check the maximiser of tr M^4 at fixed norm on the decuplet and on Sym^2(C^8), for t = y/x below and
above 6, with a modest number of random starts. Own optimiser (L-BFGS on the scale-invariant ratio f/|z|^4 with an
analytic gradient), plus an independent shifted-power ascent as a convergence cross-check."""
import sys, pickle, time
sys.path.insert(0, '.')
from ref_core import *
from scipy.optimize import minimize
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 31337)
NST = int(sys.argv[2]) if len(sys.argv) > 2 else 20
d = pickle.load(open('sym2w10.pkl', 'rb')); proj = d['proj']; Ssym = d['Ssym']
names = {(12.0, 6.0): '(35,5)', (12.0, 0.0): '(35,1)', (6.0, 6.0): "(20',5)", (6.0, 0.0): "(20',1)", (8.0, 2.0): '(45,3)'}
B36 = np.concatenate([B10, B6])
R = {'10': rho(B10), 'all': rho(B36)}
BAS = {'10': B10, 'all': B36}

def f_and_grad(v, Rm, g):
    n = Rm.shape[1]
    z = v[:n] + 1j * v[n:]
    U = np.einsum('Aij,j->Ai', Rm, z) * g[:, None]          # u_A = g_A rho_A z
    M = 2 * np.real(U.conj() @ U.T)                           # 18 x 18
    f = np.sum(M * M)
    W = M @ U                                                  # sum_B M_AB u_B
    gz = 4 * np.einsum('A,Aij,Aj->i', g, Rm, W)                # df/dzbar
    nz2 = np.real(z.conj() @ z)
    F = f / nz2**2
    gr = 2 * np.concatenate([gz.real, gz.imag]) / nz2**2 - 4 * f * v / nz2**3
    return F, gr

def maximise(Rm, g, v0):
    r = minimize(lambda v: tuple(-a for a in f_and_grad(v, Rm, g)), v0, jac=True, method='L-BFGS-B',
                 options=dict(maxiter=5000, gtol=1e-11, ftol=1e-15))
    v = r.x / np.linalg.norm(r.x)
    return f_and_grad(v, Rm, g)[0], v

def power_ascent(Rm, g, v0, iters=3000):
    """z <- normalise(grad f(z) + sigma z): monotone for a large enough shift (convex combination argument)."""
    n = Rm.shape[1]; v = v0 / np.linalg.norm(v0)
    sigma = 4 * 30 * (g.max()**4) * 50
    for it in range(iters):
        F, gr = f_and_grad(v, Rm, g)
        gr_f = gr + 4 * F * v          # gradient of f itself at |v| = 1
        v = gr_f + sigma * v; v /= np.linalg.norm(v)
    return f_and_grad(v, Rm, g)[0], v

def invariants(v, space):
    Bs = BAS[space]; n = len(Bs)
    z = v[:n] + 1j * v[n:]
    H = np.tensordot(z, Bs, axes=1); H /= np.linalg.norm(H)
    tak = np.linalg.svd(H, compute_uv=False)
    h6 = np.linalg.norm(coords(H, B6))**2
    H10 = H - np.tensordot(coords(H, B6), B6, axes=1)
    comp = {}
    if np.linalg.norm(H10) > 1e-8:
        zc = coords(H10 / np.linalg.norm(H10), B10); HH = Ssym.T @ np.kron(zc, zc)
        comp = {names[k]: round(float(np.linalg.norm(P.conj().T @ HH)**2), 6) for k, P in proj.items()}
    return np.round(tak[tak > 1e-6], 5), h6, comp

x = 1.0
for space in ('10', 'all'):
    Rm = R[space]; n = Rm.shape[1]
    for t in [0.5, 1.0, 3.0, 5.5, 6.5, 8.0, 12.0, 50.0]:
        y = t
        g = np.array([np.sqrt(x)] * 15 + [np.sqrt(y)] * 3)
        D5v = 15 * x * x + 12 * x * y + 6 * y * y; Sv = 15 * x * x + 8 * y * y
        t0 = time.time()
        vals = []; best = (-1, None)
        for s in range(NST):
            v0 = rng.normal(size=2 * n)
            F, v = maximise(Rm, g, v0)
            vals.append(F)
            if F > best[0]: best = (F, v)
        # independent ascent from 3 random starts
        pa = max(power_ascent(Rm, g, rng.normal(size=2 * n))[0] for _ in range(3))
        vals = np.array(vals)
        top = vals.max()
        tak, h6, comp = invariants(best[1], space)
        print(f'[{space:3s}] t={t:5.1f}: max {top:.8f} | D5 {D5v:.4f} S-inv {Sv:.4f} | max-max(D5,Sinv) {top-max(D5v,Sv):+.1e} | '
              f'starts within 1e-6 of max: {np.sum(vals > top - 1e-6)}/{NST} | power-ascent best {pa:.8f} | '
              f'Takagi {tak} |H6|^2 {h6:.1e} comps {comp} ({time.time()-t0:.0f}s)', flush=True)
