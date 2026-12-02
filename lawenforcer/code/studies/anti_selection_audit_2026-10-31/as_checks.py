# Anti-selection audit (31 Oct 2026): moment-map convexity checks on Sym^2(C^8), C^8 = C^4 (x) C^2.
# Minimal model of COMMON.txt sec. 1: at phi = 0 every quantity used here depends on H only through
# the PS action H -> W H W^T, W = A (x) B, A in SU(4), B in SU(2)_R.  Generators T normalised T(fund) = 1/2.
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(20261031)
np.set_printoptions(precision=6, suppress=True)

def su(n):
    g = []
    for i in range(n):
        for j in range(i+1, n):
            X = np.zeros((n, n), complex); X[i, j] = X[j, i] = 0.5; g.append(X)
            Y = np.zeros((n, n), complex); Y[i, j] = -0.5j; Y[j, i] = 0.5j; g.append(Y)
    for k in range(1, n):
        D = np.zeros((n, n), complex)
        D[:k, :k] = np.eye(k); D[k, k] = -k
        g.append(D / np.sqrt(2*k*(k+1)))
    return g
I4, I2 = np.eye(4), np.eye(2)
TA = [np.kron(X, I2) for X in su(4)]          # 15
TB = [np.kron(I4, X) for X in su(2)]          # 3
TPS = TA + TB
TU8 = [X for X in su(8)] + [np.eye(8)/4.0]    # u(8), same normalisation (tr X^2 = 1/2)

def act(X, H): return X @ H + H @ X.T
def nrm(H): return H / np.linalg.norm(H)
def mu(H, gens):  # moment map components <H, X.H> = 2 tr(X G), |H| = 1
    return np.array([np.real(np.vdot(H, act(X, H))) for X in gens])
def cas(H, gens): return sum(np.linalg.norm(act(X, H))**2 for X in gens)
def stabdim(H, gens):
    M = np.array([np.concatenate([act(X, H).real.ravel(), act(X, H).imag.ravel()]) for X in gens]).T
    return len(gens) - np.linalg.matrix_rank(M, tol=1e-9)
def purities(H):
    G = H @ H.conj().T; rho = G / np.trace(G).real
    R = rho.reshape(4, 2, 4, 2)
    rA = np.einsum('iaja->ij', R); rB = np.einsum('iaib->ab', R)
    return [np.trace(rho@rho).real, np.trace(rA@rA).real, np.trace(rB@rB).real]
# projector onto the (6,1,1): antisymmetric in colour and in weak index
def P6(H):
    R = H.reshape(4, 2, 4, 2)
    R6 = 0.25*(R - R.transpose(2, 1, 0, 3) - R.transpose(0, 3, 2, 1) + R.transpose(2, 3, 0, 1))
    return R6.reshape(8, 8)

e = np.eye(4); f = np.eye(2)
def kv(c, r): return np.kron(c, r)
v_D5 = kv(e[0], f[0])
w_E = (kv(e[0], f[0]) + kv(e[1], f[1]))/np.sqrt(2)
eps = np.array([[0, 1], [-1, 0]])
def ext(a, b): return np.outer(a, b) - np.outer(b, a)
REF = {
  'D5':      nrm(np.outer(v_D5, v_D5)),
  'E':       nrm(np.outer(w_E, w_E)),
  'S8':      nrm(np.eye(8).astype(complex)),
  'sext_real(Pf!=0)': nrm(np.kron(ext(e[0], e[1]) + ext(e[2], e[3]), eps).astype(complex)),
  'sext_hw':  nrm(np.kron(ext(e[0], e[1]), eps).astype(complex)),
  'S-inv dec': nrm(np.kron(I4, np.outer(f[0], f[0])).astype(complex)),
  'rank2 colT': nrm(np.kron(np.diag([1, 1, 0, 0]), np.eye(2)).astype(complex)),
}
def rand_sym():
    X = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); return nrm(X + X.T)

out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

P('== Controls ==')
P('symmetric check, D5 in pure (10,1,3): |P6 D5| =', round(np.linalg.norm(P6(REF['D5'])), 12),
  ' sext_hw pure (6,1,1): |H-P6 H| =', round(np.linalg.norm(REF['sext_hw']-P6(REF['sext_hw'])), 12))
P('Casimir on Sym^2 (P1/PSG C2: (10,1,3) 4.5+2.0=6.5, (6,1,1) 2.5): D5', round(cas(REF['D5'], TPS), 9),
  ' sext_hw', round(cas(REF['sext_hw'], TPS), 9))
for k in ['D5', 'sext_hw']:
    H = REF[k]; m = mu(H, TPS)
    P(f'{k}: |mu_PS|^2 = {m@m:.6f}, uncertainty Delta = <C2> - |mu|^2 = {cas(H, TPS) - m@m:.6f}  (CL: D5 4, sextet hw 2)')
H = rand_sym(); q, pA, pB = purities(H)
mA = mu(H, TA); mB = mu(H, TB)
P('|mu_A|^2 - 2(pA-1/4), |mu_B|^2 - 2(pB-1/2) (T(fund)=1/2, mu = 2 tr X rho):',
  round(mA@mA - 2*(pA-0.25), 12), round(mB@mB - 2*(pB-0.5), 12))
G = H @ H.conj().T; rho = G/np.trace(G).real; R = rho.reshape(4, 2, 4, 2)
rA = np.einsum('iaja->ij', R); rB = np.einsum('iaib->ab', R)
GA = np.kron(rA, I2/2) - np.eye(8)/8; GB = np.kron(I4/4, rB) - np.eye(8)/8
P('ITER_05 l.236 HS components: |G_(15,1)|^2-(pA-1/4)/2, |G_(1,3)|^2-(pB-1/2)/4 =',
  round(np.linalg.norm(GA)**2 - (pA-0.25)/2, 12), round(np.linalg.norm(GB)**2 - (pB-0.5)/4, 12))

P('\n== Reference points: purities (q,pA,pB), |mu_PS|^2, |mu_A|^2, |mu_B|^2, <C2>, |P6 H|^2, stab dim PS (of 18), U(8) (of 64) ==')
for k, H in REF.items():
    m = mu(H, TPS); a = mu(H, TA); b = mu(H, TB)
    P(f'{k:18s} q,pA,pB={np.round(purities(H),4)}  |mu|^2={m@m:.4f}  A={a@a:.4f} B={b@b:.4f}  <C2>={cas(H,TPS):.4f}'
      f'  |P6|^2={np.linalg.norm(P6(H))**2:.4f}  stabPS={stabdim(H,TPS)}  stabU8={stabdim(H,TU8)}')

P('\n== Weight polytope (analytic check): sextet hw weight inside conv(W . lambda_D5)? ==')
# weights in the Cartan of u(4)+u(2), traceless-projected
def tl(x): return x - x.mean()
lD5 = np.concatenate([tl(np.array([2., 0, 0, 0])), tl(np.array([2., 0]))])
l6 = np.concatenate([tl(np.array([1., 1, 0, 0])), tl(np.array([1., 1]))])
mid = 0.5*(np.concatenate([tl(np.array([2., 0, 0, 0])), tl(np.array([2., 0]))]) +
           np.concatenate([tl(np.array([0., 2, 0, 0])), tl(np.array([0., 2]))]))
P('lambda_6 =', l6, ' midpoint of two W-images of lambda_D5 =', mid, ' equal:', np.allclose(l6, mid))
P('|lambda_D5|^2 (Cartan, T=1/2 metric: x.x/2) =', lD5@lD5/2, ' |lambda_6|^2 =', l6@l6/2)

# ---- random sample and optimisation ----
def unpack(x):
    X = (x[:64] + 1j*x[64:]).reshape(8, 8); return nrm(X + X.T)
eigs = lambda m, gens: np.linalg.eigvalsh(sum(c*X for c, X in zip(m, gens)))
# convex Ad-invariant functions of mu_PS (as functions of the matrices M_A = sum mu_a T_a etc.)
def MA(H): return sum(c*X for c, X in zip(mu(H, TA), su(4)))
def MB(H): return sum(c*X for c, X in zip(mu(H, TB), su(2)))
PHI = {
  '|mu|^2':                lambda H: (lambda m: m@m)(mu(H, TPS)),
  '|mu_A|^4+|mu_B|^2':     lambda H: (lambda a, b: (a@a)**2 + b@b)(mu(H, TA), mu(H, TB)),
  'tr e^{3M_A}+tr e^{3M_B}': lambda H: np.sum(np.exp(3*np.linalg.eigvalsh(MA(H)))) + np.sum(np.exp(3*np.linalg.eigvalsh(MB(H)))),
  'sum|eig M_A|^3+0.3|eig M_B|': lambda H: np.sum(np.abs(np.linalg.eigvalsh(MA(H)))**3) + 0.3*np.sum(np.abs(np.linalg.eigvalsh(MB(H)))),
}
P('\n== T1/T2 test: convex invariant Phi(mu_PS): values at references, 300 random points, and 40-start max / min ==')
samples = [rand_sym() for _ in range(300)]
for name, Phi in PHI.items():
    ref = {k: Phi(H) for k, H in REF.items()}
    rv = np.array([Phi(H) for H in samples])
    best_max, best_min, arg_max = -np.inf, np.inf, None
    for s in range(40):
        x0 = rng.normal(size=128)
        r = minimize(lambda x: -Phi(unpack(x)), x0, method='L-BFGS-B', options={'maxiter': 400})
        if -r.fun > best_max: best_max, arg_max = -r.fun, unpack(r.x)
        r2 = minimize(lambda x: Phi(unpack(x)), x0, method='L-BFGS-B', options={'maxiter': 400})
        best_min = min(best_min, r2.fun)
    P(f'{name}: ' + ', '.join(f'{k}={v:.4f}' for k, v in ref.items()))
    P(f'   random: max {rv.max():.4f} min {rv.min():.4f} (none above D5: {bool(rv.max() <= ref["D5"]+1e-9)});'
      f' opt max {best_max:.6f} (D5 {ref["D5"]:.6f}); maximiser purities {np.round(purities(arg_max),5)},'
      f' |P6|^2 {np.linalg.norm(P6(arg_max))**2:.2e}; opt min {best_min:.6f} (Phi(0) = S8 value {ref["S8"]:.6f})')

P('\n== Line arena H = v v^T: min |mu_PS|^2 over unit v (40 starts) ==')
def line(x):
    v = x[:8] + 1j*x[8:]; v = v/np.linalg.norm(v); return np.outer(v, v)/1.0
best, argb = np.inf, None
for s in range(40):
    r = minimize(lambda x: PHI['|mu|^2'](nrm(line(x))), rng.normal(size=16), method='L-BFGS-B')
    if r.fun < best: best, argb = r.fun, nrm(line(r.x))
P(f'min on line {best:.6f}; E value {PHI["|mu|^2"](REF["E"]):.6f}; minimiser weak/colour purities {np.round(purities(argb),5)}')

P('\n== U(8) level: V = sum_k F(m_k), F(m) = e^{-m} (heat kernel), at fixed norm M ==')
for M in [1e-2, 0.3]:
    def V(H):
        s = np.linalg.svd(H, compute_uv=False)**2; return np.sum(np.exp(-M*s/np.sum(s)))
    vals = {k: V(H) for k, H in REF.items()}; rv = np.array([V(H) for H in samples])
    P(f'M={M}: ' + ', '.join(f'{k}={v - vals["S8"]:.3e}' for k, v in vals.items()) + f' (minus S8);'
      f' random above D5: {int(np.sum(rv > vals["D5"]+1e-12))}/300, below S8: {int(np.sum(rv < vals["S8"]-1e-12))}/300')

P('\n== Second-moment functionals (outside T): N_ab = Re<T_a H, T_b H> (P1/PSG mass matrix shape) ==')
def N(H): return np.array([[np.real(np.vdot(act(X, H), act(Y, H))) for Y in TPS] for X in TPS])
for k, H in REF.items():
    ev = np.linalg.eigvalsh(N(H))
    P(f'{k:18s} tr N = {ev.sum():.4f}  (=<C2>)  tr N^2 = {np.sum(ev**2):.4f}  boson-sign trace -sum e^(-ev) = {-np.sum(np.exp(-ev)):.4f}')
P('(trace of a concave function of N: a boson-weighted vector trace; lower value is preferred)')

P('\n== Concave function of the weak marginal on the rank-one orbit (BT/DE-4 structure), path D5 -> E ==')
for th in np.linspace(0, np.pi/4, 6):
    v = np.cos(th)*kv(e[0], f[0]) + np.sin(th)*kv(e[1], f[1]); H = nrm(np.outer(v, v))
    b = mu(H, TB); W = -np.log(np.sum(np.exp(-4*np.linalg.eigvalsh(MB(H)))))   # -log of log-convex: concave in rho_B
    P(f'theta={th:.3f}  pB={purities(H)[2]:.4f}  -|mu_B|^2={-(b@b):.4f}  W=-log tr e^(-4 M_B)={W:.4f}')

open(str(_REPO / "code/studies/anti_selection_audit_2026-10-31/as_checks_output.txt"), 'w').write('\n'.join(out) + '\n')
