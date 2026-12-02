# Referee check of Theorem T (independent construction, not copied from as_checks.py).
# Arena: symmetric H in C^{8x8}, C^8 = C^4 (x) C^2 (colour (x) weak-R); PS acts H -> W H W^T.
# mu_a(H) = Re tr(H^dag (T_a H + H T_a^T)) for Hermitian generators T_a (orthonormal, tr T_a T_b = delta/2).
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(20261031)

def herm_basis(n):
    B = []
    for i in range(n):
        for j in range(i+1, n):
            M = np.zeros((n, n), complex); M[i, j] = M[j, i] = 1; B.append(M/2)
            M = np.zeros((n, n), complex); M[i, j] = -1j; M[j, i] = 1j; B.append(M/2)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        B.append(np.diag(d).astype(complex)/np.sqrt(2*k*(k+1)))
    return B
I4, I2 = np.eye(4), np.eye(2)
TA = [np.kron(t, I2) for t in herm_basis(4)]   # su(4), 15
TB = [np.kron(I4, t) for t in herm_basis(2)]   # su(2)_R, 3
T = TA + TB

def act(X, H): return X @ H + H @ X.T
def mu(H):
    return np.array([np.real(np.vdot(H, act(t, H))) for t in T])
def norm1(H): return H/np.linalg.norm(H)
def vecH(x):
    A = (x[:64] + 1j*x[64:]).reshape(8, 8); return norm1(A + A.T)
def Nmat(H):
    V = [act(t, H) for t in T]
    return np.array([[np.real(np.vdot(a, b)) for b in V] for a in V])
def MAMB(H):
    rho = H @ H.conj().T; rho = rho/np.trace(rho).real
    r = rho.reshape(4, 2, 4, 2)
    rA = np.einsum('ajbj->ab', r); rB = np.einsum('iaib->ab', r)
    return 2*(rA - np.eye(4)/4), 2*(rB - np.eye(2)/2)

c = np.eye(4); r = np.eye(2)
def ket(i, a): return np.kron(c[i], r[a])
v = ket(0, 0); D5 = norm1(np.outer(v, v))
v = (ket(0, 0) + ket(1, 1))/np.sqrt(2); E = norm1(np.outer(v, v))
S8 = norm1(np.eye(8).astype(complex))
eps = np.array([[0, 1], [-1, 0]])
def sextet(a):  # a antisymmetric 4x4 (x) eps : symmetric 8x8
    return norm1(np.kron(a, eps).astype(complex))
a = np.zeros((4, 4)); a[0, 1], a[1, 0] = 1, -1; Shw = sextet(a)
a2 = a.copy(); a2[2, 3], a2[3, 2] = 1, -1; Sre = sextet(a2)
refs = dict(D5=D5, E=E, S8=S8, sext_hw=Shw, sext_Pf=Sre)

# projector onto sextet (6,1,1) = antisym colour (x) antisym weak
def P6(H):
    Hr = H.reshape(4, 2, 4, 2)
    Hs = 0.25*(Hr - Hr.transpose(2, 1, 0, 3) - Hr.transpose(0, 3, 2, 1) + Hr.transpose(2, 3, 0, 1))
    return Hs.reshape(8, 8)

out = []
def P(*s):
    line = " ".join(str(x) for x in s); print(line); out.append(line)

P("== references: |mu|^2, |P6|^2, trN, trN^2 ==")
for k, H in refs.items():
    N = Nmat(H); P(f"{k:8s} |mu|^2={mu(H)@mu(H):.4f} |P6|^2={np.linalg.norm(P6(H))**2:.4f} trN={np.trace(N):.4f} trN^2={np.trace(N@N):.4f}")

# convex Ad-invariant Phi's (independent choices)
def lmax(H):
    A, B = MAMB(H); return np.linalg.eigvalsh(A)[-1] + 2*np.linalg.eigvalsh(B)[-1]
def phis():
    return {
     '|mu|^2': lambda H: mu(H)@mu(H),
     'lmax(MA)+2lmax(MB) (convex, nonsmooth)': lmax,
     'tr MA^4 + 5 tr MB^2': lambda H: (lambda A, B: np.trace(A@A@A@A).real + 5*np.trace(B@B).real)(*MAMB(H)),
     'log tr e^{2MA} + tr|MB|': lambda H: (lambda A, B: np.log(np.trace(np.linalg.matrix_power(np.eye(4), 1) @ __import__('scipy').linalg.expm(2*A)).real) + np.abs(np.linalg.eigvalsh(B)).sum())(*MAMB(H)),
    }
def opt(f, sign, n=30):
    best = None
    for _ in range(n):
        x0 = rng.normal(size=128)
        res = minimize(lambda x: sign*f(vecH(x)), x0, method='Nelder-Mead' if False else 'BFGS', options=dict(maxiter=3000))
        if best is None or res.fun < best.fun: best = res
    return vecH(best.x), sign*best.fun

P("\n== Theorem T(a),(b): max/min of convex Phi(mu_PS) over unit sphere ==")
for name, f in phis().items():
    Hm, fm = opt(f, -1); Hn, fn = opt(f, +1)
    A, B = MAMB(Hm)
    P(f"{name}: Phi(D5)={f(D5):.6f} max_found={fm:.6f} |P6 Hmax|^2={np.linalg.norm(P6(Hm))**2:.2e} "
      f"lmax(MA),lmax(MB) at max={np.linalg.eigvalsh(A)[-1]:.4f},{np.linalg.eigvalsh(B)[-1]:.4f} | Phi(S8)={f(S8):.6f} min_found={fn:.6f}")

P("\n== Sextet hw inside D5 polytope: max over pure (6,1,1) of |mu|^2 and of lmax ==")
def vecS(x):
    a = (x[:16] + 1j*x[16:]).reshape(4, 4); return sextet(a - a.T)
for name, f in [('|mu|^2', lambda H: mu(H)@mu(H)), ('lmax', lmax)]:
    best = max((-minimize(lambda x: -f(vecS(x)), rng.normal(size=32), method='BFGS').fun) for _ in range(20))
    P(f"max over sextet of {name} = {best:.6f}  vs D5 {f(D5):.6f}")

P("\n== Line arena H = vv^T: Phi along Schmidt parameter s (claim: convex in s, symmetric => min at E) ==")
for s in np.linspace(0.5, 1, 6):
    v = np.sqrt(s)*ket(0, 0) + np.sqrt(1-s)*ket(1, 1); H = norm1(np.outer(v, v))
    P(f"s={s:.2f} |mu|^2={mu(H)@mu(H):.4f} lmax={lmax(H):.4f}")

P("\n== Second-moment counter-check to the exceptions lemma: global max of tr N^2 ==")
f = lambda H: np.trace(Nmat(H)@Nmat(H))
Hm, fm = opt(f, -1, n=12)
A, B = MAMB(Hm)
P(f"tr N^2: D5 {f(D5):.6f}; global max found {fm:.6f}; maximiser |mu|^2={mu(Hm)@mu(Hm):.4f} |P6|^2={np.linalg.norm(P6(Hm))**2:.2e}")
Hn, fn = opt(f, +1, n=12)
P(f"tr N^2 global min found {fn:.6f} (|P6|^2 at min {np.linalg.norm(P6(Hn))**2:.3f}, |mu|^2 {mu(Hn)@mu(Hn):.4f})")
P("Is tr N^2 a function of mu? E vs S8 vs sext_Pf (mu 0.5,0,0):", [round(float(np.trace(Nmat(h)@Nmat(h))), 4) for h in (E, S8, Sre)])
# test identity trN^2 vs |mu|^2 and component weights on random points
X = []; Y = []
for _ in range(40):
    H = vecH(rng.normal(size=128)); p6 = np.linalg.norm(P6(H))**2
    X.append([1, p6, p6**2, mu(H)@mu(H)]); Y.append(f(H))
coef, res, *_ = np.linalg.lstsq(np.array(X), np.array(Y), rcond=None)
P(f"fit trN^2 = a + b p6 + c p6^2 + d|mu|^2: coef={np.round(coef,6)}, max resid={np.max(np.abs(np.array(X)@coef-np.array(Y))):.2e}")

open(__file__.replace('ref_T.py', 'ref_T_output.txt'), 'w').write("\n".join(out) + "\n")
