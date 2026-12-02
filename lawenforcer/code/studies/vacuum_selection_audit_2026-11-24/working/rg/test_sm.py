# Validate generic.py on the Standard Model (Higgs doublet + top Yukawa + SU(3)xSU(2)xU(1)).
# Known: V = lam (H^dag H)^2,
#  16pi^2 beta_lam = 24 lam^2 + 12 lam y^2 - 6 y^4 - 3 lam (3 g^2 + g'^2) + 3/8 [2 g^4 + (g^2+g'^2)^2]
#  16pi^2 beta_y   = y [ 9/2 y^2 - 8 g3^2 - 9/4 g^2 - 17/12 g'^2 ]
import numpy as np
from generic import beta_V_pieces, beta_Y
rng = np.random.default_rng(1)
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
# Gell-Mann
gm = []
for a in range(3):
    for b in range(a+1, 3):
        M = np.zeros((3, 3), complex); M[a, b] = M[b, a] = 1; gm.append(M/2)
        M = np.zeros((3, 3), complex); M[a, b] = -1j; M[b, a] = 1j; gm.append(M/2)
gm.append(np.diag([1, -1, 0]).astype(complex)/2)
gm.append(np.diag([1, 1, -2]).astype(complex)/(2*np.sqrt(3)))

def Hof(x): return np.array([x[0]+1j*x[1], x[2]+1j*x[3]])/np.sqrt(2)
def xof(H): return np.sqrt(2)*np.array([H[0].real, H[0].imag, H[1].real, H[1].imag])
E = np.eye(4)
def theta_from(gen):   # delta H = i gen H
    return np.array([xof(1j*gen @ Hof(E[i])) for i in range(4)]).T
th2 = [theta_from(s/2) for s in sig]
thY = [theta_from(0.5*np.eye(2))]
th3 = [np.zeros((4, 4)) for _ in gm]

# fermions: Q[i,c] index 2*c+i (6), t^c[c] index 6+c (3)   -> 9 Weyl
nf = 9
eps = np.array([[0, 1], [-1, 0]])
def MF(x, y):
    H = Hof(x); M = np.zeros((nf, nf), complex)
    for c in range(3):
        for i in range(2):
            for j in range(2):
                M[2*c+i, 6+c] += y*eps[i, j]*H[j]
    return M + M.T
def Ys_of(y): return np.array([MF(E[i], y) for i in range(4)])
def blk(Qgen, tgen):
    t = np.zeros((nf, nf), complex); t[:6, :6] = Qgen; t[6:, 6:] = tgen; return t
tF3 = [blk(np.kron(G, np.eye(2)), -G.T) for G in gm]
tF2 = [blk(np.kron(np.eye(3), s/2), np.zeros((3, 3))) for s in sig]
tFY = [blk(np.eye(6)/6, -2/3*np.eye(3))]

def run(lam, y, g3, g, gp):
    thetas = th3+th2+thY; gs = [g3]*8+[g]*3+[gp]; tF = tF3+tF2+tFY
    Ys = Ys_of(y)
    # covariance check: M(theta x) = -i (t^T M + M t)
    x = rng.normal(size=4)
    for th, t in zip(thetas, tF):
        lhs = MF(th @ x, y); rhs = -1j*(t.T @ MF(x, y) + MF(x, y) @ t)
        assert np.allclose(lhs, rhs, atol=1e-12), "covariance fails"
    V = lambda x: lam*(0.5*x @ x)**2
    grad = lambda x: lam*(x @ x)*x
    hess = lambda x: lam*((x @ x)*np.eye(4)+2*np.outer(x, x))
    p = beta_V_pieces(x, hess, grad, thetas, gs, Ys)
    HH2 = (0.5*x @ x)**2
    exp = dict(scalar=24*lam**2, vector=3/8*(2*g**4+(g**2+gp**2)**2), fermion=-6*y**4,
               anom=lam*(12*y**2-9*g**2-3*gp**2))
    ok = True
    for k in exp:
        got = p[k]/HH2
        print("  %-8s engine %.10f  known %.10f" % (k, got, exp[k]))
        ok &= abs(got-exp[k]) < 1e-9*max(1, abs(exp[k]))
    bY = beta_Y(Ys, thetas, gs, tF)
    # project on dY/dy
    D = Ys_of(1.0)
    by = np.real(np.vdot(D, bY)/np.vdot(D, D)); res = np.linalg.norm(bY-by*D)
    expy = y*(4.5*y**2-8*g3**2-2.25*g**2-17/12*gp**2)
    print("  beta_y   engine %.10f  known %.10f  (residual off-ansatz %.2e)" % (by, expy, res))
    ok &= abs(by-expy) < 1e-9 and res < 1e-9
    return ok

allok = True
for trial in range(3):
    pars = rng.uniform(0.2, 1.2, size=5)
    print("trial", trial, "lam,y,g3,g,gp =", np.round(pars, 4))
    allok &= run(*pars)
print("SM VALIDATION:", "PASS" if allok else "FAIL")
