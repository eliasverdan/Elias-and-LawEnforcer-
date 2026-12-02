"""P2 (QFT lens) common module: a guarded COPY of the Stage D engine and PS model
(from SR/scripts/coupled_running.py, lines 31-258), with all file writes removed.
Nothing here writes to the repository. Import-safe (no flow is run on import).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, pathlib
DEPS = str(_REPO / "code/scripts/_deps")
if DEPS not in sys.path:
    sys.path.insert(0, DEPS)
import numpy as np
PI16 = 16*np.pi**2

def E(n, i, j):
    M = np.zeros((n, n), complex); M[i, j] = 1; return M
def su(n):
    out = []
    for i in range(n):
        for j in range(i+1, n):
            out.append((E(n, i, j)+E(n, j, i))/2); out.append((-1j*E(n, i, j)+1j*E(n, j, i))/2)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k; out.append(np.diag(d).astype(complex)/np.sqrt(2*k*(k+1)))
    return out
def anti(T): return -1j*T
def blockdiag(a, b):
    n, m = a.shape[0], b.shape[0]; M = np.zeros((n+m, n+m), complex); M[:n, :n] = a; M[n:, n:] = b; return M

class Engine:
    """One-loop RG for real scalars q_A (V = lambda q^4/24), Weyl fermions (L = -1/2 q_A psi Y^A psi + h.c.), gauge fields.
    Verbatim copy of the Stage D engine."""
    def __init__(self, theta, tauF, grp, ngroups, nfam, C2G):
        self.theta = np.array(theta, float); self.tauF = np.array(tauF, complex); self.grp = np.array(grp, int)
        self.nG = ngroups; self.nfam = nfam; self.C2G = np.array(C2G, float)
        self.nS = self.theta.shape[1] if self.theta.ndim == 3 else theta.shape[1]
        self.nF = self.tauF.shape[1]
        b = np.zeros(ngroups)
        for a in range(ngroups):
            X = int(np.where(self.grp == a)[0][0])
            TF = np.real(np.trace(self.tauF[X].conj().T@self.tauF[X]))
            TS = np.trace(self.theta[X].T@self.theta[X])
            b[a] = (11/3)*self.C2G[a] - (2/3)*nfam*TF - (1/6)*TS
        self.b = b
    def C2S(self, g):
        if len(self.grp) == 0: return np.zeros((self.nS, self.nS))
        w = g[self.grp]**2; return -np.einsum('x,xab,xbc->ac', w, self.theta, self.theta)
    def C2F(self, g):
        if len(self.grp) == 0: return np.zeros((self.nF, self.nF), complex)
        w = g[self.grp]**2; return -np.einsum('x,xab,xbc->ac', w, self.tauF, self.tauF)
    @staticmethod
    def three_channels(S4):
        out = S4.copy(); out += S4.transpose(0, 2, 1, 3); out += S4.transpose(0, 2, 3, 1); return out
    def fermion_tensor(self, Y):
        nS, nF = self.nS, self.nF
        P = np.matmul(np.conj(Y)[:, None], Y[None, :])
        Q = (P + P.transpose(1, 0, 2, 3))/2
        Qf = Q.reshape(nS*nS, nF*nF); QTf = Q.transpose(0, 1, 3, 2).reshape(nS*nS, nF*nF)
        return np.real(Qf @ QTf.T).reshape(nS, nS, nS, nS)
    def vector_tensor(self, g):
        nS = self.nS
        if len(self.grp) == 0: return np.zeros((nS,)*4)
        gx = g[self.grp]
        Th = np.einsum('xba,ybc->xyac', self.theta, self.theta)
        Th = (Th + Th.transpose(0, 1, 3, 2))/2
        W = ((gx[:, None]*gx[None, :])[:, :, None, None]*Th).reshape(-1, nS*nS)
        return (W.T @ W).reshape(nS, nS, nS, nS)
    def gamma16(self, Y, g):
        GammaY = np.real(np.einsum('aij,bij->ab', np.conj(Y), Y))
        return GammaY - 3*self.C2S(g), GammaY
    def beta(self, lam, Y, g, pieces=False):
        nS = self.nS
        L = lam.reshape(nS*nS, nS*nS)
        S4 = (L @ L).reshape(nS, nS, nS, nS); del L
        scal = self.three_channels(S4); del S4
        vec = 12*self.three_channels(self.vector_tensor(g))
        ferm = -8*self.three_channels(self.fermion_tensor(Y))
        gam, GammaY = self.gamma16(Y, g)
        G1 = np.tensordot(gam, lam, axes=([1], [0]))
        legs = G1 + G1.transpose(1, 0, 2, 3) + G1.transpose(1, 2, 0, 3) + G1.transpose(1, 2, 3, 0)
        del G1
        Y2F = np.einsum('aij,ajk->ik', np.conj(Y), Y)
        C2F = self.C2F(g); Yc = np.conj(Y)
        t1 = 0.5*(np.einsum('ij,ajk->aik', Y2F.T, Y) + np.einsum('aij,jk->aik', Y, Y2F))
        t2 = np.zeros_like(Y)
        for B in range(nS): t2 += 2*np.matmul(np.matmul(Y[B], Yc), Y[B])
        t3 = np.einsum('ab,bij->aij', GammaY, Y)
        t4 = -3*(np.einsum('ij,ajk->aik', C2F.T, Y) + np.einsum('aij,jk->aik', Y, C2F))
        if pieces:
            return dict(scal=scal, vec=vec, ferm=ferm, legs=legs), t1+t2+t3+t4, -self.b*g**3
        return scal+vec+ferm+legs, t1+t2+t3+t4, -self.b*g**3

def invariance_residual(Y, theta, tauF, rng):
    nS = Y.shape[0]; q = rng.normal(size=nS); M = np.tensordot(q, Y, axes=(0, 0)); res = 0.0
    for X in range(len(theta)):
        Mth = np.tensordot(theta[X]@q, Y, axes=(0, 0))
        res = max(res, float(np.max(np.abs(tauF[X].T@M + M@tauF[X] + Mth))))
    return res

# ---------------- Pati-Salam spectral model (verbatim construction) ----------------
T4 = su(4); T2 = su(2); I4 = np.eye(4); I2 = np.eye(2)
Hbasis = []
for i in range(8):
    for j in range(i, 8):
        B = E(8, i, j) + (E(8, j, i) if j != i else 0); c = 1/np.sqrt(2) if i == j else 0.5
        for ph in (1, 1j): Hbasis.append(ph*c*B)
Qb = [np.eye(2, dtype=complex), np.diag([1j, -1j]), np.array([[0, 1], [-1, 0]], complex), np.array([[0, 1j], [1j, 0]])]
nS = 76
def theta_from(dH, dPhi):
    th = np.zeros((nS, nS))
    for Bi in range(72):
        d_ = dH(Hbasis[Bi])
        for A in range(72): th[A, Bi] = 2*np.real(np.trace(Hbasis[A].conj().T@d_))
    for Bi in range(4):
        d_ = dPhi(Qb[Bi])
        for A in range(4): th[72+A, 72+Bi] = 0.5*np.real(np.trace(Qb[A].conj().T@d_))
    return th
ps_theta = []; ps_tauF = []; ps_grp = []
for T in T4:
    tau = anti(T); tE = np.kron(tau, I2)
    ps_theta.append(theta_from(lambda H, tE=tE: tE@H + H@tE.T, lambda P: np.zeros((2, 2))))
    ps_tauF.append(blockdiag(np.kron(tau, I2), np.kron(np.conj(tau), I2))); ps_grp.append(0)
for T in T2:
    tau = anti(T)
    ps_theta.append(theta_from(lambda H: np.zeros((8, 8)), lambda P, tau=tau: tau@P))
    ps_tauF.append(blockdiag(np.kron(I4, tau), np.zeros((8, 8)))); ps_grp.append(1)
for T in T2:
    tau = anti(T); tE = np.kron(I4, tau)
    ps_theta.append(theta_from(lambda H, tE=tE: tE@H + H@tE.T, lambda P, tau=tau: -P@tau))
    ps_tauF.append(blockdiag(np.zeros((8, 8)), np.kron(I4, np.conj(tau)))); ps_grp.append(2)
ps_theta = np.array(ps_theta)

def build_Y_PS(yD, yM, conj_phi, conj_H):
    Y = np.zeros((nS, 16, 16), complex)
    for A in range(nS):
        M = np.zeros((16, 16), complex)
        if A < 72:
            HA = Hbasis[A]; M[8:, 8:] = yM*(np.conj(HA) if conj_H else HA)
        else:
            QA = Qb[A-72]; PhiA = np.conj(QA) if conj_phi else QA
            BA = (yD/np.sqrt(2))*np.kron(I4, PhiA); M[:8, 8:] = BA; M[8:, :8] = BA.T
        Y[A] = M
    return Y

def composite(X):
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2): H[2*I+a, 2*J+b] = X[J, a]*X[I, b]
    return H
def Xof(x, yv):
    X = np.zeros((4, 2), complex); X[3, 0] = x; X[0, 1] = yv; return X
def q_of_H(H):
    q = np.zeros(nS)
    for A in range(72): q[A] = 2*np.real(np.trace(Hbasis[A].conj().T@H))
    return q
def H_of_q(q):
    return sum(q[A]*Hbasis[A] for A in range(72))
def cone_coords(x, yv): return q_of_H(composite(Xof(x, yv)))
def quartic_value(lam, q):
    qq = np.kron(q, q); return float(qq@(lam.reshape(nS*nS, nS*nS)@qq))/24
pts = [(1, 0), (1, 1), (2, 1), (1, 2), (3, 1), (2, 3)]
Amat = np.array([[(x*x+yv*yv)**4, (x*x+yv*yv)**2*x*x*yv*yv, (x*x*yv*yv)**2] for x, yv in pts], float)
def cone_fit_values(vals):
    c = np.linalg.lstsq(Amat, vals, rcond=None)[0]; res = float(np.max(np.abs(Amat@c - vals))/max(1.0, np.max(np.abs(vals))))
    return c, res
def cone_fit(lam):
    return cone_fit_values(np.array([quartic_value(lam, cone_coords(x, yv)) for x, yv in pts]))

# projectors on the 72 real H coordinates: (10,1,3) = sym x sym, (6,1,1) = antisym x antisym
def proj_matrix(kind):
    P = np.zeros((nS, nS))
    for Bi in range(72):
        Hm = Hbasis[Bi].reshape(4, 2, 4, 2)          # indices (I,a,J,b), row (I,a), col (J,b)
        Hs = (Hm - Hm.transpose(2, 1, 0, 3))/2          # antisymmetrise colour I<->J (then R automatically antisym)
        img = Hs if kind == '6' else Hm - Hs
        P[:72, Bi] = q_of_H(img.reshape(8, 8))[:72]   # q_of_H(Hbasis_B) = e_B
    return P
