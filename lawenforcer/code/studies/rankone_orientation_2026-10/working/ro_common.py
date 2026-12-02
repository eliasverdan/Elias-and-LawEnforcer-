"""Rank-one orientation test (RO_FROZEN.txt): common module.

- Engine: verbatim copy of P2's Stage D engine class (notes/missing_ingredients_2026-09-22/working/stage2/p2_common.py
  l.29-89, itself a copy of SR/scripts/coupled_running.py l.31-258), with one addition: a `bare` switch in beta()
  (RO_FROZEN D4) that drops the scalar anomalous dimension from the legs of beta_lambda and the t3 term of beta_Y.
- PS model: as in p2_common.py (76 fields, quaternionic bidoublet) and p2_t3_run.py (80 fields, complex bidoublet),
  with the Dirac Yukawa yD as a parameter (RO_FROZEN O1, Q1b).
- The record's D_E (RS l.1149-1156), mass-unit conversions, vector masses, CW terms.
Import-safe: nothing runs and nothing is written on import.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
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
    Verbatim copy of the Stage D engine (P2 p2_common.py l.29-89); the only addition is the `bare` switch in beta()."""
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
    def beta(self, lam, Y, g, pieces=False, bare=False):
        nS = self.nS
        L = lam.reshape(nS*nS, nS*nS)
        S4 = (L @ L).reshape(nS, nS, nS, nS); del L
        scal = self.three_channels(S4); del S4
        vec = 12*self.three_channels(self.vector_tensor(g))
        ferm = -8*self.three_channels(self.fermion_tensor(Y))
        gam, GammaY = self.gamma16(Y, g)
        if bare:
            legs = np.zeros_like(lam)
        else:
            G1 = np.tensordot(gam, lam, axes=([1], [0]))
            legs = G1 + G1.transpose(1, 0, 2, 3) + G1.transpose(1, 2, 0, 3) + G1.transpose(1, 2, 3, 0)
            del G1
        Y2F = np.einsum('aij,ajk->ik', np.conj(Y), Y)
        C2F = self.C2F(g); Yc = np.conj(Y)
        t1 = 0.5*(np.einsum('ij,ajk->aik', Y2F.T, Y) + np.einsum('aij,jk->aik', Y, Y2F))
        t2 = np.zeros_like(Y)
        for B in range(nS): t2 += 2*np.matmul(np.matmul(Y[B], Yc), Y[B])
        t3 = np.zeros_like(Y) if bare else np.einsum('ab,bij->aij', GammaY, Y)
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


# ---------------- Pati-Salam spectral model ----------------
T4 = su(4); T2 = su(2); I4 = np.eye(4); I2 = np.eye(2)
Hbasis = []
for i in range(8):
    for j in range(i, 8):
        B = E(8, i, j) + (E(8, j, i) if j != i else 0); c = 1/np.sqrt(2) if i == j else 0.5
        for ph in (1, 1j): Hbasis.append(ph*c*B)
Qb = [np.eye(2, dtype=complex), np.diag([1j, -1j]), np.array([[0, 1], [-1, 0]], complex), np.array([[0, 1j], [1j, 0]])]
Cb = [E(2, a, b)*ph for a in range(2) for b in range(2) for ph in (1, 1j)]   # tr(Cb_A^dag Cb_B) = delta_AB


class PSModel:
    """kind = 'quat' (76 fields, P2 p2_common.py) or 'complex' (80 fields, P2 p2_t3_run.py)."""
    def __init__(self, kind):
        self.kind = kind
        if kind == 'quat':
            self.nS = 76; self.nphi = 4; self.pb = Qb; self.thf = 0.5
        elif kind == 'complex':
            self.nS = 80; self.nphi = 8; self.pb = Cb; self.thf = 1.0
        else:
            raise ValueError(kind)
        th = []; tf = []; gr = []
        for T in T4:
            tau = anti(T); tE = np.kron(tau, I2)
            th.append(self.theta_from(lambda H, tE=tE: tE@H + H@tE.T, lambda P: np.zeros((2, 2))))
            tf.append(blockdiag(np.kron(tau, I2), np.kron(np.conj(tau), I2))); gr.append(0)
        for T in T2:
            tau = anti(T)
            th.append(self.theta_from(lambda H: np.zeros((8, 8)), lambda P, tau=tau: tau@P))
            tf.append(blockdiag(np.kron(I4, tau), np.zeros((8, 8)))); gr.append(1)
        for T in T2:
            tau = anti(T); tE = np.kron(I4, tau)
            th.append(self.theta_from(lambda H, tE=tE: tE@H + H@tE.T, lambda P, tau=tau: -P@tau))
            tf.append(blockdiag(np.zeros((8, 8)), np.kron(I4, np.conj(tau)))); gr.append(2)
        self.theta = np.array(th); self.tauF = tf; self.grp = gr
        self.PH = np.zeros((self.nS, self.nS)); self.PH[:72, :72] = np.eye(72)
        self.Pphi = np.eye(self.nS) - self.PH
        self.P10 = self.proj_matrix('10'); self.P6 = self.proj_matrix('6')

    def theta_from(self, dH, dPhi):
        nS = self.nS; th = np.zeros((nS, nS))
        for Bi in range(72):
            d_ = dH(Hbasis[Bi])
            for A in range(72): th[A, Bi] = 2*np.real(np.trace(Hbasis[A].conj().T@d_))
        for Bi in range(self.nphi):
            d_ = dPhi(self.pb[Bi])
            for A in range(self.nphi): th[72+A, 72+Bi] = self.thf*np.real(np.trace(self.pb[A].conj().T@d_))
        return th

    def build_Y(self, yD, yM, conj_phi, conj_H=False):
        nS = self.nS
        Y = np.zeros((nS, 16, 16), complex)
        for A in range(nS):
            M = np.zeros((16, 16), complex)
            if A < 72:
                HA = Hbasis[A]; M[8:, 8:] = yM*(np.conj(HA) if conj_H else HA)
            else:
                QA = self.pb[A-72]; PhiA = np.conj(QA) if conj_phi else QA
                BA = (yD/np.sqrt(2))*np.kron(I4, PhiA); M[:8, 8:] = BA; M[8:, :8] = BA.T
            Y[A] = M
        return Y

    # coordinates
    def q_of_H(self, H, phi=None):
        q = np.zeros(self.nS)
        for A in range(72): q[A] = 2*np.real(np.trace(Hbasis[A].conj().T@H))
        if phi is not None:
            nrm = 0.5 if self.kind == 'quat' else 1.0
            for A in range(self.nphi): q[72+A] = nrm*np.real(np.trace(self.pb[A].conj().T@phi))
        return q
    def H_of_q(self, q):
        return sum(q[A]*Hbasis[A] for A in range(72))
    def phi_of_q(self, q):
        return sum(q[72+A]*self.pb[A] for A in range(self.nphi))

    def proj_matrix(self, kind):
        nS = self.nS; P = np.zeros((nS, nS))
        for Bi in range(72):
            Hm = Hbasis[Bi].reshape(4, 2, 4, 2)
            Hs = (Hm - Hm.transpose(2, 1, 0, 3))/2
            img = Hs if kind == '6' else Hm - Hs
            P[:72, Bi] = self.q_of_H(img.reshape(8, 8))[:72]
        return P

    def rank_one_q(self, s2):
        """P2's rank_one_q (p2_massrun.py): h = sqrt(1-s2^2) e_(lepton, R-up) + s2 e_(colour 0, R-down); unit q-norm."""
        w = np.zeros(8, complex); w[2*3+0] = np.sqrt(1-s2**2); w[2*0+1] += s2
        q = self.q_of_H(np.outer(w, w)); return q/np.sqrt(q@q)


def s2_of_delta(delta):
    """Schmidt weight y^2 = s2^2 with x^2 y^2 = delta, x >= y."""
    y2 = (1 - np.sqrt(max(0.0, 1 - 4*delta)))/2
    return np.sqrt(y2)


def quartic_value(lam, q):
    nS = q.shape[0]; qq = np.kron(q, q); return float(qq@(lam.reshape(nS*nS, nS*nS)@qq))/24
def quartic_grad(lam, q):
    nS = q.shape[0]; return (lam.reshape(nS*nS, nS*nS)@np.kron(q, q)).reshape(nS, nS)@q/6
def quartic_hess(lam, q):
    nS = q.shape[0]; return (lam.reshape(nS*nS, nS*nS)@np.kron(q, q)).reshape(nS, nS)/2


def mass_beta_matrix(eng, model, lam, Y, g, bare=False):
    """P2's mass_beta_matrix (p2_massrun.py), with the bare switch: 3x3 B with 16pi^2 dm_r^2/dt = sum_s B_rs m_s^2."""
    nS = model.nS; PR = [model.P10, model.P6, model.Pphi]; nR = [np.trace(P) for P in PR]
    gam, _ = eng.gamma16(Y, g); L = lam.reshape(nS*nS, nS*nS); B = np.zeros((3, 3)); offd = 0.0
    for s, Ps in enumerate(PR):
        Ks = (L@Ps.reshape(-1)).reshape(nS, nS)
        if not bare:
            Ks = Ks + gam@Ps + Ps@gam
        for r, Pr in enumerate(PR): B[r, s] = np.trace(Pr@Ks)/nR[r]
        recon = sum(B[r, s]*PR[r] for r in range(3)); offd = max(offd, float(np.max(np.abs(Ks - recon))))
    return B, offd


# ---------------- the record's D_E (RS l.1149-1156) ----------------
def D_E(phi, H):
    """32x32: particles (colour I, slot s in (L1, L2, R1, R2)) index 4I+s, then antiparticles likewise.
    A = 1_4 x [[0, phi], [phi^dag, 0]]; M = T H T^T with T(I, a) = particle slot (I, R_a)."""
    blk = np.zeros((4, 4), complex); blk[:2, 2:] = phi; blk[2:, :2] = phi.conj().T
    A = np.kron(I4, blk)
    M = np.zeros((16, 16), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b_ in range(2):
                    M[4*I+2+a, 4*J+2+b_] = H[2*I+a, 2*J+b_]
    D = np.zeros((32, 32), complex)
    D[:16, :16] = A; D[:16, 16:] = M; D[16:, :16] = M.conj().T; D[16:, 16:] = A.conj()
    return D


# ---------------- vector masses and CW terms ----------------
def vector_mass2(model, g, q):
    """M^2_ab = g_a g_b (theta_a q).(theta_b q) (P2 p2_t1_t2.py MV2), canonical units."""
    v = np.array([model.theta[X]@q for X in range(len(model.theta))]); gx = np.asarray(g)[np.array(model.grp)]
    return (gx[:, None]*gx[None, :])*(v@v.T)


def cw_sum(m2, mu2, c):
    """sum_i m_i^4 (ln(m_i^2/mu^2) - c) for m_i^2 >= 0 (zeros contribute 0); negative masses use |m^2| (real part)."""
    m2 = np.asarray(m2, float); out = 0.0
    for x in m2:
        ax = abs(x)
        if ax < 1e-300: continue
        out += x*x*(np.log(ax/mu2) - c)
    return out


def ga_ms(m2, mu02):
    """MS-bar one-loop potential of one real scalar (BT_FROZEN S1): m^4 (ln(m^2/mu0^2) - 3/2)/(64 pi^2)."""
    if m2 <= 0: return 0.0
    return m2*m2*(np.log(m2/mu02) - 1.5)/(64*np.pi**2)


def eta_phi_ms(w, sigma, a, mu0):
    """B0: V(delta) = 4[g(a + sigma x^2) + g(a + sigma y^2)]; eta_phi = 4[V(E) - V(D5)]/w^4."""
    VE = 4*(ga_ms(a + sigma/2, mu0**2) + ga_ms(a + sigma/2, mu0**2))
    VD = 4*(ga_ms(a + sigma, mu0**2) + ga_ms(a, mu0**2))
    return 4*(VE - VD)/w**4


def V_phi_ms(w, sigma, a, mu0, delta):
    y2 = (1 - np.sqrt(max(0.0, 1 - 4*delta)))/2; x2 = 1 - y2
    return 4*(ga_ms(a + sigma*x2, mu0**2) + ga_ms(a + sigma*y2, mu0**2))


def heat_kernel_s(w, Lam=1.0):
    return (Lam**2/2)*(1 - np.exp(-w**2/Lam**2))
