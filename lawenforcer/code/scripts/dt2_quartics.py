"""dt2_quartics.py -- the one-loop running of the 22 dimensionless quartics of Test M's LRT scalar content, for test T2
(RESULTS_2026-09-25_T2_planck_orientation.md) and reused by T4. A library module: it does no start-up check itself; the
scripts that import it do.

FIELDS (46 real, canonical): Phi (1,2,2) complex 2x2 (index 2i+alpha), X_R (4,1,2) complex 4x2 (index 2I+alpha),
X_L (4,2,1) complex 4x2 (index 2I+i), T_R, T_L real triplets (T = sum t_a sigma_a / 2). Complex entries
z = (x + i y)/sqrt2; each complex block stores its x's then its y's.
  Phi -> U_L Phi U_R^+,  X_R -> U_4 X_R U_R^+,  X_L -> U_4 X_L U_L^+,  T -> U T U^+.

INVARIANTS (V4 = sum_k c_k I_k), in this order:
  0 Phi1 (tr Phi^+Phi)^2        1 Phi2 |det Phi|^2
  2 tR  t_R^2                   3 qR   tr(X_R^+X_R)^2
  4 tL  t_L^2                   5 qL   tr(X_L^+X_L)^2
  6 TR  (tr T_R^2)^2            7 TL   (tr T_L^2)^2         8 TT  tr T_L^2 tr T_R^2
  9 rho t_L t_R                 10 rhop tr(X_L X_L^+ X_R X_R^+)
  11 kRR t_R trT_R^2  12 kLL t_L trT_L^2  13 kRL t_R trT_L^2  14 kLR t_L trT_R^2
  15 pi1R trPhi^+Phi t_R  16 pi2R tr(Phi^+Phi X_R^+X_R)  17 pi1L trPhi^+Phi t_L  18 pi2L tr(Phi Phi^+ X_L^+X_L)
  19 PTR trPhi^+Phi trT_R^2  20 PTL trPhi^+Phi trT_L^2  21 PTT tr(Phi T_R Phi^+ T_L)

ONE LOOP (general formula of the engine header; pl_common's tensor functions, unchanged):
  16 pi^2 beta_abcd = Lambda2 - 8 kappa H + 3 A + LambdaY - 3 LambdaS.
Gauge boxes, gauge legs and scalar loops are exact on explicit generators. The Yukawa terms follow the declared rule of
the T2 protocol, section 1.3 (legs: Y2 = 3 y_t^2 + y_nu^2 on Phi, f^2 on X_R, f_L^2 on X_L; boxes: tr((Phi^+Phi)^2) gets
-2(3 y_t^4 + y_nu^4), q_R -4 f^4, q_L -4 f_L^4, pi2R -8 f^2 y_nu^2, pi2L -8 f_L^2 y_nu^2).
"""
import math, itertools, time
import numpy as np
import pt_engine as E
import pl_common as PLC

NAMES = ['Phi1', 'Phi2', 'tR', 'qR', 'tL', 'qL', 'TR', 'TL', 'TT', 'rho', 'rhop', 'kRR', 'kLL', 'kRL', 'kLR',
         'pi1R', 'pi2R', 'pi1L', 'pi2L', 'PTR', 'PTL', 'PTT']
IDX = {n: i for i, n in enumerate(NAMES)}
NF = 46
BLK = dict(Phi=(0, 4), XR=(8, 8), XL=(24, 8))          # complex blocks: (offset, number of complex components)
TRI = dict(TR=40, TL=43)                                 # real triplets: offset
K1 = 1.0 / (16 * math.pi ** 2)


# ----------------------------------------------------------------------------------------------------------------------
# generators
# ----------------------------------------------------------------------------------------------------------------------
def _embed_complex(M, blk):
    o, n = BLK[blk]
    R = np.zeros((NF, NF))
    R[o:o + 2 * n, o:o + 2 * n] = E.real_form(M)
    return R


def _eps():
    e = np.zeros((3, 3, 3))
    for (a, b, c), s in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)):
        e[a, b, c] = s
    return e


EPS = _eps()


def _embed_triplet(b, which):
    """real generator of the adjoint action delta T = i theta [tau_b, T] on t (T = t . sigma / 2)."""
    o = TRI[which]
    R = np.zeros((NF, NF))
    for c in range(3):
        for a in range(3):
            R[o + c, o + a] = -EPS[b, a, c]
    return R


def generators():
    t4 = E.su_gens(4)
    t2 = E.su_gens(2)
    I2, I4 = np.eye(2), np.eye(4)
    R4, RL, RR = [], [], []
    for T in t4:
        R4.append(_embed_complex(np.kron(T, I2), 'XR') + _embed_complex(np.kron(T, I2), 'XL'))
    for b, T in enumerate(t2):
        RL.append(_embed_complex(np.kron(T, I2), 'Phi') + _embed_complex(-np.kron(I4, T.T), 'XL') + _embed_triplet(b, 'TL'))
        RR.append(_embed_complex(-np.kron(I2, T.T), 'Phi') + _embed_complex(-np.kron(I4, T.T), 'XR') + _embed_triplet(b, 'TR'))
    return R4, RL, RR


# ----------------------------------------------------------------------------------------------------------------------
# quadratic forms and the invariant tensors
# ----------------------------------------------------------------------------------------------------------------------
def herm_form(M, blk):
    """symmetric F with phi.F.phi = z^+ M z on a complex block (M Hermitian)."""
    o, n = BLK[blk]
    Mr, Mi = M.real, M.imag
    F = np.zeros((NF, NF))
    F[o:o + n, o:o + n] = 0.5 * Mr
    F[o + n:o + 2 * n, o + n:o + 2 * n] = 0.5 * Mr
    F[o:o + n, o + n:o + 2 * n] = -0.5 * Mi
    F[o + n:o + 2 * n, o:o + n] = 0.5 * Mi
    return F


def reim_forms(M, blk):
    """forms of Re(z^+ M z) and Im(z^+ M z) for a general complex M."""
    Mh = (M + M.conj().T) / 2
    Ma = (M - M.conj().T) / (2j)
    return herm_form(Mh, blk), herm_form(Ma, blk)


def holo_forms(S, blk):
    """forms of Re and Im of z^T S z (S complex symmetric)."""
    o, n = BLK[blk]
    Sr, Si = S.real, S.imag
    Fr = np.zeros((NF, NF)); Fi = np.zeros((NF, NF))
    Fr[o:o + n, o:o + n] = 0.5 * Sr
    Fr[o + n:o + 2 * n, o + n:o + 2 * n] = -0.5 * Sr
    Fr[o:o + n, o + n:o + 2 * n] = -0.5 * Si; Fr[o + n:o + 2 * n, o:o + n] = -0.5 * Si
    Fi[o:o + n, o:o + n] = 0.5 * Si
    Fi[o + n:o + 2 * n, o + n:o + 2 * n] = -0.5 * Si
    Fi[o:o + n, o + n:o + 2 * n] = 0.5 * Sr; Fi[o + n:o + 2 * n, o:o + n] = 0.5 * Sr
    return Fr, Fi


def tri_form(which):
    o = TRI[which]
    F = np.zeros((NF, NF))
    F[o:o + 3, o:o + 3] = 0.5 * np.eye(3)                  # tr T^2 = t.t / 2
    return F


def t4(B, C):
    return PLC.t4_from_forms(B, C)


def unit(n, i, j):
    M = np.zeros((n, n), complex); M[i, j] = 1.0
    return M


def invariant_tensors():
    I2, I4, I8 = np.eye(2), np.eye(4), np.eye(8)
    FP = herm_form(np.eye(4), 'Phi')
    FXR = herm_form(I8, 'XR')
    FXL = herm_form(I8, 'XL')
    FTR, FTL = tri_form('TR'), tri_form('TL')
    T = [None] * 22
    T[0] = t4(FP, FP)
    S = np.zeros((4, 4), complex); S[0, 3] = S[3, 0] = 0.5; S[1, 2] = S[2, 1] = -0.5   # det Phi = z0 z3 - z1 z2
    Fr, Fi = holo_forms(S, 'Phi')
    T[1] = t4(Fr, Fr) + t4(Fi, Fi)
    T[2] = t4(FXR, FXR)
    T[4] = t4(FXL, FXL)

    def qform(blk):
        acc = 0.0
        for a in range(2):
            for b in range(2):
                Fre, Fim = reim_forms(np.kron(I4, unit(2, a, b)), blk)       # (X^+X)_{ab}
                acc = acc + t4(Fre, Fre) + t4(Fim, Fim)
        return acc
    T[3] = qform('XR')
    T[5] = qform('XL')
    T[6] = t4(FTR, FTR)
    T[7] = t4(FTL, FTL)
    T[8] = t4(FTL, FTR)
    T[9] = t4(FXL, FXR)
    acc = 0.0
    for I in range(4):
        for J in range(4):
            NJI = np.kron(unit(4, J, I), I2)                                  # (X X^+)_{IJ} = z^+ N^{JI} z
            aR, aI = reim_forms(NJI, 'XL')
            bR, bI = reim_forms(NJI, 'XR')
            acc = acc + t4(aR, bR) + t4(aI, bI)
    T[10] = acc
    T[11] = t4(FXR, FTR); T[12] = t4(FXL, FTL); T[13] = t4(FXR, FTL); T[14] = t4(FXL, FTR)
    T[15] = t4(FP, FXR)
    acc = 0.0
    for a in range(2):
        for b in range(2):
            pR, pI = reim_forms(np.kron(I2, unit(2, a, b)), 'Phi')            # (Phi^+Phi)_{ab}
            xR, xI = reim_forms(np.kron(I4, unit(2, a, b)), 'XR')             # (X_R^+X_R)_{ab}
            acc = acc + t4(pR, xR) + t4(pI, xI)
    T[16] = acc
    T[17] = t4(FP, FXL)
    acc = 0.0
    for i in range(2):
        for j in range(2):
            pR, pI = reim_forms(np.kron(unit(2, j, i), I2), 'Phi')            # (Phi Phi^+)_{ij}
            xR, xI = reim_forms(np.kron(I4, unit(2, j, i)), 'XL')             # (X_L^+X_L)_{ji}
            # tr(P Q) = sum_ij P_ij Q_ji ; P_ij = z^+ [kron(|j><i|, I2)] z ; Q_ji = z^+ [kron(I4, |j><i|)] z
            acc = acc + t4(pR, xR) - t4(pI, xI)
    T[18] = acc
    T[19] = t4(FP, FTR); T[20] = t4(FP, FTL)
    sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
    acc = 0.0
    for a in range(3):
        for b in range(3):
            K = np.kron(sig[b], sig[a].T)                                     # tr(Phi s_a Phi^+ s_b) = z^+ K z
            FK = herm_form(K, 'Phi') / 4.0
            Eab = np.zeros((NF, NF)); Eab[TRI['TR'] + a, TRI['TL'] + b] = 0.5; Eab[TRI['TL'] + b, TRI['TR'] + a] = 0.5
            acc = acc + t4(FK, Eab)
    T[21] = acc
    return T


# ----------------------------------------------------------------------------------------------------------------------
# direct evaluation of the invariant polynomials from fields (for the tensor check)
# ----------------------------------------------------------------------------------------------------------------------
def fields(phi):
    def cpx(blk, shape):
        o, n = BLK[blk]
        return ((phi[o:o + n] + 1j * phi[o + n:o + 2 * n]) / math.sqrt(2)).reshape(shape)
    Phi = cpx('Phi', (2, 2)); XR = cpx('XR', (4, 2)); XL = cpx('XL', (4, 2))
    sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
    TRm = sum(phi[TRI['TR'] + a] * sig[a] / 2 for a in range(3))
    TLm = sum(phi[TRI['TL'] + a] * sig[a] / 2 for a in range(3))
    return Phi, XR, XL, TRm, TLm


def invariants_direct(phi):
    Phi, XR, XL, TRm, TLm = fields(phi)
    tr = lambda M: complex(np.trace(M)).real
    PP = Phi.conj().T @ Phi
    tP = tr(PP); tR_ = tr(XR.conj().T @ XR); tL_ = tr(XL.conj().T @ XL)
    TR2 = tr(TRm @ TRm); TL2 = tr(TLm @ TLm)
    return np.array([
        tP ** 2, abs(np.linalg.det(Phi)) ** 2,
        tR_ ** 2, tr((XR.conj().T @ XR) @ (XR.conj().T @ XR)),
        tL_ ** 2, tr((XL.conj().T @ XL) @ (XL.conj().T @ XL)),
        TR2 ** 2, TL2 ** 2, TL2 * TR2,
        tL_ * tR_, tr(XL @ XL.conj().T @ XR @ XR.conj().T),
        tR_ * TR2, tL_ * TL2, tR_ * TL2, tL_ * TR2,
        tP * tR_, tr(PP @ XR.conj().T @ XR), tP * tL_, tr(Phi @ Phi.conj().T @ XL.conj().T @ XL),
        tP * TR2, tP * TL2, tr(Phi @ TRm @ Phi.conj().T @ TLm)])


def invariants_tensor(Tl, phi):
    return np.array([float(np.einsum('abcd,a,b,c,d->', T, phi, phi, phi, phi) / 24.0) for T in Tl])


# ----------------------------------------------------------------------------------------------------------------------
# beta-function coefficients
# ----------------------------------------------------------------------------------------------------------------------
def legs(T, Cm):
    return (np.einsum('ai,ibcd->abcd', Cm, T, optimize=True) + np.einsum('bi,aicd->abcd', Cm, T, optimize=True)
            + np.einsum('ci,abid->abcd', Cm, T, optimize=True) + np.einsum('di,abci->abcd', Cm, T, optimize=True))


class Beta:
    """one-loop beta functions of the 22 couplings: 16 pi^2 dc_k/dt."""

    def __init__(self, log=print):
        t0 = time.time()
        self.R4, self.RL, self.RR = generators()
        self.T = invariant_tensors()
        n = len(self.T)
        V = np.array([T.ravel() for T in self.T])
        self.G = V @ V.T
        self.Ginv = np.linalg.inv(self.G)
        self.V = V
        log('  invariant tensors built (%d), Gram condition %.2e, %.0f s' % (n, np.linalg.cond(self.G), time.time() - t0))
        # gauge boxes: 3A(g) = sum over group pairs of g^2 g^2 x coefficient tensor
        R = (self.R4, self.RL, self.RR)
        gb = {}
        for (key, cp) in (('44', (1, 0, 0)), ('LL', (0, 1, 0)), ('RR', (0, 0, 1)), ('4L', (1, 1, 0)), ('4R', (1, 0, 1)),
                          ('LR', (0, 1, 1))):
            gb[key] = PLC.gauge_box(list(R), list(cp))
        gb['4L'] = gb['4L'] - gb['44'] - gb['LL']
        gb['4R'] = gb['4R'] - gb['44'] - gb['RR']
        gb['LR'] = gb['LR'] - gb['LL'] - gb['RR']
        self.box = {}
        self.box_res = 0.0
        for k, B in gb.items():
            c, r = self.project(B)
            self.box[k] = c
            self.box_res = max(self.box_res, r)
        log('  gauge boxes projected (max residual %.1e), %.0f s' % (self.box_res, time.time() - t0))
        # gauge legs, per group
        self.Cas = {}
        for key, cp in (('4', (1, 0, 0)), ('L', (0, 1, 0)), ('R', (0, 0, 1))):
            self.Cas[key] = PLC.casimir_matrix(list(R), list(cp))
        self.S = {}
        self.leg_res = 0.0
        for key, Cm in self.Cas.items():
            M = np.zeros((n, n))
            for j, Tj in enumerate(self.T):
                c, r = self.project(legs(Tj, Cm))
                M[:, j] = c
                self.leg_res = max(self.leg_res, r)
            self.S[key] = M
        # Yukawa legs, per field block (projector matrices)
        P = {}
        for blk, (o, nc) in BLK.items():
            Pm = np.zeros((NF, NF)); Pm[o:o + 2 * nc, o:o + 2 * nc] = np.eye(2 * nc); P[blk] = Pm
        self.Y = {}
        for blk, Pm in P.items():
            M = np.zeros((n, n))
            for j, Tj in enumerate(self.T):
                c, r = self.project(legs(Tj, Pm))
                M[:, j] = c
                self.leg_res = max(self.leg_res, r)
            self.Y[blk] = M
        log('  legs projected (max residual %.1e), %.0f s' % (self.leg_res, time.time() - t0))
        # scalar loops: Q[k, i, j] with beta_k contains sum_ij Q[k,i,j] c_i c_j ; <T_m, sum_pairings X o Y> = 3 <T_m, X o Y>
        L = [T.reshape(NF * NF, NF * NF) for T in self.T]
        inner = np.zeros((n, n, n))                               # inner[m, i, j] = <T_m, T_i o T_j>
        for i in range(n):
            for j in range(n):
                P_ij = L[i] @ L[j]
                inner[:, i, j] = [float(np.sum(L[m] * P_ij)) for m in range(n)]
        # Lambda2(sum c T) = sum_ij c_i c_j sum_pairings T_i o T_j ; projection coefficient = Ginv . (3 inner)
        self.Q = np.einsum('km,mij->kij', self.Ginv, 3.0 * inner)
        log('  scalar loops projected, %.0f s' % (time.time() - t0))

    def project(self, B):
        v = self.V @ B.ravel()
        c = self.Ginv @ v
        resid = B.ravel() - c @ self.V
        return c, float(np.linalg.norm(resid) / max(np.linalg.norm(B), 1e-300))

    def beta(self, c, g4, gL, gR, yt, yn, f, fL):
        G4, GL, GR = g4 * g4, gL * gL, gR * gR
        T, Nn, F, FL = yt * yt, yn * yn, f * f, fL * fL
        b = (self.box['44'] * G4 * G4 + self.box['LL'] * GL * GL + self.box['RR'] * GR * GR
             + self.box['4L'] * G4 * GL + self.box['4R'] * G4 * GR + self.box['LR'] * GL * GR)
        b = b + np.einsum('kij,i,j->k', self.Q, c, c)
        b = b - 3.0 * (G4 * self.S['4'] + GL * self.S['L'] + GR * self.S['R']) @ c
        b = b + ((3 * T + Nn) * self.Y['Phi'] + F * self.Y['XR'] + FL * self.Y['XL']) @ c
        yb = np.zeros(len(c))
        kap = -(6 * T * T + 2 * Nn * Nn)                         # coefficient of tr((Phi^+Phi)^2)
        yb[IDX['Phi1']] += kap
        yb[IDX['Phi2']] += -2.0 * kap
        yb[IDX['qR']] += -4.0 * F * F
        yb[IDX['qL']] += -4.0 * FL * FL
        yb[IDX['pi2R']] += -8.0 * F * Nn
        yb[IDX['pi2L']] += -8.0 * FL * Nn
        return b + yb

    def full_beta_tensor(self, c, g4, gL, gR, yt, yn, f, fL):
        """the full 16 pi^2 beta tensor (without the Yukawa boxes, which are added in the invariant basis) for the
        closure check."""
        Lt = sum(ci * Ti for ci, Ti in zip(c, self.T))
        R = (self.R4, self.RL, self.RR)
        B = PLC.gauge_box(list(R), [g4, gL, gR]) + PLC.lam2(Lt)
        C2 = PLC.casimir_matrix(list(R), [g4, gL, gR])
        B = B - 3.0 * legs(Lt, C2)
        Y2 = np.zeros((NF, NF))
        o, nc = BLK['Phi']; Y2[o:o + 2 * nc, o:o + 2 * nc] = (3 * yt * yt + yn * yn) * np.eye(2 * nc)
        o, nc = BLK['XR']; Y2[o:o + 2 * nc, o:o + 2 * nc] = f * f * np.eye(2 * nc)
        o, nc = BLK['XL']; Y2[o:o + 2 * nc, o:o + 2 * nc] = fL * fL * np.eye(2 * nc)
        return B + legs(Lt, Y2)


def gauge_invariance_residual(bt):
    """max over generators of the infinitesimal gauge variation of each invariant tensor (relative)."""
    worst = 0.0
    for T in bt.T:
        nrm = np.linalg.norm(T)
        for R in bt.R4 + bt.RL + bt.RR:
            d = legs(T, R.T)          # sum over legs of R acting on each index
            worst = max(worst, float(np.linalg.norm(d) / nrm))
    return worst
