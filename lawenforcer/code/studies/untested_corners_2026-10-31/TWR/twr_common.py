"""twr_common.py -- shared construction for Test TWR (31 Oct 2026). numpy only.

Finite space COPIED (not imported) from notes/indefinite_trace_lemma_2026-10-28/working/itl_checks.py l.24-155
(Cl(6,4) module, J = C o conj, chi_+-, gamma_F, sectors, PS generators, the R-basis r_(I,t), Dmaj).
Added here (TWR's own construction):
  - the PS algebra A_PS = H_L + H_R + M_4(C) on H_F (CCvS convention: quaternions on the particle weak index, M_4(C) on the
    antiparticle colour index); opposite algebra via J;
  - the Euclidean spinor factor (gamma^mu Hermitian, gamma5, J_M with J_M^2 = -1, J_M gamma5 = gamma5 J_M);
  - the twist by grading (2010.15367 (7)-(9); survey 2301.08346 (64)-(66)) with Gamma = gamma5 (x) gamma_F, the flip rho,
    and R = gamma^0 (x) 1 implementing rho (2002.11700 Def. 3.1; survey (72), (78));
  - the composite map H(X)_{(I,t),(J,s)} = X_{Is} X_{Jt} (the record's composite(X); KS G1);
  - the exact constant-field density of A1 = Tr f(D_A^dag D_A) for D_A = xi-slash + P_{S+}(x)D(H+) - P_{S-}(x)D(H-), reduced to
    a 16 x 16 matrix Q(k) = [[H+, k],[k, -H-^dag]] (derivation in REPORT.txt sec. 3.2), with its analytic gradient.
"""
import itertools
import numpy as np

TOL = 1e-9
I2 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)


def kr(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out


def close(a, b, tol=TOL):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)))) < tol


def mx(a):
    return float(np.max(np.abs(a)))


def real_structures(G, etas=(+1, -1)):
    """fst_check.real_structures (via itl_checks l.39-54): C = product of a subset of gammas with C conj(G_a) C^-1 = eta G_a."""
    n, dim, found = len(G), G[0].shape[0], {}
    for eta in etas:
        for r in range(n + 1):
            for T in itertools.combinations(range(n), r):
                C = np.eye(dim, dtype=complex)
                for a in T:
                    C = C @ G[a]
                Ci = np.linalg.inv(C)
                if all(close(C @ np.conj(G[a]) @ Ci, eta * G[a]) for a in range(n)):
                    found[eta] = (T, C)
                    break
            if eta in found:
                break
    return found


# ------------------------------------------------------------------ the record's Cl(6,4) module (itl_checks l.65-93)
g6 = [kr(s1, I2, I2), kr(s2, I2, I2), kr(s3, s1, I2), kr(s3, s2, I2), kr(s3, s3, s1), kr(s3, s3, s2)]
chi6 = 1j * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
g4 = [1j * kr(s1, I2), 1j * kr(s2, I2), 1j * kr(s3, s1), 1j * kr(s3, s2)]
chi4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
I8, I4, N = np.eye(8), np.eye(4), 32
Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, g) for g in g4]
chi_p = np.kron(chi6, I4)
chi_m = np.kron(I8, chi4)
gF = chi_p @ chi_m
T_C, CF = real_structures(Gam, etas=(+1,))[+1]
CFi = np.linalg.inv(CF)


def JopF(X):
    return CF @ np.conj(X) @ CFi


def JvF(v):
    return CF @ np.conj(v)


# PS generators (itl_checks l.95-110)
so6 = [np.kron(0.5 * g6[a] @ g6[b], I4) for a in range(6) for b in range(a + 1, 6)]
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]


def M4(a, b):
    return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]


qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]
qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
chi4L = (I4 + chi4) / 2
chi4R = (I4 - chi4) / 2
qL4, qR4 = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
suL = [np.kron(I8, q) for q in qL4]
suR = [np.kron(I8, q) for q in qR4]
PS = so6 + suL + suR

# sectors (itl_checks l.113-115)
Pp, Pm = (np.eye(N) + chi_p) / 2, (np.eye(N) - chi_p) / 2
PLw, PRw = (np.eye(N) + chi_m) / 2, (np.eye(N) - chi_m) / 2
SECT = {'L': Pp @ PLw, 'R': Pp @ PRw, 'Lb': Pm @ PLw, 'Rb': Pm @ PRw}


def basis_in(P):
    idx = np.where(np.abs(np.diag(P)) > 0.5)[0]
    assert close(P, np.diag(np.diag(P))), 'projector not diagonal in the standard basis'
    vs = []
    for i in idx:
        v = np.zeros(P.shape[0], complex)
        v[i] = 1.0
        vs.append(v)
    return vs


e4 = [np.asarray(v) for v in basis_in((I8 + chi6) / 2)]          # the "4" (particles' colour slot)
e4b = [np.asarray(v) for v in basis_in((I8 - chi6) / 2)]         # the "4bar" (antiparticles' colour slot)
e2R = [np.asarray(v) for v in basis_in((I4 - chi4) / 2)]
rb = [np.kron(e4[I], e2R[t]) for I in range(4) for t in range(2)]  # r_(I,t), index a = 2I + t (itl_checks l.149)
Jrb = [JvF(r) for r in rb]
Rmat = np.array(rb).T            # 32 x 8, columns r_a
JRmat = np.array(Jrb).T          # 32 x 8, columns J r_a


def Dmaj(H):
    """itl_checks l.153-155: D(H) = M + M^dag, M = sum_ab H_ab |J r_a><r_b|."""
    M = JRmat @ H @ Rmat.conj().T
    return M + M.conj().T


def Hblock(DF):
    """Read H back from a Majorana-type finite operator: H_ab = <J r_a, DF r_b>."""
    return JRmat.conj().T @ DF @ Rmat


# ------------------------------------------------------------------ the PS algebra A_PS = H_L + H_R + M_4(C) on H_F
def quat4(q, chir):
    """quaternion q = (q0,q1,q2,q3) real, on S(V-) = C^4, supported on 2_L (chir='L') or 2_R."""
    P, gens = (chi4L, qL4) if chir == 'L' else (chi4R, qR4)
    return q[0] * P + 2 * sum(q[k + 1] * gens[k] for k in range(3))


m8_units = [[np.outer(e4b[i], e4b[j].conj()) for j in range(4)] for i in range(4)]


def piF(qL, qR, m):
    """pi_F(q_L, q_R, m): q_L, q_R act on the particle weak index, m in M_4(C) on the antiparticle colour index."""
    Q = quat4(qL, 'L') + quat4(qR, 'R')
    m8 = sum(m[i, j] * m8_units[i][j] for i in range(4) for j in range(4))
    return Pp @ np.kron(I8, Q) @ Pp + Pm @ np.kron(m8, I4) @ Pm


def rand_alg(rng):
    return (rng.normal(size=4), rng.normal(size=4), rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))


def alg_star(a):
    qL, qR, m = a
    cj = np.array([1, -1, -1, -1.0])
    return (qL * cj, qR * cj, m.conj().T)


ONE_ALG = (np.array([1.0, 0, 0, 0]), np.array([1.0, 0, 0, 0]), np.eye(4, dtype=complex))
E_R = (np.zeros(4), np.array([1.0, 0, 0, 0]), np.zeros((4, 4), complex))   # unit of H_R
E_C = (np.zeros(4), np.zeros(4), np.eye(4, dtype=complex))                  # unit of M_4(C)

# ------------------------------------------------------------------ the Euclidean spinor factor
sig = [np.eye(2, dtype=complex), 1j * s1, 1j * s2, 1j * s3]
gam = [np.block([[np.zeros((2, 2)), sig[m]], [sig[m].conj().T, np.zeros((2, 2))]]) for m in range(4)]
g5 = gam[0] @ gam[1] @ gam[2] @ gam[3]
if np.real(g5[0, 0]) < 0:
    g5 = -g5
_tc, CM = real_structures(gam, etas=(-1,))[-1]    # C_M conj(gamma^mu) C_M^-1 = -gamma^mu  =>  J_M commutes with -i gamma.d
CMi = np.linalg.inv(CM)
I4s = np.eye(4, dtype=complex)
PSp, PSm = (I4s + g5) / 2, (I4s - g5) / 2          # spin chirality projectors

# ------------------------------------------------------------------ the product (128-dim) and the twist by grading
NT = 128
Gamma = np.kron(g5, gF)
Pi_p, Pi_m = (np.eye(NT) + Gamma) / 2, (np.eye(NT) - Gamma) / 2
Ctot = np.kron(CM, CF)
Ctoti = np.linalg.inv(Ctot)
Rtw = np.kron(gam[0], np.eye(N))                     # R = gamma^0 (x) 1


def J(X):
    return Ctot @ np.conj(X) @ Ctoti


def pi2(a, ap):
    """doubled algebra element (a, a') on L^2(S) (x) H_F: Pi_+ a + Pi_- a' (2010.15367 (8))."""
    A1 = np.kron(I4s, piF(*a)) if isinstance(a, tuple) else np.kron(I4s, a)
    A2 = np.kron(I4s, piF(*ap)) if isinstance(ap, tuple) else np.kron(I4s, ap)
    return Pi_p @ A1 + Pi_m @ A2


def slash(xi):
    return sum(xi[m] * gam[m] for m in range(4))


def Dprod(xi, DF):
    """momentum-space symbol of D = -i gamma.d (x) 1 + gamma5 (x) D_F at constant fields."""
    return np.kron(slash(xi), np.eye(N)) + np.kron(g5, DF)


# ------------------------------------------------------------------ composites and reference points
def comp(X):
    """H(X)_{(I,t),(J,s)} = X_{Is} X_{Jt}, index a = 2I + t."""
    H = np.einsum('is,jt->itjs', X, X)
    return H.reshape(8, 8)


def comp_mixed(X, Y):
    return np.einsum('is,jt->itjs', X, Y).reshape(8, 8)


C_LEP, C_Q1, R_NU, R_E = 3, 0, 0, 1        # colour index of the lepton row (a choice of basis), weak indices


def unit(n, i):
    v = np.zeros(n, complex)
    v[i] = 1
    return v


X0 = np.outer(unit(4, C_LEP), unit(2, R_NU))                 # D5 = comp(X0)
H_D5 = comp(X0)
w_E = (np.kron(unit(4, C_LEP), unit(2, R_NU)) + np.kron(unit(4, C_Q1), unit(2, R_E))) / np.sqrt(2)
H_E = np.outer(w_E, w_E)
H_S8 = np.eye(8, dtype=complex) / np.sqrt(8)
X_spread = (np.outer(unit(4, C_LEP), unit(2, R_NU)) + np.outer(unit(4, C_Q1), unit(2, R_E))) / np.sqrt(2)
H_conespread = comp(X_spread)                                 # Takagi values (1,1,1,1)/2: the cone's spread point


def takagi(H):
    return np.linalg.svd(H, compute_uv=False)


# ------------------------------------------------------------------ cutoffs
CUTOFFS = {
    'exp': (lambda u: np.exp(-u), lambda u: -np.exp(-u)),
    'pow3': (lambda u: (1 + u) ** -3.0, lambda u: -3.0 * (1 + u) ** -4.0),
}


def F_density(x, name):
    """RS lem:density, F(x) = int_x^inf (v - x) f(v) dv, closed forms."""
    return np.exp(-x) if name == 'exp' else 0.5 / (1 + x)


# ------------------------------------------------------------------ A1 exact constant-field density on the R+Rb sector
_gl_s, _gl_w = np.polynomial.legendre.leggauss(160)
_s = 0.5 * (_gl_s + 1)
KN = _s / (1 - _s)                         # k in (0, inf)
KW = 0.5 * _gl_w / (1 - _s) ** 2           # dk weights
KW3 = KW * KN ** 3
EYE8 = np.eye(8)


def Qstack(Hp, Hm):
    n = len(KN)
    Q = np.zeros((n, 16, 16), complex)
    Q[:, :8, :8] = Hp
    Q[:, 8:, 8:] = -Hm.conj().T
    Q[:, :8, 8:] = KN[:, None, None] * EYE8
    Q[:, 8:, :8] = KN[:, None, None] * EYE8
    return Q


def V_A1(Hp, Hm, name, grad=False):
    """V = int_0^inf k^3 dk sum_j [f(lam_j(k)) - f(k^2)], lam_j = eig(Q^dag Q); overall positive constant dropped.
    With Hp = Hm = H this equals sum_k [F(sigma_k^2) - F(0)] (RS lem:density)."""
    f, fp = CUTOFFS[name]
    Q = Qstack(Hp, Hm)
    QQ = np.conj(np.transpose(Q, (0, 2, 1))) @ Q
    if not grad:
        lam = np.linalg.eigvalsh(QQ)
        return float(np.sum(KW3[:, None] * (f(lam) - f(KN[:, None] ** 2))))
    lam, U = np.linalg.eigh(QQ)
    V = float(np.sum(KW3[:, None] * (f(lam) - f(KN[:, None] ** 2))))
    Fp = (U * fp(lam)[:, None, :]) @ np.conj(np.transpose(U, (0, 2, 1)))     # f'(Q^dag Q)
    G = Q @ Fp                                                                 # dV = 2 Re <G, dQ>
    Gs = np.sum(KW3[:, None, None] * G, axis=0)
    gHp = 2 * Gs[:8, :8]
    gHm = -2 * Gs[8:, 8:].conj().T
    return V, gHp, gHm


def comp_grad(Gh, X):
    """gradient of Re<Gh, dH> w.r.t. X for H = comp(X): returns Gamma_X with dV = Re sum conj(Gamma_X) dX."""
    G4 = Gh.reshape(4, 2, 4, 2)
    g1 = np.einsum('itjs,is->jt', G4, X.conj())
    g2 = np.einsum('itjs,jt->is', G4, X.conj())
    return g1 + g2
