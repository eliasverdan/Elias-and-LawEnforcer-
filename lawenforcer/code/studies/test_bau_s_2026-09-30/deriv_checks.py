"""Derivation-stage checks for the sign/size rule of the fermion-induced type-II term (Test BAU-S draft).
Generic and synthetic inputs only: no T0 quantity (D = T0 Dirac masses, V = CKM) is used anywhere."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, math, pathlib
SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCRIPTS))
import bau_common as B
np = B.np
mp = B.mp

rng = np.random.default_rng(20260930001)


def rand_unitary(r):
    X = r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))
    Q, R = np.linalg.qr(X)
    return Q @ np.diag(np.diag(R) / abs(np.diag(R)))


def rand_sym(r, scale=1.0):
    X = r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))
    return scale * (X + X.T) / 2


def herm_pd(r, D=None):
    V = rand_unitary(r)
    D = np.exp(r.normal(size=3)) if D is None else np.asarray(D, float)
    return V.conj().T @ np.diag(D) @ V, V, D


def Tb(G, mD):
    return np.trace(G.conj() @ mD.conj() @ G @ mD.conj().T)


def big6(vt, G, mD, w):
    return np.block([[-vt * G.conj(), mD], [mD.T, w * G]])


def tr4(M):
    H = M @ M.conj().T
    return np.trace(H @ H).real


print('C1: T_b real and = ||mD^{T/2} G mD^{1/2}||_F^2 (Hermitian PD mD, complex symmetric G)')
worst_im, worst_rel = 0.0, 0.0
for t in range(2000):
    mD, V, D = herm_pd(rng)
    G = rand_sym(rng)
    tb = Tb(G, mD)
    ev, U = np.linalg.eigh(mD)
    sq = U @ np.diag(np.sqrt(ev)) @ U.conj().T          # mD^{1/2}
    C = sq.T @ G @ sq
    fro = np.sum(abs(C) ** 2)
    worst_im = max(worst_im, abs(tb.imag) / abs(tb))
    worst_rel = max(worst_rel, abs(tb.real - fro) / fro)
print('   max |Im T_b|/|T_b| = %.2e ; max rel |Re T_b - ||C||^2| = %.2e ; min T_b > 0 by construction' % (worst_im, worst_rel))

print('C2: d/dvt Tr((M M^dag)^2) at vt = 0 equals -4 w Re T_b (O(1) synthetic scales, central differences)')
worst = 0.0
for t in range(500):
    mD, V, D = herm_pd(rng)
    G = rand_sym(rng)
    w = float(np.exp(rng.normal()) * 5)
    h = 1e-5
    fd = (tr4(big6(h, G, mD, w)) - tr4(big6(-h, G, mD, w))) / (2 * h)
    an = -4 * w * Tb(G, mD).real
    worst = max(worst, abs(fd - an) / abs(an))
print('   max rel deviation = %.2e' % worst)

print('C2b: same identity at hierarchical scales in mpmath (dps 80; w = 1.2e14, mD ~ (1e-3, 0.3, 80) GeV, G ~ O(1))')
worst = 0.0
with mp.workdps(80):
    for t in range(40):
        V = rand_unitary(rng)
        D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * rng.normal(size=3))
        mD = V.conj().T @ np.diag(D) @ V
        G = rand_sym(rng)
        w = 1.2e14
        def tr4mp(vt):
            M = mp.matrix(6, 6)
            A = big6(0.0, G, mD, w)
            for i in range(6):
                for j in range(6):
                    M[i, j] = mp.mpc(complex(A[i, j]))
            for i in range(3):
                for j in range(3):
                    M[i, j] = -mp.mpf(vt) * mp.mpc(complex(G[i, j])).conjugate()
            H = M * M.transpose_conj()
            return mp.re(sum((H * H)[k, k] for k in range(6)))
        h = mp.mpf('1e-30')
        fd = (tr4mp(h) - tr4mp(-h)) / (2 * h)
        an = -4 * w * Tb(G, mD).real
        worst = max(worst, float(abs(fd - an) / abs(an)))
print('   max rel deviation = %.2e' % worst)

print('C3: minimiser of V(vt) = c Tr((M M^dag)^2) + (M_Delta^2/2) vt^2 at fixed G vs 4 c w T_b / M_Delta^2 (mpmath)')
rows = []
with mp.workdps(80):
    for t in range(12):
        V = rand_unitary(rng)
        D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * rng.normal(size=3))
        mD = V.conj().T @ np.diag(D) @ V
        G = rand_sym(rng)
        w = 1.2e14
        c = 0.05
        MDel = 4.5e13 * float(np.exp(rng.uniform(-1.1, 1.1)))
        A0 = big6(0.0, G, mD, w)
        Gm = mp.matrix([[mp.mpc(complex(G[i, j])) for j in range(3)] for i in range(3)])
        def Vpot(vt):
            M = mp.matrix(6, 6)
            for i in range(6):
                for j in range(6):
                    M[i, j] = mp.mpc(complex(A0[i, j]))
            for i in range(3):
                for j in range(3):
                    M[i, j] = -vt * Gm[i, j].conjugate()
            H = M * M.transpose_conj()
            return c * mp.re(sum((H * H)[k, k] for k in range(6))) + mp.mpf(MDel) ** 2 / 2 * vt ** 2
        pred = 4 * c * w * Tb(G, mD).real / MDel ** 2
        # minimise the 1D function by Newton on the derivative (central differences in mpmath)
        x = mp.mpf(0)
        for it in range(30):
            h = mp.mpf('1e-22')
            d1 = (Vpot(x + h) - Vpot(x - h)) / (2 * h)
            d2 = (Vpot(x + h) - 2 * Vpot(x) + Vpot(x - h)) / h ** 2
            x = x - d1 / d2
        rows.append((pred, float(x)))
        print('   pred %+.4e  argmin %+.4e  ratio %.6f' % (pred, float(x), float(x) / pred))

print('C4: one-loop CW form with a cutoff, V = (1/32pi^2) sum_i m_i^4 (log(Lam^2/m_i^2) + 1/2) + (M_Delta^2/2) vt^2:'
      ' sign of the minimiser and the effective c')
with mp.workdps(60):
    for t in range(8):
        V = rand_unitary(rng)
        D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * rng.normal(size=3))
        mD = V.conj().T @ np.diag(D) @ V
        G = rand_sym(rng)
        w = 1.2e14
        Lam = 2.4e18
        MDel = 4.5e13
        A0 = big6(0.0, G, mD, w)
        Gm = mp.matrix([[mp.mpc(complex(G[i, j])) for j in range(3)] for i in range(3)])
        def sv(vt):
            M = mp.matrix(6, 6)
            for i in range(6):
                for j in range(6):
                    M[i, j] = mp.mpc(complex(A0[i, j]))
            for i in range(3):
                for j in range(3):
                    M[i, j] = -vt * Gm[i, j].conjugate()
            H = M * M.transpose_conj()
            E, Q = mp.eighe(H)
            return [mp.sqrt(abs(e)) for e in E]
        def Vcw(vt):
            s = 0
            for m in sv(vt):
                if m > 0:
                    s += m ** 4 * (mp.log(mp.mpf(Lam) ** 2 / m ** 2) + mp.mpf(1) / 2)
            return s / (32 * mp.pi ** 2) + mp.mpf(MDel) ** 2 / 2 * vt ** 2
        h = mp.mpf('1e-20')
        d1 = (Vcw(h) - Vcw(-h)) / (2 * h)
        d2 = (Vcw(h) - 2 * Vcw(0) + Vcw(-h)) / h ** 2
        vstar = -d1 / d2
        tb = Tb(G, mD).real
        c_eff = float(vstar) * MDel ** 2 / (4 * w * tb)
        Mh = sorted(float(m) for m in sv(0))[3:]
        c_range = [(math.log(Lam ** 2 / M ** 2) - 0.5) / (32 * math.pi ** 2) for M in Mh]
        print('   vt* %+.3e (>0: %s) ; c_eff %.4f ; per-heavy-state (log(Lam^2/M^2)-1/2)/32pi^2 in [%.4f, %.4f]'
              % (float(vstar), float(vstar) > 0, c_eff, min(c_range), max(c_range)))

print('C5: convention check with bau_common (synthetic D, V, mhat): Schur complement of [[-vt G*, mD],[mD^T, wG]] = -mhat,'
      ' and Takagi(wG) = heavy singular values of the 6x6')
worst_s, worst_M = 0.0, 0.0
for t in range(60):
    V = rand_unitary(rng)
    D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * rng.normal(size=3))
    mD = V.conj().T @ np.diag(D) @ V
    ml = 10 ** rng.uniform(-3, -1.7)
    P = B.OSC['NO']
    mh, U, m = B.mhat_batch('NO', np.array([ml]), np.array([rng.uniform(0, math.pi)]), np.array([rng.uniform(0, math.pi)]),
                            np.array([0.47]), np.array([math.radians(212)]), P, 0.77)
    sig, UZ = B.z_takagi_batch(mh, V, D)
    w = 1.2e14
    for sgn in (-1, 1):
        avt = 10 ** rng.uniform(-13, -10)
        vt = sgn * avt
        if sgn > 0 and avt > w * sig[0, 0] ** 2 / 4:
            continue
        for bits in [(0, 0, 0), (0, 1, 1), (1, 0, 1)]:
            G, ok, cm = B.g_from_takagi(sig, UZ, V[None], D, np.array([vt]), w, bits)
            if not ok[0]:
                continue
            G = G[0]
            schur = -vt * G.conj() - mD @ np.linalg.inv(w * G) @ mD.T
            dev = np.max(abs(schur + mh[0])) / np.max(abs(mh[0]))
            worst_s = max(worst_s, dev)
            Mb, mDp, UM = B.heavy_basis_batch(G[None], mD[None], w)
            s6 = np.linalg.svd(big6(vt, G, mD, w), compute_uv=False)
            heavy6 = np.sort(s6)[3:]
            worst_M = max(worst_M, np.max(abs(heavy6 - Mb[0]) / Mb[0]))
print('   max rel |Schur + mhat| = %.2e ; max rel |heavy singular values - Takagi(wG)| = %.2e' % (worst_s, worst_M))

print('C6: identity T_b = sum_jk D_j^2 D_k^2 |Y_jk|^2 with G = V^T D^1/2 Y D^1/2 V, and sign classes S_u != +1')
worst = 0.0
neg = 0
for t in range(2000):
    V = rand_unitary(rng)
    D = np.exp(rng.normal(size=3))
    Y = rand_sym(rng)
    Dh = np.sqrt(D)
    G = V.T @ (np.outer(Dh, Dh) * Y) @ V
    mD = V.conj().T @ np.diag(D) @ V
    lhs = Tb(G, mD).real
    rhs = float(np.sum(np.outer(D ** 2, D ** 2) * abs(Y) ** 2))
    worst = max(worst, abs(lhs - rhs) / rhs)
    S = np.diag([1.0, 1.0, -1.0])
    mDs = V.conj().T @ np.diag(D) @ S @ V
    if Tb(G, mDs).real < 0:
        neg += 1
print('   max rel deviation = %.2e ; with S_u = diag(1,1,-1): T_b < 0 in %d of 2000 random draws' % (worst, neg))
