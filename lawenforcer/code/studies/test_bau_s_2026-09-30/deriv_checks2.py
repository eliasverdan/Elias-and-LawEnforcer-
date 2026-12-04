"""Derivation-stage checks, part 2 (Test BAU-S draft): C4 redone at adequate precision, C5 with the alternative
mapping as a discrimination check.  Synthetic inputs only (no T0 quantity)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, math, pathlib
SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCRIPTS))
import bau_common as B
np = B.np
mp = B.mp
rng = np.random.default_rng(20260930002)


def rand_unitary(r):
    X = r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))
    Q, R = np.linalg.qr(X)
    return Q @ np.diag(np.diag(R) / abs(np.diag(R)))


def rand_sym(r, scale=1.0):
    X = r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))
    return scale * (X + X.T) / 2


def Tb(G, mD):
    return np.trace(G.conj() @ mD.conj() @ G @ mD.conj().T)


print('C4 (redone): leading-log CW V = (1/32pi^2) sum_i m_i^4 (log(Lam^2/m_i^2) + 1/2) + (M_Delta^2/2) vt^2 at fixed G;'
      ' dps 160, central difference with h = 1e-12 GeV')
with mp.workdps(160):
    for t in range(10):
        V = rand_unitary(rng)
        D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * rng.normal(size=3))
        mD = V.conj().T @ np.diag(D) @ V
        G = rand_sym(rng)
        w = 1.2e14
        Lam = [1.35e15, 2.4e18][t % 2]
        MDel = 4.5e13
        A = np.block([[np.zeros((3, 3)), mD], [mD.T, w * G]])
        Am = mp.matrix([[mp.mpc(complex(A[i, j])) for j in range(6)] for i in range(6)])
        Gc = mp.matrix([[mp.mpc(complex(G[i, j])).conjugate() for j in range(3)] for i in range(3)])

        def masses(vt):
            M = Am.copy()
            for i in range(3):
                for j in range(3):
                    M[i, j] = -vt * Gc[i, j]
            H = M * M.transpose_conj()
            E = mp.eighe(H)[0]
            return [mp.sqrt(abs(e)) for e in E]

        def Vcw(vt):
            s = mp.mpf(0)
            for m in masses(vt):
                if m > 0:
                    s += m ** 4 * (mp.log(mp.mpf(Lam) ** 2 / m ** 2) + mp.mpf(1) / 2)
            return s / (32 * mp.pi ** 2)

        h = mp.mpf('1e-12')
        d1 = (Vcw(h) - Vcw(-h)) / (2 * h)             # linear coefficient (tadpole)
        vstar = -d1 / mp.mpf(MDel) ** 2                # minimiser of d1 vt + M^2 vt^2 / 2 (the Tr part's curvature
        tb = Tb(G, mD).real                            # is negligible against M_Delta^2 at these scales)
        c_eff = float(vstar) * MDel ** 2 / (4 * w * tb)
        Mh = sorted(float(m) for m in masses(0))[3:]
        ci = [math.log(Lam ** 2 / M ** 2) / (32 * math.pi ** 2) for M in Mh]
        print('   Lam %.2e : vt* %+.4e (>0: %s) ; c_eff %.5f ; per-heavy-state log(Lam^2/M_i^2)/32pi^2 in [%.5f, %.5f]'
              ' (M = %.2e, %.2e, %.2e)' % (Lam, float(vstar), float(vstar) > 0, c_eff, min(ci), max(ci), *Mh))

print('C5 (sharpened): mapping m_L = -vt G* against the alternative m_L = +vt G*, on draws where type II is sizable')
rows = []
for t in range(400):
    V = rand_unitary(rng)
    D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * rng.normal(size=3))
    mD = V.conj().T @ np.diag(D) @ V
    ml = 10 ** rng.uniform(-3, -1.7)
    mh, U, m = B.mhat_batch('NO', np.array([ml]), np.array([rng.uniform(0, math.pi)]),
                            np.array([rng.uniform(0, math.pi)]), np.array([0.47]), np.array([math.radians(212)]),
                            B.OSC['NO'], 0.77)
    sig, UZ = B.z_takagi_batch(mh, V, D)
    w = 1.2e14
    sgn = 1 if t % 2 else -1
    avt = 10 ** rng.uniform(-11.5, -9.5)
    vt = sgn * avt
    if sgn > 0 and avt > w * sig[0, 0] ** 2 / 4:
        continue
    bits = [(0, 0, 0), (1, 1, 1), (0, 1, 0), (1, 0, 1)][t % 4]
    G, ok, cm = B.g_from_takagi(sig, UZ, V[None], D, np.array([vt]), w, bits)
    if not ok[0]:
        continue
    G = G[0]
    typeI = mD @ np.linalg.inv(w * G) @ mD.T
    share = np.linalg.norm(vt * G) / np.linalg.norm(mh[0])
    if share < 0.1:
        continue
    good = np.max(abs(-vt * G.conj() - typeI + mh[0])) / np.max(abs(mh[0]))
    alt = np.max(abs(+vt * G.conj() - typeI + mh[0])) / np.max(abs(mh[0]))
    rows.append((share, good, alt))
rows = np.array(rows)
print('   draws with type-II share >= 0.1: %d ; max rel dev (-vt G*) = %.2e ; min rel dev (+vt G*) = %.2e'
      % (len(rows), rows[:, 1].max(), rows[:, 2].min()))
