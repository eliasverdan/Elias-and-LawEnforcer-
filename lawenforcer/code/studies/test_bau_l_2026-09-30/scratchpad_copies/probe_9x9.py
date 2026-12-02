_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, pathlib, math
sys.path.insert(0, str(_REPO / "code/scripts"))
import bau_common as B
np, mp = B.np, B.mp
rng = np.random.default_rng(1)


def mpm(A):
    return mp.matrix([[mp.mpc(complex(A[i][j])) for j in range(A.shape[1])] for i in range(A.shape[0])])


def sv_mp(M, dps=80):
    with mp.workdps(dps):
        Mm = mpm(M)
        E = mp.eighe(Mm * Mm.transpose_conj())[0]
        return sorted(float(mp.sqrt(abs(mp.re(e)))) for e in E)


w, wL = 1.0, 1e-3
eps = wL / w
for t in range(6):
    y = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    X = rng.standard_normal((3, 3))
    MS = 10.0 * (X + X.T) / 2 + 30.0 * np.eye(3)
    mDW = (lambda A: (A + A.conj().T) / 2)(1e-4 * (rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))))
    a = y.conj() * wL
    b = y * w
    M9 = np.block([[np.zeros((3, 3)), mDW, a], [mDW.T, np.zeros((3, 3)), b], [a.T, b.T, MS]])
    s9 = sv_mp(M9)
    MSi = np.linalg.inv(MS)
    A = -y @ MSi @ y.T
    eff = np.block([[np.zeros((3, 3)), mDW], [mDW.T, np.zeros((3, 3))]]) - np.vstack([a, b]) @ MSi @ np.hstack([a.T, b.T])
    s6 = sv_mp(eff)
    light = eff[:3, :3] - eff[:3, 3:] @ np.linalg.inv(eff[3:, 3:]) @ eff[:3, 3:].T
    sl = sorted(np.linalg.svd(light, compute_uv=False))
    print('9x9 light', ['%.4e' % x for x in s9[:3]], ' 9x9 next', ['%.3e' % x for x in s9[3:6]])
    print('6x6 light', ['%.4e' % x for x in s6[:3]], ' formula', ['%.4e' % x for x in sl])
    print('  |A| svals', ['%.3e' % x for x in sorted(np.linalg.svd(A, compute_uv=False))], ' |M_Lc| max', '%.2e' % np.max(abs(eff[:3, 3:])))
