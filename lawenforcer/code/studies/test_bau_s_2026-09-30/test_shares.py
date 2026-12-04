"""Quick pre-freeze test of bau_sign_common.shares_mp / size_record against the C4 finite-difference route
(synthetic inputs only)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, math, time, pathlib
SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCRIPTS))
import bau_sign_common as S
B = S.B
np = B.np
mp = B.mp
rng = np.random.default_rng(424242)


def rand_unitary(r):
    X = r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))
    Q, R = np.linalg.qr(X)
    return Q @ np.diag(np.diag(R) / abs(np.diag(R)))


def rand_sym(r):
    X = r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))
    return (X + X.T) / 2


for t in range(4):
    V = rand_unitary(rng)
    D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * rng.normal(size=3))
    G = rand_sym(rng)
    w = B.IN['w']
    mD = S.dirac(V, D)
    t0 = time.time()
    rec = S.size_record(3e-11, G, V, D)
    t1 = time.time()
    # FD route at Lambda_beta = LAMBDA_U and MBAR_PL
    out = []
    for Lam in (S.LAMBDA_U, S.MBAR_PL):
        with mp.workdps(160):
            A = np.block([[np.zeros((3, 3)), mD], [mD.T, w * G]])
            Am = mp.matrix([[mp.mpc(complex(A[i, j])) for j in range(6)] for i in range(6)])
            Gc = mp.matrix([[mp.mpc(complex(G[i, j])).conjugate() for j in range(3)] for i in range(3)])

            def Vcw(vt):
                M = Am.copy()
                for i in range(3):
                    for j in range(3):
                        M[i, j] = -vt * Gc[i, j]
                H = M * M.transpose_conj()
                E = mp.eighe(H)[0]
                s = mp.mpf(0)
                for e in E:
                    lam = abs(mp.re(e))
                    if lam > 0:
                        s += lam ** 2 * (mp.log(mp.mpf(Lam) ** 2 / lam) + mp.mpf(1) / 2)
                return s / (32 * mp.pi ** 2)
            h = mp.mpf('1e-12')
            d1 = (Vcw(h) - Vcw(-h)) / (2 * h)
            cfd = float(-d1 / (4 * w * rec['T_b']))
        out.append(cfd)
    print('draw %d: T_b %.4e (trace %.4e) resp_check %.10f L_s %.4f | c_eff(Lambda) %.6f vs FD %.6f | c_eff(MPl) %.6f vs FD %.6f'
          ' | ci_Lambda %s | window %.2e..%.2e | %.2f s'
          % (t, rec['T_b'], rec['T_b_trace'], rec['resp_check'], rec['L_s'], rec['c_eff_Lambda'], out[0],
             rec['c_eff_MPl'], out[1], ['%.4f' % c for c in rec['ci_Lambda']], rec['vt_window'][0], rec['vt_window'][1],
             t1 - t0))
