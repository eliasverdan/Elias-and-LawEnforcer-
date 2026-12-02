"""r5_misc.py -- referee side checks.
 (a) Dirac-Majorana separation at the D5 vacuum: the Hessian cross block between V2's Majorana directions and its
     Dirac directions (exact density, Daleckii-Krein), generic#1 texture;
 (b) non-Hermitian Yukawas (REPORT_A sec. 7 claims the structure of V holds for them, [I]): V2 rebuilt numerically for
     a random non-Hermitian (Y_u, Y_d, Y_nu, Y_e) and compared with the analytic V; colour-singlet box-null dimension."""
import sys, time, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import r_lib as L
import r_data as Dt

t0 = time.time()
out = {}
A = L.alg_basis()
JA = np.array([L.Jc(a) for a in A])
F = np.diag([0.01, 0.1, 1.0]).astype(complex)
MRvac = np.zeros((24, 24), complex)
for f in range(3):
    for g in range(3):
        MRvac[L.kidx(f, 3, 0), L.kidx(g, 3, 0)] = F[f, g]


def spans(D, rng, n2=2500):
    X1 = []
    for b in A:
        Db = D @ b - b @ D
        X1.append(L.coords(np.array([L.Smap(a @ Db) for a in A])))
    X1 = np.vstack(X1)
    Q1, r1, _ = L.rowspace(X1)
    V1ops = np.array([L.from_coords(Q1[:, i]) for i in range(r1)])
    S2 = []
    for _ in range(n2):
        Aop = np.tensordot(rng.standard_normal(r1), V1ops, axes=1)
        ja = JA[rng.integers(len(JA))]
        jb = JA[rng.integers(len(JA))]
        S2.append(L.coords(L.Smap(ja @ (Aop @ jb - jb @ Aop))))
    Q2, r2, g2 = L.rowspace(np.vstack([X1, np.array(S2)]))
    return Q2, r2, g2


rng = np.random.default_rng(2718)
# (a)
Yu, Yd, Ye = Dt.base_yukawas()
Ynu = dict(Dt.textures())['generic#1']
s = 1 / np.linalg.norm(Yu)
D = L.operator(K=L.K_SM(s * Yu, s * Yd, s * Ynu, s * Ye), MR=0.5 * MRvac)
Q2, r2, g2 = spans(D, rng)
nk = 2 * 576
QD, rD, _ = L.rowspace(Q2[:nk, :].T)
QM, rM, _ = L.rowspace(Q2[nk:, :].T)
Dops = []
for i in range(rD):
    v = np.zeros(Q2.shape[0]); v[:nk] = QD[:, i]
    Dops.append(L.from_coords(v))
Mops = []
for i in range(rM):
    v = np.zeros(Q2.shape[0]); v[nk:] = QM[:, i]
    Mops.append(L.from_coords(v))
Dops, Mops = np.array(Dops), np.array(Mops)
DM = L.operator(MR=0.1 * MRvac)
H = L.hessian_form(DM, np.concatenate([Dops, Mops]))
cross = H[:rD, rD:]
out['a'] = dict(rank_V2=r2, rank_dirac=rD, rank_majorana=rM, max_cross=float(np.max(np.abs(cross))),
                max_dirac_block=float(np.max(np.abs(H[:rD, :rD]))), max_majorana_block=float(np.max(np.abs(H[rD:, rD:]))))
print('(a)', out['a'], '%.0f s' % (time.time() - t0), flush=True)

# (b) non-Hermitian Yukawas
rngY = np.random.default_rng(99)
cm = lambda: rngY.standard_normal((3, 3)) + 1j * rngY.standard_normal((3, 3))
Ys = [cm() for _ in range(4)]
Ys = [Y / np.linalg.norm(Y) for Y in Ys]
Ys[0] = Ys[0] * 1.0; Ys[1] *= 0.3; Ys[2] *= 0.2; Ys[3] *= 0.1
D = L.operator(K=L.K_SM(*Ys), MR=0.5 * MRvac)
Q2, r2, g2 = spans(D, rng)
QD, rD, _ = L.rowspace(Q2[:nk, :].T)
Ka = L.analytic_V(*Ys)
Qa, ra, _ = L.rowspace(2 * L.rv(Ka))
out['b'] = dict(rank_V2=r2, gap=g2, rank_dirac=rD, rank_analytic=ra, sine_analytic_in_dirac=L.sine(QD, Qa),
                sine_dirac_in_analytic=L.sine(Qa, QD))
print('(b)', out['b'], '%.0f s' % (time.time() - t0), flush=True)
(HERE / 'r5_misc.json').write_text(json.dumps(out, indent=1, default=str), encoding='utf-8')
print('DONE %.0f s' % (time.time() - t0))
