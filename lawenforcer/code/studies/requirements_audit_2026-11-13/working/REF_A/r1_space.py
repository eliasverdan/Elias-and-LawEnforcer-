"""r1_space.py -- referee check 1: rebuild the fluctuation spans V1, V2 with the record's definitions in this file's
own conventions; compare the Dirac part of V2 with REPORT_A's analytic V; test closure under re-fluctuation (a third
round with D' = D + X, X in V2, and second-order terms with A in V2 instead of V1).
Data: T0, r = 0.3, one generic Y_nu, Y_nu = 0 (r_data); D5 Majorana block w (z z^T) (x) F, F = diag(0.01, 0.1, 1)."""
import sys, time, json, pathlib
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

# sanity: J^2, J D = D J, D gamma = -gamma D, [a, J b J^-1] = 0 (order zero)
Yu, Yd, Ye = Dt.base_yukawas()
K0 = L.K_SM(Yu, Yd, 0.3 * Yu, Ye)
D = L.operator(K=K0 / np.linalg.norm(K0), MR=0.5 * MRvac)
out['sanity'] = dict(JD_minus_DJ=float(np.max(np.abs(L.Jc(D) - D))),
                     Dgamma_plus_gammaD=float(np.max(np.abs(D * L.GAMMA[None, :] + L.GAMMA[:, None] * D))),
                     order_zero=float(max(np.max(np.abs(a @ jb - jb @ a)) for a in A[::5] for jb in JA[::5])),
                     alg_even=float(max(np.max(np.abs(a * L.GAMMA[None, :] - L.GAMMA[:, None] * a)) for a in A)))
print('sanity', out['sanity'], flush=True)


def spans(D, rng, n2=2500, A1ops=None):
    X1 = []
    for b in A:
        Db = D @ b - b @ D
        X1.append(L.coords(np.array([L.Smap(a @ Db) for a in A])))
    X1 = np.vstack(X1)
    Q1, r1, gap1 = L.rowspace(X1)
    V1ops = np.array([L.from_coords(Q1[:, i]) for i in range(r1)])
    src = V1ops if A1ops is None else A1ops
    S2 = []
    for _ in range(n2):
        Aop = np.tensordot(rng.standard_normal(len(src)), src, axes=1)
        ja = JA[rng.integers(len(JA))]
        jb = JA[rng.integers(len(JA))]
        S2.append(L.coords(L.Smap(ja @ (Aop @ jb - jb @ Aop))))
    X2 = np.vstack([X1, np.array(S2)])
    Q2, r2, gap2 = L.rowspace(X2)
    return Q1, r1, gap1, Q2, r2, gap2


rng = np.random.default_rng(5150)
for tname, Ynu in Dt.textures():
    if tname not in ('T0', 'r=0.3', 'generic#1', 'Ynu=0'):
        continue
    s = 1 / np.linalg.norm(Yu)
    K0 = L.K_SM(s * Yu, s * Yd, s * Ynu, s * Ye)
    D = L.operator(K=K0, MR=0.5 * MRvac)
    Q1, r1, g1, Q2, r2, g2 = spans(D, rng)
    nk = 2 * 576
    QD, rD, gD = L.rowspace(Q2[:nk, :].T)
    QM, rM, gM = L.rowspace(Q2[nk:, :].T)
    Ka = L.analytic_V(s * Yu, s * Yd, s * Ynu, s * Ye)
    Qa, ra, ga = L.rowspace(2 * L.rv(Ka))
    # direct-sum check: V2 contains its Dirac projection
    pad = np.vstack([QD, np.zeros((Q2.shape[0] - nk, QD.shape[1]))])
    res_ds = float(np.max(np.linalg.norm(pad - Q2 @ (Q2.T @ pad), axis=0)))
    # re-fluctuation: D' = D + X, X random in V2; V1(D'), V2(D') with A in V1(D'); and second-order with A in V2(D)
    V2ops = np.array([L.from_coords(Q2[:, i]) for i in range(r2)])
    X = np.tensordot(rng.standard_normal(r2) * 0.3, V2ops, axes=1)
    _, r1p, _, Q2p, r2p, g2p = spans(D + X, rng, n2=1500)
    _, _, _, Q2q, r2q, g2q = spans(D, rng, n2=1500, A1ops=V2ops)
    big = np.hstack([Q2, Q2p, Q2q])
    Qb, rb, gb = L.rowspace(big.T)
    out[tname] = dict(rank_V1=r1, gap_V1=g1, rank_V2=r2, gap_V2=g2, rank_dirac=rD, rank_majorana=rM,
                      rank_analytic=ra, sine_analytic_in_dirac=L.sine(QD, Qa), sine_dirac_in_analytic=L.sine(Qa, QD),
                      V2_contains_dirac_projection=res_ds,
                      refluct_rank_V1=r1p, refluct_rank_V2=r2p, secondorder_with_A_in_V2_rank=r2q,
                      rank_union_all=rb, union_gap=gb)
    print(tname, out[tname], '%.0f s' % (time.time() - t0), flush=True)
(HERE / 'r1_space.json').write_text(json.dumps(out, indent=1, default=str), encoding='utf-8')
print('DONE %.0f s' % (time.time() - t0))
