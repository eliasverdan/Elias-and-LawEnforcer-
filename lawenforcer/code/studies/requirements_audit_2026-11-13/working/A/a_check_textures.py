"""a_check_textures.py -- check that the analytic V (a_lib.analytic_V) equals the Dirac part of the numerically built
V2 (record definitions, my builder validated in a_controls C1) on the ACTUAL data of a_run.py for the special textures
(T0, r = 0.3, Y_nu = 0) and one generic draw, with the D5 Majorana block w F (F = seesaw diag(0.01, 0.1, 1))."""
import sys
sys.dont_write_bytecode = True
import pathlib, json
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import a_lib as L

src = (HERE / 'a_run.py').read_text(encoding='utf-8')
defs = src.split('# ===================================================================================== M2 checks')[0]
ns = {'__file__': str(HERE / 'a_run.py'), '__name__': 'a_run_defs'}
exec(compile(defs, 'a_run_defs', 'exec'), ns)
Yu0, Yd0, Ye0 = ns['Yu0'], ns['Yd0'], ns['Ye0']
F = np.diag([0.01, 0.1, 1.0]).astype(complex)
g3 = L.Geom(3)
z = np.kron(np.eye(4)[3], np.eye(2)[0])
rng = np.random.default_rng(99)
out = {}
for tname, Ynu in ns['TEX']:
    if tname not in ('T0 (Y_nu = Y_u)', 'r = 0.3', 'Y_nu = 0', 'Y_nu random ~ Y_e #1'):
        continue
    # scale the Yukawas up so that the Dirac and Majorana blocks are comparable (spans do not depend on the scale)
    s = 1.0 / np.linalg.norm(Yu0)
    K0 = L.K_of(s * Yu0, s * Yd0, s * Ynu, s * Ye0)
    D = g3.operator(K=K0, MR=0.5 * np.kron(np.outer(z, z), F))
    X1 = L.odd_coords_hs(g3, g3.v1_generators(D))
    Q1, s1, r1 = L.orth_rows(X1)
    nk = 24 * 24
    V1ops = []
    for col in Q1.T:
        Kc = (col[:nk] + 1j * col[nk:2 * nk]).reshape(24, 24) / 2.0
        MRc = (col[2 * nk:3 * nk] + 1j * col[3 * nk:4 * nk]).reshape(24, 24) / L.SQ2
        MLc = (col[4 * nk:5 * nk] + 1j * col[5 * nk:6 * nk]).reshape(24, 24) / L.SQ2
        X = g3.operator(K=Kc, MR=MRc)
        X[g3.sl['aL'], g3.sl['pL']] += MLc
        X[g3.sl['pL'], g3.sl['aL']] += MLc.conj().T
        V1ops.append(X)
    V1ops = np.array(V1ops)
    S2 = g3.v2_samples(V1ops, 2500, rng)
    X2 = np.vstack([X1, L.odd_coords_hs(g3, S2)])
    Q2, s2, r2 = L.orth_rows(X2)
    QD, _, rD = L.orth_rows(Q2[:2 * nk, :].T)
    QM, _, rM = L.orth_rows(Q2[2 * nk:, :].T)
    Ka, _ = L.analytic_V(s * Yu0, s * Yd0, s * Ynu, s * Ye0)
    Qa, _, ra = L.orth_rows(L.rvec(Ka))
    out[tname] = dict(rank_V1=r1, rank_V2=r2, rank_dirac=rD, rank_majorana=rM, rank_analytic=ra,
                      sine_analytic_vs_dirac=[L.principal_sine(QD, Qa), L.principal_sine(Qa, QD)],
                      gap_V2=float(s2[r2 - 1] / s2[r2]) if r2 < len(s2) else None)
    print(tname, out[tname], flush=True)
(HERE / 'a_check_textures.json').write_text(json.dumps(out, indent=1, default=str), encoding='utf-8')
print('DONE')
