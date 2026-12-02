"""Dev unit test (not a DIP run): T0 machinery at the K8 scoping settings and the primary point, Casas-Ibarra (B6(a),
K5-type).  Writes nothing outside this folder."""
import sys, pathlib, time, math
SCRIPTS = pathlib.Path(__file__).resolve().parents[3] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import dip_common as C  # noqa: E402
import numpy as np  # noqa: E402

t00 = time.time()
pt = C.sm_point()
MD1, mD = C.t0_dirac(pt, np.eye(3))
MDc, _ = C.t0_dirac(pt, C.ckm())
print('m_t(m_R) = %.4f GeV ; M_D diag = %s (edit_numbers: 5.34035620e-04 2.60289802e-01 7.98231932e+01)' % (pt['yt'] * C.V_EW / C.SQ2, mD))
# K8 scoping setting
wk8 = C.SQ2 * 4.5180e13 / 0.540761
S = C.T0Setting('NO', MD1, 1.0, 1.0 * wk8, label='K8 scoping')
r = C.t0_mmin(S, log=print)
print('K8 refined m_1,min = %.5e eV = %.4f x 3.69e-3 (window [0.97, 1.00]; reference 3.660e-3, 0.992)' % (r['m_min'], r['m_min'] / 3.69e-3))
t0 = time.time()
k, gv = C.t0_first_accepted_index(S)
print('K8 first accepted grid index %s: m = %.5e eV = %.4f x 3.69e-3 (window [1.00, 1.03]; reference k = 285, 1.010) ; '
      '%d evaluations [%.0f s]' % (k, C.T0_GRID[k], C.T0_GRID[k] / 3.69e-3, len(gv), time.time() - t0))
print('   g at k-1, k: %.5f %.5f (exp(g) = min sigma/cap; referee: 1.030566, 0.948112)' % (math.exp(S.g(C.T0_GRID[k - 1])), math.exp(S.g(C.T0_GRID[k]))))
# primary point
w = C.carrier_w(pt['mR'], pt['gR'])
cap = 1.5882 * w
Sp = C.T0Setting('NO', MDc, pt['eta_MZ'], cap, label='primary (drafting f_max 1.5882)')
rp = C.t0_mmin(Sp, log=print)
print('primary NO m_1,min = %.5e eV (drafting 2.864e-3) ; Sigma = %.5f (0.06219)' % (rp['m_min'], rp['Sigma_at_m_min']))
# a reduced full-grid run to exercise the accepted-set collector (45 x 45 phases, 1 polish): expectations only
Sg = C.T0Setting('NO', MDc, pt['eta_MZ'], cap, ngrid=45, npol=1, label='reduced grid (test only)')
gr = C.t0_full_grid(Sg, log=print)
print('reduced-grid accepted set:', gr['accepted_set'] | {'accepted_ml': '%d values' % len(gr['accepted_set']['accepted_ml'])})
rg = C.t0_mmin(Sg, grid_result=gr, log=print)
print('reduced-grid bracketed m_min = %.5e' % rg['m_min'])
# empty and <1e-6 failure modes
Se = C.T0Setting('NO', MDc, pt['eta_MZ'], 1e5, label='tiny cap (expect empty)')
print('tiny cap:', C.t0_mmin(Se)['status'])
Sl = C.T0Setting('NO', MDc, pt['eta_MZ'], 1e30, label='huge cap (expect <1e-6)')
print('huge cap:', C.t0_mmin(Sl)['status'])
# Casas-Ibarra
worst = 0.0
for order in ('NO', 'IO'):
    for ml in (0.0, 1e-4, 1e-3, 1e-2, 3e-2, 0.1):
        for a21 in (0.0, 1.3):
            b = C.b6a_point(order, ml, a21, 2.1, cap, pt['eta_MZ'], w)
            worst = max(worst, b['round_trip'])
            if not b['ok']:
                print('B6(a) FAIL', order, ml, b)
print('B6(a) worst round trip %.2e ; s at NO 0.1 eV: %.4f' % (worst, C.b6a_point('NO', 0.1, 0, 0, cap, pt['eta_MZ'], w)['s']))
rng = np.random.default_rng(11)
wr = 0.0
for _ in range(10):
    order = ('NO', 'IO')[rng.integers(2)]
    ml = 10 ** rng.uniform(-4, -1)
    U = C.u_pmns(order, None, *rng.uniform(0, 2 * math.pi, 2))
    m = C.light_masses(order, ml) * 1e-9
    M = 10 ** rng.uniform(8, 14, 3)
    R = C.random_complex_orthogonal(rng, 0.3)
    Y = C.casas_ibarra(U, m, M, R)
    tgt = U.conj() @ np.diag(m) @ U.conj().T
    wr = max(wr, np.linalg.norm(C.seesaw_light(Y, np.diag(M)) - tgt) / np.linalg.norm(tgt))
print('K5-type random round trip worst %.2e (R R^T - 1 = %.1e)' % (wr, np.linalg.norm(R @ R.T - np.eye(3))))
H = C.haar_unitary(np.random.default_rng(C.SEED_T0_HAAR))
print('Haar unitary check %.1e' % np.linalg.norm(H @ H.conj().T - np.eye(3)))
print('3-sigma U points:', [lab for lab, _ in C.osc_3sigma_extremes()])
print('mbb extremes NO m1=0: %s ; IO m3=0 floor: %.5f eV (18.2 meV)' % (C.mbb_extremes('NO', 0.0), C.mbb_extremes('IO', 0.0)[0]))
print('done in %.0f s' % (time.time() - t00))
