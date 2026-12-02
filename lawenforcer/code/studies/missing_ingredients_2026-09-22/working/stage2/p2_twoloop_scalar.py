"""P2 T4c (partial): pure-scalar two-loop contribution to the quartic beta function on the cone at Lambda.
beta^(2)_abcd = -2 sum_{3 pairings} lambda_abef lambda_cegh lambda_dfgh + sum_legs gamma^(2) lambda,
gamma^(2)_ab = (1/12) lambda_acde lambda_bcde   (V = lambda_abcd q^4/24).
Validated on O(N): beta = (N+8)/3 lambda^2 - (3N+14)/3 lambda^3 (units 16pi^2 per loop), N = 1, 2, 4.
Only q-contracted quantities are computed. Gauge and Yukawa two-loop terms are NOT included."""
import sys, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
from p2_common import *
def contractions(lam, q):
    n = lam.shape[0]
    B = np.tensordot(lam, q, axes=([0], [0]))          # B_egh = lambda_cegh q_c   (n,n,n)
    A = np.tensordot(B, q, axes=([0], [0]))            # A_gh = lambda(q,q,g,h)
    Bm = B.reshape(n, n*n)
    T = float(np.sum(A*(Bm@Bm.T)))                     # sum_ef A_ef sum_gh B_egh B_fgh
    one = 3*float(np.sum(A*A))                         # one-loop scalar: three channels of lambda lambda, contracted
    L2 = lam.reshape(n, n**3); gam2 = (L2@L2.T)/12      # gamma^(2)_ab
    legs = 4*float((gam2@q)@(A@q))                     # 4 lambda(gamma q, q, q, q)
    return one, -6*T + legs, T, legs
out = {}
for N in (1, 2, 4):
    lamv = 0.7; d = np.eye(N)
    lamN = (lamv/3)*(np.einsum('ab,cd->abcd', d, d) + np.einsum('ac,bd->abcd', d, d) + np.einsum('ad,bc->abcd', d, d))
    q = np.random.default_rng(N).normal(size=N); qq = float(q@q)**2
    one, two, T, legs = contractions(lamN, q)
    out['O(%d) one-loop engine vs (N+8)/3 l^2' % N] = [one/qq, (N+8)/3*lamv**2]
    out['O(%d) two-loop engine vs -(3N+14)/3 l^3' % N] = [two/qq, -(3*N+14)/3*lamv**3]
    assert abs(one/qq - (N+8)/3*lamv**2) < 1e-10 and abs(two/qq - (-(3*N+14)/3*lamv**3)) < 1e-10
G0SQ = 0.28; g0 = np.sqrt(G0SQ)
Y0 = build_Y_PS(g0/np.sqrt(2), np.sqrt(8)*g0, True, False)
eng = Engine(ps_theta, ps_tauF, ps_grp, 3, 3, [4, 2, 2])
lam0 = Engine.three_channels(eng.fermion_tensor(Y0))/G0SQ
vals1, vals2, valsT = [], [], []
for x, yv in pts:
    q = cone_coords(x, yv); one, two, T, legs = contractions(lam0, q)
    vals1.append(one/24); vals2.append(two/24); valsT.append(quartic_value(lam0, q))
c_tree, _ = cone_fit_values(np.array(valsT)); c1, r1 = cone_fit_values(np.array(vals1)); c2, r2 = cone_fit_values(np.array(vals2))
out['tree cone (alpha, eta, kappa)'] = [float(v) for v in c_tree]
out['16pi^2 x one-loop scalar-loop d(alpha,eta,kappa)/dt (cf. p2_t1_t2 scal piece 241.47,-842.96,842.96)'] = [float(v) for v in c1] + [r1]
out['(16pi^2)^2 x two-loop pure-scalar d(alpha,eta,kappa)/dt'] = [float(v) for v in c2] + [r2]
al, et = c_tree[0], c_tree[1]
d1 = float((c1[1] - (et/al)*c1[0])/al); d2 = float((c2[1] - (et/al)*c2[0])/al)
out['d(eta/alpha)/dt: one-loop scalar piece x 16pi^2'] = d1
out['d(eta/alpha)/dt: two-loop pure-scalar x (16pi^2)^2'] = d2
out['ratio two-loop pure scalar / one-loop TOTAL (57.19/16pi^2), per e-fold'] = d2/PI16/57.19
out['ratio two-loop pure scalar alpha-rate / one-loop scalar alpha-rate'] = float(c2[0]/PI16/c1[0])
for k, v in out.items(): print(k, '=', v)
(HERE/'p2_twoloop_scalar.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
