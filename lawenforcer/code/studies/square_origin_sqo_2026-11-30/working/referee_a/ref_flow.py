"""Referee A, items 3 and 6, low-noise version (offline; reads the dump of ref_dump.py).
The PQ-charged invariants average to zero over the Phi sphere (the average contains the PQ phase), so the exact
projection of a quartic on the norms is the projection of its NEUTRAL components. ref_proj.py projected the full
vectors and carried the charged part as noise; here the charged entries are dropped before the fit.
(1) check: the charged part of H_b's boundary projects to zero within its noise;
(2) the rate table again (P5, neutral components), with bootstrap errors;
(3) the integrated flow from H_b (the flow itself is the full one, charged part included);
(4) the flow down to m_R.
py -3.11 -B ref_flow.py <dump.npz> > ref_flow_output.txt"""
import sys, math, json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

Z = np.load(sys.argv[1], allow_pickle=False)
meta = json.loads(str(Z['meta']))
K = int(Z['K']); K16 = 16 * math.pi ** 2
G2 = Z['G2']; Tarr = Z['Tarr']; Ti1 = Z['Ti1']; Ti2 = Z['Ti2']; Farr = Z['Farr']; Fidx = Z['Fidx']
Y2m = Z['Y2m']; C2m = Z['C2m']; deg = Z['deg']; ns = int(Z['ns'])
c0 = Z['c0']; CHG = Z['CHG']; tb = float(Z['tb']); vsp = CubicSpline(Z['tg'], Z['vg']); v0 = vsp(tb)
rng = np.random.default_rng(78)


def beta(c, v, parts=False):
    g2 = v[:3] ** 2; Y = v[3:3 + 3 * ns].reshape(3, ns)
    sc = 0.5 * ((G2 @ c).reshape(K, K) @ c)
    ga = (1.5 * g2[Ti1] * g2[Ti2]) @ Tarr
    yu = -(np.prod(Y[:, Fidx], axis=2).sum(axis=0) @ Farr)
    wg = (deg @ (-3.0 * (C2m @ g2))) * c
    wy = (deg @ (Y2m @ (Y ** 2).sum(axis=0))) * c
    if parts:
        return dict(scalar=sc / K16, gauge_g4=ga / K16, yukawa_y4=yu / K16, wavefn=(wg + wy) / K16,
                    total=(sc + ga + yu + wg + wy) / K16, scalar_g4_y4=(sc + ga + yu) / K16)
    return (sc + ga + yu + wg + wy) / K16


dR, dL, dX = int(Z['mR'].sum()), int(Z['mL'].sum()), int(Z['mX'].sum()); NA = dR + dL + dX
dA = np.array([dR, dL, dX], float); E1 = dA / NA
E2 = np.outer(dA, dA) / (NA * (NA + 2.0)); E2[np.diag_indices(3)] = dA * (dA + 2.0) / (NA * (NA + 2.0))
PAIRS = [(i, j) for i in range(5) for j in range(i, 5)]
n5 = Z['n5']; VAL5 = Z['VAL5']
X15 = np.stack([n5[:, i] * n5[:, j] for (i, j) in PAIRS], axis=1)


def reduce15(a):
    A = dict(zip(PAIRS, a))
    lA = 4 * sum(A[(i, j)] * E2[i, j] for (i, j) in PAIRS if j <= 2)
    return np.array([lA, 4 * A[(3, 3)], 4 * A[(4, 4)], 2 * sum(A[(i, 3)] * E1[i] for i in range(3)),
                     2 * sum(A[(i, 4)] * E1[i] for i in range(3)), 2 * A[(3, 4)]])


def proj(cvec, nboot=60, neutral=True):
    cv = cvec.copy()
    if neutral:
        cv[CHG] = 0.0
    y = VAL5 @ cv
    a, *_ = np.linalg.lstsq(X15, y, rcond=None)
    res = y - X15 @ a
    bs = []; M = len(y)
    for _ in range(nboot):
        idx = rng.integers(0, M, M)
        ab, *_ = np.linalg.lstsq(X15[idx], y[idx], rcond=None); bs.append(reduce15(ab))
    return reduce15(a), np.array(bs), res


def rates6(b, g6):
    lA, pF, pS, kAF, kAS, kFS = g6; bA, bF, bS, bAF, bAS, bFS = b
    return np.array([(kAF / math.sqrt(lA * pF)) * (bAF / kAF - 0.5 * bA / lA - 0.5 * bF / pF),
                     (kAS / math.sqrt(lA * pS)) * (bAS / kAS - 0.5 * bA / lA - 0.5 * bS / pS),
                     (kFS / math.sqrt(pF * pS)) * (bFS / kFS - 0.5 * bF / pF - 0.5 * bS / pS),
                     bA / lA, bF / pF - bA / lA, bS / pS - bA / lA])


def portals6(co):
    lA, pF, pS, kAF, kAS, kFS = co
    return np.array([lA, pF / lA, pS / lA, kAF / math.sqrt(lA * pF), kAS / math.sqrt(lA * pS), kFS / math.sqrt(pF * pS)])


g6 = (1.0, 0.3, 0.9, math.sqrt(0.3), math.sqrt(0.9), math.sqrt(0.27))
rmsV = math.sqrt(((VAL5 @ c0) ** 2).mean())
# (1)
cch = c0.copy(); cch[~CHG] = 0.0
co, bs, res = proj(cch, neutral=False)
print('(1) the PQ-charged part of H_b\'s boundary projected on the norms (P5): coefficients', np.round(co, 6),
      '+-', np.round(bs.std(axis=0), 6))
print('    (units of lambda_N = 1; zero within the bootstrap errors, as the PQ phase average requires)')
# (2)
print('\n(2) one-loop beta at H_b, P5 projection of the neutral components, per e-fold towards the ultraviolet')
print('piece            d sAF/dt             d sAS/dt             d sFS/dt           dln lN    dln(pF/lN)        dln(pS/lN)       neutral remainder')
RT = {}
for nm, bvec in beta(c0, v0, parts=True).items():
    co, bs, res = proj(bvec)
    r = rates6(co, g6); er = np.array([rates6(b, g6) for b in bs]).std(axis=0); RT[nm] = (r, er)
    print(f'{nm:14s} {r[0]:+.5f} +- {er[0]:.5f}  {r[1]:+.5f} +- {er[1]:.5f}  {r[2]:+.5f} +- {er[2]:.5f}  {r[3]:+.4f}  '
          f'{r[4]:+.4f} +- {er[4]:.4f}  {r[5]:+.4f} +- {er[5]:.4f}  {math.sqrt((res ** 2).mean()) / rmsV:.2e}')
w = np.array([1.0, math.sqrt(0.3), math.sqrt(0.9)])
ex = [-(1.0 / (4 * math.pi ** 2)) * (w[k] - w[l]) ** 2 for k, l in ((0, 1), (0, 2), (1, 2))]
print('exact scalar term on the pure square (closed form):', ['%+.5f' % x for x in ex])
best = np.array(ex) + RT['gauge_g4'][0][:3] + RT['yukawa_y4'][0][:3]
berr = np.hypot(RT['gauge_g4'][1][:3], RT['yukawa_y4'][1][:3])
print('BEST TOTAL = exact scalar + g^4 + y^4 (wave-function exactly zero; the b x b part ~1e-4 on sFS neglected):')
print('    d sAF/dt %+.5f +- %.5f   d sAS/dt %+.5f +- %.5f   d sFS/dt %+.5f +- %.5f' % (best[0], berr[0], best[1], berr[1], best[2], berr[2]))
print("    author's table: total -0.0075 -0.0023 -0.0084 ; author's scalar + g^4 + y^4 rows: -0.0071 -0.0018 -0.0053")

# (3)
print('\n(3) integrated one-loop flow from H_b (full flow; neutral components projected, P5); + is towards the ultraviolet')
print('   dt      lambda_N   pF/lN     pS/lN     sAF                 sAS                 sFS                | author (sAF, sAS, sFS)')
AUTH = {-1.0: (1.01216, 1.00781, 1.01250), -0.5: (1.00485, 1.00254, 1.00551), -0.3: (1.00255, 1.00120, 1.00313),
        -0.2: (1.00156, 1.00070, 1.00205), -0.1: (1.00067, 1.00030, 1.00105), 0.1: (0.99923, 0.99983, 0.99929),
        0.2: (0.99868, 0.99976, 0.99853)}
tmR = math.log(meta['MR'])
sol_dn = solve_ivp(lambda t, c: beta(c, vsp(t)), (tb, tmR), c0, method='RK45', rtol=1e-9, atol=1e-13, dense_output=True)
sol_up = solve_ivp(lambda t, c: beta(c, vsp(t)), (tb, tb + 0.2), c0, method='RK45', rtol=1e-9, atol=1e-13, dense_output=True)
for dt in (-1.0, -0.5, -0.3, -0.2, -0.1, 0.1, 0.2):
    ct = (sol_dn if dt < 0 else sol_up).sol(tb + dt)
    co, bs, res = proj(ct, nboot=40)
    p = portals6(co); pe = np.array([portals6(b) for b in bs]).std(axis=0)
    print(f'  {dt:+.2f}   {p[0]:8.4f}   {p[1]:.5f}   {p[2]:.5f}   {p[3]:.5f} +- {pe[3]:.5f}  {p[4]:.5f} +- {pe[4]:.5f}  {p[5]:.5f} +- {pe[5]:.5f} | {AUTH[dt]}')

# (4)
print('\n(4) the same flow down to m_R (neutral components, P5) and the coefficient-space fit GL-SQ used (its T1)')
cols = np.array([Z['A2'], Z['F2'], Z['S2'], Z['AF'], Z['AS'], Z['FS']]).T


def glsq(c):
    x, *_ = np.linalg.lstsq(cols, c, rcond=None)
    lA, lF, lS, kAF, kAS, kFS = x
    return np.array([kAF / (2 * math.sqrt(lA * lF)), kAS / (2 * math.sqrt(lA * lS)), kFS / (2 * math.sqrt(lF * lS))]), \
        float(np.linalg.norm(cols @ x - c) / np.linalg.norm(c))


print('   dt       mu (GeV)   | sphere average: sAF, sAS, sFS (+- bootstrap)              | coefficient-space fit: sAF  sAS  sFS  remainder')
for dt in (-0.405, -1.1, -2.0, -2.708, -3.0, tmR - tb):
    ct = sol_dn.sol(tb + dt)
    co, bs, res = proj(ct, nboot=40)
    p = portals6(co); pe = np.array([portals6(b) for b in bs]).std(axis=0)
    gq, rem = glsq(ct)
    print(f'   {dt:+.3f}   {math.exp(tb + dt):.3e} | {p[3]:.4f} +- {pe[3]:.4f}  {p[4]:.4f} +- {pe[4]:.4f}  {p[5]:.4f} +- {pe[5]:.4f} | '
          f'{gq[0]:.4f}  {gq[1]:.4f}  {gq[2]:.4f}  {rem:.3f}')
print('   GL-SQ (NOTE l.1210; older content, Lambda_b 1.5e15, at m_R): (0.994, 1.056, 0.986), remainder 0.37')
print('done')
