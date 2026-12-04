"""Referee A, items 3, 4, 6 (offline; reads the dump written by ref_dump.py, never the engine).
Projection used here ("P5"): field points with INDEPENDENT norms and directions in the five blocks R, L, X, P, S;
least squares on the 15 monomials n_i n_j; then the exact average over the 132-sphere of A = R + L + X by Dirichlet
moments (fractions ~ Dirichlet(30, 30, 6)).  The triplet/sextet split is therefore fitted, not left as noise.
Also: the author's design re-run on the referee's own points ("P3own") and on the author's cache ("P3cache", halves),
to show the size of the sampling noise in the wave-function row.
py -3.11 -B ref_proj.py <dump.npz> > ref_proj_output.txt"""
import sys, math, json, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

HERE = pathlib.Path(__file__).resolve().parent
Z = np.load(sys.argv[1], allow_pickle=False)
meta = json.loads(str(Z['meta']))
K = int(Z['K']); K16 = 16 * math.pi ** 2
G2 = Z['G2']; Tarr = Z['Tarr']; Ti1 = Z['Ti1']; Ti2 = Z['Ti2']; Farr = Z['Farr']; Fidx = Z['Fidx']
Y2m = Z['Y2m']; C2m = Z['C2m']; deg = Z['deg']; ns = int(Z['ns'])
c0 = Z['c0']; CHG = Z['CHG']; tb = float(Z['tb']); tg = Z['tg']; vg = Z['vg']
vsp = CubicSpline(tg, vg)
v0 = vsp(tb)
print('groups', meta['groups'], ' Yukawa names', meta['names'], ' m_R', meta['MR'], ' Lambda_b', meta['LB_B'], ' Ltop', meta['Ltop'])
print('v(Lambda_b) from the spline - stored:', float(np.abs(v0 - np.array(meta['v_Lb'])).max()))
print('g^2 (4, L, R) at Lambda_b:', [round(float(x) ** 2, 5) for x in v0[:3]])
rng = np.random.default_rng(77)


def beta(c, v):
    g2 = v[:3] ** 2; Y = v[3:3 + 3 * ns].reshape(3, ns)
    bt = 0.5 * ((G2 @ c).reshape(K, K) @ c)
    bt += (1.5 * g2[Ti1] * g2[Ti2]) @ Tarr
    bt -= np.prod(Y[:, Fidx], axis=2).sum(axis=0) @ Farr
    gam = Y2m @ (Y ** 2).sum(axis=0) - 3.0 * (C2m @ g2)
    bt += (deg @ gam) * c
    return bt / K16


def pieces(c, v):
    g2 = v[:3] ** 2; Y = v[3:3 + 3 * ns].reshape(3, ns)
    sc = 0.5 * ((G2 @ c).reshape(K, K) @ c) / K16
    ga = ((1.5 * g2[Ti1] * g2[Ti2]) @ Tarr) / K16
    yu = -(np.prod(Y[:, Fidx], axis=2).sum(axis=0) @ Farr) / K16
    wg = ((deg @ (-3.0 * (C2m @ g2))) * c) / K16
    wy = ((deg @ (Y2m @ (Y ** 2).sum(axis=0))) * c) / K16
    tot = beta(c, v)
    assert np.abs(sc + ga + yu + wg + wy - tot).max() < 1e-12
    return dict(scalar=sc, gauge_g4=ga, yukawa_y4=yu, wavefn_gauge=wg, wavefn_yukawa=wy, total=tot,
                total_minus_wavefn=sc + ga + yu)


# ------------------------------------------------------------------ projections
dR, dL, dX = int(Z['mR'].sum()), int(Z['mL'].sum()), int(Z['mX'].sum()); NA = dR + dL + dX
dA = np.array([dR, dL, dX], float)
E1 = dA / NA
E2 = np.outer(dA, dA) / (NA * (NA + 2.0)); E2[np.diag_indices(3)] = dA * (dA + 2.0) / (NA * (NA + 2.0))
PAIRS = [(i, j) for i in range(5) for j in range(i, 5)]               # blocks 0 R, 1 L, 2 X, 3 P, 4 S
n5 = Z['n5']; VAL5 = Z['VAL5']
X15 = np.stack([n5[:, i] * n5[:, j] for (i, j) in PAIRS], axis=1)
P15 = np.linalg.pinv(X15)
print('design 5: %d points; condition number of the 15-monomial design %.1f' % (len(n5), np.linalg.cond(X15)))


def reduce15(a):
    """15 plain coefficients a_ij (V = sum_{i<=j} a_ij n_i n_j) -> (lA, pF, pS, kAF, kAS, kFS), V = (1/4)[lA nA^2 + ...
    + 2 kAF nA nF + ...] after the exact average over the 132-sphere."""
    A = dict(zip(PAIRS, a))
    lA = 4 * sum(A[(i, j)] * E2[i, j] for (i, j) in PAIRS if j <= 2)
    pF = 4 * A[(3, 3)]; pS = 4 * A[(4, 4)]
    kAF = 2 * sum(A[(i, 3)] * E1[i] for i in range(3)); kAS = 2 * sum(A[(i, 4)] * E1[i] for i in range(3))
    kFS = 2 * A[(3, 4)]
    return np.array([lA, pF, pS, kAF, kAS, kFS])


def reduce15_T(a):
    """the same keeping the sextet apart: T = R + L averaged over the 120-sphere; 10 numbers
    (pT, pX, pF, pS, kTX, kTF, kTS, kXF, kXS, kFS), V = (1/4)[pT nT^2 + ... + 2 kTX nT nX + ...]."""
    A = dict(zip(PAIRS, a)); NT = dR + dL
    e1 = np.array([dR, dL], float) / NT
    e2 = np.outer([dR, dL], [dR, dL]) / (NT * (NT + 2.0)); e2[0, 0] = dR * (dR + 2.0) / (NT * (NT + 2.0)); e2[1, 1] = dL * (dL + 2.0) / (NT * (NT + 2.0))
    pT = 4 * (A[(0, 0)] * e2[0, 0] + A[(1, 1)] * e2[1, 1] + A[(0, 1)] * e2[0, 1])
    pX = 4 * A[(2, 2)]; pF = 4 * A[(3, 3)]; pS = 4 * A[(4, 4)]
    kTX = 2 * (A[(0, 2)] * e1[0] + A[(1, 2)] * e1[1]); kTF = 2 * (A[(0, 3)] * e1[0] + A[(1, 3)] * e1[1])
    kTS = 2 * (A[(0, 4)] * e1[0] + A[(1, 4)] * e1[1])
    return np.array([pT, pX, pF, pS, kTX, kTF, kTS, 2 * A[(2, 3)], 2 * A[(2, 4)], 2 * A[(3, 4)]])


def proj5(cvec, nboot=60):
    y = VAL5 @ cvec
    a = P15 @ y
    res = y - X15 @ a
    bs = []
    M = len(y)
    for _ in range(nboot):
        idx = rng.integers(0, M, M)
        ab, *_ = np.linalg.lstsq(X15[idx], y[idx], rcond=None); bs.append(reduce15(ab))
    return reduce15(a), np.array(bs), a, res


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
csq = c0.copy(); csq[CHG] = 0.0
co0, bs0, a0, res0 = proj5(c0)
y0 = VAL5 @ c0; rmsV = math.sqrt((y0 ** 2).mean())
print('control (P5): H_b boundary -> lA, pF/lA, pS/lA, sAF, sAS, sFS =', np.round(portals6(co0), 6),
      ' remainder rms / rms V = %.3e' % (math.sqrt((res0 ** 2).mean()) / rmsV))
cos, _, _, ress = proj5(csq)
print('control (P5): neutral part of the boundary ->', np.round(portals6(cos), 9),
      ' remainder rms / rms V = %.3e' % (math.sqrt((ress ** 2).mean()) / rmsV))
print('charged entries non-zero at H_b:')
for k_, d_ in meta['desc'].items():
    print('   ', k_, float(c0[int(k_)]), '|', d_[:260])

HDR = 'piece                 d sAF/dt             d sAS/dt             d sFS/dt           dln lN    dln(pF/lN)        dln(pS/lN)       remainder'
print('\n=== (3) one-loop beta at H_b, P5 projection (referee\'s own points), per e-fold towards the ultraviolet ===')
print(HDR)
PZ = pieces(c0, v0)
OUT = {}
for nm, bvec in PZ.items():
    co, bs, a, res = proj5(bvec)
    r = rates6(co, g6); rb = np.array([rates6(b, g6) for b in bs]); er = rb.std(axis=0)
    OUT[nm] = dict(co=co.tolist(), co_err=bs.std(axis=0).tolist(), rates=r.tolist(), rates_err=er.tolist())
    print(f'{nm:19s} {r[0]:+.5f} +- {er[0]:.5f}  {r[1]:+.5f} +- {er[1]:.5f}  {r[2]:+.5f} +- {er[2]:.5f}  {r[3]:+.4f}  '
          f'{r[4]:+.4f} +- {er[4]:.4f}  {r[5]:+.4f} +- {er[5]:.4f}  {math.sqrt((res ** 2).mean()) / rmsV:.2e}')
print("(remainder: rms of what the 15 block-norm monomials do not fit, over rms V; the author's 'shape' with the split removed)")
print('author, REPORT s.3 (ii) total row:   -0.0075              -0.0023              -0.0084                      +0.061            +0.004')

# exact wave-function rates from the anomalous dimensions (no sampling at all)
print('\n=== exact wave-function rates on the pure square (from deg and gamma; no field points) ===')
grp = meta['groups']
g2 = v0[:3] ** 2; Y = v0[3:3 + 3 * ns].reshape(3, ns)
gam_g = -3.0 * (C2m @ g2); gam_y = Y2m @ (Y ** 2).sum(axis=0)
for nm_, gm in (('gauge', gam_g), ('Yukawa', gam_y)):
    print('   gamma_%s by group:' % nm_, {str(g_): round(float(x), 5) for g_, x in zip(grp, gm)})
ig = {str(g_): i for i, g_ in enumerate(grp)}
for nm_, gm in (('gauge', gam_g), ('Yukawa', gam_y), ('sum', gam_g + gam_y)):
    gT = 0.5 * (gm[ig['R']] + gm[ig['L']]); gX = gm[ig['X']]; gF = gm[ig['P']]; gS = gm[ig['S']]
    gAeff = ((dR + dL) * gT + dX * gX) / NA
    print(f'   {nm_:7s}: dln(pF/lN) = {4 * (gF - gAeff) / K16:+.5f}, dln(pS/lN) = {4 * (gS - gAeff) / K16:+.5f} (A = sphere average);'
          f'  with lN the TRIPLET coupling: {4 * (gF - gT) / K16:+.5f}, {4 * (gS - gT) / K16:+.5f};  dln x^2 = {4 * (gX - gT) / K16:+.5f};'
          f'  r = {(gS - gAeff) / (gF - gAeff):.4f} (A average), {(gS - gT) / (gF - gT):.4f} (triplet)')
gm = gam_g + gam_y
gT = 0.5 * (gm[ig['R']] + gm[ig['L']]); gX = gm[ig['X']]; gF = gm[ig['P']]; gS = gm[ig['S']]
gAeff = ((dR + dL) * gT + dX * gX) / NA
rF_ex = 4 * (gF - gAeff) / K16; rS_ex = 4 * (gS - gAeff) / K16
rF_T = 4 * (gF - gT) / K16; rS_T = 4 * (gS - gT) / K16
for lab, rF, rS in (('A average', rF_ex, rS_ex), ('triplet', rF_T, rS_T)):
    print(f'   W relation ({lab}): r = {rS / rF:.4f}; pS/lN at pF/lN = 0.30: {0.3 ** (rS / rF):.3f}; e-folds needed {math.log(1 / 0.3) / rF:.1f}'
          f'   [author: r = 0.1105, 0.875, 8.6]')
print('   portal rates of the wave-function term in the exact average: 0, 0, 0 (ref_toy (c))')

# ------------------------------------------------------------------ the author's design, on the referee's points and on the cache
print("\n=== the author's three-norm fit (A as ONE sphere): wave-function and total rows on different point sets ===")


def fit3(n3, VAL, vec, idx=None):
    nA, nF, nS = n3.T
    X6 = np.stack([nA * nA, nF * nF, nS * nS, 2 * nA * nF, 2 * nA * nS, 2 * nF * nS], axis=1) / 4.0
    y = VAL @ vec
    if idx is not None:
        X6 = X6[idx]; y = y[idx]
    co, *_ = np.linalg.lstsq(X6, y, rcond=None)
    return co


sets = [('referee design 3, all %d' % len(Z['n3']), Z['n3'], Z['VAL3'], None),
        ('referee design 3, 1st half', Z['n3'], Z['VAL3'], np.arange(len(Z['n3']) // 2)),
        ('referee design 3, 2nd half', Z['n3'], Z['VAL3'], np.arange(len(Z['n3']) // 2, len(Z['n3'])))]
CACHE = HERE.parent / 'sqo_val_cache.npz'
if CACHE.exists():
    zc = np.load(CACHE); pc = zc['pts']; Vc = zc['VAL']
    mA = Z['mR'] | Z['mL'] | Z['mX']
    n3c = np.stack([(pc[:, mA] ** 2).sum(1), (pc[:, Z['mP']] ** 2).sum(1), (pc[:, Z['mS']] ** 2).sum(1)], axis=1)
    Mc = len(pc)
    sets += [("author's cache, all %d" % Mc, n3c, Vc, None), ("author's cache, 1st half", n3c, Vc, np.arange(Mc // 2)),
             ("author's cache, 2nd half", n3c, Vc, np.arange(Mc // 2, Mc)),
             ("author's cache, even rows", n3c, Vc, np.arange(0, Mc, 2)), ("author's cache, odd rows", n3c, Vc, np.arange(1, Mc, 2))]
for lab, n3_, V_, idx in sets:
    rw = rates6(fit3(n3_, V_, PZ['wavefn_gauge'] + PZ['wavefn_yukawa'], idx), g6)
    rt = rates6(fit3(n3_, V_, PZ['total'], idx), g6)
    rn = rates6(fit3(n3_, V_, PZ['total_minus_wavefn'], idx), g6)
    print(f'   {lab:28s} wave-function row: {rw[0]:+.5f} {rw[1]:+.5f} {rw[2]:+.5f} | total: {rt[0]:+.5f} {rt[1]:+.5f} {rt[2]:+.5f}'
          f' | scalar+g4+y4: {rn[0]:+.5f} {rn[1]:+.5f} {rn[2]:+.5f}')
if CACHE.exists():
    # the author's cache read with the split fitted (15 monomials from its own sub-block norms), as a second evidence
    nc5 = np.stack([(pc[:, Z[m]] ** 2).sum(1) for m in ('mR', 'mL', 'mX', 'mP', 'mS')], axis=1)
    Xc = np.stack([nc5[:, i] * nc5[:, j] for (i, j) in PAIRS], axis=1)
    for nm in ('wavefn_gauge', 'total'):
        a, *_ = np.linalg.lstsq(Xc, Vc @ PZ[nm], rcond=None)
        r = rates6(reduce15(a), g6)
        print(f"   author's cache, split fitted (15 monomials, cond {np.linalg.cond(Xc):.0f}), {nm:12s}: {r[0]:+.5f} {r[1]:+.5f} {r[2]:+.5f}"
              f'  dln(pF/lN) {r[4]:+.4f} dln(pS/lN) {r[5]:+.4f}')

# ------------------------------------------------------------------ ST: the sources and the sign of the AS equation
print('\n=== (4) ST: sources C (P5), per e-fold, units of lambda_N ===')


def mat(co):
    return np.array([[co[0], co[3], co[4]], [co[3], co[1], co[5]], [co[4], co[5], co[2]]])


Cg = mat(np.array(OUT['gauge_g4']['co'])); Cy = mat(np.array(OUT['yukawa_y4']['co']))
eg = mat(np.array(OUT['gauge_g4']['co_err'])); ey = mat(np.array(OUT['yukawa_y4']['co_err']))
for nm, M_, e_ in (('gauge g^4', Cg, eg), ('Yukawa y^4', Cy, ey)):
    print(f'   {nm:11s} AA {M_[0, 0]:+.5f}({e_[0, 0]:.5f}) FF {M_[1, 1]:+.5f}({e_[1, 1]:.5f}) SS {M_[2, 2]:+.5f}({e_[2, 2]:.5f}) '
          f'AF {M_[0, 1]:+.5f}({e_[0, 1]:.5f}) AS {M_[0, 2]:+.5f}({e_[0, 2]:.5f}) FS {M_[1, 2]:+.5f}({e_[1, 2]:.5f})')
print("   author:     gauge AA +0.00929 FF +0.00247 SS +0.00738 AF +0.00181 AS +0.00661 FS +0.00161; Yukawa FF -0.00234 AF -0.00021")
C = Cg + Cy
print('   AS equation: d sAS/dt = -(lN/4 pi^2)(1 - wS)^2 + [C_AS/wS - C_AA/2 - C_SS/(2 wS^2)] / lN ; the bracket is at most')
print('   (C_AS - sqrt(C_AA C_SS)) / wS for every wS > 0:  C_AS = %.5f, sqrt(C_AA C_SS) = %.5f, difference %+.5f (errors ~1e-4)'
      % (C[0, 2], math.sqrt(C[0, 0] * C[2, 2]), C[0, 2] - math.sqrt(C[0, 0] * C[2, 2])))
print('   so d sAS/dt < 0 for ALL positive (lambda_N, w_F, w_S) at these gauge and Yukawa couplings: no stationary square.')
print('   F-F source, gauge + Yukawa: %+.5f +- %.5f (a near-cancellation; its sign matters only below pF/lN ~ 0.01)'
      % (C[1, 1], math.hypot(eg[1, 1], ey[1, 1])))


def ds(lN, wF, wS):
    w = np.array([1.0, wF, wS]); out = []
    for k, l in ((0, 1), (0, 2), (1, 2)):
        out.append(-(lN / (4 * math.pi ** 2)) * (w[k] - w[l]) ** 2 + C[k, l] / (lN * w[k] * w[l]) - 0.5 * C[k, k] / (lN * w[k] ** 2)
                   - 0.5 * C[l, l] / (lN * w[l] ** 2))
    return np.array(out)


print('   at H_b: rates (closed-form scalar + P5 sources) =', np.round(ds(1.0, math.sqrt(0.3), math.sqrt(0.9)), 6),
      '; P5 total minus wave-function =', np.round(OUT['total_minus_wavefn']['rates'][:3], 6))
cnt = np.zeros(3, int); mx = np.full(3, -np.inf); n_ = 0
for lN in np.geomspace(0.3, 3, 12):
    for pF in np.geomspace(0.14, 0.44, 12):
        for pS in np.geomspace(0.55, 1.45, 12):
            r = ds(lN, math.sqrt(pF), math.sqrt(pS)); cnt += (r > 0); mx = np.maximum(mx, r); n_ += 1
print('   the author\'s 12^3 grid with the referee\'s sources: positive at', cnt.tolist(), 'of', n_, '; largest rates', np.round(mx, 6))
cnt = np.zeros(3, int); mx = np.full(3, -np.inf); n_ = 0; both = 0
for lN in np.geomspace(0.01, 20, 40):
    for wF in np.geomspace(0.03, 10, 60):
        for wS in np.geomspace(0.03, 10, 60):
            r = ds(lN, wF, wS); cnt += (r > 0); mx = np.maximum(mx, r); n_ += 1; both += int(r[0] > 0 and r[2] > 0)
print('   the solver\'s whole search box (lN 0.01-20, w 0.03-10): positive at', cnt.tolist(), 'of', n_, '(sAF, sAS, sFS); largest',
      np.round(mx, 6), '; sAF and sFS both positive at', both)

# ------------------------------------------------------------------ integrated flow from H_b
print('\n=== (3) integrated one-loop flow from H_b (P5 projection); dt in e-folds, + towards the ultraviolet ===')
print('   dt      lambda_N   pF/lN     pS/lN     sAF       sAS       sFS      | author (sAF, sAS, sFS)')
AUTH = {-1.0: (1.01216, 1.00781, 1.01250), -0.5: (1.00485, 1.00254, 1.00551), -0.3: (1.00255, 1.00120, 1.00313),
        -0.1: (1.00067, 1.00030, 1.00105), 0.1: (0.99923, 0.99983, 0.99929), 0.2: (0.99868, 0.99976, 0.99853)}
tmR = math.log(meta['MR'])
FLOW = {}
sol_dn = solve_ivp(lambda t, c: beta(c, vsp(t)), (tb, tmR), c0, method='RK45', rtol=1e-9, atol=1e-13, dense_output=True)
sol_up = solve_ivp(lambda t, c: beta(c, vsp(t)), (tb, tb + 0.2), c0, method='RK45', rtol=1e-9, atol=1e-13, dense_output=True)
for dt in (-1.0, -0.5, -0.3, -0.1, 0.1, 0.2):
    ct = (sol_dn if dt < 0 else sol_up).sol(tb + dt)
    co, bs, a, res = proj5(ct, nboot=30)
    p = portals6(co); pe = np.array([portals6(b) for b in bs]).std(axis=0)
    FLOW[dt] = p.tolist()
    print(f'  {dt:+.2f}   {p[0]:8.4f}   {p[1]:.5f}   {p[2]:.5f}   {p[3]:.5f}   {p[4]:.5f}   {p[5]:.5f}  (+-{pe[3]:.5f} {pe[4]:.5f} {pe[5]:.5f}) | {AUTH[dt]}')

# ------------------------------------------------------------------ (6) GL-SQ: down to m_R, two definitions of "portal"
print('\n=== (6) the flow down to m_R: function-space (P5) portals against the coefficient-space fit GL-SQ used ===')
cols = np.array([Z['A2'], Z['F2'], Z['S2'], Z['AF'], Z['AS'], Z['FS']]).T


def glsq_defect(c):
    x, *_ = np.linalg.lstsq(cols, c, rcond=None)
    lA, lF, lS, kAF, kAS, kFS = x                       # c = lA A2 + lF F2 + lS S2 + kAF AF + ... (no factor 2: GL-SQ's D3)
    rem = float(np.linalg.norm(cols @ x - c) / np.linalg.norm(c))
    return np.array([kAF / (2 * math.sqrt(lA * lF)), kAS / (2 * math.sqrt(lA * lS)), kFS / (2 * math.sqrt(lF * lS))]), rem


print('   (GL-SQ T1, older content, Lambda_b 1.5e15, b = A: portals/2 at 1e15, 5e14, 1e14, m_R =')
print('    (1.0023, 1.0013, 1.0019), (1.0060, 1.0066, 1.0048), (1.0036, 1.0341, 0.9993), (0.9908, 1.0560, 0.9836); b = 0: last')
print('    row (0.9935, 1.0560, 0.9859), the numbers quoted in NOTE l.1210; remainder 0.9 % -> 37 %)')
print('   dt       mu (GeV)    | P5: sAF      sAS      sFS    remainder | coefficient-space fit: sAF   sAS   sFS   remainder')
for cstart, lab in ((c0, 'H_b boundary (with its PQ-charged part)'), (csq, 'the same with the PQ-charged part removed')):
    sd = sol_dn if cstart is c0 else solve_ivp(lambda t, c: beta(c, vsp(t)), (tb, tmR), cstart, method='RK45', rtol=1e-9,
                                                atol=1e-13, dense_output=True)
    print('  ', lab)
    for dt in (-0.3, -0.405, -1.0, -1.1, -2.0, -2.708, -3.0, tmR - tb):
        ct = sd.sol(tb + dt)
        co, bs, a, res = proj5(ct, nboot=2)
        p = portals6(co); yv = VAL5 @ ct
        gq, rem = glsq_defect(ct)
        print(f'   {dt:+.3f}   {math.exp(tb + dt):.3e}  | {p[3]:.4f}   {p[4]:.4f}   {p[5]:.4f}   {math.sqrt((res ** 2).mean()) / math.sqrt((yv ** 2).mean()):.3f}'
              f'     | {gq[0]:.4f}   {gq[1]:.4f}   {gq[2]:.4f}   {rem:.3f}')

# ------------------------------------------------------------------ (4) W: the featureless square run down
print('\n=== (4) W: featureless square lambda_0 at Lambda_b e^T run down to Lambda_b (P5; T = triplets, X = sextet apart) ===')
print('   T    lambda_0 | lambda_N(T)  pF/lN    pS/lN    x^2     | sTF      sTS      sFS      sTX      sXF      sXS    | three-norm reading: lN, pF/lN, pS/lN, sAF, sAS, sFS')
ctop_unit = Z['A2'] + Z['F2'] + Z['S2'] + 2 * Z['AF'] + 2 * Z['AS'] + 2 * Z['FS']
t_hi = float(Z['t_hi'])
for T in (0.3, 1.0, 2.0, 3.05):
    if tb + T >= t_hi:
        print('  %.2f above the dump range' % T); continue
    for l0 in (1.0, 5.0, 30.0):
        ct0 = l0 * ctop_unit; ct0 = ct0.copy(); ct0[CHG] = 0.0
        sol = solve_ivp(lambda t, c: beta(c, vsp(t)), (tb + T, tb), ct0, method='LSODA', rtol=1e-9, atol=1e-13)
        if sol.status != 0 or not np.isfinite(sol.y[:, -1]).all():
            print(f'  {T:4.2f}  {l0:5.1f}  integration failed'); continue
        ct = sol.y[:, -1]
        co, bs, a, res = proj5(ct, nboot=2)
        pT, pX, pF, pS, kTX, kTF, kTS, kXF, kXS, kFS = reduce15_T(a)
        p3 = portals6(co)
        print(f'  {T:4.2f}  {l0:5.1f}  | {pT:7.4f}     {pF / pT:.4f}   {pS / pT:.4f}   {pX / pT:.4f}  | {kTF / math.sqrt(pT * pF):.4f}   '
              f'{kTS / math.sqrt(pT * pS):.4f}   {kFS / math.sqrt(pF * pS):.4f}   {kTX / math.sqrt(pT * pX):.4f}   {kXF / math.sqrt(pX * pF):.4f}   '
              f'{kXS / math.sqrt(pX * pS):.4f} | {p3[0]:.4f} {p3[1]:.4f} {p3[2]:.4f} {p3[3]:.4f} {p3[4]:.4f} {p3[5]:.4f}')
print("   author (sqo_w_output, l0 = 30): T 0.3: 0.9760 0.9590 0.9937 0.9679 | 1.0011 1.0006 1.0007 ; T 1: 0.3143 0.8765 0.9825 0.8660 | 1.0116 1.0070 1.0080")
print("                                   T 2: 0.1650 0.7817 0.9741 0.6488 | 1.0485 1.0293 1.0337 ; T 3.05: 0.1098 0.7016 0.9755 0.3038 | 1.1242 1.0757 1.0864")
(HERE / 'ref_proj.json').write_text(json.dumps(dict(rates=OUT, flow=FLOW), indent=1), encoding='utf-8')
print('done')
