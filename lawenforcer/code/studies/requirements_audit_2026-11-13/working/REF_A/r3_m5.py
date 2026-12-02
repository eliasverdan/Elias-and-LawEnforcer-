"""r3_m5.py -- referee checks 3 and 4: on the box-null space of REPORT_A's V (own construction, r_lib conventions):
 S1  exact splitting of the full density rho(D_M + D_X) = rho(D_M) + rho(D_X) - rho(0) for X in the null space;
 S2  SU(2)_R (K -> (1 (x) q_R) K on the R weak index) maps P_q (x) W' to itself; the image of the up-type doublet D1_q
     under i sigma_2 and its couplings; SU(2)_L x SU(2)_R orbit check D1_q ~ D2_q;
 M5  minimise R = Tr((K^dag K)^2)/Tr(K^dag K)^2 (own Riemannian gradient descent with backtracking, no scipy) over
     (a) the neutral colour-singlet null space, (b) the full colour-singlet null space, (c) the FULL box-null space of
     V (all colour sectors, i.e. without (iv)): is the tree vacuum colour-singlet when the coloured null states are
     kept? Read-out at the minimiser: singular values of the colour-0 up rows / down rows / lepton e rows, and the
     colour-singlet share."""
import sys, time, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import r_lib as L
import r_data as Dt

t0 = time.time()
out = {}
wL = 0.1
F = np.diag([0.01, 0.1, 1.0]).astype(complex)
PQ = np.diag([1.0, 1.0, 1.0, 0.0]).astype(complex)
MR = np.zeros((24, 24), complex)
for f in range(3):
    for g in range(3):
        MR[L.kidx(f, 3, 0), L.kidx(g, 3, 0)] = wL * F[f, g]
DM = L.operator(MR=MR)
NUR = L.nuR_rows()


def kernel(Bs, extract, tol=1e-9):
    A = np.array([extract(k) for k in Bs]).T
    U, s, Vt = np.linalg.svd(A, full_matrices=True)
    r = int(np.sum(s > tol * s[0])) if len(s) and s[0] > 0 else 0
    return L.orthoK(np.tensordot(Vt[r:], Bs, axes=1))


ext_nu = lambda k: np.concatenate([k[NUR, :].real.ravel(), k[NUR, :].imag.ravel()])
CHG = (L.YR[:, None] - L.YL[None, :])
# electric charge Q = T3L + Y for a K entry: Q(r) - Q(l) with Q(r) = Y(r), Q(l) = T3L(l) + Y(l)
T3L = np.zeros(24)
for f in range(3):
    for c in range(4):
        T3L[L.kidx(f, c, 0)], T3L[L.kidx(f, c, 1)] = 0.5, -0.5
QEM = L.YR[:, None] - (T3L[None, :] + L.YL[None, :])
MASKC = np.abs(QEM) > 1e-9
ext_charged = lambda k: np.concatenate([k[MASKC].real, k[MASKC].imag])


def Rgrad(c, Ns):
    K = np.tensordot(c, Ns, axes=1)
    A = K.conj().T @ K
    t2 = float(np.real(np.trace(A)))
    t4 = float(np.real(np.trace(A @ A)))
    KA = K @ A
    g4 = 4 * np.real(np.einsum('ij,nij->n', KA.conj(), Ns))
    g2 = 2 * np.real(np.einsum('ij,nij->n', K.conj(), Ns))
    return t4 / t2 ** 2, g4 / t2 ** 2 - 2 * t4 * g2 / t2 ** 3


def minimise_R(Ns, rng, nstart=30, iters=4000):
    best = (np.inf, None)
    vals = []
    for _ in range(nstart):
        c = rng.standard_normal(len(Ns)); c /= np.linalg.norm(c)
        step = 0.5
        R, g = Rgrad(c, Ns)
        for it in range(iters):
            gt = g - (g @ c) * c
            gn = np.linalg.norm(gt)
            if gn < 1e-11:
                break
            while True:
                cn = c - step * gt; cn /= np.linalg.norm(cn)
                Rn, gnew = Rgrad(cn, Ns)
                if Rn <= R - 1e-4 * step * gn * gn or step < 1e-14:
                    break
                step *= 0.5
            c, R, g = cn, Rn, gnew
            step = min(step * 2.0, 4.0)
        vals.append(R)
        if R < best[0]:
            best = (R, c.copy())
    return best, np.array(vals)


def readout(K):
    K = K / math.sqrt(np.real(np.trace(K.conj().T @ K)))
    sv = lambda M: [float('%.5g' % x) for x in np.linalg.svd(M, compute_uv=False)]
    # colour-singlet share: average the three quark colour blocks, drop colour-off-diagonal blocks
    Kcs = np.zeros_like(K)
    for f in range(3):
        pass
    B = np.zeros((4, 4, 6, 6), complex)
    perm = np.array([[L.kidx(f, c, w) for w in range(2) for f in range(3)] for c in range(4)])
    for c in range(4):
        for d in range(4):
            B[c, d] = K[np.ix_(perm[c], perm[d])]
    qavg = (B[0, 0] + B[1, 1] + B[2, 2]) / 3
    cs_norm2 = 3 * np.sum(np.abs(qavg) ** 2) + np.sum(np.abs(B[3, 3]) ** 2)
    return dict(colour_singlet_share=float('%.6g' % cs_norm2), all_sv=sv(K)[:10],
                up_rows=sv(L.row_block(K, 0, 0)), dn_rows=sv(L.row_block(K, 0, 1)), e_rows=sv(L.row_block(K, 3, 1)),
                charged_share=float('%.3g' % np.sum(np.abs(K[MASKC]) ** 2)))


rng = np.random.default_rng(31337)
for tname, Ynu in Dt.textures():
    Yu, Yd, Ye = Dt.base_yukawas()
    VB = L.orthoK(L.analytic_V(Yu, Yd, Ynu, Ye))
    C = L.casimir_su3(VB)
    ev, U = np.linalg.eigh(C)
    Vs = L.orthoK(np.tensordot(U[:, np.abs(ev) < 1e-8].T, VB, axes=1))
    N0 = kernel(Vs, ext_nu)                      # colour-singlet box-null space (any full-rank F)
    N0n = kernel(N0, ext_charged)                # its neutral part
    Nall = kernel(VB, ext_nu)                    # box-null space of all of V
    r = dict(dim_N0=len(N0), dim_N0_neutral=len(N0n), dim_null_all_V=len(Nall))
    # S1
    worst = 0.0
    for scale in (0.05, 0.5, 2.0):
        c = rng.standard_normal(len(N0)); c *= scale / np.linalg.norm(c)
        X = L.operator(K=np.tensordot(c, N0, axes=1))
        lhs = L.density(DM + X) - L.density(DM)
        rhs = L.density(X) - L.density(np.zeros_like(X))
        worst = max(worst, abs(lhs - rhs) / abs(rhs))
    r['S1_split_max_rel'] = worst
    # S2
    Ya, Yb = Yu - Ynu, Yd - Ye
    Wp = [L.K_general(PQ, L.W_of(q, (Ya + Yb) / 2)) for q in L.QB] + \
         [L.K_general(PQ, L.W_of(1j * q, (Ya - Yb) / 2)) for q in L.QB]
    PqW = L.orthoK(np.array(Wp))
    QP, rP, _ = L.rowspace(L.rv(PqW))
    QN, rN, _ = L.rowspace(L.rv(N0))
    outside = lambda Q, K: float(np.linalg.norm(L.rv(K) - Q @ (Q.T @ L.rv(K))) / np.linalg.norm(L.rv(K)))
    r['PqW_real_dim'] = len(PqW)
    r['PqW_outside_N0'] = max(outside(QN, k) for k in PqW)
    qR_op = lambda q: np.kron(np.eye(3), np.kron(np.eye(4), q))       # acts on rows (f, c, a): R weak index
    qL_op = qR_op
    inv = 0.0
    for _ in range(6):
        v = rng.standard_normal(4); q = L.quat(*(v / np.linalg.norm(v)))
        inv = max(inv, max(outside(QP, qR_op(q) @ k) for k in PqW), max(outside(QP, k @ qL_op(q).conj().T) for k in PqW))
    r['PqW_SU2L_x_SU2R_invariance'] = inv
    is2 = L.quat(0, 0, 1, 0)                                           # i sigma_2 = [[0, 1], [-1, 0]]
    if np.linalg.norm(Ya) > 0:
        D1 = L.K_general(PQ, np.kron(np.diag([1, 0]), Ya) + np.kron(np.diag([0, 1]), Yb))
        D2 = L.K_general(PQ, np.kron(np.diag([1, 0]), Yb) + np.kron(np.diag([0, 1]), Ya))
        img = qR_op(is2) @ D1 @ qL_op(is2).conj().T       # (iσ2, iσ2) in SU(2)_R x SU(2)_L
        r['D1q_image_minus_D2q'] = float(np.linalg.norm(img - D2) / np.linalg.norm(D2))
        r['D1q_image_plus_D2q'] = float(np.linalg.norm(img + D2) / np.linalg.norm(D2))
        imgR = qR_op(is2) @ D1
        r['D1q_iSigma2R_image_rows'] = dict(up=[float('%.5g' % x) for x in np.linalg.svd(L.row_block(imgR, 0, 0), compute_uv=False)],
                                             dn=[float('%.5g' % x) for x in np.linalg.svd(L.row_block(imgR, 0, 1), compute_uv=False)],
                                             charged_share=float('%.3g' % (np.sum(np.abs(imgR[MASKC]) ** 2) / np.sum(np.abs(imgR) ** 2))))
        r['R(D1q), R(D2q)'] = [Rgrad(np.array([1.0]), np.array([D1 / np.linalg.norm(D1)]))[0],
                               Rgrad(np.array([1.0]), np.array([D2 / np.linalg.norm(D2)]))[0]]
        r['density(D1q) - density(D2q) at |K| = 1, 3'] = [
            L.density(DM + L.operator(K=s * D1 / np.linalg.norm(D1))) - L.density(DM + L.operator(K=s * D2 / np.linalg.norm(D2)))
            for s in (1.0, 3.0)]
    # M5
    for lab, Ns in (('N0_neutral', N0n), ('N0', N0), ('null_all_V', Nall)):
        (Rm, c), vals = minimise_R(Ns, rng, nstart=30 if len(Ns) < 40 else 16)
        Km = np.tensordot(c, Ns, axes=1)
        ro = readout(Km)
        up, dn = ro['up_rows'][0], ro['dn_rows'][0]
        r['M5_' + lab] = dict(dim=len(Ns), min_R=float('%.9g' % Rm), spread=[float('%.9g' % vals.min()), float('%.9g' % np.sort(vals)[min(4, len(vals) - 1)])],
                              mt_over_mb=float('%.6g' % (up / dn)) if dn > 1e-12 else None, **ro)
    out[tname] = r
    print(tname, json.dumps(r, default=str), '%.0f s' % (time.time() - t0), flush=True)
(HERE / 'r3_m5.json').write_text(json.dumps(out, indent=1, default=str), encoding='utf-8')
print('DONE %.0f s' % (time.time() - t0))
