"""r4_iv_free.py -- referee checks 5 and 1(b).
Part A (REPORT_A EX2): Q = box + delta * G15 on the neutral colour singlets of A's V (G15 = HS norm of the
  su(4)-traceless colour part), heat kernel, w/Lambda = 0.1, F = seesaw. For each delta/lam_max: the eigen-levels in
  pairs (hypercharge phase), the max |y_tt| inside each level, the lowest level and its couplings, the lowest level
  that carries a y_t-sized top coupling (>= 0.5 y_t), and the lowest octet and (3,2)_{7/6} levels.
Part B (free-field reading, GL-S content with tilde Yukawas): F = 1_4 (x) W(Y1, Y2) (+) Herm_0(4) (x) W(Y3, Y4), one
  complex (1,2,2) and one complex (15,2,2), with the family matrices fixed by the data through the SM direction
  K0 = Phi + Sigma (equal quaternion parameters, one common composition for up and down):
     Y_u = Y1 + t_q Y3, Y_nu = Y1 + t_l Y3, Y_d = Y2 + t_q Y4, Y_e = Y2 + t_l Y4 (t_q, t_l the T15 entries).
  Box / G on its colour singlets: null dimension, gap, lowest level, its couplings; and the same with delta."""
import sys, time, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import r_lib as L
import r_data as Dt

t0 = time.time()
out = {'A_EX2': {}, 'B_free': {}}
wL = 0.1
Fs = np.diag([0.01, 0.1, 1.0]).astype(complex)
MR = np.zeros((24, 24), complex)
for f in range(3):
    for g in range(3):
        MR[L.kidx(f, 3, 0), L.kidx(g, 3, 0)] = wL * Fs[f, g]
DM = L.operator(MR=MR)
T15 = np.diag([1.0, 1.0, 1.0, -3.0]) / (2 * math.sqrt(6))
TQ, TL = T15[0, 0], T15[3, 3]
NUR = L.nuR_rows()
T3L = np.zeros(24)
for f in range(3):
    for c in range(4):
        T3L[L.kidx(f, c, 0)], T3L[L.kidx(f, c, 1)] = 0.5, -0.5
QEM = L.YR[:, None] - (T3L[None, :] + L.YL[None, :])
MASKC = np.abs(QEM) > 1e-9
M7 = np.zeros((24, 24), bool)          # |Y| = 7/6 entries
YCH = L.YR[:, None] - L.YL[None, :]
M7[np.abs(np.abs(YCH) - 7 / 6) < 1e-9] = True


def kernel(Bs, extract, tol=1e-9):
    A = np.array([extract(k) for k in Bs]).T
    U, s, Vt = np.linalg.svd(A, full_matrices=True)
    r = int(np.sum(s > tol * s[0])) if len(s) and s[0] > 0 else 0
    return L.orthoK(np.tensordot(Vt[r:], Bs, axes=1))


ext_charged = lambda k: np.concatenate([k[MASKC].real, k[MASKC].imag])


def p15(K):
    perm = [np.array([L.kidx(f, c, w) for f in range(3) for w in range(2)]) for c in range(4)]
    K2 = K.copy()
    avg = sum(K[np.ix_(perm[c], perm[c])] for c in range(4)) / 4
    for c in range(4):
        K2[np.ix_(perm[c], perm[c])] -= avg
    return K2


def forms(Vs):
    Xs = np.array([L.operator(K=k) for k in Vs])
    B = L.hessian_form(DM, Xs) - L.hessian_form(np.zeros_like(DM), Xs)
    G = L.gram(Vs)
    P = np.array([p15(k) for k in Vs])
    G15 = L.gram(P)
    return B, G, G15


def ytt(K):
    return 2 * Dt.G_R * L.top_entry(K)


def level_table(B, G, G15, Vs, delta):
    lam, Z = L.gen_eig(B + delta * G15, G)
    # cluster levels
    order = np.argsort(lam)
    lam, Z = lam[order], Z[:, order]
    clusters = []
    i = 0
    while i < len(lam):
        j = i + 1
        while j < len(lam) and abs(lam[j] - lam[i]) <= 1e-9 * abs(lam[-1]):
            j += 1
        Ks = np.tensordot(Z[:, i:j].T, Vs, axes=1)          # G-orthonormal
        T = np.array([ytt(k) for k in Ks])
        tmax = float(np.linalg.svd(np.vstack([T.real, T.imag]), compute_uv=False)[0])
        k0 = Ks[0]
        dn = 2 * Dt.G_R * L.neutral_block(k0, 0, 1)
        dmass = Dt.VCKM.conj().T @ dn @ Dt.VCKM
        e = 2 * Dt.G_R * L.neutral_block(k0, 3, 1)
        # max bottom coupling over the cluster
        Tb = []
        for k in Ks:
            d = Dt.VCKM.conj().T @ (2 * Dt.G_R * L.neutral_block(k, 0, 1)) @ Dt.VCKM
            Tb.append(d[2, 2])
        Tb = np.array(Tb)
        bmax = float(np.linalg.svd(np.vstack([Tb.real, Tb.imag]), compute_uv=False)[0])
        Te = np.array([2 * Dt.G_R * L.neutral_block(k, 3, 1)[2, 2] for k in Ks])
        emax = float(np.linalg.svd(np.vstack([Te.real, Te.imag]), compute_uv=False)[0])
        clusters.append(dict(level=float(lam[i]), mult=j - i, ytt_max=tmax, ybb_max=bmax, ytautau_max=emax))
        i = j
    return clusters


def sector_bases(VB):
    C = L.casimir_su3(VB)
    ev, U = np.linalg.eigh(C)
    sing = L.orthoK(np.tensordot(U[:, np.abs(ev) < 1e-8].T, VB, axes=1))
    octs = L.orthoK(np.tensordot(U[:, np.abs(ev - 3) < 1e-8].T, VB, axes=1))
    trip = L.orthoK(np.tensordot(U[:, np.abs(ev - 4 / 3) < 1e-8].T, VB, axes=1))
    # |Y| = 7/6 part of the triplets
    ext_not7 = lambda k: np.concatenate([k[~M7].real, k[~M7].imag])
    lq7 = kernel(trip, ext_not7)
    return sing, octs, lq7


def run_delta_scan(VB, label, store):
    sing, octs, lq7 = sector_bases(VB)
    sn = kernel(sing, ext_charged)
    B, G, G15 = forms(sn)
    Ball, Gall, _ = forms(sing)
    lmax = float(L.gen_eig(Ball, Gall)[0].max())
    Bo, Go, G15o = forms(octs)
    Bq, Gq, G15q = forms(lq7) if len(lq7) else (None, None, None)
    rows = []
    for d in (0.0, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0):
        delta = d * lmax
        cl = level_table(B, G, G15, sn, delta)
        lowest = cl[0]
        top_ok = [c for c in cl if c['ytt_max'] >= 0.5 * Dt.YT]
        oct_low = float(L.gen_eig(Bo + delta * G15o, Go)[0].min() / lmax)
        lq_low = float(L.gen_eig(Bq + delta * G15q, Gq)[0].min() / lmax) if Bq is not None else None
        rows.append(dict(delta_over_lmax=d,
                         lowest=dict(level=float('%.6g' % (lowest['level'] / lmax)), mult=lowest['mult'],
                                     ytt_max=round(lowest['ytt_max'], 5), ybb_max=round(lowest['ybb_max'], 5),
                                     ytautau_max=round(lowest['ytautau_max'], 5)),
                         lowest_ytsized_level=float('%.6g' % (top_ok[0]['level'] / lmax)) if top_ok else None,
                         lowest_ytsized_over_delta=float('%.6g' % (top_ok[0]['level'] / delta)) if (top_ok and delta > 0) else None,
                         octet_lowest=float('%.6g' % oct_low), lq76_lowest=float('%.6g' % lq_low) if lq_low is not None else None,
                         levels=[(float('%.4g' % (c['level'] / lmax)), c['mult'], round(c['ytt_max'], 4), round(c['ybb_max'], 4))
                                 for c in cl[:6]]))
    store[label] = dict(dim_singlet=len(sing), dim_neutral=len(sn), dim_oct=len(octs), dim_lq76=len(lq7), rows=rows)
    print(label, json.dumps(store[label]), '%.0f s' % (time.time() - t0), flush=True)


Yu, Yd, Ye = Dt.base_yukawas()
for tname, Ynu in Dt.textures():
    if tname not in ('T0', 'r=0.3', 'generic#1', 'Ynu=0'):
        continue
    VB = L.orthoK(L.analytic_V(Yu, Yd, Ynu, Ye))
    run_delta_scan(VB, tname, out['A_EX2'])

# ---------------- Part B: the free-field arena ----------------
for tname, Ynu in Dt.textures():
    Y1 = (TL * Yu - TQ * Ynu) / (TL - TQ)
    Y3 = (Yu - Ynu) / (TQ - TL)
    Y2 = (TL * Yd - TQ * Ye) / (TL - TQ)
    Y4 = (Yd - Ye) / (TQ - TL)
    mats = []
    for q in L.QB:
        mats.append(L.K_general(np.eye(4), L.W_of(q, (Y1 + Y2) / 2)))
        mats.append(L.K_general(np.eye(4), L.W_of(1j * q, (Y1 - Y2) / 2)))
    h4 = L.herm4()
    # traceless part of Herm(4)
    for mu in h4:
        mu0 = mu - np.trace(mu) / 4 * np.eye(4)
        if np.linalg.norm(mu0) < 1e-12:
            continue
        for q in L.QB:
            mats.append(L.K_general(mu0, L.W_of(q, (Y3 + Y4) / 2)))
            mats.append(L.K_general(mu0, L.W_of(1j * q, (Y3 - Y4) / 2)))
    FB = L.orthoK(np.array(mats))
    VB = L.orthoK(L.analytic_V(Yu, Yd, Ynu, Ye))
    QV, _, _ = L.rowspace(L.rv(VB))
    QF, rF, _ = L.rowspace(L.rv(FB))
    K0 = L.K_SM(Yu, Yd, Ynu, Ye)
    K0n = K0 / np.linalg.norm(K0)
    inF = float(np.linalg.norm(L.rv(K0n) - QF @ (QF.T @ L.rv(K0n))))
    sing, octs, lq7 = sector_bases(FB)
    B, G, G15 = forms(sing)
    lam, Z = L.gen_eig(B, G)
    lmaxF = float(lam.max())
    null = lam <= 1e-10 * lmaxF
    srt = np.sort(lam)
    cl = level_table(B, G, G15, sing, 0.0)
    xs = L.operator(K=K0n)
    bsm = (L.hessian_form(DM, np.array([xs])) - L.hessian_form(np.zeros_like(DM), np.array([xs])))[0, 0]
    res = dict(dimF=rF, F_in_V=L.sine(QV, QF), SM_in_F=inF, dim_singlet=len(sing), dim_oct=len(octs),
               null_real_dim=int(null.sum()),
               lowest_levels_over_max=[float('%.4g' % x) for x in srt[:12] / lmaxF],
               gap_over_max=float((srt[4] - srt[0]) / lmaxF),
               band_real_dim=int(np.sum(lam <= lam.min() + 1e-3 * lmaxF)),
               SM_lam_over_max=float(bsm / lmaxF),
               clusters=[dict(level=float('%.4g' % (c['level'] / lmaxF)), mult=c['mult'], ytt_max=round(c['ytt_max'], 5),
                              ybb_max=round(c['ybb_max'], 5), ytautau_max=round(c['ytautau_max'], 5)) for c in cl[:6]])
    out['B_free'][tname] = res
    print('FREE', tname, json.dumps(res), '%.0f s' % (time.time() - t0), flush=True)
    if tname in ('r=0.3', 'Ynu=0', 'generic#1'):
        run_delta_scan(FB, 'FREE ' + tname, out['B_free'])
(HERE / 'r4_iv_free.json').write_text(json.dumps(out, indent=1, default=str), encoding='utf-8')
print('DONE %.0f s' % (time.time() - t0))
