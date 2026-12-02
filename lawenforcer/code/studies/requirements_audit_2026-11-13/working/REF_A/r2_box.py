"""r2_box.py -- referee check 2: rebuild the box and the kinetic form independently and redo M2-M3 on the colour
singlets (and the coloured sectors) of REPORT_A's V, for six data cases.
 - Hessian of the exact density at the D5 vacuum by the Daleckii-Krein formula on the full 96 x 96 operator
   (heat kernel, w/Lambda = 0.1, F = seesaw diag(0.01, 0.1, 1) and one random complex symmetric F); box := Hessian at
   D_M minus Hessian at D_M = 0 (the universal a2 part), kinetic form G = Re Tr K_i^dag K_j.
 - Colour sectors from the su(3) Casimir on V (eigenvalues 0 / 4/3 / 3), hypercharge from Y = T3R + (B-L)/2.
 - Null space, gap, frozen band (lam <= lam_min + 1e-3 lam_max), top coupling range, the explicit quark-only
   bidoublet P_q (x) W' and its two doublets, the SM direction, and the closed form sum_k beta_k ||K^dag p_k||^2."""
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
rngF = np.random.default_rng(777)
Zr = rngF.standard_normal((3, 3)) + 1j * rngF.standard_normal((3, 3))
Qh, Rh = np.linalg.qr(Zr)
Wh = Qh * (np.diag(Rh) / np.abs(np.diag(Rh)))
F_rand = Wh @ np.diag([0.03, 0.2, 0.9]) @ Wh.T
FS = [('seesaw', np.diag([0.01, 0.1, 1.0]).astype(complex)), ('random', F_rand)]
PQ = np.diag([1.0, 1.0, 1.0, 0.0]).astype(complex)


def MR_of(F):
    M = np.zeros((24, 24), complex)
    for f in range(3):
        for g in range(3):
            M[L.kidx(f, 3, 0), L.kidx(g, 3, 0)] = wL * F[f, g]
    return M


def sector_split(VB):
    C = L.casimir_su3(VB)
    ev, U = np.linalg.eigh(C)
    groups = {}
    for val, name in ((0.0, 'singlet'), (4 / 3, 'triplet'), (3.0, 'octet')):
        sel = np.abs(ev - val) < 1e-8
        groups[name] = np.tensordot(U[:, sel].T, VB, axes=1)
    return groups, sorted(set(np.round(ev, 8)))


def hyper(K):
    """K is an eigenvector of ad(Y) iff (YR_i - YL_j) K_ij is proportional to K; return its charges present."""
    M = (L.YR[:, None] - L.YL[None, :])
    vals = np.unique(np.round(M[np.abs(K) > 1e-9], 6))
    return [float(v) for v in vals]


def yt_of(K):
    return 2 * Dt.G_R * L.top_entry(K)


def range_of(Ns, fn):
    if len(Ns) == 0:
        return 0.0, 0.0, None
    T = np.array([fn(k) for k in Ns])
    A = np.vstack([T.real, T.imag])
    s = np.linalg.svd(A, compute_uv=False)
    U, sv, Vt = np.linalg.svd(A)
    smin = float(sv[-1]) if len(Ns) <= 2 else 0.0
    return float(sv[0]), smin, Vt[0]


def couplings(K):
    """G-unit K -> canonical Yukawas y = 2 g x: SU(2)_L-invariant singular values of the four row blocks, and
    the t-t and b-b neutral entries in the mass bases."""
    n = math.sqrt(np.real(np.trace(K.conj().T @ K)))
    K = K / n
    sv = lambda M: [float('%.5g' % x) for x in np.linalg.svd(2 * Dt.G_R * M, compute_uv=False)]
    up_n = 2 * Dt.G_R * L.neutral_block(K, 0, 0)
    dn_n = 2 * Dt.G_R * L.neutral_block(K, 0, 1)
    dn_mass = Dt.VCKM.conj().T @ dn_n @ Dt.VCKM
    e_n = 2 * Dt.G_R * L.neutral_block(K, 3, 1)
    return dict(y_tt=float('%.5g' % abs(up_n[2, 2])), y_bb=float('%.5g' % abs(dn_mass[2, 2])),
                y_tautau=float('%.5g' % abs(e_n[2, 2])),
                up_rows=sv(L.row_block(K, 0, 0)), dn_rows=sv(L.row_block(K, 0, 1)),
                nu_rows=sv(L.row_block(K, 3, 0)), e_rows=sv(L.row_block(K, 3, 1)))


for tname, Ynu in Dt.textures():
    Yu, Yd, Ye = Dt.base_yukawas()
    VB = L.orthoK(L.analytic_V(Yu, Yd, Ynu, Ye))
    groups, cas = sector_split(VB)
    res = dict(dimV=len(VB), casimir_values=cas, dims={k: len(v) for k, v in groups.items()})
    Vs = groups['singlet']
    # hypercharges in the singlet sector (expect +-1/2 only) and the triplet sector (expect +-1/6, +-7/6)
    res['singlet_hypercharges'] = sorted(set(sum((hyper(k) for k in Vs), [])))
    res['triplet_hypercharges'] = sorted(set(sum((hyper(k) for k in groups['triplet']), [])))
    for Fname, F in FS:
        MR = MR_of(F)
        DM = L.operator(MR=MR)
        Xs = np.array([L.operator(K=k) for k in Vs])
        Hv = L.hessian_form(DM, Xs)
        H0 = L.hessian_form(np.zeros_like(DM), Xs)
        G = L.gram(Vs)
        B = Hv - H0
        lam, Z = L.gen_eig(B, G)
        lmax = float(lam.max())
        null = lam <= 1e-10 * lmax
        band = lam <= lam.min() + 1e-3 * lmax
        N0 = np.tensordot(Z[:, null].T, Vs, axes=1)
        N0 = L.orthoK(N0) if len(N0) else N0
        tmax, tmin, cmax = range_of(N0, yt_of)
        Nb = L.orthoK(np.tensordot(Z[:, band].T, Vs, axes=1))
        bmax, bmin, _ = range_of(Nb, yt_of)
        r = dict(H0_over_G=float(np.max(np.abs(H0 + 2 / math.pi ** 2 * G))),
                 box_min_eig=float(np.linalg.eigvalsh(0.5 * (B + B.T)).min() / lmax),
                 lam_over_max=[float('%.4g' % x) for x in lam / lmax],
                 null_real_dim=int(null.sum()), band_real_dim=int(band.sum()),
                 gap_above_lowest_over_max=float((np.sort(lam)[4] - lam.min()) / lmax),
                 first_positive_over_max=float(lam[~null].min() / lmax),
                 top_null_max_min=[tmax, tmin], top_band_max_min=[bmax, bmin])
        # closed form of REPORT_A sec. 3.1: B_closed = (2/pi^2) sum_k beta_k Re <K_i^dag p_k, K_j^dag p_k>
        U_, s_, Vh_ = np.linalg.svd(F)
        P = Vh_.conj().T
        beta = 1 - np.exp(-(wL * s_) ** 2)
        rows = L.nuR_rows()
        Bc = np.zeros_like(B)
        for k in range(3):
            v = np.array([P[:, k].conj() @ K[rows, :] for K in Vs])
            Bc += beta[k] * np.real(v.conj() @ v.T)
        Bc *= 2 / math.pi ** 2
        r['closed_form_vs_DK_max_rel'] = float(np.max(np.abs(Bc - B)) / np.max(np.abs(B)))
        # the explicit quark-only bidoublet P_q (x) W' and its two doublets
        Ya, Yb = Yu - Ynu, Yd - Ye
        D1 = L.K_general(PQ, np.kron(np.diag([1, 0]), Ya) + np.kron(np.diag([0, 1]), Yb))      # up = Ya, down = Yb
        D2 = L.K_general(PQ, np.kron(np.diag([1, 0]), Yb) + np.kron(np.diag([0, 1]), Ya))      # up = Yb, down = Ya
        QN, rN, _ = L.rowspace(L.rv(N0)) if len(N0) else (np.zeros((1152, 0)), 0, None)
        out_res = lambda K: float(np.linalg.norm(L.rv(K) - QN @ (QN.T @ L.rv(K))) / np.linalg.norm(L.rv(K)))
        QV, _, _ = L.rowspace(L.rv(VB))
        inV = lambda K: float(np.linalg.norm(L.rv(K) - QV @ (QV.T @ L.rv(K))) / np.linalg.norm(L.rv(K)))
        r['D1q'] = dict(in_V=inV(D1), outside_null=out_res(D1), **couplings(D1)) if np.linalg.norm(Ya) > 0 else 'Ya = 0'
        r['D2q'] = dict(in_V=inV(D2), outside_null=out_res(D2), **couplings(D2))
        if cmax is not None:
            r['maxtop_null_direction'] = couplings(np.tensordot(cmax, N0, axes=1))
        KSM = L.K_SM(Yu, Yd, Ynu, Ye)
        KSM = KSM / np.linalg.norm(KSM)
        xs = L.operator(K=KSM)
        bsm = (L.hessian_form(DM, np.array([xs])) - L.hessian_form(np.zeros_like(DM), np.array([xs])))[0, 0]
        r['SM_direction_lam_over_max'] = float(bsm / lmax)
        r['SM_direction_in_V'] = inV(KSM)
        # coloured sectors: box-null counts
        for sec in ('octet', 'triplet'):
            Vc = groups[sec]
            Xc = np.array([L.operator(K=k) for k in Vc])
            Bcol = L.hessian_form(DM, Xc) - L.hessian_form(np.zeros_like(DM), Xc)
            lc = L.gen_eig(Bcol, L.gram(Vc))[0]
            r[sec + '_null_real_dim'] = int(np.sum(lc <= 1e-10 * lmax))
            r[sec + '_band_real_dim'] = int(np.sum(lc <= lam.min() + 1e-3 * lmax))
        res[Fname] = r
    out[tname] = res
    print(tname, json.dumps(res, default=str), '%.0f s' % (time.time() - t0), flush=True)
(HERE / 'r2_box.json').write_text(json.dumps(out, indent=1, default=str), encoding='utf-8')
print('DONE %.0f s' % (time.time() - t0))
