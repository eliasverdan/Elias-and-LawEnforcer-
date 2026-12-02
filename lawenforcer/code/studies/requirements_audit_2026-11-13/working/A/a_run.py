"""a_run.py -- Test II-3F, M2-M4 (BRIEF sec. 3.3), frozen decision rule sec. 3.4. Own code (a_lib.py). M5: a_m5.py.

Operational definitions (fixed in REPORT_A sec. 0.1 before this script was run):
  - V = the Dirac part of the record's V2 (analytic form checked against the record's V2 in a_controls C1-C2).
  - K-form G(K) = Tr(K^dag K) (Hilbert-Schmidt with colour multiplicities); box B(K) = sum_k beta_k ||K^dag p_k||^2,
    beta_k = int_0^{w^2 s_k^2/Lambda^2} f (exact) or f(0) w^2 s_k^2/Lambda^2 (leading order); a2 part = -f2 G.
  - Generalised eigenvalues lam = B/G on the colour-singlet doublets V_cs; box scale = lam_max on V_cs; null space:
    lam <= 1e-10 lam_max; frozen band: lam <= lam_min + 1e-3 lam_max.
  - Canonical Yukawa of a G-unit neutral direction: y = 2 g x (block), g = g_R(m_R) = 0.540761 (CCM normalisation,
    the record's Y_2 = 4 g^2). Top coupling = |y_tt| = 2 g |(R-up, L-up) quark block (3,3)| in the up-quark mass basis.
    "y_t-sized" = |y_tt| >= 0.5 y_t; y_t = 0.453951 (Test Y data vector at m_R).
Data: Test Y data vector at m_R (N/test_y_2026-10-11/dry/ty_controls_run2_output.txt l.147-160), Hermitian Yukawas
(exact parity): Y_u diagonal, Y_d = V_CKM diag V_CKM^dag, Y_e = U_e diag U_e^dag (U_e = 1 primary; V_CKM, random variants).
"""
import sys
sys.dont_write_bytecode = True
import pathlib, json, time, math
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import a_lib as L

t00 = time.time()
OUT = {}
def show(k, v, quiet=False):
    OUT[k] = v
    if not quiet:
        print(k, '=', v, flush=True)

NF = 3
VH = 246.22 / math.sqrt(2.0)                       # 174.10 GeV
M = dict(u=5.174857e-04, c=2.608468e-01, t=7.903453e+01, d=1.152690e-03, s=2.294566e-02, b=1.099884e+00,
         e=4.751287e-04, mu=1.000930e-01, tau=1.700188e+00)
CKM = dict(s12=2.250410e-01, s23=4.661964e-02, s13=4.159359e-03, delta=1.146958e+00)
G_R = 0.540761                                     # g_R(m_R), Test Y / BAU record
W_GEV = 1.1815567500730402e14                      # w = sqrt2 m_R/g_R (Test Y l.65)
YT, YB, YTAU = M['t'] / VH, M['b'] / VH, M['tau'] / VH
show('data y_t, y_b, y_tau at m_R', [YT, YB, YTAU])


def ckm(s12, s23, s13, d):
    c12, c23, c13 = math.sqrt(1 - s12 ** 2), math.sqrt(1 - s23 ** 2), math.sqrt(1 - s13 ** 2)
    e = np.exp(1j * d)
    return np.array([[c12 * c13, s12 * c13, s13 / e],
                     [-s12 * c23 - c12 * s23 * s13 * e, c12 * c23 - s12 * s23 * s13 * e, s23 * c13],
                     [s12 * s23 - c12 * c23 * s13 * e, -c12 * s23 - s12 * c23 * s13 * e, c23 * c13]])


VCKM = ckm(CKM['s12'], CKM['s23'], CKM['s13'], CKM['delta'])
show('CKM unitarity residual', float(np.max(np.abs(VCKM @ VCKM.conj().T - np.eye(3)))))


def haar(rng, n=3):
    Z = (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))) / math.sqrt(2)
    Q, R = np.linalg.qr(Z)
    return Q * (np.diag(R) / np.abs(np.diag(R)))


def yukawas(Ue):
    Yu = np.diag([M['u'], M['c'], M['t']]).astype(complex) / VH
    Yd = VCKM @ np.diag([M['d'], M['s'], M['b']]) @ VCKM.conj().T / VH
    Ye = Ue @ np.diag([M['e'], M['mu'], M['tau']]) @ Ue.conj().T / VH
    return Yu, Yd, Ye


def rand_herm(rng, norm):
    A = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    H = 0.5 * (A + A.conj().T)
    return H * norm / np.linalg.norm(H)


def textures(Yu, Ye, rng):
    T = [('T0 (Y_nu = Y_u)', Yu.copy()), ('r = 0.3', 0.3 * Yu), ('r = 0.1', 0.1 * Yu), ('r = 0.01', 0.01 * Yu)]
    for i in range(3):
        T.append(('Y_nu random ~ Y_e #%d' % (i + 1), rand_herm(rng, np.linalg.norm(Ye))))
    T.append(('Y_nu = 0', np.zeros((3, 3), complex)))
    return T


def F_cases(rng):
    out = [('seesaw diag(0.01,0.1,1)', np.diag([0.01, 0.1, 1.0]).astype(complex)),
           ('democratic ones/3 + diag(.01,.02,.03)', (np.ones((3, 3)) / 3 + np.diag([0.01, 0.02, 0.03])).astype(complex)),
           ('reversed diag(1,0.1,0.01)', np.diag([1.0, 0.1, 0.01]).astype(complex))]
    for i in range(20):
        s = np.sort(10 ** rng.uniform(-2, 0, 3))
        W = haar(rng)
        out.append(('random #%d' % (i + 1), W @ np.diag(s) @ W.T))
    return out


Yu0, Yd0, Ye0 = yukawas(np.eye(3))
TEX = textures(Yu0, Ye0, np.random.default_rng(20261113))
FS = F_cases(np.random.default_rng(20261114))
show('F Takagi values', {nm: [round(float(x), 5) for x in np.linalg.svd(F, compute_uv=False)] for nm, F in FS})

# weak off-diagonal mask (charged components)
MASK = np.zeros((24, 24), dtype=bool)
for c in range(4):
    for c2 in range(4):
        for f in range(NF):
            for f2 in range(NF):
                MASK[L.kidx(c, 0, f, NF), L.kidx(c2, 1, f2, NF)] = True
                MASK[L.kidx(c, 1, f, NF), L.kidx(c2, 0, f2, NF)] = True


def orth_basis_K(Kmats):
    """G-orthonormal real basis of the real span of K matrices (returned as K matrices)."""
    Kmats = np.asarray(Kmats)
    if len(Kmats) == 0:
        return np.zeros((0, 24, 24), complex)
    Q, s, r = L.orth_rows(L.rvec(Kmats))
    n = Kmats.shape[-1] ** 2
    return np.array([(Q[:n, i] + 1j * Q[n:, i]).reshape(24, 24) for i in range(r)])


def subspace(basisK, QV, proj):
    P = np.array([proj(k, NF) for k in basisK])
    B = orth_basis_K(P)
    res = max(L.outside(QV, L.rvec(b)) for b in B) if len(B) else 0.0
    return B, res


NU_ROWS = [L.kidx(L.LEP, 0, f, NF) for f in range(NF)]


def kernel_combos(Bs, extract, tol=1e-9):
    """G-orthonormal real combinations of the G-orthonormal K matrices Bs annihilated by the real-linear map extract
    (exact linear algebra on the basis: no eigenvector contamination)."""
    if len(Bs) == 0:
        return Bs
    A = np.array([extract(k) for k in Bs]).T
    U, s, Vt = np.linalg.svd(A, full_matrices=True)
    r = int(np.sum(s > tol * s[0])) if (len(s) and s[0] > 0) else 0
    return np.tensordot(Vt[r:], Bs, axes=1)


ext_charged = lambda k: np.concatenate([k[MASK].real, k[MASK].imag])
ext_nu = lambda k: np.concatenate([k[NU_ROWS, :].real.ravel(), k[NU_ROWS, :].imag.ravel()])
ext_both = lambda k: np.concatenate([ext_charged(k), ext_nu(k)])


def neutral_subspace(Bs):
    """Charge-neutral part (zero weak off-diagonal blocks) of the span of Bs."""
    return kernel_combos(Bs, ext_charged)


def lq_sector_masks():
    """|Y| = 7/6 sector: (R quark, L lepton) blocks in R-up rows and (R lepton, L quark) blocks in R-dn rows;
    |Y| = 1/6 sector: the other halves (K convention: rows = R index)."""
    m7 = np.zeros((24, 24), dtype=bool)
    m1 = np.zeros((24, 24), dtype=bool)
    for c in range(3):
        for f in range(NF):
            for f2 in range(NF):
                for al in range(2):
                    m7[L.kidx(c, 0, f, NF), L.kidx(L.LEP, al, f2, NF)] = True
                    m7[L.kidx(L.LEP, 1, f, NF), L.kidx(c, al, f2, NF)] = True
                    m1[L.kidx(c, 1, f, NF), L.kidx(L.LEP, al, f2, NF)] = True
                    m1[L.kidx(L.LEP, 0, f, NF), L.kidx(c, al, f2, NF)] = True
    return m7, m1


M7, M1 = lq_sector_masks()


def blocks_of(K):
    yb = L.yukawa_blocks(K, NF)
    return yb['quu'], yb['qdd'], yb['luu'], yb['ldd']


def couplings(K, Ue):
    Bu, Bd, Bn, Be = blocks_of(K)
    yu, yd, yn, ye = (2 * G_R * x for x in (Bu, Bd, Bn, Be))
    yd_mass = VCKM.conj().T @ yd @ VCKM
    ye_mass = Ue.conj().T @ ye @ Ue
    sv = lambda A: [float('%.6g' % x) for x in np.linalg.svd(A, compute_uv=False)]
    return dict(y_tt=float('%.6g' % abs(yu[2, 2])), y_bb=float('%.6g' % abs(yd_mass[2, 2])),
                y_tautau=float('%.6g' % abs(ye_mass[2, 2])), y_nu33=float('%.6g' % abs(yn[2, 2])),
                sv_u=sv(yu), sv_d=sv(yd), sv_nu=sv(yn), sv_e=sv(ye))


def ytt(K):
    return 2 * G_R * blocks_of(K)[0][2, 2]


def functional_range(Ns, fn):
    """Max and min of |fn(K)| over G-unit real combinations of the orthonormal Ns (fn real-linear, complex-valued)."""
    if len(Ns) == 0:
        return 0.0, 0.0, None, None
    T = np.array([fn(k) for k in Ns])
    A = np.vstack([T.real, T.imag])
    U, s, Vt = np.linalg.svd(A)
    smax = float(s[0])
    smin = float(s[-1]) if len(Ns) <= 2 else 0.0
    rk = int(np.sum(s > 1e-12 * max(smax, 1e-300)))
    return smax, smin, Vt[0], Vt[rk:]


class TextureSpace:
    def __init__(self, Yu, Yd, Ynu, Ye):
        Ka, _ = L.analytic_V(Yu, Yd, Ynu, Ye)
        self.VB = orth_basis_K(Ka)
        self.QV, _, _ = L.orth_rows(L.rvec(self.VB))
        self.Vcs, r1 = subspace(self.VB, self.QV, L.project_colour_singlet)
        self.Voc, r2 = subspace(self.VB, self.QV, L.project_octet)
        self.Vlq, r3 = subspace(self.VB, self.QV, L.project_lq)
        self.Vlq7, r4 = subspace(self.Vlq, self.QV, lambda k, nf: np.where(M7, k, 0))
        self.Vlq1, r5 = subspace(self.Vlq, self.QV, lambda k, nf: np.where(M1, k, 0))
        self.res = max(r1, r2, r3, r4, r5)
        self.Vcs0 = neutral_subspace(self.Vcs)              # charge-neutral part of the colour-singlet doublets
        self.N0 = kernel_combos(self.Vcs, ext_nu)           # exact box-null space (no nu_R rows), any full-rank F
        self.N00 = kernel_combos(self.Vcs, ext_both)        # its neutral part
        self.Y = (Yu, Yd, Ynu, Ye)


def analyse(ts, F, wL, cut, order, Ue, detail=False):
    out = dict(dimV=len(ts.VB), dim_cs=len(ts.Vcs), dim_cs_neutral=len(ts.Vcs0), dim_oct=len(ts.Voc),
               dim_lq=len(ts.Vlq), dim_lq7=len(ts.Vlq7), dim_lq1=len(ts.Vlq1), sector_inV_residual=ts.res,
               kernel_null_real_dim=len(ts.N0), kernel_null_neutral_real_dim=len(ts.N00))
    G, B, beta = L.quad_form_closed(ts.Vcs, NF, F, wL, cut, order)
    lam, Z = L.gen_eig(B, G)
    lmax = float(lam.max())
    null = lam <= 1e-10 * lmax
    band = lam <= lam.min() + 1e-3 * lmax
    out.update(lam_over_max=[float('%.6g' % x) for x in lam / lmax], lam_max=lmax, beta=[float(x) for x in beta],
               null_real_dim=int(null.sum()), band_real_dim=int(band.sum()),
               first_positive_over_max=float(lam[~null].min() / lmax) if (~null).any() else None)
    # box on the exact kernel (must vanish) and the neutral band from the eigenproblem on the neutral part
    Gk, Bk_, _ = L.quad_form_closed(ts.N0, NF, F, wL, cut, order) if len(ts.N0) else (None, np.zeros((1, 1)), None)
    out['box_on_kernel_over_max'] = float(np.max(np.abs(Bk_)) / lmax)
    G0, B0, _ = L.quad_form_closed(ts.Vcs0, NF, F, wL, cut, order)
    lam0, Z0 = L.gen_eig(B0, G0)
    band0 = lam0 <= lam.min() + 1e-3 * lmax
    Nb = orth_basis_K(np.tensordot(Z0[:, band0].T, ts.Vcs0, axes=1))
    N0 = ts.N00
    tmax0, tmin0, cmax0, ker0 = functional_range(N0, ytt)
    tmaxb, tminb, _, _ = functional_range(Nb, ytt)
    out.update(neutral_null_real_dim=len(N0), neutral_band_real_dim=len(Nb),
               lam_neutral_over_max=[float('%.6g' % x) for x in lam0 / lmax],
               top_coupling_null=[tmax0, tmin0], top_coupling_band=[tmaxb, tminb])
    if len(N0):
        kmax = np.tensordot(cmax0, N0, axes=1)
        su = np.linalg.svd(blocks_of(kmax)[0], compute_uv=False)
        out['maxtop_null_up_sv_ratios'] = [float(su[1] / su[0]), float(su[2] / su[0])]
    for nm, Vs in (('oct', ts.Voc), ('lq', ts.Vlq), ('lq7', ts.Vlq7), ('lq1', ts.Vlq1)):
        Gs, Bs, _ = L.quad_form_closed(Vs, NF, F, wL, cut, order)
        ls, Zs = L.gen_eig(Bs, Gs)
        out[nm + '_null_real_dim'] = int(np.sum(ls <= 1e-10 * lmax))
        out[nm + '_band_real_dim'] = int(np.sum(ls <= lam.min() + 1e-3 * lmax))
    if detail:
        dets = []
        Nvec = ts.N0
        if len(N0):
            dets.append(('max-top neutral direction', couplings(np.tensordot(cmax0, N0, axes=1), Ue)))
            for i, kc in enumerate(ker0):
                dets.append(('zero-top neutral direction %d' % (i + 1), couplings(np.tensordot(kc, N0, axes=1), Ue)))
            share = dict(quark=0.0, lepton=0.0, Rup=0.0, Rdn=0.0)
            for k in Nvec:
                Bk = L.colour_blocks(k, NF)
                share['quark'] += sum(float(np.sum(np.abs(Bk[c, c]) ** 2)) for c in range(3))
                share['lepton'] += float(np.sum(np.abs(Bk[3, 3]) ** 2))
                for c in range(4):
                    share['Rup'] += float(np.sum(np.abs(Bk[c, c][:NF, :]) ** 2))
                    share['Rdn'] += float(np.sum(np.abs(Bk[c, c][NF:, :]) ** 2))
            tot = share['quark'] + share['lepton']
            out['null_composition'] = {k: float('%.6g' % (v / tot)) for k, v in share.items()}
            Yu, Yd, Ynu, Ye = ts.Y
            Ypp = 0.5 * ((Yu - Ynu) + (Yd - Ye))
            Ypm = 0.5 * ((Yu - Ynu) - (Yd - Ye))
            PqW = np.array([np.kron(L.P_Q, np.kron(q, Ypp)) for q in L.QB]
                           + [np.kron(L.P_Q, np.kron(1j * q, Ypm)) for q in L.QB])
            Qn, _, _ = L.orth_rows(L.rvec(Nvec))
            Qp, _, rp = L.orth_rows(L.rvec(PqW))
            out['PqW_dim_and_max_outside_null'] = [rp, max(L.outside(Qn, Qp[:, i]) for i in range(rp))]
        out['detail'] = dets
        Yu, Yd, Ynu, Ye = ts.Y
        K0 = L.K_of(Yu, Yd, Ynu, Ye)
        K0 = K0 / np.linalg.norm(K0)
        G0, B0, _ = L.quad_form_closed(np.array([K0]), NF, F, wL, cut, order)
        out['SM_direction_lam_over_max'] = float(B0[0, 0] / G0[0, 0] / lmax)
        out['SM_direction_couplings'] = couplings(K0, Ue)
    return out


def seesaw_check(Ynu, F):
    """Largest light-neutrino mass (eV, at m_R) of type I with m_D = Y_nu v/sqrt2, M_R = w F, w = 1.18e14 GeV."""
    if np.linalg.norm(Ynu) == 0:
        return 0.0
    mnu = VH ** 2 * Ynu.T @ np.linalg.inv(W_GEV * F) @ Ynu
    return float(np.linalg.svd(mnu, compute_uv=False)[0] * 1e9)


# ===================================================================================== M2 checks
g3 = L.Geom(NF)
ts03 = TextureSpace(Yu0, Yd0, 0.3 * Yu0, Ye0)
show('M1 dim V (analytic, data case r = 0.3); colour-singlet, octet, leptoquark real dims; sector-in-V residual',
     [len(ts03.VB), len(ts03.Vcs), len(ts03.Voc), len(ts03.Vlq), ts03.res])
VB = ts03.VB
Gm = np.real(np.array([[np.trace(a.conj().T @ b) for b in VB] for a in VB]))
z = np.kron(np.eye(4)[3], np.eye(2)[0])
D0 = g3.operator(K=None, MR=0.1 * np.kron(np.outer(z, z), FS[0][1]))
sub = list(range(0, len(VB), 9))
A2 = np.array([[float(np.real(np.trace(g3.operator(K=VB[i]) @ g3.operator(K=VB[j])))) for j in sub] for i in sub])
show('M2(b) a2 part: max |Tr(D_i D_j) - 4 G_ij| on a sample of V (a2 = -f2 x this: universal)',
     float(np.max(np.abs(A2 - 4 * Gm[np.ix_(sub, sub)]))))
show('M2(b) linear cross terms Tr(D_M D_X) on V (max |.|)',
     max(abs(float(np.real(np.trace(D0 @ g3.operator(K=k))))) for k in VB))

# ===================================================================================== M3/M4 grid
results = []
t0 = time.time()
for tname, Ynu in TEX:
    ts = TextureSpace(Yu0, Yd0, Ynu, Ye0)
    for fname, F in FS:
        for cut, order in (('heat', 'exact'), ('cm3', 'exact'), ('heat', 'lo')):
            r = analyse(ts, F, 0.1, cut, order, np.eye(3))
            r.update(texture=tname, F=fname, cut=cut, order=order, seesaw_I_declared_eV=seesaw_check(Ynu, F))
            results.append(r)
    print('texture %s done (%.0f s)' % (tname, time.time() - t0), flush=True)

summ = {}
for tname, _ in TEX:
    rs = [r for r in results if r['texture'] == tname]
    fp = [r['first_positive_over_max'] for r in rs if r['first_positive_over_max'] is not None]
    summ[tname] = dict(
        dimV=sorted(set(r['dimV'] for r in rs)), dim_cs=sorted(set(r['dim_cs'] for r in rs)),
        dim_cs_neutral=sorted(set(r['dim_cs_neutral'] for r in rs)),
        dim_oct_lq_lq7_lq1=sorted(set((r['dim_oct'], r['dim_lq'], r['dim_lq7'], r['dim_lq1']) for r in rs)),
        null_real_dim=sorted(set(r['null_real_dim'] for r in rs)),
        kernel_null_real_dim=sorted(set(r['kernel_null_real_dim'] for r in rs)),
        kernel_null_neutral_real_dim=sorted(set(r['kernel_null_neutral_real_dim'] for r in rs)),
        box_on_kernel_over_max=max(r['box_on_kernel_over_max'] for r in rs),
        band_real_dim=sorted(set(r['band_real_dim'] for r in rs)),
        neutral_band_real_dim=sorted(set(r['neutral_band_real_dim'] for r in rs)),
        first_positive_over_max_range=[min(fp), max(fp)] if fp else None,
        top_null_max_range=[min(r['top_coupling_null'][0] for r in rs), max(r['top_coupling_null'][0] for r in rs)],
        top_null_min_max=max(r['top_coupling_null'][1] for r in rs),
        top_band_max_range=[min(r['top_coupling_band'][0] for r in rs), max(r['top_coupling_band'][0] for r in rs)],
        top_band_min_max=max(r['top_coupling_band'][1] for r in rs),
        maxtop_null_up_sv_ratios=rs[0].get('maxtop_null_up_sv_ratios'),
        oct_null=sorted(set(r['oct_null_real_dim'] for r in rs)), lq_null=sorted(set(r['lq_null_real_dim'] for r in rs)),
        lq7_null=sorted(set(r['lq7_null_real_dim'] for r in rs)), lq1_null=sorted(set(r['lq1_null_real_dim'] for r in rs)),
        oct_band=sorted(set(r['oct_band_real_dim'] for r in rs)), lq_band=sorted(set(r['lq_band_real_dim'] for r in rs)),
        lq7_band=sorted(set(r['lq7_band_real_dim'] for r in rs)), lq1_band=sorted(set(r['lq1_band_real_dim'] for r in rs)),
        seesaw_I_declared_eV_range=[min(r['seesaw_I_declared_eV'] for r in rs), max(r['seesaw_I_declared_eV'] for r in rs)],
        n_F_overshoot_0p05eV=sum(1 for r in rs if r['cut'] == 'heat' and r['order'] == 'exact'
                                 and r['seesaw_I_declared_eV'] > 0.05),
        sector_inV_residual=max(r['sector_inV_residual'] for r in rs))
show('M3/M4 summary per texture (23 F cases x 3 density treatments each)', summ)


def classify(r):
    yt_sized = r['top_coupling_band'][0] >= 0.5 * YT
    low_top = r['top_coupling_band'][1] < 0.5 * YT
    if r['band_real_dim'] == 4:
        return 'one-dimensional (check ABSORBED)'
    if yt_sized and low_top:
        return 'DEGENERATE-case'
    if not yt_sized:
        return 'STANDS-case'
    return 'other'


cls = {}
for r in results:
    cls.setdefault(r['texture'], {})
    c = classify(r)
    cls[r['texture']][c] = cls[r['texture']].get(c, 0) + 1
show('frozen-rule classification per texture (counts over F x density treatment)', cls)
show('seesaw (declared m_D = Y_nu v/sqrt2) per texture and F, eV at m_R',
     {t: {r['F']: float('%.3g' % r['seesaw_I_declared_eV']) for r in results
          if r['texture'] == t and r['cut'] == 'heat' and r['order'] == 'exact'} for t, _ in TEX})

det = {}
for tname, Ynu in TEX:
    ts = TextureSpace(Yu0, Yd0, Ynu, Ye0)
    r = analyse(ts, FS[0][1], 0.1, 'heat', 'exact', np.eye(3), detail=True)
    det[tname] = {k: r[k] for k in ('null_real_dim', 'kernel_null_real_dim', 'band_real_dim', 'neutral_null_real_dim',
                                    'neutral_band_real_dim', 'first_positive_over_max', 'lam_neutral_over_max',
                                    'maxtop_null_up_sv_ratios', 'box_on_kernel_over_max',
                                    'top_coupling_null', 'top_coupling_band', 'null_composition',
                                    'PqW_dim_and_max_outside_null', 'detail', 'SM_direction_lam_over_max',
                                    'SM_direction_couplings', 'lam_over_max', 'beta') if k in r}
show('M3 detail (F = seesaw diag(0.01,0.1,1), heat kernel, w/Lambda = 0.1, U_e = 1)', det)

var = {}
rngU = np.random.default_rng(7)
for uname, Ue in (('U_e = V_CKM', VCKM), ('U_e random', haar(rngU))):
    Yu_, Yd_, Ye_ = yukawas(Ue)
    for tname, Ynu in (('T0 (Y_nu = Y_u)', Yu_), ('r = 0.3', 0.3 * Yu_), ('Y_nu = 0', 0 * Yu_)):
        ts = TextureSpace(Yu_, Yd_, Ynu, Ye_)
        r = analyse(ts, FS[0][1], 0.1, 'heat', 'exact', Ue, detail=True)
        var[uname + ' / ' + tname] = {k: r[k] for k in ('null_real_dim', 'band_real_dim', 'top_coupling_null',
                                                        'top_coupling_band', 'detail')}
show('U_e variants (F = seesaw, heat, w/Lambda = 0.1)', var)

show('seconds', round(time.time() - t00, 1))
(HERE / 'a_run.json').write_text(json.dumps(dict(OUT=OUT, results=results), indent=1, default=str), encoding='utf-8')
print('DONE')
