"""lsa_job1_mass_shell.py -- Job 1 of the frozen protocol RESULTS_2026-09-26_lorentzian_spectral_action.md
(prefix 2dd5b8b0...713c): the mass shells of reading A's adopted Lorentzian fermion action.

The literal product D(p) = pslash (x) 1 + chi_M (x) D_L on the positive-total-chirality space H+, with the unrestricted
Weyl Grassmann J-bilinear K(p) = B+^T (C_tot^dag beta) D(p) B+ (paper thm:fermionic).  At rest the shells are the
generalised eigenvalues E of K0 + E K1; they are cross-checked against -eig(T), T = B+^dag (gamma0 chi_M (x) D_L) B+,
and against the spacelike roots.  Controls K1-0..K1-3; decision rules protocol section 1.3; recorded R1-1, R1-2.

Usage (Codex 3.12 runtime, PYTHONIOENCODING=utf-8):  python lsa_job1_mass_shell.py > ../results/lsa_job1_run1_output.txt
"""
import sys, pathlib, ast, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import lsa_common as L
L.startup(__file__, imports=['jl_common.py', 'dt_fin.py', 'fst_check.py'])
import numpy as np

say = L.say
T0 = time.time()
rec = dict(controls={}, points={}, recorded={})

# ----------------------------------------------------------------------------------------------------------------------
# spacetime: hermitian_gammas(4) extracted from fst_check.py by AST (no side effects), as core_actions_II.py does
# ----------------------------------------------------------------------------------------------------------------------
def kr(*xs):
    out = np.array([[1]], complex)
    for x in xs:
        out = np.kron(out, x)
    return out


ctx = dict(np=np, kr=kr, s1=np.array([[0, 1], [1, 0]], complex), s2=np.array([[0, -1j], [1j, 0]]),
           s3=np.diag([1, -1]).astype(complex), I2=np.eye(2, dtype=complex))
src = (L.HERE / 'fst_check.py').read_text(encoding='utf-8-sig')
node = next(n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == 'hermitian_gammas')
exec(compile(ast.Module(body=[node], type_ignores=[]), 'legacy_hermitian_gammas', 'exec'), ctx)
hg = [np.asarray(h, complex) for h in ctx['hermitian_gammas'](4)]
g = [hg[0]] + [1j * h for h in hg[1:]]
chM = -1j * g[0] @ g[1] @ g[2] @ g[3]
bM = -g[0]
CM = 1j * g[2]
I4 = np.eye(4)
eta = [1, -1, -1, -1]
ok_st = all(np.allclose(g[a] @ g[b] + g[b] @ g[a], 2 * eta[a] * (a == b) * I4) for a in range(4) for b in range(4))
ok_st &= np.allclose(g[0], g[0].conj().T) and all(np.allclose(g[i], -g[i].conj().T) for i in (1, 2, 3))
ok_st &= np.allclose(chM @ chM, I4) and np.allclose(chM, chM.conj().T) and all(np.allclose(chM @ q + q @ chM, 0) for q in g)
ok_st &= np.allclose(CM @ CM.conj(), I4) and all(np.allclose(CM @ q.conj() @ np.linalg.inv(CM), -q) for q in g)
ok_st &= np.allclose(CM @ chM.conj() + chM @ CM, 0)
say('spacetime Cl(1,3): Clifford relations, hermiticity, chi_M, C_M (C_M C_M* = 1, C_M g* C_M^-1 = -g, J_M chi_M = -chi_M J_M): %s'
    % ok_st)

# ----------------------------------------------------------------------------------------------------------------------
# finite reading A (dt_fin imports jl_common unchanged and calls finite_objects())
# ----------------------------------------------------------------------------------------------------------------------
say('loading the reading-A finite geometry ...')
import dt_fin as FN
N = FN.N
Cf = FN.Cm                      # J_+ = C K
chi = FN.chi                    # gamma_F
chim = FN.beta                  # chi_- (beta_F of reading A)
chip = FN.F['F2'].chi_p         # chi_+
Gam = FN.F['Gam']
say('loaded, %.0f s' % (time.time() - T0))
I32 = np.eye(N)


def DL_of(yu=1.0, yd=0.37, f=0.7, r=0.0):
    col = np.diag([1 + r, 1 + r, 1 + r, 1 - 3 * r]).astype(float)
    Dd = yu * FN.dirac(col, 0, 0) + yd * FN.dirac(col, 1, 1)
    Dm = f * FN.D_MAJ
    return Dd + Dm, Dd, Dm


# total structures
ct = np.kron(chM, chi)
w_, V_ = np.linalg.eigh((ct + ct.conj().T) / 2)
Bp = V_[:, w_ > 0.5]                                   # 128 x 64 isometry onto H+
assert Bp.shape[1] == 64
CJ = np.kron(CM, Cf @ chi.conj())                      # J = J_M (x) J_F gamma_F
beta = np.kron(bM, chim @ chi)                         # beta = beta_M (x) beta_F gamma_F
Mb = CJ.conj().T @ beta
CJi = np.linalg.inv(CJ)
kin = [np.kron(q, I32) for q in g]


def total_signs(CJm, bt, chit):
    def sgn(a, b):
        if np.allclose(a, b, atol=1e-12):
            return 1
        if np.allclose(a, -b, atol=1e-12):
            return -1
        return 0
    eps = sgn(CJm @ CJm.conj(), np.eye(CJm.shape[0]))
    epp = sgn(CJm @ chit.conj(), chit @ CJm)
    kap = eps * sgn(CJm @ bt.conj(), bt @ CJm)
    kpp = epp * sgn(bt @ chit, chit @ bt)
    return eps, epp, kap, kpp


def shells_at_rest(DL, Bp=Bp, Mb=Mb, chM=chM):
    """E from the pencil K0 + E K1 of the J-bilinear, and -eig(T)."""
    K0 = Bp.T @ Mb @ np.kron(chM, DL) @ Bp
    K1 = Bp.T @ Mb @ kin[0] @ Bp
    Ep = np.linalg.eigvals(-np.linalg.solve(K1, K0))
    T = Bp.conj().T @ np.kron(g[0] @ chM, DL) @ Bp
    ET, U = np.linalg.eig(T)
    return Ep, -ET, U, K0, K1


def match_multisets(a, b):
    """max |a_i - b_pi(i)| over the best greedy matching (sorted by real then imaginary part is fragile; greedy)."""
    a = list(a); b = list(b)
    worst = 0.0
    for x in a:
        j = int(np.argmin([abs(x - y) for y in b]))
        worst = max(worst, abs(x - b[j]))
        b.pop(j)
    return worst


_wchi, _Vchi = np.linalg.eigh((chi + chi.conj().T) / 2)
CHI_SECTORS = {s: _Vchi[:, np.abs(_wchi - s) < 1e-9] for s in (1, -1)}


def euclid_sq(DL):
    """eigenvalues of D_E^2 on the gamma_F = +-1 sectors, each with the spinor multiplicity 2 it has on H+."""
    DE = chim @ DL
    DE2 = DE @ DE
    ev = []
    for s in (1, -1):
        Ps = CHI_SECTORS[s]
        ev += list(np.linalg.eigvalsh(Ps.conj().T @ ((DE2 + DE2.conj().T) / 2) @ Ps)) * 2
    return np.array(ev), DE


# neutrino subspace (particles and antiparticles of nu_L, nu_R), for sector classification
nu_vecs = [FN.psiL(3, 0), FN.psiR(3, 0)]
nu_vecs += [FN.Jv(v) for v in nu_vecs]
Qn, _ = np.linalg.qr(np.array(nu_vecs).T)
PnuF = Qn @ Qn.conj().T
Pnu = np.kron(I4, PnuF)
nu_rank = int(round(np.real(np.trace(PnuF))))

# ======================================================================================================================
# controls
# ======================================================================================================================
say('\n================ controls ================')
DLc, Ddc, Dmc = DL_of()
# K1-1: the construction against the paper
sg = total_signs(CJ, beta, ct)
Wp, Vp = np.linalg.eigh(Bp.conj().T @ np.kron(I4, (np.eye(N) + chip) / 2) @ Bp)
Bpart = Bp @ Vp[:, Wp > 0.5]
Nkin = Bpart.conj().T @ beta @ kin[0] @ Bpart
inert = np.linalg.eigvalsh((Nkin + Nkin.conj().T) / 2)
inertia = (int(np.sum(inert > 1e-9)), int(np.sum(inert < -1e-9)))
M0 = Bp.T @ Mb @ np.kron(chM, DLc) @ Bp
M1 = [Bp.T @ Mb @ q @ Bp for q in kin]
m0_anti = float(np.max(np.abs(M0.T + M0)))
m1_sym = max(float(np.max(np.abs(q.T - q))) for q in M1)
kin_rank = int(np.linalg.matrix_rank(M1[0], tol=1e-9))
Rmaj = Bp.T @ Mb @ np.kron(chM, FN.D_MAJ) @ Bp
maj_rank = int(np.linalg.matrix_rank(Rmaj, tol=1e-9))
Mass = np.kron(chM, DLc)
krein_sa = float(np.max(np.abs(beta @ Mass.conj().T @ beta - Mass)))
j_comm = float(np.max(np.abs(CJ @ Mass.conj() @ CJi - Mass)))
kin_ksa = max(float(np.max(np.abs(beta @ (1j * q).conj().T @ beta + 1j * q))) for q in kin)
kin_j = max(float(np.max(np.abs(CJ @ (1j * q).conj() @ CJi - 1j * q))) for q in kin)
odd = max(float(np.max(np.abs(ct @ X + X @ ct))) for X in [Mass] + kin)
k11 = (sg == (-1, 1, -1, -1) and inertia == (0, 32) and m0_anti < 1e-12 and m1_sym < 1e-12 and kin_rank == 64
       and maj_rank == 4 and max(krein_sa, j_comm, kin_ksa, kin_j, odd) < 1e-12 and ok_st)
say('K1-1: total signs %s (want (-1, 1, -1, -1)); particle kinetic inertia %s (want (0, 32)); |M0^T + M0| = %.1e; '
    '|M1^T - M1| = %.1e; kinetic rank %d (64); nu_R Majorana rank %d (4); chi_M(x)D_L Krein-s.a. %.1e, J-comm %.1e; '
    'i gamma(x)1 Krein-anti-s.a. %.1e, J-comm %.1e; oddness %.1e -> %s'
    % (sg, inertia, m0_anti, m1_sym, kin_rank, maj_rank, krein_sa, j_comm, kin_ksa, kin_j, odd, 'PASS' if k11 else 'FAIL'))
rec['controls']['K1-1'] = dict(total_signs=sg, inertia=inertia, M0_antisym=m0_anti, M1_sym=m1_sym, kin_rank=kin_rank,
                               maj_rank=maj_rank, krein_sa=krein_sa, j_comm=j_comm, kin_ksa=kin_ksa, kin_j=kin_j,
                               odd=odd, ok=k11)
# K1-2 (a) D_L = 0
Ep0, ET0, _, _, _ = shells_at_rest(np.zeros((N, N), complex))
k12a = float(np.max(np.abs(Ep0))) < 1e-12
# K1-2 (b) Dirac only
_, Dd_only, _ = DL_of(f=0.0)
Epb, ETb, _, _, _ = shells_at_rest(Dd_only)
eu_b, _ = euclid_sq(Dd_only)
dev_b = match_multisets(Epb ** 2, eu_b.astype(complex))
real_b = float(np.max(np.abs(np.imag(Epb))))
k12b = dev_b < 1e-10 * max(1.0, float(np.max(np.abs(eu_b)))) and real_b < 1e-10
# K1-2 (c) toy: one nu_R pair
chiT = np.diag([1.0, -1.0]).astype(complex)
ctT = np.kron(chM, chiT)
wT, VT = np.linalg.eigh(ctT)
BpT = VT[:, wT > 0.5]
Mval = 0.8
toy = {}
for lab, DF in (('Hermitian', np.array([[0, Mval], [Mval, 0]], complex)), ('anti-Hermitian', np.array([[0, Mval], [-Mval, 0]], complex))):
    TT = BpT.conj().T @ np.kron(g[0] @ chM, DF) @ BpT
    toy[lab] = -np.linalg.eigvals(TT)
k12c = (np.allclose(np.sort_complex(toy['Hermitian']), np.sort_complex(np.array([-1j * Mval, -1j * Mval, 1j * Mval, 1j * Mval])), atol=1e-12)
        and np.allclose(np.sort_complex(toy['anti-Hermitian']), np.sort_complex(np.array([-Mval, -Mval, Mval, Mval], complex)), atol=1e-12))
say('K1-2: (a) D_L = 0: max|E| = %.1e -> %s; (b) Dirac only: max|E^2 - eig D_E^2| = %.1e, max|Im E| = %.1e -> %s; '
    '(c) toy nu pair: Hermitian Majorana E = %s, anti-Hermitian E = %s -> %s'
    % (float(np.max(np.abs(Ep0))), k12a, dev_b, real_b, k12b, np.round(np.sort_complex(toy['Hermitian']), 12),
       np.round(np.sort_complex(toy['anti-Hermitian']), 12), k12c))
rec['controls']['K1-2'] = dict(a=k12a, b_dev=dev_b, b_imag=real_b, b=k12b, c_hermitian=toy['Hermitian'],
                               c_antihermitian=toy['anti-Hermitian'], c=k12c, ok=bool(k12a and k12b and k12c))
# K1-3: Lorentz covariance at the central point
Epc, ETc, Uc, _, _ = shells_at_rest(DLc)


def boost(p, eta_, axis):
    ch, sh = np.cosh(eta_), np.sinh(eta_)
    q = np.array(p, complex)
    E0, px = q[0], q[1 + axis]
    q[0], q[1 + axis] = ch * E0 + sh * px, sh * E0 + ch * px
    return q


def D_of_p(p, DL):
    ps = g[0] * p[0] - g[1] * p[1] - g[2] * p[2] - g[3] * p[3]       # gamma^mu p_mu with p_mu = eta p^mu
    return np.kron(ps, I32) + np.kron(chM, DL)


worst13 = 0.0
for E in Epc:
    for axis in range(3):
        for et in (0.3, 1.0, 2.0):
            p = boost([E, 0, 0, 0], et, axis)
            sv = np.linalg.svd(D_of_p(p, DLc) @ Bp, compute_uv=False)
            worst13 = max(worst13, float(sv[-1] / sv[0]))
k13 = worst13 < 1e-9
say('K1-3: largest (smallest/largest singular value) of D(Lambda p0) B+ over the 64 central shells x 9 boosts = %.1e -> %s'
    % (worst13, 'PASS' if k13 else 'FAIL'))
rec['controls']['K1-3'] = dict(worst=worst13, ok=k13)
controls_ok = bool(k11 and rec['controls']['K1-2']['ok'] and k13 and ok_st)
say('controls: %s' % ('ALL PASS' if controls_ok else 'FAILURE'))

# ======================================================================================================================
# the parameter points
# ======================================================================================================================
say('\n================ the mass shells ================')
points = [('central f=0.7', dict(f=0.7)), ('f=0.05', dict(f=0.05)), ('f=0.5', dict(f=0.5)), ('f=2', dict(f=2.0)),
          ('f=20', dict(f=20.0)), ('admixture r=-0.058', dict(f=0.7, r=-0.058))]
verdict_rows = {}
for lab, kw in points:
    DL, Dd, Dm = DL_of(**kw)
    Ep, ET, U, K0, K1 = shells_at_rest(DL)
    scale = max(1.0, float(np.max(np.abs(Ep))))
    cross = match_multisets(Ep, ET)
    T1 = Bp.conj().T @ np.kron(g[1] @ chM, DL) @ Bp
    kk = -np.linalg.eigvals(T1)
    n_real_k = int(np.sum(np.abs(np.imag(kk)) < 1e-9 * scale))
    is_real = np.abs(np.imag(Ep)) < 1e-9 * scale
    is_imag = (np.abs(np.real(Ep)) < 1e-9 * scale) & ~is_real
    is_cplx = ~is_real & ~is_imag
    # sector of each shell from the eigenvectors of T (E_T = -eig T in the same order as U's columns)
    nu_w = np.array([float(np.real(np.vdot(Bp @ U[:, i], Pnu @ (Bp @ U[:, i]))) / max(np.linalg.norm(Bp @ U[:, i]) ** 2, 1e-300))
                     for i in range(U.shape[1])])
    is_nu_T = nu_w > 0.5
    ET_real = np.abs(np.imag(ET)) < 1e-9 * scale
    # Euclidean comparison, total and by sector
    eu, DE = euclid_sq(DL)
    dev_all = match_multisets(Ep ** 2, eu.astype(complex))
    # non-nu sector: D_E^2 restricted to the complement of the nu subspace (invariant for this D_F)
    Pc = np.eye(N) - PnuF
    inv_err = float(np.max(np.abs(Pc @ DE @ PnuF)))
    DE2 = DE @ DE
    evc = []
    for s in (1, -1):
        Ps = CHI_SECTORS[s]
        Pcs = Ps.conj().T @ Pc @ Ps
        wc, Vc = np.linalg.eigh((Pcs + Pcs.conj().T) / 2)
        Bc = Ps @ Vc[:, wc > 0.5]
        evc += list(np.linalg.eigvalsh(Bc.conj().T @ ((DE2 + DE2.conj().T) / 2) @ Bc)) * 2
    E_nonnu = ET[~is_nu_T]
    dev_nonnu = match_multisets(E_nonnu ** 2, np.array(evc, complex)) if len(E_nonnu) == len(evc) else float('inf')
    nonreal_outside_nu = int(np.sum(~ET_real & ~is_nu_T))
    nonreal_in_nu = int(np.sum(~ET_real & is_nu_T))
    healthy = bool(np.all(is_real) and dev_all < 1e-8 * max(1.0, float(np.max(np.abs(eu)))))
    nu_E2 = sorted([complex(e) for e in ET[is_nu_T] ** 2], key=lambda z: (round(z.real, 9), round(z.imag, 9)))
    nu_eu = []
    for s in (1, -1):
        Ps = CHI_SECTORS[s]
        Pns = Ps.conj().T @ PnuF @ Ps
        wn, Vn = np.linalg.eigh((Pns + Pns.conj().T) / 2)
        Bn = Ps @ Vn[:, wn > 0.5]
        nu_eu += list(np.linalg.eigvalsh(Bn.conj().T @ ((DE2 + DE2.conj().T) / 2) @ Bn)) * 2
    DL2nu = np.linalg.eigvals(Qn.conj().T @ (DL @ DL) @ Qn)
    say('\n%s: shells E (at rest), 64 values: %d real, %d imaginary (tachyonic), %d complex ; spacelike real roots k: %d ; '
        'pencil vs -eig(T) max diff %.1e' % (lab, int(is_real.sum()), int(is_imag.sum()), int(is_cplx.sum()), n_real_k, cross))
    say('   healthy (all real and {E^2} = eig D_E^2): %s (max |E^2 - D_E^2| over the matching %.3e)' % (healthy, dev_all))
    say('   non-real shells: %d in the neutrino sector, %d outside it ; non-nu sector {E^2} vs D_E^2 (nu-complement, '
        'invariance residual %.1e): max diff %.3e' % (nonreal_in_nu, nonreal_outside_nu, inv_err, dev_nonnu))
    say('   neutrino sector: Lorentzian E^2 = %s' % [complex(round(z.real, 6), round(z.imag, 6)) for z in sorted(set(np.round(nu_E2, 8)), key=lambda z: (z.real, z.imag))])
    say('                    Euclidean masses^2 (D_E^2 on the nu subspace) = %s' % sorted(set(np.round(nu_eu, 6))))
    say('                    eig of D_L^2 on the nu subspace = %s' % [complex(round(z.real, 6), round(z.imag, 6)) for z in DL2nu])
    verdict_rows[lab] = dict(n_real=int(is_real.sum()), n_imag=int(is_imag.sum()), n_complex=int(is_cplx.sum()),
                             n_real_k=n_real_k, pencil_vs_T=cross, healthy=healthy, dev_all=dev_all,
                             nonreal_in_nu=nonreal_in_nu, nonreal_outside_nu=nonreal_outside_nu, dev_nonnu=dev_nonnu,
                             nu_invariance=inv_err, nu_E2=nu_E2, nu_euclid=nu_eu, E=list(Ep),
                             scale2=max(1.0, float(np.max(np.abs(eu)))))
rec['points'] = verdict_rows

# decision (protocol 1.3)
if not controls_ok:
    label = 'INCONCLUSIVE (a control failed)'
elif all(v['healthy'] for v in verdict_rows.values()):
    label = 'HEALTHY'
elif all(v['nonreal_outside_nu'] == 0 and v['dev_nonnu'] < 1e-8 * v['scale2'] for v in verdict_rows.values()) and \
        any(v['nonreal_in_nu'] > 0 for v in verdict_rows.values()):
    label = 'TACHYONIC-nu'
else:
    label = 'UNHEALTHY-OTHER'
rec['label'] = label
say('\nJOB 1 VERDICT: %s' % label)

# ======================================================================================================================
# recorded R1-1: alternative encodings (central point); R1-2: the finite a4 cross term
# ======================================================================================================================
say('\n================ recorded R1-1: alternative encodings (central point) ================')


def encoding_report(lab, Mass_x, T_x, maj_piece=None, CJx=CJ, betax=beta):
    ksa = float(np.max(np.abs(betax @ Mass_x.conj().T @ betax - Mass_x)))
    kasa = float(np.max(np.abs(betax @ Mass_x.conj().T @ betax + Mass_x)))
    CJxi = np.linalg.inv(CJx)
    jc = float(np.max(np.abs(CJx @ Mass_x.conj() @ CJxi - Mass_x)))
    jac = float(np.max(np.abs(CJx @ Mass_x.conj() @ CJxi + Mass_x)))
    od = float(np.max(np.abs(ct @ Mass_x + Mass_x @ ct)))
    E = -np.linalg.eigvals(T_x)
    sc = max(1.0, float(np.max(np.abs(E))))
    nre = int(np.sum(np.abs(np.imag(E)) < 1e-9 * sc))
    maj_surv = None
    if maj_piece is not None:
        Mbx = CJx.conj().T @ betax
        Rm = Bp.T @ Mbx @ maj_piece @ Bp
        maj_surv = float(np.linalg.norm(Rm - Rm.T) / 2)          # the Grassmann mass keeps the antisymmetric part
    say('%-44s Krein-s.a. %.1e (anti %.1e) ; J-comm %.1e (anti %.1e) ; odd %.1e ; shells: %d of 64 real ; '
        'Majorana term in the Grassmann J-bilinear (antisymmetric part norm) %s'
        % (lab, ksa, kasa, jc, jac, od, nre, None if maj_surv is None else '%.3e' % maj_surv))
    return dict(krein_sa=ksa, krein_anti=kasa, j_comm=jc, j_anti=jac, odd=od, n_real=nre, E=list(E), maj_survival=maj_surv)


DEc = chim @ DLc
DEd, DEm = chim @ Ddc, chim @ Dmc
rr = {}
rr['adopted: chi_M (x) D_L'] = encoding_report('adopted: chi_M (x) D_L', np.kron(chM, DLc),
                                               Bp.conj().T @ np.kron(g[0] @ chM, DLc) @ Bp, np.kron(chM, Dmc))
rr['(i) i chi_M (x) D_E'] = encoding_report('(i) i chi_M (x) D_E', np.kron(1j * chM, DEc),
                                            Bp.conj().T @ np.kron(g[0] @ (1j * chM), DEc) @ Bp, np.kron(1j * chM, DEm))
rr['(ii) chi_M (x) D_E'] = encoding_report('(ii) chi_M (x) D_E', np.kron(chM, DEc),
                                           Bp.conj().T @ np.kron(g[0] @ chM, DEc) @ Bp, np.kron(chM, DEm))
Dp = Ddc + 1j * Dmc
rr['(iii) chi_M (x) (D_Dir + i D_Maj)'] = encoding_report('(iii) chi_M (x) (D_Dir + i D_Maj)', np.kron(chM, Dp),
                                                          Bp.conj().T @ np.kron(g[0] @ chM, Dp) @ Bp, np.kron(chM, 1j * Dmc))
# (iv) the (2,2) reading: J_F = gamma_F J_+, bidoublet chi_+ Gamma(v), v in V_-
C22 = chi @ Cf
CJ22 = np.kron(CM, C22 @ chi.conj())
# a V_- direction: the negative-block generator among Gam that anticommutes with chi_- ... pick the first Gam[a] with
# Gam[a]^2 = -1 (negative norm) or anticommuting with chim
vneg = [a for a in range(len(Gam)) if np.allclose(chim @ Gam[a] + Gam[a] @ chim, 0)]
D22 = 0.25 * chip @ Gam[vneg[0]]
say('(iv) the (2,2) reading uses D_F = 0.25 chi_+ Gamma_%d (a V_- direction; the (2,2) bidoublet of prop:vectors); '
    'finite checks: Krein-s.a. %.1e, J_- real %.1e, odd %.1e'
    % (vneg[0], float(np.max(np.abs(chim @ D22.conj().T @ chim - D22))),
       float(np.max(np.abs(C22 @ D22.conj() @ np.linalg.inv(C22) - D22))), float(np.max(np.abs(chi @ D22 + D22 @ chi)))))
rr['(iv) (2,2) reading, Dirac bidoublet'] = encoding_report('(iv) (2,2) reading, Dirac bidoublet', np.kron(chM, D22),
                                                            Bp.conj().T @ np.kron(g[0] @ chM, D22) @ Bp, None, CJx=CJ22)
rec['recorded']['R1-1'] = rr

say('\n================ recorded R1-2: the finite a4 Dirac-Majorana cross term (central point) ================')


def mixed_quartic(A, B):
    t4 = lambda X: complex(np.trace(np.linalg.matrix_power(X, 4)))
    return 0.5 * (t4(A + B) + t4(A - B)) - t4(A) - t4(B)


def mixed_quartic_herm(A, B):
    t4 = lambda X: complex(np.trace(np.linalg.matrix_power(X.conj().T @ X, 2)))
    return 0.5 * (t4(A + B) + t4(A - B)) - t4(A) - t4(B)


cL = mixed_quartic(Ddc, Dmc)
cE = mixed_quartic(DEd, DEm)
cEh = mixed_quartic_herm(DEd, DEm)
say('Tr D^4 Dirac-Majorana mixed (even) part: Lorentzian Tr D_L^4 -> %s ; Euclidean Tr D_E^4 -> %s ; Tr (D_E^dag D_E)^2 -> %s'
    % (np.round(cL, 8), np.round(cE, 8), np.round(cEh, 8)))
say('   opposite sign (Lorentzian vs Euclidean): %s' % bool(np.real(cL) * np.real(cE) < 0))
rec['recorded']['R1-2'] = dict(lorentzian=cL, euclidean=cE, euclidean_herm=cEh, opposite=bool(np.real(cL) * np.real(cE) < 0))

L.save_json('lsa_job1.json', rec)
say('\nSUMMARY JOB 1: controls %s ; verdict %s ; %.0f s' % ('PASS' if controls_ok else 'FAIL', label, time.time() - T0))
