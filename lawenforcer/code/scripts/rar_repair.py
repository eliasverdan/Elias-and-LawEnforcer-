"""rar_repair.py -- the frozen protocol RESULTS_2026-09-26_reading_A_lorentzian_repair.md (prefix 8af4bec5...3e73).

Q1: the eight finite data J_F in {J+, J-}, beta_F in {1, gamma_F, chi_+, chi_-}, composed with the West-coast base by
the paper's product rule (chi = chi_M (x) gamma_F, J = J_M (x) J_F gamma_F, beta = beta_M (x) beta_F gamma_F,
D = D_M (x) 1 + chi_M (x) D_F); properties P1-P4; controls C-0..C-3.
Q2: the repaired reading (J-, gamma_F), D_F = chi_+ D_L, at Job 1's six points; checks A-H; controls K2-0..K2-2.
Recorded: R-NG, R-EQ, R-VEC, R-RECON, R-A4.

Usage (Codex 3.12 runtime, PYTHONIOENCODING=utf-8):  python rar_repair.py > ../results/rar_repair_run1_output.txt
"""
import sys, pathlib, ast, time, traceback
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import rar_common as R
R.startup(__file__, imports=['jl_common.py', 'dt_fin.py', 'fst_check.py', 'fst_check2.py', 'fst_check3.py'])
import numpy as np

say = R.say
T0 = time.time()
rec = dict(controls={}, Q1={}, Q2={}, recorded={}, crashes={})
rng = np.random.default_rng(20260926)


def run_part(name, fn):
    say('\n================ %s ================' % name)
    try:
        return fn()
    except Exception:
        tb = traceback.format_exc()
        say('CRASH in %s:\n%s' % (name, tb))
        rec['crashes'][name] = tb
        return None


def mx(A):
    return float(np.max(np.abs(A))) if np.size(A) else 0.0


# ----------------------------------------------------------------------------------------------------------------------
# spacetime (as lsa_job1_mass_shell.py)
# ----------------------------------------------------------------------------------------------------------------------
def kr(*xs):
    out = np.array([[1]], complex)
    for x in xs:
        out = np.kron(out, x)
    return out


ctx = dict(np=np, kr=kr, s1=np.array([[0, 1], [1, 0]], complex), s2=np.array([[0, -1j], [1j, 0]]),
           s3=np.diag([1, -1]).astype(complex), I2=np.eye(2, dtype=complex))
src = (R.HERE / 'fst_check.py').read_text(encoding='utf-8-sig')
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
say('spacetime Cl(1,3) checks (as Job 1): %s' % ok_st)

# ----------------------------------------------------------------------------------------------------------------------
# finite objects
# ----------------------------------------------------------------------------------------------------------------------
say('loading the reading-A finite geometry ...')
import dt_fin as FN
N = FN.N
I32 = np.eye(N)
Cp = FN.Cm                         # J_+ = C K
gF = FN.chi                        # gamma_F
chim = FN.beta                     # chi_-
chip = FN.F['F2'].chi_p            # chi_+
Gam = FN.F['Gam']
CL = FN.F['CL']
F3 = FN.F['F3']
Cm_ = gF @ Cp                      # J_- = gamma_F J_+
piA = list(F3.piA)
say('loaded, %.0f s ; %d algebra operators' % (time.time() - T0, len(piA)))
P16_is_gammaF = bool(np.allclose(F3.P16, (I32 + gF) / 2) or np.allclose(F3.P16, (I32 - gF) / 2))
say('menu_general "odd" = off-diagonal between P16 and P16b; P16 is a gamma_F eigenprojector: %s' % P16_is_gammaF)
s_val = float(np.real(np.trace(gF @ chip @ chim)) / N)
s_sign = 1 if s_val > 0 else -1
s_res = mx(gF - s_sign * chip @ chim)
say('K2-2: gamma_F = s chi_+ chi_- with s = %+d (trace ratio %.6f), residual %.1e -> %s'
    % (s_sign, s_val, s_res, 'PASS' if s_res < 1e-12 else 'FAIL'))
rec['controls']['K2-2'] = dict(s=s_sign, residual=s_res, ok=s_res < 1e-12)


def DL_of(yu=1.0, yd=0.37, f=0.7, r=0.0):
    col = np.diag([1 + r, 1 + r, 1 + r, 1 - 3 * r]).astype(float)
    Dd = yu * FN.dirac(col, 0, 0) + yd * FN.dirac(col, 1, 1)
    Dm = f * FN.D_MAJ
    return Dd + Dm, Dd, Dm


DLc, Ddc, Dmc = DL_of()
DMAJ = FN.D_MAJ

# total structures
ct = np.kron(chM, gF)
w_, V_ = np.linalg.eigh((ct + ct.conj().T) / 2)
Bp = V_[:, w_ > 0.5]
assert Bp.shape[1] == 64
kin = [np.kron(q, I32) for q in g]
Wp, Vp = np.linalg.eigh(Bp.conj().T @ np.kron(I4, (I32 + chip) / 2) @ Bp)
Bpart = Bp @ Vp[:, Wp > 0.5]                       # particle Weyl space (chi_+ = +1 part of H+), 32 complex dims


def product(CF, bF):
    return np.kron(CM, CF @ gF.conj()), np.kron(bM, bF @ gF)


def sgn(a, b):
    if np.allclose(a, b, atol=1e-12):
        return 1
    if np.allclose(a, -b, atol=1e-12):
        return -1
    return 0


def signs(Cj, bt, chit):
    eps = sgn(Cj @ Cj.conj(), np.eye(Cj.shape[0]))
    epp = sgn(Cj @ chit.conj(), chit @ Cj)
    kap = eps * sgn(Cj @ bt.conj(), bt @ Cj)
    kpp = epp * sgn(bt @ chit, chit @ bt)
    return eps, epp, kap, kpp


TAB = {(1, 1): 0, (-1, -1): 2, (-1, 1): 4, (1, -1): 6}


def mn(sg):
    return (TAB.get((sg[2], sg[3])), TAB.get((sg[0], sg[1])))


def menu_basis(CF, bF):
    W = CL.menu_general(CF, bF)
    A = np.array([CL.vec(w) for w in W]).T if W else np.zeros((2 * N * N, 0))
    return W, A


def span_res(A, M):
    v = CL.vec(M)
    nv = np.linalg.norm(v)
    if nv == 0:
        return 0.0
    return float(np.linalg.norm(v - A @ (A.T @ v)) / nv)


def real_rank(mats, tol=1e-8):
    if not mats:
        return 0, []
    Am = np.array([CL.vec(m) for m in mats])
    u, s, vt = np.linalg.svd(Am, full_matrices=False)
    k = int(np.sum(s > tol * max(1.0, s[0])))
    return k, [CL.unvec(b, N) for b in vt[:k]]


def classify(E, scale=None):
    sc = max(1.0, float(np.max(np.abs(E)))) if scale is None else scale
    is_real = np.abs(np.imag(E)) < 1e-9 * sc
    is_imag = (np.abs(np.real(E)) < 1e-9 * sc) & ~is_real
    return int(is_real.sum()), int(is_imag.sum()), int((~is_real & ~is_imag).sum())


def T_of(DF):
    return Bp.conj().T @ np.kron(g[0] @ chM, DF) @ Bp


def inertia(Bsub, bt):
    Nk = Bsub.conj().T @ bt @ kin[0] @ Bsub
    ev = np.linalg.eigvalsh((Nk + Nk.conj().T) / 2)
    return int(np.sum(ev > 1e-9)), int(np.sum(ev < -1e-9))


def match_multisets(a, b):
    a = list(a); b = list(b)
    worst = 0.0
    for x in a:
        j = int(np.argmin([abs(x - y) for y in b]))
        worst = max(worst, abs(x - b[j]))
        b.pop(j)
    return worst


_wchi, _Vchi = np.linalg.eigh((gF + gF.conj().T) / 2)
CHI_SECTORS = {s: _Vchi[:, np.abs(_wchi - s) < 1e-9] for s in (1, -1)}


def euclid_sq(DL):
    DE = chim @ DL
    DE2 = DE @ DE
    ev = []
    for s in (1, -1):
        Ps = CHI_SECTORS[s]
        ev += list(np.linalg.eigvalsh(Ps.conj().T @ ((DE2 + DE2.conj().T) / 2) @ Ps)) * 2
    return np.array(ev), DE


nu_vecs = [FN.psiL(3, 0), FN.psiR(3, 0)]
nu_vecs += [FN.Jv(v) for v in nu_vecs]
Qn, _ = np.linalg.qr(np.array(nu_vecs).T)
PnuF = Qn @ Qn.conj().T
Pnu = np.kron(I4, PnuF)


def shells(DF, CJ, bt):
    Mb = CJ.conj().T @ bt
    K0 = Bp.T @ Mb @ np.kron(chM, DF) @ Bp
    K1 = Bp.T @ Mb @ kin[0] @ Bp
    Ep = np.linalg.eigvals(-np.linalg.solve(K1, K0))
    ET, U = np.linalg.eig(T_of(DF))
    return Ep, -ET, U


def nu_E2(ET, U):
    w = np.array([float(np.real(np.vdot(Bp @ U[:, i], Pnu @ (Bp @ U[:, i]))) / max(np.linalg.norm(Bp @ U[:, i]) ** 2, 1e-300))
                  for i in range(U.shape[1])])
    return sorted(set(np.round([complex(e) for e in ET[w > 0.5] ** 2], 6)), key=lambda z: (z.real, z.imag))


G_LAB = ['1', 'chi+', 'chi-', 'gF', 'i', 'i chi+', 'i chi-', 'i gF']
G_OPS = [I32, chip, chim, gF, 1j * I32, 1j * chip, 1j * chim, 1j * gF]
DATA = [('J+', '1'), ('J+', 'gF'), ('J+', 'chi+'), ('J+', 'chi-'), ('J-', '1'), ('J-', 'gF'), ('J-', 'chi+'), ('J-', 'chi-')]
CMAT = {'J+': Cp, 'J-': Cm_}
BMAT = {'1': I32, 'gF': gF, 'chi+': chip, 'chi-': chim}
MENUS = {}


# ======================================================================================================================
# Q1 controls C-1 .. C-3 and the classification
# ======================================================================================================================
def part_controls():
    out = {}
    paper = {('J+', 'chi+'): ((2, 6), (-1, 1, 1, -1)), ('J+', 'chi-'): ((6, 6), (-1, 1, -1, -1)),
             ('J-', 'chi+'): ((6, 2), (1, 1, -1, -1)), ('J-', 'chi-'): ((2, 2), (1, 1, 1, -1))}
    ok1 = True
    for key, (mn_p, tot_p) in paper.items():
        CF, bF = CMAT[key[0]], BMAT[key[1]]
        fs = signs(CF, bF, gF)
        CJ, bt = product(CF, bF)
        ts = signs(CJ, bt, ct)
        good = mn(fs) == mn_p and ts == tot_p
        ok1 &= good
        say('C-1 %s: finite signs %s (m,n) %s (paper %s) ; total signs %s (paper %s) -> %s'
            % (key, fs, mn(fs), mn_p, ts, tot_p, 'ok' if good else 'MISMATCH'))
    out['C-1'] = ok1
    ok2 = True
    for key, dim_p in ((('J+', 'chi-'), 272), (('J-', 'chi+'), 272), (('J+', 'chi+'), 240), (('J-', 'chi-'), 240)):
        W, A = menu_basis(CMAT[key[0]], BMAT[key[1]])
        MENUS[key] = (W, A)
        good = len(W) == dim_p
        ok2 &= good
        say('C-2 %s: menu real dimension %d (thm:menu %d) -> %s' % (key, len(W), dim_p, 'ok' if good else 'MISMATCH'))
    out['C-2'] = ok2
    # C-3: Job 1 reproduced for the adopted datum
    CJ, bt = product(Cp, chim)
    ts = signs(CJ, bt, ct)
    inert = inertia(Bpart, bt)
    Mb = CJ.conj().T @ bt
    M1 = Bp.T @ Mb @ kin[0] @ Bp
    krank = int(np.linalg.matrix_rank(M1, tol=1e-9))
    mrank = int(np.linalg.matrix_rank(Bp.T @ Mb @ np.kron(chM, DMAJ) @ Bp, tol=1e-9))
    Ep, ET, U = shells(DLc, CJ, bt)
    cls = classify(Ep)
    nuE = nu_E2(ET, U)
    want = [complex(-0.353964), complex(-0.011036)]
    nu_ok = len(nuE) == 2 and all(min(abs(z - w) for z in nuE) < 1e-6 for w in want)
    ok3 = ts == (-1, 1, -1, -1) and inert == (0, 32) and krank == 64 and mrank == 4 and cls == (56, 8, 0) and nu_ok
    say('C-3 (Job 1 reproduced): total signs %s ; particle inertia %s ; kinetic rank %d ; Majorana rank %d ; central '
        'shells real/imag/complex %s ; nu E^2 %s -> %s' % (ts, inert, krank, mrank, cls, nuE, 'PASS' if ok3 else 'FAIL'))
    out['C-3'] = ok3
    out['C-0'] = bool(ok_st and P16_is_gammaF)
    say('C-0: prefix hash PASS (start-up), jl_common PASS (start-up), spacetime %s, P16 = gamma_F projector %s'
        % (ok_st, P16_is_gammaF))
    rec['controls'].update(out)
    return all(out.values())


def part_Q1():
    res = {}
    for key in DATA:
        CF, bF = CMAT[key[0]], BMAT[key[1]]
        if key not in MENUS:
            MENUS[key] = menu_basis(CF, bF)
        W, A = MENUS[key]
        fs = signs(CF, bF, gF)
        CJ, bt = product(CF, bF)
        ts = signs(CJ, bt, ct)
        Mb = CJ.conj().T @ bt
        J2 = sgn(CJ @ CJ.conj(), np.eye(4 * N))
        Jchi = sgn(CJ @ ct.conj(), ct @ CJ)
        # closure under dagger, Hermitian and colour-odd parts
        clos = max(span_res(A, w.conj().T) for w in W) if W else 0.0
        herm_dim, Hb = real_rank([(w + w.conj().T) / 2 for w in W])
        codd_dim, _ = real_rank([(w - chip @ w @ chip) / 2 for w in W])
        # images of reading A
        img = {}
        for lab, X in zip(G_LAB, G_OPS):
            img[lab] = (span_res(A, X @ DLc) < 1e-10, span_res(A, X @ Ddc) < 1e-10, span_res(A, X @ DMAJ) < 1e-10)
        img_full = [lab for lab in G_LAB if img[lab][0]]
        img_maj = [lab for lab in G_LAB if img[lab][2]]
        # P1
        if herm_dim == 0 and clos < 1e-10:
            P1 = True
            worst_im = 0.0
            for _ in range(20):
                Dr = sum(c * w for c, w in zip(rng.normal(size=len(W)), W))
                E = -np.linalg.eigvals(T_of(Dr))
                worst_im = max(worst_im, float(np.max(np.abs(np.imag(E)))) / max(1.0, float(np.max(np.abs(E)))))
            P1 = P1 and worst_im < 1e-9
            p1_note = '20 random menu elements: largest |Im E|/scale %.1e' % worst_im
        else:
            P1 = False
            H = Hb[0]
            E = -np.linalg.eigvals(T_of(H))
            p1_note = 'Hermitian menu element (Hermitian part dim %d): shells real/imag/complex %s' % (herm_dim, classify(E))
        # P2
        surv = {}
        for lab in img_maj:
            X = G_OPS[G_LAB.index(lab)]
            Rm = Bp.T @ Mb @ np.kron(chM, X @ DMAJ) @ Bp
            surv[lab] = float(np.linalg.norm(Rm - Rm.T) / 2)
        P2 = any(v > 1e-8 for v in surv.values())
        # P3
        inert_p = inertia(Bpart, bt)
        inert_all = inertia(Bp, bt)
        P3 = (inert_p[0] == 0) != (inert_p[1] == 0)
        # P4
        Dr = sum(c * w for c, w in zip(rng.normal(size=len(W)), W)) if W else np.zeros((N, N), complex)
        M0 = Bp.T @ Mb @ np.kron(chM, Dr) @ Bp
        M1 = Bp.T @ Mb @ kin[0] @ Bp
        anti = mx(M0 + M0.T) / max(1.0, mx(M0))
        sym = max(mx(Bp.T @ Mb @ q @ Bp - (Bp.T @ Mb @ q @ Bp).T) for q in kin) / max(1.0, mx(M1))
        krank = int(np.linalg.matrix_rank(M1, tol=1e-9))
        Deven = (Dr + chip @ Dr @ chip) / 2
        M0e = Bp.T @ Mb @ np.kron(chM, Deven) @ Bp
        dirac_surv = float(np.linalg.norm(M0e - M0e.T) / 2)
        P4 = anti < 1e-12 and sym < 1e-12 and krank == 64 and dirac_surv > 1e-8
        res[key] = dict(finite_signs=fs, finite_mn=mn(fs), total_signs=ts, total_mn=mn(ts), J2=J2, J_chi=Jchi,
                        menu_dim=len(W), closure=clos, herm_dim=herm_dim, colour_odd_dim=codd_dim,
                        image_full=img_full, image_majorana=img_maj, majorana_survival=surv, P1=P1, P1_note=p1_note,
                        P2=P2, inertia_particles=inert_p, inertia_Hplus=inert_all, P3=P3, M0_anti=anti, M1_sym=sym,
                        kin_rank=krank, dirac_survival=dirac_surv, P4=P4)
        say('%-12s finite %s (m,n)=%s ; total %s (m,n)=%s ; J^2 %+d, J chi %+d ; menu %d (closure %.1e, Hermitian part %d, '
            'colour-odd %d)' % (str(key), fs, mn(fs), ts, mn(ts), J2, Jchi, len(W), clos, herm_dim, codd_dim))
        say('             images of D_L: %s ; of D_MAJ: %s (J-bilinear Majorana survival %s)'
            % (img_full, img_maj, {k: '%.2e' % v for k, v in surv.items()}))
        say('             P1 %s (%s) ; P2 %s ; P3 %s (particle inertia %s, H+ inertia %s) ; P4 %s (M0 anti %.1e, M1 sym %.1e, '
            'kinetic rank %d, Dirac survival %.2e)' % (P1, p1_note, P2, P3, inert_p, inert_all, P4, anti, sym, krank, dirac_surv))
    passing = [k for k, v in res.items() if v['P1'] and v['P2'] and v['P3'] and v['P4']]
    rec['Q1']['data'] = res
    rec['Q1']['passing'] = passing
    return passing


# ======================================================================================================================
# Q2: the repaired reading
# ======================================================================================================================
CJr, btr = product(Cm_, gF)
Mbr = CJr.conj().T @ btr
CJri = np.linalg.inv(CJr)


def DF_of(DL):
    return chip @ DL


def part_K21():
    Ep0, _, _ = shells(np.zeros((N, N), complex), CJr, btr)
    a = mx(Ep0) < 1e-12
    _, Dd_only, _ = DL_of(f=0.0)
    Epb, _, _ = shells(DF_of(Dd_only), CJr, btr)
    eu_b, _ = euclid_sq(Dd_only)
    dev_b = match_multisets(Epb ** 2, eu_b.astype(complex))
    b = dev_b < 1e-10 * max(1.0, float(np.max(np.abs(eu_b)))) and mx(np.imag(Epb)) < 1e-10
    chiT = np.diag([1.0, -1.0]).astype(complex)
    wT, VT = np.linalg.eigh(np.kron(chM, chiT))
    BpT = VT[:, wT > 0.5]
    toy = {}
    for lab, DF in (('Hermitian', np.array([[0, 0.8], [0.8, 0]], complex)), ('anti-Hermitian', np.array([[0, 0.8], [-0.8, 0]], complex))):
        toy[lab] = np.sort_complex(-np.linalg.eigvals(BpT.conj().T @ np.kron(g[0] @ chM, DF) @ BpT))
    c = (np.allclose(toy['Hermitian'], np.sort_complex(np.array([-0.8j, -0.8j, 0.8j, 0.8j])), atol=1e-12)
         and np.allclose(toy['anti-Hermitian'], np.sort_complex(np.array([-0.8, -0.8, 0.8, 0.8], complex)), atol=1e-12))
    say('K2-1: (a) D_F = 0: max|E| %.1e -> %s ; (b) Dirac only, repaired: max|E^2 - eig D_E^2| %.1e -> %s ; (c) toy %s / %s -> %s'
        % (mx(Ep0), a, dev_b, b, np.round(toy['Hermitian'], 12), np.round(toy['anti-Hermitian'], 12), c))
    rec['controls']['K2-1'] = dict(a=a, b_dev=dev_b, b=b, c=c, ok=bool(a and b and c))
    return bool(a and b and c)


def part_Q2():
    out = {}
    W, A = MENUS[('J-', 'gF')]
    DF = DF_of(DLc)
    DE = chim @ DLc
    # A. finite axioms
    fa = dict(odd=mx(gF @ DF + DF @ gF), krein=mx(gF @ DF.conj().T @ gF - DF),
              jreal=mx(Cm_ @ DF.conj() @ np.linalg.inv(Cm_) - DF), in_menu=span_res(A, DF),
              partner=mx(gF @ DF - s_sign * DE))
    okA = max(fa['odd'], fa['krein'], fa['jreal'], fa['partner']) < 1e-12 and fa['in_menu'] < 1e-10
    say('A. finite axioms: odd %.1e, gamma_F-Krein-s.a. %.1e, J_- real %.1e, in the (J-,gF) menu %.1e, gamma_F D_F = s D_E %.1e -> %s'
        % (fa['odd'], fa['krein'], fa['jreal'], fa['in_menu'], fa['partner'], 'PASS' if okA else 'FAIL'))
    out['A'] = dict(fa, ok=okA)
    # B. total axioms
    ts = signs(CJr, btr, ct)
    Mass = np.kron(chM, DF)
    tb = dict(signs=ts, odd=mx(ct @ Mass + Mass @ ct), krein=mx(btr @ Mass.conj().T @ btr - Mass),
              jcomm=mx(CJr @ Mass.conj() @ CJri - Mass),
              kin_anti=max(mx(btr @ (1j * q).conj().T @ btr + 1j * q) for q in kin),
              kin_j=max(mx(CJr @ (1j * q).conj() @ CJri - 1j * q) for q in kin),
              kin_odd=max(mx(ct @ q + q @ ct) for q in kin))
    okB = ts == (1, 1, -1, -1) and max(v for k, v in tb.items() if k != 'signs') < 1e-12
    say('B. total: signs %s (m,n)=%s ; chi_M(x)D_F odd %.1e, Krein-s.a. %.1e, J-comm %.1e ; i gamma(x)1 Krein-anti %.1e, '
        'J-comm %.1e, odd %.1e -> %s' % (ts, mn(ts), tb['odd'], tb['krein'], tb['jcomm'], tb['kin_anti'], tb['kin_j'],
                                           tb['kin_odd'], 'PASS' if okB else 'FAIL'))
    out['B'] = dict(tb, ok=okB)
    # C. shells at the six points
    points = [('central f=0.7', dict(f=0.7)), ('f=0.05', dict(f=0.05)), ('f=0.5', dict(f=0.5)), ('f=2', dict(f=2.0)),
              ('f=20', dict(f=20.0)), ('admixture r=-0.058', dict(f=0.7, r=-0.058))]
    rows = {}
    okC = True
    for lab, kw in points:
        DL, Dd, Dm = DL_of(**kw)
        DFp = DF_of(DL)
        Ep, ET, U = shells(DFp, CJr, btr)
        eu, _ = euclid_sq(DL)
        sc2 = max(1.0, float(np.max(np.abs(eu))))
        sc = max(1.0, float(np.max(np.abs(Ep))))
        cls = classify(Ep, sc)
        dev = match_multisets(Ep ** 2, eu.astype(complex))
        cross = match_multisets(Ep, ET)
        kk = -np.linalg.eigvals(Bp.conj().T @ np.kron(g[1] @ chM, DFp) @ Bp)
        nk = int(np.sum(np.abs(np.imag(kk)) < 1e-9 * max(1.0, float(np.max(np.abs(kk))))))
        good = cls == (64, 0, 0) and dev < 1e-8 * sc2 and cross < 1e-8 * sc and nk == 0
        okC &= good
        nuE = nu_E2(ET, U)
        rows[lab] = dict(classes=cls, dev=dev, pencil_vs_T=cross, spacelike_real=nk, nu_E2=nuE, ok=good)
        say('C. %-20s shells real/imag/complex %s ; max|E^2 - eig D_E^2| %.2e (scale %.3g) ; pencil vs -eig T %.1e ; '
            'real spacelike roots %d ; nu E^2 %s -> %s' % (lab, cls, dev, sc2, cross, nk,
                                                            [complex(round(z.real, 6), round(z.imag, 6)) for z in nuE],
                                                            'ok' if good else 'FAIL'))
    out['C'] = dict(rows=rows, ok=okC)
    # D. covariance
    Epc, _, _ = shells(DF, CJr, btr)

    def boost(p, et, axis):
        ch, sh = np.cosh(et), np.sinh(et)
        q = np.array(p, complex)
        E0, px = q[0], q[1 + axis]
        q[0], q[1 + axis] = ch * E0 + sh * px, sh * E0 + ch * px
        return q

    worst = 0.0
    for E in Epc:
        for axis in range(3):
            for et in (0.3, 1.0, 2.0):
                p = boost([E, 0, 0, 0], et, axis)
                ps = g[0] * p[0] - g[1] * p[1] - g[2] * p[2] - g[3] * p[3]
                sv = np.linalg.svd((np.kron(ps, I32) + np.kron(chM, DF)) @ Bp, compute_uv=False)
                worst = max(worst, float(sv[-1] / sv[0]))
    okD = worst < 1e-9
    say('D. covariance: largest smallest/largest singular value over 64 shells x 9 boosts %.1e -> %s' % (worst, 'PASS' if okD else 'FAIL'))
    out['D'] = dict(worst=worst, ok=okD)
    # E. the Grassmann J-bilinear
    M0 = Bp.T @ Mbr @ np.kron(chM, DF) @ Bp
    M1 = [Bp.T @ Mbr @ q @ Bp for q in kin]
    anti = mx(M0 + M0.T)
    sym = max(mx(q - q.T) for q in M1)
    krank = int(np.linalg.matrix_rank(M1[0], tol=1e-9))
    mrank = int(np.linalg.matrix_rank(Bp.T @ Mbr @ np.kron(chM, chip @ DMAJ) @ Bp, tol=1e-9))
    ip = inertia(Bpart, btr)
    ia = inertia(Bp, btr)
    okE = anti < 1e-12 and sym < 1e-12 and krank == 64 and mrank == 4 and ip in ((0, 32), (32, 0))
    say('E. J-bilinear: |M0^T + M0| %.1e ; |M1^T - M1| %.1e ; kinetic rank %d ; Majorana rank %d ; particle inertia %s ; '
        'H+ inertia %s -> %s' % (anti, sym, krank, mrank, ip, ia, 'PASS' if okE else 'FAIL'))
    out['E'] = dict(M0_anti=anti, M1_sym=sym, kin_rank=krank, maj_rank=mrank, inertia_particles=ip, inertia_Hplus=ia, ok=okE)
    # F. Majorana-Weyl
    J2 = sgn(CJr @ CJr.conj(), np.eye(4 * N))
    Pp = Bp @ Bp.conj().T
    pres = mx((np.eye(4 * N) - Pp) @ CJr @ Bp.conj())
    vecs = []
    for k in range(Bp.shape[1]):
        for v in (Bp[:, k], 1j * Bp[:, k]):
            w = (v + CJr @ v.conj()) / 2
            vecs.append(np.concatenate([w.real, w.imag]))
    u, sv, vt = np.linalg.svd(np.array(vecs), full_matrices=False)
    rdim = int(np.sum(sv > 1e-8 * sv[0]))
    Emw = np.array([b[:4 * N] + 1j * b[4 * N:] for b in vt[:rdim]]).T
    A0 = Emw.conj().T @ btr @ np.kron(chM, DF) @ Emw
    A1 = Emw.conj().T @ btr @ kin[0] @ Emw
    A0m = Emw.conj().T @ btr @ np.kron(chM, chip @ DMAJ) @ Emw
    f = dict(J2=J2, preserves_Hplus=pres, real_dim=rdim, A0_real_part=mx(A0.real), A0_sym_part=mx(A0 + A0.T),
             A1_imag_part=mx(A1.imag), A1_antisym_part=mx(A1 - A1.T),
             A1_rank=int(np.linalg.matrix_rank(A1, tol=1e-9)), majorana_part=float(np.linalg.norm(A0m)),
             majorana_imag_antisym=max(mx(A0m.real), mx(A0m + A0m.T)))
    okF = (J2 == 1 and pres < 1e-12 and rdim == 64 and max(f['A0_real_part'], f['A0_sym_part'], f['A1_imag_part'],
                                                             f['A1_antisym_part']) < 1e-12
           and f['A1_rank'] == 64 and f['majorana_part'] > 1e-8)
    say('F. Majorana-Weyl: J^2 %+d, J preserves H+ %.1e, real dim %d ; A0 real part %.1e, symmetric part %.1e ; A1 imaginary '
        'part %.1e, antisymmetric part %.1e, rank %d ; Majorana part of A0 %.3e (imag/antisym residual %.1e) -> %s'
        % (J2, pres, rdim, f['A0_real_part'], f['A0_sym_part'], f['A1_imag_part'], f['A1_antisym_part'], f['A1_rank'],
           f['majorana_part'], f['majorana_imag_antisym'], 'PASS' if okF else 'FAIL'))
    out['F'] = dict(f, ok=okF)
    # G. order zero and order one
    Cpi, Cmi = np.linalg.inv(Cp), np.linalg.inv(Cm_)
    opp_p = lambda b: Cp @ b.T @ Cpi
    opp_m = lambda b: Cm_ @ b.T @ Cmi
    oz = 0.0
    for _ in range(6):
        a = sum(c * x for c, x in zip(rng.normal(size=len(piA)), piA))
        b = sum(c * x for c, x in zip(rng.normal(size=len(piA)), piA))
        B_ = opp_m(b)
        oz = max(oz, mx(a @ B_ - B_ @ a) / (np.linalg.norm(a) * np.linalg.norm(B_)))

    def eq_dim(D, opp):
        rows_ = []
        for a in piA:
            Da = D @ a - a @ D
            rows_.append(np.concatenate([(Da @ opp(b) - opp(b) @ Da).ravel() for b in piA]))
        Mx = np.array(rows_).T
        s_ = np.linalg.svd(np.vstack([Mx.real, Mx.imag]), compute_uv=False)
        return len(piA) - int(np.sum(s_ > 1e-8 * max(1.0, s_[0])))

    mseg = F3.majorana_on(F3.l_segre)
    mr2 = F3.majorana_on(F3.l_rank2)
    eqA = dict(segre=eq_dim(chim @ mseg, opp_p), rank2=eq_dim(chim @ mr2, opp_p), dirac=eq_dim(Ddc, opp_p), full=eq_dim(DLc, opp_p))
    eqR = dict(segre=eq_dim(chip @ chim @ mseg, opp_m), rank2=eq_dim(chip @ chim @ mr2, opp_m), dirac=eq_dim(chip @ Ddc, opp_m),
               full=eq_dim(chip @ DLc, opp_m))
    okG = oz < 1e-12 and eqA == eqR and (eqA['segre'], eqA['rank2'], eqA['dirac']) == (24, 13, 40)
    say('G. order zero with J_-: %.1e ; equalizers reading A %s ; repaired %s (paper 24, 13, 40) -> %s'
        % (oz, eqA, eqR, 'PASS' if okG else 'FAIL'))
    out['G'] = dict(order_zero=oz, eq_readingA=eqA, eq_repaired=eqR, ok=okG)
    # H. fluctuations
    def om1(D):
        return F3.span_basis(a @ (D @ b - b @ D) for a in piA for b in piA)

    QL, QR = om1(DLc), om1(DF)
    worst_h = 0.0
    for r in QL:
        v = (chip @ r.reshape(N, N)).ravel()
        proj = (v @ QR.conj().T) @ QR
        worst_h = max(worst_h, float(np.linalg.norm(v - proj) / np.linalg.norm(v)))
    dims = dict(L_full=QL.shape[0], R_full=QR.shape[0], L_dirac=om1(Ddc).shape[0], R_dirac=om1(chip @ Ddc).shape[0],
                L_maj=om1(DMAJ).shape[0], R_maj=om1(chip @ DMAJ).shape[0])
    okH = QL.shape[0] == QR.shape[0] and worst_h < 1e-10
    say('H. Omega^1: dims %s ; chi_+ Omega^1(D_L) inside Omega^1(chi_+ D_L): residual %.1e -> %s' % (dims, worst_h, 'PASS' if okH else 'FAIL'))
    out['H'] = dict(dims=dims, residual=worst_h, ok=okH)
    rec['Q2'] = out
    return all(v['ok'] for v in out.values())


# ======================================================================================================================
# recorded items
# ======================================================================================================================
def menu_signed(Cc, beta, a, j):
    idx16 = np.where(np.abs(np.diag(F3.P16)) > 0.5)[0]
    idx16b = np.where(np.abs(np.diag(F3.P16b)) > 0.5)[0]
    Ci = np.linalg.inv(Cc)
    gens = []
    for i in idx16:
        for k in idx16b:
            for (r, c) in ((i, k), (k, i)):
                Em = np.zeros((N, N), complex); Em[r, c] = 1.0
                for Y in (Em, 1j * Em):
                    Z = (Y + a * beta @ Y.conj().T @ beta) / 2
                    Z = (Z + j * Cc @ np.conj(Z) @ Ci) / 2
                    gens.append(Z)
    return CL.real_basis(gens, N)


def part_RNG():
    Cprime = Cp @ gF.conj()
    bprime = chim @ gF
    Cpri = np.linalg.inv(Cprime)
    out = {}
    for lab, a, j, spac in (('S1 (1 (x) Y1)', 1, 1, I4), ('S2 (chi_M (x) Y2)', -1, -1, chM)):
        S = menu_signed(Cprime, bprime, a, j)
        cond = max(max(mx(bprime @ Y.conj().T @ bprime - a * Y), mx(Cprime @ Y.conj() @ Cpri - j * Y), mx(gF @ Y + Y @ gF)) for Y in S)
        ev_dim, Ev = real_rank([(Y + chip @ Y @ chip) / 2 for Y in S])
        od_dim, Od = real_rank([(Y - chip @ Y @ chip) / 2 for Y in S])

        def herm_class(Ys):
            worst_h, worst_a = 0.0, 0.0
            for Y in Ys:
                T = Bp.conj().T @ np.kron(g[0] @ spac, Y) @ Bp
                n = max(mx(T), 1e-300)
                worst_h = max(worst_h, mx(T - T.conj().T) / n)
                worst_a = max(worst_a, mx(T + T.conj().T) / n)
            return worst_h, worst_a

        eh = herm_class(Ev)
        oh = herm_class(Od)
        out[lab] = dict(dim=len(S), conditions=cond, dirac_type_dim=ev_dim, majorana_type_dim=od_dim,
                        dirac_T_nonhermiticity=eh[0], dirac_T_nonantihermiticity=eh[1],
                        majorana_T_nonhermiticity=oh[0], majorana_T_nonantihermiticity=oh[1])
        say('R-NG %s: dim %d (conditions %.1e) ; Dirac-type (chi_+-even) %d: T Hermitian to %.1e ; Majorana-type (chi_+-odd) %d: '
            'T anti-Hermitian to %.1e' % (lab, len(S), cond, ev_dim, eh[0], od_dim, oh[1]))
    rec['recorded']['R-NG'] = out


def part_REQ():
    W, A = MENUS[('J-', 'gF')]
    DE = chim @ DLc
    out = {}
    out['iDE_in_menu'] = span_res(A, 1j * DE)
    out['barrett_identity'] = mx(np.kron(1j * chM, DE) - np.kron(chM, 1j * DE))
    V = (I32 + 1j * gF) / np.sqrt(2)
    VDV = V @ (1j * DE) @ V.conj().T
    sgn_v = 1 if mx(VDV - chip @ DLc) < mx(VDV + chip @ DLc) else -1
    out['V_sign'] = sgn_v
    out['V_residual'] = mx(VDV - sgn_v * chip @ DLc)
    out['V_unitary'] = mx(V @ V.conj().T - I32)
    out['V_commutes_Jminus'] = mx(Cm_ @ V.conj() @ np.linalg.inv(Cm_) - V)
    out['V_commutes_gF_chis'] = max(mx(V @ X - X @ V) for X in (gF, chip, chim))
    out['V_commutes_algebra'] = max(mx(V @ a - a @ V) for a in piA)
    p = rng.normal(size=4)
    ps = g[0] * p[0] - g[1] * p[1] - g[2] * p[2] - g[3] * p[3]
    lhs = np.kron(bM, chim @ gF) @ (np.kron(ps, chip) + np.kron(chM, DLc))
    rhs = s_sign * np.kron(bM, I32) @ (np.kron(ps, I32) + np.kron(chM, chip @ DLc))
    out['twisted_kinetic_identity'] = mx(lhs - rhs)
    say('R-EQ: i D_E in the (J-,gF) menu %.1e ; i chi_M(x)D_E = chi_M(x)(i D_E) %.1e ; V(i D_E)V^dag = %+d chi_+ D_L to %.1e '
        '(V unitary %.1e, commutes with J_- %.1e, with gamma_F/chi_+/chi_- %.1e, with pi(A_F) %.1e) ; twisted-kinetic '
        'identity %.1e' % (out['iDE_in_menu'], out['barrett_identity'], sgn_v, out['V_residual'], out['V_unitary'],
                           out['V_commutes_Jminus'], out['V_commutes_gF_chis'], out['V_commutes_algebra'],
                           out['twisted_kinetic_identity']))
    rec['recorded']['R-EQ'] = out


def part_RVEC():
    vneg = [a for a in range(len(Gam)) if np.allclose(chim @ Gam[a] + Gam[a] @ chim, 0)]
    G = Gam[vneg[0]]
    WA, AA = MENUS[('J+', 'chi-')]
    WR, AR = MENUS[('J-', 'gF')]
    out = dict(index=vneg[0], n_vminus=len(vneg), Gamma_in_readingA=span_res(AA, G), Gamma_in_repaired=span_res(AR, G),
               chip_Gamma_in_repaired=span_res(AR, chip @ G))
    say('R-VEC: V_- generator Gamma_%d (of %d): in the reading-A menu (residual %.1e) ; in the repaired menu (residual %.2e) ; '
        'chi_+ Gamma in the repaired menu (residual %.1e)' % (out['index'], out['n_vminus'], out['Gamma_in_readingA'],
                                                               out['Gamma_in_repaired'], out['chip_Gamma_in_repaired']))
    rec['recorded']['R-VEC'] = out


def part_RRECON():
    out = {}
    for lab, (CF, bF, Dd, Dm) in (('adopted (J+, chi-)', (Cp, chim, Ddc, Dmc)), ('repaired (J-, gF)', (Cm_, gF, chip @ Ddc, chip @ Dmc))):
        CJ, bt = product(CF, bF)
        ts = signs(CJ, bt, ct)
        s_tot = ts[0] * ts[2]
        B = Bpart
        Q = CJ @ B.conj()
        H = B.conj().T @ bt @ np.kron(chM, Dd) @ B
        Ha = Q.conj().T @ bt @ np.kron(chM, Dd) @ Q
        Hk = B.conj().T @ bt @ (1j * kin[0]) @ B
        Hka = Q.conj().T @ bt @ (1j * kin[0]) @ Q
        Mx = Q.conj().T @ bt @ np.kron(chM, Dm) @ B
        r = dict(s_tot=s_tot, dirac_rel=mx(Ha.T - s_tot * H) / max(mx(H), 1e-300),
                 kinetic_rel=mx(Hka.T + s_tot * Hk) / max(mx(Hk), 1e-300),
                 majorana_cross_antisym=mx(Mx + Mx.T) / max(mx(Mx), 1e-300), majorana_cross_norm=float(np.linalg.norm(Mx)),
                 grassmann_factor=1 - s_tot, commuting_factor=1 + s_tot)
        out[lab] = r
        say('R-RECON %s: s_tot %+d ; H_a^T = s H to %.1e ; kinetic H_a^T = -s H to %.1e ; Majorana cross antisymmetric to %.1e '
            '(norm %.3e) ; Grassmann factor 1-s = %d, commuting factor 1+s = %d'
            % (lab, s_tot, r['dirac_rel'], r['kinetic_rel'], r['majorana_cross_antisym'], r['majorana_cross_norm'],
               r['grassmann_factor'], r['commuting_factor']))
    rec['recorded']['R-RECON'] = out


def part_RA4():
    def mixed_quartic(A_, B_):
        t4 = lambda X: complex(np.trace(np.linalg.matrix_power(X, 4)))
        return 0.5 * (t4(A_ + B_) + t4(A_ - B_)) - t4(A_) - t4(B_)
    cR = mixed_quartic(chip @ Ddc, chip @ Dmc)
    cE = mixed_quartic(chim @ Ddc, chim @ Dmc)
    cL = mixed_quartic(Ddc, Dmc)
    say('R-A4: Tr D^4 Dirac-Majorana mixed part: repaired D_F -> %s ; Euclidean D_E -> %s ; literal D_L -> %s'
        % (np.round(cR, 8), np.round(cE, 8), np.round(cL, 8)))
    rec['recorded']['R-A4'] = dict(repaired=cR, euclidean=cE, literal=cL)


# ======================================================================================================================
ctrl_ok = run_part('controls C-0..C-3 (Q1) and K2-2', part_controls)
passing = run_part('Q1: the eight finite data', part_Q1)
k21 = run_part('K2-1 (Q2 known answers)', part_K21)
q2_ok = run_part('Q2: the repaired reading (J-, gamma_F), D_F = chi_+ D_L', part_Q2)
run_part('R-NG: the no-go for the adopted datum', part_RNG)
run_part('R-EQ: equivalences', part_REQ)
run_part('R-VEC: the fibre vectors', part_RVEC)
run_part('R-RECON: the reconstruction of thm:fermionic(b)', part_RRECON)
run_part('R-A4: the finite a4 cross term', part_RA4)

# verdicts
controls_q1 = bool(ctrl_ok) and 'controls C-0..C-3 (Q1) and K2-2' not in rec['crashes']
if not controls_q1 or passing is None:
    q1 = 'INCONCLUSIVE'
elif len(passing) == 1 and passing[0] == ('J-', 'gF'):
    q1 = 'UNIQUE REPAIR'
elif len(passing) == 1:
    q1 = 'UNIQUE (OTHER)'
elif len(passing) >= 2:
    q1 = 'MULTIPLE'
else:
    q1 = 'NONE'
controls_q2 = controls_q1 and bool(k21) and rec['controls'].get('K2-2', {}).get('ok', False)
if not controls_q2 or q2_ok is None:
    q2 = 'INCONCLUSIVE'
elif q2_ok:
    q2 = 'REPAIR HEALTHY'
else:
    q2 = 'REPAIR DEFECTIVE (%s)' % ', '.join(k for k, v in rec['Q2'].items() if not v['ok'])
rec['verdicts'] = dict(Q1=q1, Q1_passing=passing, Q2=q2)
say('\nQ1 VERDICT: %s (data passing P1-P4: %s)' % (q1, passing))
say('Q2 VERDICT: %s' % q2)
R.save_json('rar_repair.json', rec)
say('SUMMARY: controls Q1 %s, Q2 %s ; Q1 %s ; Q2 %s ; crashes %s ; %.0f s'
    % (controls_q1, controls_q2, q1, q2, list(rec['crashes']), time.time() - T0))
