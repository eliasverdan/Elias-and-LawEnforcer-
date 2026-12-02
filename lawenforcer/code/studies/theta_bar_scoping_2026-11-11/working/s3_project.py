"""Scoping TB, step S3(b): the one-loop Yukawa term of the quartic beta functional, 16 pi^2 dV/dt = ... - tr[(M M^dag)^2]
(W1's betacore convention, L = -1/2 psi^T M(phi) psi + h.c.), for THREE families with general family matrices, projected
on the 191 invariants and in particular on the parity-even CP-odd ones.

Own construction (the engine's Yukawa running, glhs_lib / gls_rg, has block-diagonal families with real diagonal
couplings and cannot take general matrices): per family 16 Weyl fermions (psi_L (4,2,1): 8, psi^c (4bar,1,2): 8),
  M = [[ FL (x) conj(H_L) ,  sum_a Y_a (x) D_a ],
       [ (same)^T         ,  F  (x) H_R        ]],     48 x 48, family (x) gauge,
  D_Phi = 1_4 (x) conj(Phi), D_Phi~ = 1_4 (x) conj(Phi~), Phi~ = eps conj(Phi) eps^T,
  D_Sigma[(i,al),(j,a)] = conj(Sigma[i,j,al,a]), Sigma~[i,j,al,a] = eps_al,be eps_a,b conj(Sigma[j,i,be,b]).
  Parity (W1's Content.parity) is a symmetry iff Y_a = Y_a^dag and FL = conj(F) (checked below).
Steps: (a) checks: gauge invariance, parity, the span; (b) trace identities on random matrices; (c) regression of the
CP-odd coefficients on the candidate invariants Im Tr(H A B), H = F^dag F or its transpose, A, B Dirac matrices;
(d) numbers at K1 with two declared three-family completions and a scan over their free phases.
Usage: python s3_project.py -> s3_project_output.json (refuses to overwrite)."""
import sys, pathlib, pickle, json, math, itertools
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.linalg import expm

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 's3_project_output.json'
assert not OUT.exists(), 'output exists; never overwrite'
N = HERE.parents[1]
W1 = N / 'gauge_loop_so77_2026-11-05' / 'w1'
GL = N / 'gl_mechanisms_2026-11-06'
sys.path.insert(0, str(W1))
from fields import Content                       # noqa: E402
from invariants import eval_pattern_batch, EPS   # noqa: E402

basis = pickle.load(open(GL / 'glhe' / 'basis_191.pkl', 'rb')); K = len(basis)
names = [''.join(f + ('~' if cj else '') for f, cj in b[0]) + ' ' + b[3] for b in basis]
is_im = np.array([b[3] == 'im' for b in basis])
C = Content(with_sigma=True)
rng = np.random.default_rng(20261111)
NP = 420
pts = rng.normal(size=(NP, C.n))
fields = ['R', 'L', 'P', 'S']
st = {}
for f in fields:
    T = np.array([C.tensor(p, f) for p in pts]); st[(f, False)] = T; st[(f, True)] = T.conj()
V0 = np.zeros((K, NP))
for k, (slots, spec, neps, part) in enumerate(basis):
    v = eval_pattern_batch(st, tuple(slots), spec, neps); V0[k] = v.real if part == 're' else v.imag
V0pinv = np.linalg.pinv(V0.T)                         # coefficients c = V0pinv @ values
d1 = np.load(HERE / 's1_Pm_Cm.npz', allow_pickle=True); Pm, Cm = d1['Pm'], d1['Cm']

I4 = np.eye(4)
def blocks(phi):
    HR = C.tensor(phi, 'R').reshape(8, 8); HL = C.tensor(phi, 'L').reshape(8, 8)
    P = C.tensor(phi, 'P'); S = C.tensor(phi, 'S')
    Pt = EPS @ P.conj() @ EPS.T
    St = np.einsum('xy,ab,jiyb->ijxa', EPS, EPS, S.conj())
    D = [np.kron(I4, P.conj()), np.kron(I4, Pt.conj()),
         S.conj().transpose(0, 2, 1, 3).reshape(8, 8), St.conj().transpose(0, 2, 1, 3).reshape(8, 8)]
    return HL, HR, D
def Mfull(phi, Ys, F, FL):
    HL, HR, D = blocks(phi)
    nf = F.shape[0]
    MLR = sum(np.kron(Y, Da) for Y, Da in zip(Ys, D))
    M = np.zeros((16 * nf, 16 * nf), complex)
    M[:8 * nf, :8 * nf] = np.kron(FL, HL.conj()); M[8 * nf:, 8 * nf:] = np.kron(F, HR)
    M[:8 * nf, 8 * nf:] = MLR; M[8 * nf:, :8 * nf] = MLR.T
    return M
def Q(phi, Ys, F, FL):
    M = Mfull(phi, Ys, F, FL); A = M @ M.conj().T
    return float(np.real(np.trace(A @ A)))
def coef(Ys, F, FL=None, P=pts):
    FL = F.conj() if FL is None else FL
    q = np.array([Q(p, Ys, F, FL) for p in P])
    c = V0pinv @ q
    return c, float(np.linalg.norm(V0.T @ c - q) / np.linalg.norm(q))

def herm(n, r): A = r.normal(size=(n, n)) + 1j * r.normal(size=(n, n)); return (A + A.conj().T) / 2
def csym(n, r): A = r.normal(size=(n, n)) + 1j * r.normal(size=(n, n)); return (A + A.T) / 2
Z3 = np.zeros((3, 3))
res = {}

# ---------------------------------------------------------------- (a) checks
r = np.random.default_rng(5)
Ys = [herm(3, r) for _ in range(4)]; F = csym(3, r)
phi = pts[0]; q0 = Q(phi, Ys, F, F.conj())
g_inv = max(abs(Q(expm(0.3 * C.t[A]) @ phi, Ys, F, F.conj()) - q0) / abs(q0) for A in range(21))
p_inv = abs(Q(C.parity(phi), Ys, F, F.conj()) - q0) / abs(q0)
Yn = [Y + 0.3 * (r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))) for Y in Ys]
p_viol_nonherm = abs(Q(C.parity(phi), Yn, F, F.conj()) - Q(phi, Yn, F, F.conj())) / abs(q0)
p_viol_FL = abs(Q(C.parity(phi), Ys, F, F) - Q(phi, Ys, F, F)) / abs(q0)
c, rs = coef(Ys, F)
print(f'(a) gauge invariance of tr[(M M^dag)^2]: {g_inv:.1e}; parity with Hermitian Y_a and FL = conj(F): {p_inv:.1e}; '
      f'with non-Hermitian Y_a: {p_viol_nonherm:.1e}; with FL = F: {p_viol_FL:.1e}')
print(f'    fit onto the 191: residual {rs:.1e}; |c Pm - c| / |c| = {np.linalg.norm(c @ Pm - c) / np.linalg.norm(c):.1e}; '
      f'CP-odd part / total = {np.linalg.norm(c[is_im]) / np.linalg.norm(c):.3e}')
res['checks'] = dict(gauge=g_inv, parity=p_inv, parity_nonherm=p_viol_nonherm, parity_FL=p_viol_FL, fit_res=rs)

# ---------------------------------------------------------------- (b) trace identities
def odd_norm(Ys, F):
    c, rs = coef(Ys, F); return float(np.linalg.norm(c[is_im])), float(np.linalg.norm(c)), c
cases = {}
r = np.random.default_rng(7)
Y, Yt, S, St, F = herm(3, r), herm(3, r), herm(3, r), herm(3, r), csym(3, r)
one = lambda x: np.array([[x]], complex)
cases['one family (real numbers)'] = odd_norm([one(0.5), one(0.0), one(0.3), one(0.0)], one(0.4))
cases['one family, all four Dirac couplings, complex f'] = odd_norm([one(0.5), one(0.2), one(0.3), one(-0.4)], one(0.4 * np.exp(0.7j)))
cases['3 fam: Y, S Hermitian; F = 0'] = odd_norm([Y, Z3, S, Z3], Z3)
cases['3 fam: Y, S real symmetric; F real symmetric'] = odd_norm([Y.real, Z3, S.real, Z3], F.real)
cases['3 fam: Y only + complex F'] = odd_norm([Y, Z3, Z3, Z3], F)
cases['3 fam: S only + complex F'] = odd_norm([Z3, Z3, S, Z3], F)
Uq, _ = np.linalg.qr(r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3)))
cases['3 fam: Y, S Hermitian; F^dag F = 1 (F = U U^T)'] = odd_norm([Y, Z3, S, Z3], Uq @ Uq.T)
cases['3 fam: Y, S commuting (S = a Y + b Y^2); complex F'] = odd_norm([Y, Z3, 0.3 * Y + 0.2 * Y @ Y, Z3], F)
cases['3 fam: Y, S Hermitian; complex F  (PQ-conserving, generic)'] = odd_norm([Y, Z3, S, Z3], F)
cases['3 fam: Y, Yt Hermitian; F = 0'] = odd_norm([Y, Yt, Z3, Z3], Z3)
cases['3 fam: Y, Yt, S Hermitian; F = 0'] = odd_norm([Y, Yt, S, Z3], Z3)
cases['3 fam: four Dirac matrices; F = 0'] = odd_norm([Y, Yt, S, St], Z3)
cases['3 fam: four Dirac matrices; complex F (generic)'] = odd_norm([Y, Yt, S, St], F)
print('(b) CP-odd part of the projection (norm over the 69 CP-odd coefficients; total norm):')
res['cases'] = {}
for nm, (a, b, cc) in cases.items():
    im_idx = [int(k) for k in np.where(is_im & (np.abs(cc) > 1e-9 * b))[0]]
    print(f'    {nm:62s} {a:10.3e}  {b:10.3e}  nonzero CP-odd elements: {im_idx}')
    res['cases'][nm] = dict(odd=a, total=b, elements=im_idx)

# ---------------------------------------------------------------- (c) regression on Im Tr(H A B)
def cand(Ys, F):
    H = F.conj().T @ F; out = []; lab = []
    nm = ['Y', 'Yt', 'S', 'St']
    for Hn, HH in (('H', H), ('H^T', H.T)):
        for a, b in itertools.combinations(range(4), 2):
            out.append(np.imag(np.trace(HH @ Ys[a] @ Ys[b]))); lab.append(f'Im Tr({Hn} {nm[a]} {nm[b]})')
    return np.array(out), lab
ND = 30
r = np.random.default_rng(11)
X = []; Cq = []
for _ in range(ND):
    Ys = [herm(3, r) for _ in range(4)]; F = csym(3, r)
    x, lab = cand(Ys, F); X.append(x)
    cF, _ = coef(Ys, F); c0, _ = coef(Ys, Z3)          # subtract the Dirac-only part: isolates terms with F
    Cq.append(cF - c0)
X = np.array(X); Cq = np.array(Cq)
TREE = [10, 12, 87, 88, 89, 91, 92, 95, 97]            # CP-odd elements that feed M4 at tree level (s2_tree)
print('(c) terms containing F: coefficient of CP-odd element k = sum_J a_kJ * J, J = Im Tr(H A B), H = F^dag F:')
res['regression'] = dict(labels=lab, elements={})
allim = np.where(is_im)[0]
worst = 0.0
for k in allim:
    a, *_ = np.linalg.lstsq(X, Cq[:, k], rcond=None)
    rr = np.linalg.norm(X @ a - Cq[:, k]) / max(np.linalg.norm(Cq[:, k]), 1e-300)
    if np.linalg.norm(Cq[:, k]) < 1e-9:
        continue
    worst = max(worst, rr)
    a[np.abs(a) < 1e-8] = 0.0
    res['regression']['elements'][int(k)] = dict(name=names[k], coef=a.tolist(), res=float(rr))
    if k in TREE:
        print(f'    {k:3d} {names[k]:12s} res {rr:.1e}: ' + ' '.join(f'{v:+.4f}*{l}' for v, l in zip(a, lab) if v != 0))
print(f'    worst relative residual over all CP-odd elements with an F-dependent source: {worst:.1e}; '
      f'elements sourced: {sorted(res["regression"]["elements"])}')
# the F-quartic part alone (no Dirac matrices) is CP-even; the Dirac-only part: which CP-odd elements, on what
r = np.random.default_rng(13)
c0, _ = coef([Z3, Z3, Z3, Z3], csym(3, r)); print(f'    Majorana-only (no Dirac couplings): CP-odd part {np.linalg.norm(c0[is_im]):.1e}')
res['regression']['worst'] = worst

# ---------------------------------------------------------------- (d) numbers at K1
k1 = json.load(open(HERE / 'k1_majorana_output.json'))['cands'][0]
cx = lambda A: np.array([[complex(z[0], z[1]) for z in row] for row in A])
Fk = cx(k1['f_dirac']); Vk = cx(k1['V'])
s2 = json.load(open(HERE / 's2_tree_output.json'))
hr = np.array(s2['points']['K1']['h'])
KQ = 1 / math.sqrt(12.0); KL = -3 / math.sqrt(12.0); VEW = 174.104
mu_, mc_, mt_ = k1['D']
md_, ms_, mb_ = 1.152690e-03, 2.294566e-02, 1.099884e+00
me_, mm_, mtau_ = 4.751287e-04, 1.000930e-01, 1.700188e+00
s12, s23, s13, dl = 2.250410e-01, 4.661964e-02, 4.159359e-03, 1.146958
c12, c23, c13 = (math.sqrt(1 - x * x) for x in (s12, s23, s13)); ed = np.exp(1j * dl)
VCKM = np.array([[c12 * c13, s12 * c13, s13 / ed],
                 [-s12 * c23 - c12 * s23 * s13 * ed, c12 * c23 - s12 * s23 * s13 * ed, s23 * c13],
                 [s12 * s23 - c12 * c23 * s13 * ed, -c12 * s23 - s12 * c23 * s13 * ed, c23 * c13]])
h0, h1, h2, h3 = hr
Mu = np.diag([mu_, mc_, mt_]) / VEW
def comp(kind, a=0.0, b=0.0):
    """basis: M_u = M_nuD diagonal (K1's Dirac basis). Md = Pq V_CKM D_d V_CKM^dag Pq^dag with Pq = diag(e^{ia},1,e^{ib})
    (the unknown relative phases between the quark and the lepton conventions); C4: M_e = V_K1 D_e V_K1^dag."""
    Pq = np.diag([np.exp(1j * a), 1.0, np.exp(1j * b)])
    Md = Pq @ VCKM @ np.diag([md_, ms_, mb_]) @ VCKM.conj().T @ Pq.conj().T / VEW
    if kind == 'C2':
        Ai = np.linalg.inv(np.array([[h0, KQ * h1], [h2, KQ * h3]]))
        return [Ai[0, 0] * Mu + Ai[0, 1] * Md, Z3, Ai[1, 0] * Mu + Ai[1, 1] * Md, Z3]
    Me = Vk @ np.diag([me_, mm_, mtau_]) @ Vk.conj().T / VEW
    A4 = np.array([[h0, h2, KQ * h1, KQ * h3], [h2, h0, KQ * h3, KQ * h1],
                   [h0, h2, KL * h1, KL * h3], [h2, h0, KL * h3, KL * h1]])
    Ai4 = np.linalg.inv(A4); Ms = [Mu, Md, Mu, Me]
    return [sum(Ai4[i, j] * Ms[j] for j in range(4)) for i in range(4)]
LLOG = math.log(1.5e15 / 4.518e13); K16 = 16 * math.pi ** 2
print(f'(d) K1: |f| (Dirac basis) diag {np.abs(np.diag(Fk)).round(8).tolist()}, |f_23| {abs(Fk[1, 2]):.5e}; '
      f'leading log L = ln(Lambda_b / m_R) = {LLOG:.4f}; c_k(m_R) = + coef_k[tr (M M^dag)^2] L / 16 pi^2 from zero at Lambda_b')
res['K1'] = dict(L=LLOG, comps={})
H = Fk.conj().T @ Fk
for kind in ('C2', 'C4'):
    sens = {int(k): v for k, v in s2['points']['K1']['sens'][kind]['dtheta_per_element'].items()}
    def theta_of(a, b, full=False):
        Ys = comp(kind, a, b)
        cF, rs = coef(Ys, Fk)
        cm = cF * LLOG / K16
        th = sum(sens[k] * cm[k] for k in sens)
        if full:
            return th, cm, Ys, rs
        return th
    th, cm, Ys, rs = theta_of(k1['params']['rhoL'], k1['params']['sigmaL'], full=True)
    x, lab = cand(Ys, Fk)
    print(f'  completion {kind} with the relative phases set to K1\'s (rhoL, sigmaL) = ({k1["params"]["rhoL"]:.3f}, '
          f'{k1["params"]["sigmaL"]:.3f}): fit residual {rs:.1e}')
    print('    invariants: ' + '  '.join(f'{l} = {v:+.3e}' for v, l in zip(x, lab) if abs(v) > 1e-12))
    print('    CP-odd couplings at m_R (leading log) on the tree-level feeders: '
          + '  '.join(f'c_{k} = {cm[k]:+.3e}' for k in sorted(sens)))
    print('    contributions to theta-bar: ' + '  '.join(f'{k}: {sens[k] * cm[k]:+.3e}' for k in sorted(sens)))
    print(f'    theta-bar (tree-level response to the leading-log couplings) = {th:+.3e}  -> |theta-bar| / 1e-10 = {abs(th) / 1e-10:.2e}')
    # CP-even check: the PQ-charged real couplings generated (C4 only), against the benchmark's b84
    print(f'    for comparison, CP-even: c_84(m_R) generated = {cm[84]:+.3e} (benchmark b84(Lambda_b) = -9.2e-4)')
    # scan over the two free relative phases
    grid = np.linspace(0, 2 * math.pi, 13)[:-1]
    ths = np.array([[theta_of(a, b) for b in grid] for a in grid])
    frac_small = float((np.abs(ths) < 1e-10).mean())
    print(f'    scan of the two relative phases (12 x 12): |theta-bar| min {np.abs(ths).min():.2e}, median '
          f'{np.median(np.abs(ths)):.2e}, max {np.abs(ths).max():.2e}; fraction below 1e-10: {frac_small:.3f}; '
          f'sign changes: {bool((ths > 0).any() and (ths < 0).any())}')
    res['K1']['comps'][kind] = dict(theta=th, cm={int(k): float(cm[k]) for k in sorted(sens)},
                                    invariants=dict(zip(lab, x.tolist())), c84=float(cm[84]),
                                    scan=dict(min=float(np.abs(ths).min()), median=float(np.median(np.abs(ths))),
                                              max=float(np.abs(ths).max()), frac_below=frac_small),
                                    absYs=[np.abs(Y_).tolist() for Y_ in Ys])
    # real-F control: Majorana matrix made real in this basis (|f| kept): does theta-bar vanish?
    cF, _ = coef(comp(kind, 0.0, 0.0), np.abs(Fk)); cmr = cF * LLOG / K16
    thr = sum(sens[k] * cmr[k] for k in sens)
    Ysr = [np.real(Y_) for Y_ in comp(kind, 0.0, 0.0)]
    cF2, _ = coef(Ysr, Fk); thr2 = sum(sens[k] * cF2[k] * LLOG / K16 for k in sens)
    cF3, _ = coef(Ysr, np.abs(Fk)); thr3 = sum(sens[k] * cF3[k] * LLOG / K16 for k in sens)
    print(f'    controls: F -> |F| (real), Dirac matrices as fitted (CKM phase kept): theta-bar {thr:+.3e}; '
          f'Dirac matrices real, F complex: {thr2:+.3e}; all real: {thr3:+.3e}')
    res['K1']['comps'][kind]['controls'] = dict(F_real=thr, Dirac_real=thr2, all_real=thr3)

json.dump(res, open(OUT, 'w'), indent=1, default=float)
print('saved', OUT.name)
