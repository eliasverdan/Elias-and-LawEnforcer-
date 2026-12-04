"""Referee MSC, item 4: the fitted points of msc_loop_output.json and the size of the loop invariant with Majorana
textures of the referee's choice.
Part A (own code only: own Eisenstein series, own observables): validate the 23 fits, describe them (distance of tau
  from the CP lines, size of d, e, branch), and evaluate I = Im Tr(F^dag F Y^dag S) for five families of Majorana
  matrices, all with largest singular value 0.41.
Part B (the AUTHOR's machinery, copied from msc_loop.py l.140-206 and run read-only: W1 fields/invariants, the
  191-element basis, TB's Hessian blocks, K1's block): coefficient of element 12 for the referee's F, and the
  response d theta-bar / d c_12 at each fitted point, so that theta-bar = sens x 8 I L / 16 pi^2 can be formed.
  Part B is NOT an independent check of the projection or of the blocks.
Run: py -3.11 ref_inv.py > ref_inv_out.txt ; writes ref_inv_out.json in this folder."""
import sys, json, math, cmath, pathlib, pickle
sys.dont_write_bytecode = True
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE.parent
N = WORK.parents[1]
KQ = 1 / math.sqrt(12)
H_K1 = np.array([0.8705, 0.0005, 0.0136, -0.4920])
VH = 174.104
LLOG = math.log(1.5e15 / 4.518e13)
K16 = 16 * math.pi ** 2
FMAX = 0.41
C0 = 1e-7
dg = lambda A: A.conj().T
rng = np.random.default_rng(555)


def eis(tau, nmax=400):
    q = cmath.exp(2j * math.pi * tau); e4 = e6 = 1.0 + 0j; qn = 1.0 + 0j
    for n in range(1, nmax + 1):
        qn *= q
        if abs(qn) < 1e-40:
            break
        e4 += 240 * n ** 3 * qn / (1 - qn); e6 -= 504 * n ** 5 * qn / (1 - qn)
    return e4, e6


def tex(c, tau):
    a, b, g, d, e = c; e4, e6 = eis(tau)
    return np.array([[0, 0, a], [0, b, g * e6], [a, g * e6, d * e4 ** 3 + e * e6 ** 2]], complex)


def M0(a, b, g, x, psi):
    return np.array([[0, 0, a], [0, b, g], [a, g, x * cmath.exp(1j * psi)]], complex)


def ckm(Mu, Md):
    wu, Uu = np.linalg.eigh(Mu @ dg(Mu)); wd, Ud = np.linalg.eigh(Md @ dg(Md))
    V = dg(Uu) @ Ud
    s13 = abs(V[0, 2]); c13 = math.sqrt(1 - s13 ** 2)
    J = (V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1])).imag
    return np.sqrt(np.abs(wu)), np.sqrt(np.abs(wd)), abs(V[0, 1]) / c13, abs(V[1, 2]) / c13, s13, J


def norm_f(F):
    return F * FMAX / np.linalg.svd(F, compute_uv=False)[0]


def inv(F, Y, S):
    return np.trace(dg(F) @ F @ dg(Y) @ S).imag


d = json.load(open(WORK / 'msc_loop_output.json'))
good = [f for f in d['fits'] if f['cost'] < 1.0]
rows_author = d['rows']
print(f'{len(d["fits"])} fits stored, {len(good)} with cost < 1; author rows: {len(rows_author)}')

pts = []
print('PART A. the fitted points, re-evaluated with own code')
print(' #  tau               dCP    |ImB*C|  max|d,e|  dev    b_u/X_u   |Y33|  |S33|  psiS-psiP  K33=Im(YdS)33  Im(YdS)_11,22')
for i, f in enumerate(good):
    x = np.array(f['x']); cu, cd = C0 * np.sinh(x[0:5]), C0 * np.sinh(x[5:10]); tau = complex(x[10], x[11])
    Mu, Md = tex(cu, tau), tex(cd, tau)
    mu, md, s12, s23, s13, J = ckm(Mu * VH, Md * VH)
    t = f['target']
    dev = max(np.abs(np.log(mu / np.array(t['mu']))).max(), np.abs(np.log(md / np.array(t['md']))).max(),
              abs(math.log(s12 / t['s12'])), abs(math.log(s23 / t['s23'])), abs(math.log(s13 / t['s13'])),
              abs(J / t['J'] - 1))
    e4, e6 = eis(tau); al = cmath.phase(e6)
    Dm = np.diag([cmath.exp(1j * al), 1, cmath.exp(-1j * al)])          # D^-1
    Ai = np.linalg.inv(np.array([[H_K1[0], KQ * H_K1[1]], [H_K1[2], KQ * H_K1[3]]]))
    Y, S = Ai[0, 0] * Mu + Ai[0, 1] * Md, Ai[1, 0] * Mu + Ai[1, 1] * Md
    Y0, S0 = Dm @ Y @ Dm, Dm @ S @ Dm                                   # basis in which only the 33 entries are complex
    assert max(np.abs(Y0.imag[:2, :]).max(), np.abs(Y0.imag[:, :2]).max(), np.abs(S0.imag[:2, :]).max()) < 1e-9 * np.abs(Y0).max() + 1e-14
    dcp = min(abs(tau.real), abs(abs(tau.real) - 0.5), abs(abs(tau) - 1))
    BC = (np.conj(e4 ** 3) * e6 ** 2).imag / abs(e4 ** 3 * e6 ** 2)
    K = (dg(Y0) @ S0 - dg(S0) @ Y0) / 2j
    dpsi = cmath.phase(S0[2, 2]) - cmath.phase(Y0[2, 2])
    Xu = cu[3] * e4 ** 3 + cu[4] * e6 ** 2
    pts.append(dict(i=i, tau=tau, Y0=Y0, S0=S0, K=K, Mu=Mu, Md=Md, Y=Y, S=S, al=al, row=rows_author[i]))
    print(f'{i:2d}  {tau.real:+.3f}{tau.imag:+.3f}i  {dcp:.3f}  {abs(BC):.1e}  {max(abs(cu[3]), abs(cu[4]), abs(cd[3]), abs(cd[4])):8.2e}  '
          f'{dev:.0e}  {abs(cu[1] / Xu):8.2e}  {abs(Y0[2, 2]):.3f}  {abs(S0[2, 2]):.4f}  {math.sin(dpsi):+.3f}     '
          f'{K[2, 2].real:+.2e}      {K[0, 0].real:+.0e},{K[1, 1].real:+.0e}')
print('  dCP = distance of tau from the nearest CP-conserving line (Re tau = 0, +-1/2, |tau| = 1); max|d,e| = largest 33 coupling of')
print('  M_u/v, M_d/v (bound in the fit: 50); dev = largest relative deviation from the synthetic target (own evaluation).')
print(f'  points with dCP < 0.02: {sum(1 for p in pts if min(abs(p["tau"].real), abs(abs(p["tau"].real) - 0.5), abs(abs(p["tau"]) - 1)) < 0.02)} of {len(pts)}')


# ---- Majorana families, all normalised to largest singular value 0.41, in the basis of Y0, S0
def fam_author_like(p):                      # author's recipe re-implemented: real couplings at the fitted tau, 3 decades
    cf = np.exp(rng.uniform(math.log(1e-3), 0.0, 5)) * rng.choice([-1, 1], 5)
    Dm = np.diag([cmath.exp(1j * p['al']), 1, cmath.exp(-1j * p['al'])])
    return norm_f(Dm @ tex(cf, p['tau']) @ Dm)


def fam_phys(p, dec=3):                      # physical parametrisation: a, b, g, |X| log-uniform, psi_F uniform
    a, b, g, x = np.exp(rng.uniform(math.log(10.0 ** -dec), 0.0, 4)) * np.array([*rng.choice([-1, 1], 3), 1])
    return norm_f(M0(a, b, g, x, rng.uniform(0, 2 * math.pi)))


def fam_slot3(p):                            # K1-like hierarchy, heavy state in slot 3
    return norm_f(M0(2e-5 * rng.choice([-1, 1]), math.exp(rng.uniform(math.log(1e-4), math.log(5e-2))) * rng.choice([-1, 1]),
                     5e-3 * rng.choice([-1, 1]), 0.41, rng.uniform(0, 2 * math.pi)))


def fam_slot2(eps):                          # heavy state in slot 2: b = 0.41, g = |X| = eps, a = min(eps, 2e-5)
    def f(p):
        return norm_f(M0(min(eps, 2e-5) * rng.choice([-1, 1]), 0.41, eps * rng.choice([-1, 1]), eps, rng.uniform(0, 2 * math.pi)))
    return f


fams = [('author-like (real couplings at tau, 3 dec.)', fam_author_like), ('physical param., 3 decades, psi_F free', fam_phys),
        ('physical param., 5 decades', lambda p: fam_phys(p, 5)),
        ('slot-3 hierarchy (0.41, 5e-3, 2e-5)', fam_slot3),
        ('slot-2 heavy, eps = 5e-3', fam_slot2(5e-3)), ('slot-2 heavy, eps = 1e-3', fam_slot2(1e-3)),
        ('slot-2 heavy, eps = 1e-4', fam_slot2(1e-4)), ('slot-2 heavy, eps = 1e-5', fam_slot2(1e-5))]
ND = 64
INV = {}
for lab, fam in fams:
    INV[lab] = np.array([[inv(fam(p), p['Y0'], p['S0']) for _ in range(ND)] for p in pts])
print('\n|I| = |Im Tr(F^dag F Y^dag S)| over the 23 points x 64 draws (median of point medians; range of point medians; '
      'smallest draw)')
for lab, _ in fams:
    A = np.abs(INV[lab]); pm = np.median(A, axis=1)
    print(f'  {lab:46s}: {np.median(pm):.1e};  {pm.min():.1e} .. {pm.max():.1e};  {A.min():.1e}')
am = np.array([p['row']['inv_med'] for p in pts])
print(f'  author\'s stored inv_med (8 draws per point)    : {np.median(am):.1e};  {am.min():.1e} .. {am.max():.1e}')
pm = np.median(np.abs(INV[fams[0][0]]), axis=1)
print(f'  own author-like point medians / author\'s inv_med: median ratio {np.median(pm / am):.2f}, range {np.min(pm / am):.2f} .. {np.max(pm / am):.2f}')
lead = np.array([FMAX ** 2 * abs(p['K'][2, 2].real) for p in pts])
pm3 = np.median(np.abs(INV['slot-3 hierarchy (0.41, 5e-3, 2e-5)']), axis=1)
print(f'  slot-3 hierarchy against the leading term 0.41^2 |K33|: ratio median {np.median(pm3 / lead):.3f}, range {np.min(pm3 / lead):.3f} .. {np.max(pm3 / lead):.3f}')
print(f'  rough theta-bar per unit response: 8 I L / 16 pi^2 = {8 * LLOG / K16:.4f} x I')

out = dict(points=[dict(tau=[p['tau'].real, p['tau'].imag], K33=float(p['K'][2, 2].real)) for p in pts],
           inv={k: v.tolist() for k, v in INV.items()})

# =============================================================================================== PART B
print('\nPART B. the author\'s projection and response (copied machinery, read-only inputs)')
try:
    W1 = N / 'gauge_loop_so77_2026-11-05' / 'w1'
    GL = N / 'gl_mechanisms_2026-11-06'
    J2 = N / 'gl_joint_nt2_2026-11-11'
    TB = N / 'theta_bar_scoping_2026-11-11' / 'working'
    sys.path.insert(0, str(W1))
    from fields import Content
    from invariants import eval_pattern_batch, EPS
    basis = pickle.load(open(GL / 'glhe' / 'basis_191.pkl', 'rb')); K = len(basis)
    is_im = np.array([b[3] == 'im' for b in basis])
    C = Content(with_sigma=True)
    r0 = np.random.default_rng(20261111)
    NP = 420
    fp = r0.normal(size=(NP, C.n))
    st = {}
    for f in ['R', 'L', 'P', 'S']:
        T = np.array([C.tensor(p, f) for p in fp]); st[(f, False)] = T; st[(f, True)] = T.conj()
    V0 = np.zeros((K, NP))
    for k, (slots, spec, neps, part) in enumerate(basis):
        v = eval_pattern_batch(st, tuple(slots), spec, neps); V0[k] = v.real if part == 're' else v.imag
    V0pinv = np.linalg.pinv(V0.T)
    I4 = np.eye(4)
    Z3 = np.zeros((3, 3), complex)

    def blocks(phi):
        HR = C.tensor(phi, 'R').reshape(8, 8); HL = C.tensor(phi, 'L').reshape(8, 8)
        P = C.tensor(phi, 'P'); S = C.tensor(phi, 'S')
        Pt = EPS @ P.conj() @ EPS.T
        St = np.einsum('xy,ab,jiyb->ijxa', EPS, EPS, S.conj())
        D = [np.kron(I4, P.conj()), np.kron(I4, Pt.conj()),
             S.conj().transpose(0, 2, 1, 3).reshape(8, 8), St.conj().transpose(0, 2, 1, 3).reshape(8, 8)]
        return HL, HR, D
    BL = [blocks(p) for p in fp]

    def coef(Ys, F, FL):
        nf = F.shape[0]; q = np.zeros(NP)
        for i, (HL, HR, D) in enumerate(BL):
            MLR = sum(np.kron(Y, Da) for Y, Da in zip(Ys, D))
            M = np.zeros((16 * nf, 16 * nf), complex)
            M[:8 * nf, :8 * nf] = np.kron(FL, HL.conj()); M[8 * nf:, 8 * nf:] = np.kron(F, HR)
            M[:8 * nf, 8 * nf:] = MLR; M[8 * nf:, :8 * nf] = MLR.T
            A = M @ M.conj().T
            q[i] = np.real(np.trace(A @ A))
        c = V0pinv @ q
        return c, float(np.linalg.norm(V0.T @ c - q) / np.linalg.norm(q))

    hb = np.load(TB / 's2_hess_blocks.npz')
    MuK, MdK, EK = hb['MuK'], hb['MdK'], hb['EK']
    feeds = [k for k in range(K) if is_im[k] and max(np.abs(MuK[k]).max(), np.abs(MdK[k]).max(), np.abs(EK[k]).max()) > 1e-12]
    K1 = json.load(open(J2 / 'gljn2' / 'out' / 'S2_c1_it1.json'))
    kb = K1['solved']['base'] if 'base' in K1.get('solved', {}) else K1['strict']['base']
    Mu0, Md0, E0 = (np.array(kb[n], complex) for n in ('Mu', 'Md', 'E'))
    M4c = lambda Mu, Md, E: np.block([[Mu, E.conj()], [E.T, Md.T]])
    light = lambda M: np.linalg.eigh(M)[1][:, 0]
    h0v = light(M4c(Mu0, Md0, E0)); h0v = h0v * np.sign(h0v[0].real)
    wrap = lambda x: (x + math.pi) % (2 * math.pi) - math.pi

    def thbar(Yp, Ys, h):
        h0, h1, h2, h3 = h
        Mu = np.conj(h0) * Yp + KQ * np.conj(h1) * Ys; Md = h2 * Yp + KQ * h3 * Ys
        return float(np.angle(np.linalg.det(Mu)) + np.angle(np.linalg.det(Md)))

    def theta_from(cm, Yp, Ys):
        dMu = np.tensordot(cm[feeds], MuK[feeds], axes=1); dMd = np.tensordot(cm[feeds], MdK[feeds], axes=1)
        dE = np.tensordot(cm[feeds], EK[feeds], axes=1)
        h = light(M4c(Mu0 + dMu, Md0 + dMd, E0 + dE))
        return wrap(thbar(Yp, Ys, h) - thbar(Yp, Ys, h0v))

    print(f'  feeders: {feeds};  K1 light doublet {np.round(h0v.real, 5).tolist()}')
    sens, chk = [], []
    for p in pts:
        e12 = np.zeros(K); e12[12] = 1e-9
        s_p = theta_from(e12, p['Y'], p['S']) / 1e-9
        e12[12] = -1e-9
        s_m = theta_from(e12, p['Y'], p['S']) / -1e-9
        sens.append(0.5 * (s_p + s_m))
    sens = np.array(sens)
    print('  response d theta-bar / d c_12 at the 23 points: |.| median '
          f'{np.median(np.abs(sens)):.1f}, min {np.abs(sens).min():.2f}, max {np.abs(sens).max():.1f}  (TB at K1 with its own Dirac sector: 32)')
    # cross-check at 6 points: the author's projection with the referee's F (in the original basis: F = D F0 D)
    for j in (0, 3, 7, 11, 16, 22):
        p = pts[j]
        Dd = np.diag([cmath.exp(-1j * p['al']), 1, cmath.exp(1j * p['al'])])
        F0 = fam_slot3(p); F = Dd @ F0 @ Dd
        c, rs = coef([p['Y'], Z3, p['S'], Z3], F, F)
        I0 = inv(F0, p['Y0'], p['S0'])
        oth = [k for k in feeds if k != 12]
        cm = np.where(is_im, c, 0.0) * LLOG / K16
        th_full = theta_from(cm, p['Y'], p['S'])
        print(f'  point {j:2d}: fit residual {rs:.0e}; c_12 = {c[12]:+.4e}, -8 I = {-8 * I0:+.4e}; other feeders max {np.abs(c[oth]).max():.1e}; '
              f'theta-bar (author\'s chain) = {th_full:+.3e}; sens x c_12 L/16pi^2 = {sens[j] * c[12] * LLOG / K16:+.3e}')
    out['sens'] = sens.tolist()
    print('\n  |theta-bar| = |sens| x 8 |I| L / 16 pi^2 over the 23 points x 64 draws:')
    print('  family                                          median of point medians   range of point medians    smallest draw   draws < 1e-10')
    for lab, _ in fams:
        TH = np.abs(sens)[:, None] * 8 * np.abs(INV[lab]) * LLOG / K16
        pm = np.median(TH, axis=1)
        print(f'  {lab:46s}: {np.median(pm):.1e}                 {pm.min():.1e} .. {pm.max():.1e}        {TH.min():.1e}        {np.mean(TH < 1e-10):.3f}')
        out.setdefault('theta', {})[lab] = TH.tolist()
    am_t = np.array([p['row']['theta_med'] for p in pts])
    print(f'  author\'s stored theta_med                      : {np.median(am_t):.1e}                 {am_t.min():.1e} .. {am_t.max():.1e}')
except Exception as ex:                                              # report, do not hide
    import traceback; traceback.print_exc(file=sys.stdout)
    print('  PART B FAILED:', repr(ex))
OUT = HERE / 'ref_inv_out.json'
json.dump(out, open(OUT, 'w'))
print('saved', OUT.name)
