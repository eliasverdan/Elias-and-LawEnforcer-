"""pt_A_controls.py -- engine controls for test A (run before any physics verdict).

K1  one-loop composite unification with the 16 Sep inputs of gut_rg.py (PDG at M_Z, one-loop running).
K3  one-loop PS scalar and Yukawa betas: general LWX/MV formulas evaluated numerically on explicit PS representation
    matrices (24 real scalars, 16 Weyl fermions) versus the hand-derived formulas of pt_engine.ps_rhs; SM limit.
K3b two-loop gauge coefficients and the two-loop Yukawa term from representation-matrix traces versus the tables;
    same trace code applied to the SM reproduces b_ij of Buttazzo (96)-(98).
K3c heavy vector spectrum from |D Delta|^2 (m_R = gR w/2 check) and the gauge-box coefficients via Tr M^4;
    the same for the secondary model's (10,1,3).
K4  one-loop run of A versus the 16 Sep step-3 numbers (x = 2.07 -> M_h ~ 125, m_t ~ 176), with a stepwise
    decomposition of every difference.
Usage: python pt_A_controls.py  (from scripts/); log -> results/pt_A_controls_runN_output.txt
"""
import sys, math, itertools
import pt_engine as E
E.startup(__file__)
import numpy as np
from scipy.optimize import brentq, root

PI = math.pi
rec = {}
verdicts = {}


def say(*a):
    print(*a, flush=True)


# =====================================================================================================
# K1
# =====================================================================================================
say('\n================ K1: one-loop composite unification (16 Sep inputs) ================')
MZ16 = 91.1876; ainv_em = 127.951; s2 = 0.23121; als16 = 0.1180
a1 = (3 / 5) * (1 - s2) * ainv_em; a2 = s2 * ainv_em; a3 = 1 / als16
C = E.CONTENTS['composite']
say('alpha^-1(M_Z) = (%.4f, %.4f, %.4f); b_SM = %s; b_PS = %s' % (a1, a2, a3, E.B_SM1, C['b']))
x_an = E.one_loop_guess(np.array([a1, a2, a3]), MZ16, E.B_SM1, C['b'])
mR_an, L_an, g_an = math.exp(x_an[0]), math.exp(x_an[0] + x_an[1]), math.sqrt(4 * PI / x_an[2])
say('analytic one-loop: m_R = %.4e  Lambda = %.4e  g = %.5f' % (mR_an, L_an, g_an))
# the same with the ODE engine (one-loop gauge only), shooting down from Lambda to M_Z
cfgK1 = E.default_cfg(ps_gl=1, sm_loops=1, Mt_in=MZ16)
tgt = np.array([a1, a2, a3])
def resK1(x):
    tr = E.down_run(x, 1.0, cfgK1)
    return 4 * PI / tr.y_end[:3] ** 2 - tgt
sol = root(resK1, x_an * np.array([1.0, 1.02, 1.0]), method='hybr', options=dict(xtol=1e-13))
mR_o, L_o, g_o = math.exp(sol.x[0]), math.exp(sol.x[0] + sol.x[1]), math.sqrt(4 * PI / sol.x[2])
say('ODE engine one-loop: m_R = %.4e  Lambda = %.4e  g = %.5f  (residual %.1e)' % (mR_o, L_o, g_o, np.max(np.abs(resK1(sol.x)))))
ref = dict(mR=4.2e13, Lambda=2.4e15, g=0.528)
dev = dict(mR=abs(mR_o / ref['mR'] - 1), Lambda=abs(L_o / ref['Lambda'] - 1), g=abs(g_o / ref['g'] - 1))
say('relative deviations from step2_result.md (4.2e13, 2.4e15, 0.528):', {k: '%.3f' % v for k, v in dev.items()})
say('gut_rg.py printed-precision values are 2-significant-figure roundings; tolerance "a few per cent" = 5%')
okK1 = all(v < 0.05 for v in dev.values()) and abs(mR_o / mR_an - 1) < 1e-6
verdicts['K1'] = 'PASS' if okK1 else 'FAIL'
rec['K1'] = dict(analytic=[mR_an, L_an, g_an], ode=[mR_o, L_o, g_o], deviations=dev, verdict=verdicts['K1'])
say('K1:', verdicts['K1'])

# =====================================================================================================
# K3: explicit representation matrices
# =====================================================================================================
say('\n================ K3: one-loop PS scalar/Yukawa betas, numerical LWX vs hand ================')
T4 = E.su_gens(4); T2 = E.su_gens(2)
I2, I4 = np.eye(2), np.eye(4)
Z22, Z88 = np.zeros((4, 4)), np.zeros((8, 8))
# complex scalar vector z = [vec(Phi) (4: index 2a+i), vec(Delta) (8: index 2 alpha + i)]
def scal_gen(kind, T):
    t = np.zeros((12, 12), complex)
    if kind == '4':
        t[4:, 4:] = np.kron(T, I2)
    elif kind == 'L':
        t[:4, :4] = np.kron(T, I2)
    elif kind == 'R':
        t[:4, :4] = -np.kron(I2, T.T)          # Phi -> U_L Phi U_R^+
        t[4:, 4:] = np.kron(I4, T)             # Delta -> U_4 Delta U_R^T
    return t
# Weyl fermions of one family: psi_L (alpha,a) -> 2 alpha + a ; psi_R^c (alpha,i) -> 8 + 2 alpha + i
def ferm_gen(kind, T):
    t = np.zeros((16, 16), complex)
    if kind == '4':
        t[:8, :8] = np.kron(T, I2); t[8:, 8:] = np.kron(-T.conj(), I2)
    elif kind == 'L':
        t[:8, :8] = np.kron(I4, T)
    elif kind == 'R':
        t[8:, 8:] = np.kron(I4, -T.conj())
    return t
GENS = [('4', T) for T in T4] + [('L', T) for T in T2] + [('R', T) for T in T2]
grp_index = {'4': 0, 'L': 1, 'R': 2}
S_c = [scal_gen(k, T) for k, T in GENS]
F_c = [ferm_gen(k, T) for k, T in GENS]
S_r = [E.real_form(t) for t in S_c]
GRP = np.array([grp_index[k] for k, _ in GENS])
NS = 24
# gauge-covariance sanity: real generators antisymmetric, closure of the algebra on the scalar rep
asym = max(np.max(np.abs(R + R.T)) for R in S_r)
say('real scalar generators antisymmetric: max |R+R^T| = %.1e' % asym)
# index bookkeeping (real index: x part = complex index, y part = 12 + complex index)
ih = 0                      # h = sqrt2 Re Phi_{00}   (neutral component of h_u = column i=0)
hu_real = [0, 2, 12, 14]    # h_u = (Phi_00, Phi_10) complex doublet -> 4 real
i_s = 4 + 2 * 3 + 0         # s = sqrt2 Re Delta_{alpha=3 (lepton), i=0}
say('h index %d, h_u real indices %s, s index %d' % (ih, hu_real, i_s))

def quartic_tensor(lh, lhs, ls):
    P = np.zeros((NS, NS)); P[hu_real, hu_real] = 1.0
    S = np.zeros((NS, NS)); S[i_s, i_s] = 1.0
    def pairs(A, B):
        return (np.einsum('ab,cd->abcd', A, B) + np.einsum('ac,bd->abcd', A, B) + np.einsum('ad,bc->abcd', A, B))
    return 2 * lh * pairs(P, P) + 2 * lhs * (pairs(P, S) + pairs(S, P)) + 2 * ls * pairs(S, S)

def yukawa_mats(yt, yn, f):
    Y = np.zeros((NS, 16, 16), complex)
    for alpha in range(4):
        y = yt if alpha < 3 else yn
        for a in range(2):              # Phi_{a0}: a=0 neutral (couples u_L u_R^c), a=1 charged (d_L u_R^c)
            L = 2 * alpha + a; Rr = 8 + 2 * alpha + 0
            ci = 2 * a + 0              # complex index of Phi_{a0}
            for (ri, ph) in ((ci, 1.0), (12 + ci, 1j)):
                Y[ri, L, Rr] += ph * y / math.sqrt(2); Y[ri, Rr, L] += ph * y / math.sqrt(2)
    N = 8 + 2 * 3 + 0
    Y[i_s, N, N] = f
    return Y

def sym4(Tn):
    out = np.zeros_like(Tn)
    for p in itertools.permutations(range(4)):
        out += Tn.transpose(p)
    return out / 24.0

def lwx_quartic_beta(lam, Y, g):
    """16 pi^2 beta_abcd = Lambda2 - 4 H + 3 A + LambdaY - 3 LambdaS (MV/LWX, Weyl fermions)."""
    L2 = np.einsum('abef,efcd->abcd', lam, lam)
    L2 = L2 + L2.transpose(0, 2, 1, 3) + L2.transpose(0, 3, 2, 1)   # (ab)(cd) + (ac)(bd) + (ad)(bc)
    gw = g[GRP] ** 2
    Rs = np.array(S_r)
    Cs = -np.einsum('A,Aab,Abc->ac', gw, Rs, Rs)                    # C2(S)_ac, positive
    Pm = np.einsum('Aab,Bbc->ABac', Rs, Rs); Pm = Pm + Pm.transpose(1, 0, 2, 3)   # {R^A, R^B}
    W = np.sqrt(gw)[:, None] * np.sqrt(gw)[None, :]
    Pw = Pm * W[:, :, None, None]
    A1 = np.einsum('ABab,ABcd->abcd', Pw, Pw)
    A = A1 + A1.transpose(0, 2, 1, 3) + A1.transpose(0, 3, 2, 1)
    Yd = np.conj(Y).transpose(0, 2, 1)
    M = np.einsum('aij,bjk->abik', Y, Yd)                            # Y^a Y^b+
    nf = M.shape[-1]
    Amat = M.reshape(NS * NS, nf * nf)
    Bmat = M.transpose(0, 1, 3, 2).reshape(NS * NS, nf * nf)
    Tt = (Amat @ Bmat.T).real.reshape(NS, NS, NS, NS)               # Tr(Y^a Y^b+ Y^c Y^d+)
    H = 6.0 * sym4(Tt)                                               # (1/4) sum over 24 permutations
    Y2 = np.einsum('aij,bij->ab', np.conj(Y), Y).real                # Re Tr(Y^a+ Y^b)
    def legs(Mx):
        return (np.einsum('ae,ebcd->abcd', Mx, lam) + np.einsum('be,aecd->abcd', Mx, lam)
                + np.einsum('ce,abed->abcd', Mx, lam) + np.einsum('de,abce->abcd', Mx, lam))
    return L2 - 4 * H + 3 * A + legs(Y2) - 3 * legs(Cs)

def lwx_yukawa_beta(Y, g):
    gw = g[GRP] ** 2
    CF = sum(w * (t @ t) for w, t in zip(gw, F_c))
    Yd = np.conj(Y).transpose(0, 2, 1)
    Y2F = np.einsum('bij,bjk->ik', Yd, Y)
    gam = np.einsum('aij,bij->ab', np.conj(Y), Y).real
    out = np.zeros_like(Y)
    for a in range(NS):
        out[a] = 0.5 * (Y2F.T @ Y[a] + Y[a] @ Y2F) + 2 * np.einsum('bij,jk,bkl->il', Y, Yd[a], Y) \
                 + np.einsum('b,bij->ij', gam[:, a], Y) - 3 * (CF.T @ Y[a] + Y[a] @ CF)
    return out

rng = np.random.default_rng(20260924)
worst = 0.0
rows = []
for trial in range(4):
    g4, gL, gR = rng.uniform(0.3, 0.8, 3)
    yt, yn, f = rng.uniform(0.2, 1.1, 3)
    lh, lhs, ls = rng.uniform(-0.3, 1.5, 3)
    g = np.array([g4, gL, gR])
    lam = quartic_tensor(lh, lhs, ls)
    Y = yukawa_mats(yt, yn, f)
    B = lwx_quartic_beta(lam, Y, g)
    num = np.array([B[ih, ih, ih, ih] / 6, B[ih, ih, i_s, i_s] / 2, B[i_s, i_s, i_s, i_s] / 6])
    By = lwx_yukawa_beta(Y, g)
    numy = np.array([math.sqrt(2) * By[ih, 0, 8].real, math.sqrt(2) * By[ih, 6, 14].real, By[i_s, 14, 14].real])
    P = dict(gl=1, content=E.CONTENTS['composite'], has_s=True, has_N=True)
    hand = np.array(E.ps_rhs(0.0, [g4, gL, gR, yt, yn, f, lh, lhs, ls], P)) / E.K1
    handq, handy = hand[6:9], hand[3:6]
    err = max(np.max(np.abs(num - handq)) / max(1, np.max(np.abs(handq))), np.max(np.abs(numy - handy)) / max(1, np.max(np.abs(handy))))
    worst = max(worst, err)
    rows.append(dict(couplings=[g4, gL, gR, yt, yn, f, lh, lhs, ls], numeric_quartic=num, hand_quartic=handq,
                     numeric_yukawa=numy, hand_yukawa=handy, rel_err=err))
    say('trial %d: quartic betas numeric %s hand %s | Yukawa numeric %s hand %s | rel.err %.2e' %
        (trial, np.round(num, 6), np.round(handq, 6), np.round(numy, 6), np.round(handy, 6), err))
    # the quartic tensor restricted to h_u must stay O(4)-symmetric (SU(2)_L x U(1) invariance of the box)
    sub = B[np.ix_(hu_real, hu_real, hu_real, hu_real)]
    Ptest = np.zeros((4, 4, 4, 4))
    for a_, b_, c_, d_ in itertools.product(range(4), repeat=4):
        Ptest[a_, b_, c_, d_] = (a_ == b_) * (c_ == d_) + (a_ == c_) * (b_ == d_) + (a_ == d_) * (b_ == c_)
    o4 = np.max(np.abs(sub - sub[0, 0, 0, 0] / 3 * Ptest))
    say('          beta tensor on the h_u doublet is O(4) symmetric: residual %.1e' % o4)
    worst = max(worst, o4)
rec['K3_trials'] = rows
say('K3(a) worst relative difference numeric vs hand: %.2e' % worst)
okK3a = worst < 1e-10

say('\n-- K3 SM limit: same numerical formula with only SU(3)xSU(2)_LxU(1)_Y generators acting --')
# SM generators embedded: SU(3) = T4[0..] restricted to the 3x3 block, SU(2)_L, Y = T3R + sqrt(2/3) T15
su3 = []
for T in E.su_gens(3):
    M = np.zeros((4, 4), complex); M[:3, :3] = T; su3.append(M)
T15 = np.diag([1, 1, 1, -3]).astype(complex) / (2 * math.sqrt(6))
T3R = np.diag([0.5, -0.5]).astype(complex)
def scal_gen_SM(kind, T):
    if kind == 'Y':
        return scal_gen('R', T3R) + scal_gen('4', math.sqrt(2 / 3) * T15)
    return scal_gen(kind, T)
GENS_SM = [('4', T) for T in su3] + [('L', T) for T in T2] + [('Y', None)]
S_r_SM = [E.real_form(scal_gen_SM(k, T)) for k, T in GENS_SM]
GRP_SM = np.array([0] * 8 + [1] * 3 + [2])
def lwx_gauge_only(lam, gsm):
    gw = gsm[GRP_SM] ** 2
    Rs = np.array(S_r_SM)
    Cs = -np.einsum('A,Aab,Abc->ac', gw, Rs, Rs)
    Pm = np.einsum('Aab,Bbc->ABac', Rs, Rs); Pm = Pm + Pm.transpose(1, 0, 2, 3)
    W = np.sqrt(gw)[:, None] * np.sqrt(gw)[None, :]
    Pw = Pm * W[:, :, None, None]
    A1 = np.einsum('ABab,ABcd->abcd', Pw, Pw)
    A = A1 + A1.transpose(0, 2, 1, 3) + A1.transpose(0, 3, 2, 1)
    L2 = np.einsum('abef,efcd->abcd', lam, lam)
    L2 = L2 + L2.transpose(0, 2, 1, 3) + L2.transpose(0, 3, 2, 1)
    def legs(Mx):
        return (np.einsum('ae,ebcd->abcd', Mx, lam) + np.einsum('be,aecd->abcd', Mx, lam)
                + np.einsum('ce,abed->abcd', Mx, lam) + np.einsum('de,abce->abcd', Mx, lam))
    return L2 + 3 * A - 3 * legs(Cs)
worst_sm = 0.0
for trial in range(3):
    g3, g2, gy = rng.uniform(0.3, 1.2, 3)
    yt = rng.uniform(0.3, 1.0); lh = rng.uniform(0.05, 0.5)
    lam = quartic_tensor(lh, 0.0, 0.0)
    Y = yukawa_mats(yt, 0.0, 0.0)
    Bg = lwx_gauge_only(lam, np.array([g3, g2, gy]))
    # Yukawa pieces from the full routine with gauge couplings zero
    By = lwx_quartic_beta(lam, Y, np.zeros(3))
    num = (Bg[ih, ih, ih, ih] + By[ih, ih, ih, ih] - (np.einsum('abef,efcd->abcd', lam, lam)[ih, ih, ih, ih] * 3)) / 6
    # Buttazzo (99) one-loop, converted to d/dt: 2 x [ ... ] with g1^2 = 5/3 gY^2
    G1 = 5 / 3 * gy ** 2; G2 = g2 ** 2
    sm = 2 * (lh * (12 * lh + 6 * yt ** 2 - 9 * G2 / 2 - 9 * G1 / 10) - 3 * yt ** 4 + 9 * G2 ** 2 / 16 + 27 * G1 ** 2 / 400 + 9 * G2 * G1 / 40)
    err = abs(num - sm) / abs(sm)
    worst_sm = max(worst_sm, err)
    say('SM-limit trial %d: numeric %.10f  Buttazzo one-loop %.10f  rel.err %.1e ; s-direction gauge terms (SM singlet) = %.1e' %
        (trial, num, sm, err, abs(Bg[i_s, i_s, i_s, i_s])))
okK3sm = worst_sm < 1e-10
# reduction of the hand PS formula: gR, g4 -> 0, f = ynu = lhs = 0 must give the SM with g' = 0
P = dict(gl=1, content=E.CONTENTS['composite'], has_s=True, has_N=True)
hh = np.array(E.ps_rhs(0.0, [0.0, 0.6, 0.0, 0.9, 0.0, 0.0, 0.2, 0.0, 0.0], P))[6] / E.K1
smz = 2 * (0.2 * (12 * 0.2 + 6 * 0.81 - 9 * 0.36 / 2) - 3 * 0.81 ** 2 + 9 * 0.36 ** 2 / 16)
say('hand PS lam_h beta at gR = g4 = 0: %.10f vs SM(g1=0): %.10f' % (hh, smz))
okK3sm = okK3sm and abs(hh - smz) < 1e-10

say('\n-- K3b: two-loop gauge coefficients and two-loop Yukawa term from representation-matrix traces --')
def trace_coeffs(ferm_gens_by_group, scal_gens_by_group, CG, nfam=3):
    """b_a, b_ab from traces over the (reducible) Weyl-fermion and complex-scalar representations.
    ferm_gens_by_group[a] = list of generator matrices of group a on the fermions (one family)."""
    na = len(CG)
    b = np.zeros(na); bab = np.zeros((na, na))
    CF = [sum(t @ t for t in ferm_gens_by_group[a]) for a in range(na)]
    CS = [sum(t @ t for t in scal_gens_by_group[a]) for a in range(na)]
    for a in range(na):
        tf = ferm_gens_by_group[a][0]; ts = scal_gens_by_group[a][0]
        S2F = nfam * np.trace(tf @ tf).real; S2S = np.trace(ts @ ts).real
        b[a] = -11 / 3 * CG[a] + 2 / 3 * S2F + 1 / 3 * S2S
        bab[a, a] = (-34 / 3 * CG[a] ** 2 + nfam * np.trace((2 * CF[a] + 10 / 3 * CG[a] * np.eye(len(CF[a]))) @ tf @ tf).real
                     + np.trace((4 * CS[a] + 2 / 3 * CG[a] * np.eye(len(CS[a]))) @ ts @ ts).real)
        for c in range(na):
            if c != a:
                bab[a, c] = nfam * 2 * np.trace(CF[c] @ tf @ tf).real + 4 * np.trace(CS[c] @ ts @ ts).real
    return b, bab
fg = [[ferm_gen('4', T) for T in T4], [ferm_gen('L', T) for T in T2], [ferm_gen('R', T) for T in T2]]
sg = [[scal_gen('4', T) for T in T4], [scal_gen('L', T) for T in T2], [scal_gen('R', T) for T in T2]]
bT, babT = trace_coeffs(fg, sg, (4.0, 2.0, 2.0))
say('PS composite from traces: b = %s ; b_ab = %s' % (np.round(bT, 10), np.round(babT, 10).tolist()))
say('PS composite from tables: b = %s ; b_ab = %s' % (np.round(C['b'], 10), np.round(C['bab'], 10).tolist()))
dK3b = max(np.max(np.abs(bT - C['b'])), np.max(np.abs(babT - C['bab'])))
# SM normalisation check of the same trace code: SM generators on the 16 (nu_R included is inert) + Higgs
sqrt35 = math.sqrt(3 / 5)
YF = np.zeros((16, 16), complex)
YF[:8, :8] = np.kron(math.sqrt(2 / 3) * T15, I2)
YF[8:, 8:] = -(np.kron(math.sqrt(2 / 3) * T15, I2) + np.kron(I4, T3R)).conj()
fg_sm = [[sqrt35 * YF], [ferm_gen('L', T) for T in T2], [ferm_gen('4', T) for T in su3]]
# SM Higgs doublet = h_u column of Phi (4 complex components restricted to column 0)
proj = np.zeros((12, 2), complex); proj[0, 0] = 1; proj[2, 1] = 1
def restrict(t):
    return proj.conj().T @ t @ proj
YS = restrict(scal_gen('R', T3R) + scal_gen('4', math.sqrt(2 / 3) * T15))
sg_sm = [[sqrt35 * YS], [restrict(scal_gen('L', T)) for T in T2], [restrict(scal_gen('4', T)) for T in su3]]
bS, babS = trace_coeffs(fg_sm, sg_sm, (0.0, 2.0, 3.0))
say('SM from the same trace code: b = %s ; b_ab = %s' % (np.round(bS, 10), np.round(babS, 10).tolist()))
b_ref = np.array([41 / 10, -19 / 6, -7]); bab_ref = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]])
dSM = max(np.max(np.abs(bS - b_ref)), np.max(np.abs(babS - bab_ref)))
say('SM reference (Buttazzo 96-98): b = %s b_ab = %s ; max deviation %.1e' % (b_ref, bab_ref.tolist(), dSM))
# two-loop Yukawa coefficients: (1/d(G_a)) Tr[C2_a(F) sum Y Y+]
def yuk2(fgens, dG, Y):
    YY = np.einsum('aij,akj->ik', Y, np.conj(Y))
    return [np.trace(sum(t @ t for t in fgens[a]) @ YY).real / dG[a] for a in range(3)]
cy_t = yuk2(fg, (15, 3, 3), yukawa_mats(1.0, 0.0, 0.0)); cy_n = yuk2(fg, (15, 3, 3), yukawa_mats(0.0, 1.0, 0.0))
cy_f = yuk2(fg, (15, 3, 3), yukawa_mats(0.0, 0.0, 1.0))
say('PS two-loop Yukawa coefficients (SU4, SU2L, SU2R): y_t^2 %s  y_nu^2 %s  [f^2 %s, not in the protocol set]' %
    (np.round(cy_t, 10), np.round(cy_n, 10), np.round(cy_f, 10)))
cy_sm = yuk2(fg_sm, (1, 3, 8), yukawa_mats(1.0, 0.0, 0.0))
say('SM two-loop Yukawa coefficients (U1_GUT, SU2, SU3) for y_t^2 from the same code: %s (Buttazzo: 17/10, 3/2, 2)' % np.round(cy_sm, 10))
dY = max(np.max(np.abs(np.array(cy_t) - 1.5)), np.max(np.abs(np.array(cy_n) - 0.5)),
         np.max(np.abs(np.array(cy_sm) - np.array([1.7, 1.5, 2.0]))))
okK3b = dK3b < 1e-10 and dSM < 1e-10 and dY < 1e-10
say('K3b deviations: PS tables %.1e ; SM %.1e ; Yukawa %.1e' % (dK3b, dSM, dY))

say('\n-- K3c: heavy vector masses from |D Delta|^2 with Delta_nu = (w+s)/sqrt2, and gauge boxes via Tr M^4 --')
def vector_mass2(zv, gcoup, scal_c=S_c, grp=GRP):
    gw = gcoup[grp]
    TZ = np.array([t @ zv for t in scal_c])
    return 2 * (np.conj(TZ) @ TZ.T).real * gw[:, None] * gw[None, :]
w = 1.0
zv = np.zeros(12, complex); zv[i_s] = w / math.sqrt(2)
g4, gR = 0.57, 0.54
M2 = vector_mass2(zv, np.array([g4, 0.6, gR]))
ev = np.sort(np.linalg.eigvalsh(M2))
expect = np.sort(np.r_[np.zeros(12), [gR ** 2 * w ** 2 / 4] * 2, [g4 ** 2 * w ** 2 / 4] * 6, [w ** 2 * (gR ** 2 / 4 + 3 * g4 ** 2 / 8)]])
dvec = np.max(np.abs(ev - expect))
say('vector mass^2 eigenvalues / w^2: %s' % np.round(ev[ev > 1e-12], 6))
say('expected: W_R^+- gR^2/4 = %.6f (x2), leptoquarks g4^2/4 = %.6f (x6), Z\' gR^2/4 + 3 g4^2/8 = %.6f, 12 massless ; max dev %.1e' %
    (gR ** 2 / 4, g4 ** 2 / 4, gR ** 2 / 4 + 3 * g4 ** 2 / 8, dvec))
say('=> m_R = M_WR = gR w/2 (holds exactly); M_X = g4 w/2 = (g4/gR) m_R; M_Zprime = sqrt(1 + 3 g4^2/(2 gR^2)) m_R')
box_s_num = 6 * np.sum(ev ** 2) / w ** 4
box_s_hand = C['a44'] * g4 ** 4 + C['a4R'] * g4 ** 2 * gR ** 2 + C['aRR'] * gR ** 4
zh = np.zeros(12, complex); zh[0] = 1 / math.sqrt(2)
gg = np.array([g4, 0.6, gR])
Mh2 = vector_mass2(zh, gg)
box_h_num = 6 * np.sum(np.linalg.eigvalsh(Mh2) ** 2)
box_h_hand = 3 / 8 * (2 * 0.6 ** 4 + 2 * gR ** 4 + (0.6 ** 2 + gR ** 2) ** 2)
box_hs_num = 3 * 2 * np.trace(Mh2 @ vector_mass2(zv, gg)) / w ** 2
box_hs_hand = C['hRR'] * gR ** 4
say('gauge boxes (16pi^2 beta): s: Tr-method %.10f hand %.10f | h: %.10f hand %.10f | hs: %.10f hand %.10f' %
    (box_s_num, box_s_hand, box_h_num, box_h_hand, box_hs_num, box_hs_hand))
dbox = max(abs(box_s_num - box_s_hand), abs(box_h_num - box_h_hand), abs(box_hs_num - box_hs_hand))
# secondary model: s in (10,1,3) = Sym^2(4) x Sym^2(2)
def sym_isometry(n):
    cols = []
    for i in range(n):
        for j in range(i, n):
            v = np.zeros(n * n, complex)
            if i == j:
                v[i * n + i] = 1
            else:
                v[i * n + j] = v[j * n + i] = 1 / math.sqrt(2)
            cols.append(v)
    return np.array(cols).T
U4s, U2s = sym_isometry(4), sym_isometry(2)
Ufull = np.kron(U4s, U2s)          # (16*4) x (10*3), ordering (4x4) x (2x2)
def H10_gen(kind, T):
    if kind == '4':
        big = np.kron(np.kron(T, I4) + np.kron(I4, T), np.eye(4))
    elif kind == 'R':
        big = np.kron(np.eye(16), np.kron(T, I2) + np.kron(I2, T))
    else:
        big = np.zeros((64, 64), complex)
    return Ufull.conj().T @ big @ Ufull
H_c = [H10_gen(k, T) for k, T in GENS]
v10 = np.zeros(64, complex); v10[(3 * 4 + 3) * 4 + 0] = 1.0
zv10 = Ufull.conj().T @ v10 * (w / math.sqrt(2))
M2g = vector_mass2(zv10, np.array([g4, 0.6, gR]), scal_c=H_c)
evg = np.sort(np.linalg.eigvalsh(M2g))
expg = np.sort(np.r_[np.zeros(12), [gR ** 2 / 2] * 2, [g4 ** 2 / 2] * 6, [gR ** 2 + 1.5 * g4 ** 2]])
dvg = np.max(np.abs(evg - expg))
Cg = E.CONTENTS['general']
box_g_num = 6 * np.sum(evg ** 2)
box_g_hand = Cg['a44'] * g4 ** 4 + Cg['a4R'] * g4 ** 2 * gR ** 2 + Cg['aRR'] * gR ** 4
Mh2g = vector_mass2(zh, gg)
hs_g_num = 3 * 2 * np.trace(Mh2g @ M2g)
C2s_g = sum(w_ * (t @ t) for w_, t in zip(np.array([g4, 0.6, gR])[GRP] ** 2, H_c))
c2s_num = (zv10.conj() @ C2s_g @ zv10).real / (w ** 2 / 2)
say('(10,1,3): vector masses^2/w^2 %s ; expected W_R gR^2/2 (x2), X g4^2/2 (x6), Zp gR^2 + 3g4^2/2 ; dev %.1e' %
    (np.round(evg[evg > 1e-12], 6), dvg))
say('(10,1,3): box s %.10f vs table %.10f ; box hs %.10f vs table %.10f ; C2(s) %.10f vs table %.10f' %
    (box_g_num, box_g_hand, hs_g_num, Cg['hRR'] * gR ** 4, c2s_num, Cg['c4s'] * g4 ** 2 + Cg['cRs'] * gR ** 2))
dgen = max(dvg, abs(box_g_num - box_g_hand), abs(hs_g_num - Cg['hRR'] * gR ** 4),
           abs(c2s_num - (Cg['c4s'] * g4 ** 2 + Cg['cRs'] * gR ** 2)))
okK3c = dvec < 1e-12 and dbox < 1e-10 and dgen < 1e-10
verdicts['K3'] = 'PASS' if (okK3a and okK3sm and okK3b and okK3c) else 'FAIL'
rec['K3'] = dict(worst_numeric_vs_hand=worst, sm_limit=worst_sm, tables_vs_traces=dK3b, sm_trace=dSM, yukawa2=dY,
                 vector_masses=dvec, boxes=dbox, general=dgen, verdict=verdicts['K3'])
say('K3: %s   (a) %s  SM-limit %s  (b) %s  (c) %s' % (verdicts['K3'], okK3a, okK3sm, okK3b, okK3c))

# =====================================================================================================
# K4
# =====================================================================================================
say('\n================ K4: one-loop A versus the 16 Sep step-3 numbers ================')
def legacy_run(x, mode):
    """Legacy scan_x.py prescription and its stepwise upgrades.
    mode L0: g=0.5281, m_R=4.23e13, Lambda=2.414e15 fixed; PS one-loop (y_t, y_nu without f), quartics frozen,
             lambda(m_R) = 4g^2(3-x^2)/(3+x)^2 (Schur at cutoff values); SM one-loop to 172.6;
             m_t = y_t v/sqrt2 (1+4 alpha_s/3pi), m_H = sqrt(2 lambda) v, alpha_s = 0.118.
    mode L1: L0 but pole masses from the inverse Buttazzo formulas at mu = 172.57."""
    gU, mR, Lam = 0.5281, 4.23e13, 2.414e15
    y0 = E.boundary_at_Lambda(gU, x)
    P = dict(gl=1, content=E.CONTENTS['composite'], has_s=False, has_N=True)
    seg = E.integrate(E.ps_rhs, math.log(Lam), math.log(mR), y0, args=(P,))
    yp = seg.y[:, -1]
    g1, g2, g3 = E.match_ps_to_sm(yp)
    lam0 = 4 * gU ** 2 * (3 - x * x) / (3 + x) ** 2
    mu_low = 172.6 if mode == 'L0' else 172.57
    sm = E.integrate(E.sm_rhs, math.log(mR), math.log(mu_low), [g1, g2, g3, yp[3], lam0], args=(1, False))
    yt, lam = sm.y[3, -1], sm.y[4, -1]
    if mode == 'L0':
        mt = yt * 246.22 / math.sqrt(2) * (1 + 4 * 0.118 / (3 * PI))
        mH = math.sqrt(2 * lam) * 246.22 if lam > 0 else float('nan')
        return mH, mt
    return E.invert_pole(lam, yt, 0.1180)
say('L0 (scan_x.py prescription reproduced with the engine):')
legacy_ref = {1.0: (171, 186), math.sqrt(3): (146, 179), 2.07: (125.2, 176), 2.5: (68, 172)}
L0dev = 0.0
for xx, (mh_ref, mt_ref) in legacy_ref.items():
    mH, mt = legacy_run(xx, 'L0')
    say('   x = %.3f : m_H = %.2f (16 Sep table %s)  m_t = %.2f (16 Sep table %s)' % (xx, mH, mh_ref, mt, mt_ref))
    if abs(xx - 2.07) < 1e-9:
        L0dev = max(abs(mH - 125.2), abs(mt - 176))
xs_L0 = brentq(lambda xx: legacy_run(xx, 'L0')[0] - 125.2, 1.8, 2.3)
say('   L0 fit: x* = %.4f (16 Sep: 2.07), m_t(x*) = %.2f' % (xs_L0, legacy_run(xs_L0, 'L0')[1]))
steps = []
mh1, mt1 = legacy_run(2.07, 'L1')
say('L1 = L0 + inverse Buttazzo (55),(57) at 172.57 GeV: at x = 2.07  M_h = %.2f  M_t = %.2f' % (mh1, mt1))
steps.append(('L1 Buttazzo inversion', mh1, mt1))
# L2: + one-loop gauge fit from Buttazzo g_i(M_t) (scales and g refitted), otherwise as L1 (frozen quartics)
cfg1 = E.default_cfg(ps_gl=1, sm_loops=1)
def l2_run(x, frozen=True, with_f=False):
    xg, _ = E.gauge_fit(x, cfg1)
    mR, Lam, g = math.exp(xg[0]), math.exp(xg[0] + xg[1]), math.sqrt(4 * PI / xg[2])
    y0 = E.boundary_at_Lambda(g, x)
    P = dict(gl=1, content=E.CONTENTS['composite'], has_s=with_f, has_N=True)
    seg = E.integrate(E.ps_rhs, math.log(Lam), math.log(mR), y0, args=(P,))
    yp = seg.y[:, -1]
    g1, g2, g3 = E.match_ps_to_sm(yp)
    lam0 = 4 * g ** 2 * (3 - x * x) / (3 + x) ** 2
    sm = E.integrate(E.sm_rhs, math.log(mR), math.log(172.57), [g1, g2, g3, yp[3], lam0], args=(1, False))
    return E.invert_pole(sm.y[4, -1], sm.y[3, -1], 0.1180), (mR, Lam, g)
(mh2, mt2), sc2 = l2_run(2.07)
say('L2 = L1 + one-loop gauge fit to Buttazzo g_i(M_t) [m_R = %.3e, Lambda = %.3e, g = %.5f]: M_h = %.2f  M_t = %.2f' %
    (sc2[0], sc2[1], sc2[2], mh2, mt2))
steps.append(('L2 gauge fit at M_t', mh2, mt2))
(mh3, mt3), _ = l2_run(2.07, with_f=True)
say('L3 = L2 + f in the y_nu running (1/2 f^2) and f running [quartics still frozen]: M_h = %.2f  M_t = %.2f' % (mh3, mt3))
steps.append(('L3 f in y_nu', mh3, mt3))
r4 = E.evaluate(2.07, cfg1)
say('L4 = one-loop A (quartics run in the PS phase, Schur complement at m_R): lam(m_R) = %.4f vs frozen %.4f ; M_h = %.2f  M_t = %.2f' %
    (r4['lam_match'], 4 * r4['g'] ** 2 * (3 - 2.07 ** 2) / (5.07) ** 2, r4['Mh'], r4['Mt']))
steps.append(('L4 running quartics = one-loop A', r4['Mh'], r4['Mt']))
roots1, _ = E.fit_n(cfg1, ngrid=np.linspace(1.5, 2.5, 11), log=lambda *a: None)
n1 = roots1[0]
say('one-loop A fit: n* = %.4f  M_t^pred = %.3f  (16 Sep: x* = 2.07, m_t = 176)' % (n1['n'], n1['Mt']))
okK4 = L0dev < 0.3
verdicts['K4'] = 'PASS' if okK4 else 'FAIL'
say('K4 criterion (engine reproduction): L0 reproduces scan_x.py at x = 2.07 within 0.3 GeV (deviation %.3f GeV).' % L0dev)
say('K4 difference budget at x = 2.07 (M_h, M_t in GeV): L0 (%.2f, %.2f)' % legacy_run(2.07, 'L0'))
prev = legacy_run(2.07, 'L0')
for (name, mh, mt) in steps:
    say('   %-38s -> (%.2f, %.2f)   step change (%+.2f, %+.2f)' % (name, mh, mt, mh - prev[0], mt - prev[1]))
    prev = (mh, mt)
say('K4:', verdicts['K4'])
rec['K4'] = dict(L0_dev=L0dev, x_L0=xs_L0, steps=steps, one_loop_A=dict(n=n1['n'], Mt=n1['Mt'], Mh=n1['Mh']),
                 verdict=verdicts['K4'])
rec['verdicts'] = verdicts
E.save_json('pt_A_controls.json', rec)
say('\nCONTROL VERDICTS:', verdicts)
