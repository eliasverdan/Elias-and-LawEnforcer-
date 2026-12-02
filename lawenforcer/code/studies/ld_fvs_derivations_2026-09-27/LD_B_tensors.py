"""LD_B_tensors.py -- Method B derivation for Test LD (Gate 0): the renormalisable (10,1,3) Majorana carrier.

Independent construction (does NOT use pt_engine's generator code):
  * fermions of the third family as 16 left-handed Weyl fields:
        F^c = (4bar,1,2): index Fc(al,i) = 2*al + i        (al = 0..3 SU(4), i = 0,1 SU(2)_R)
        F   = (4,2,1)   : index F(al,a)  = 8 + 2*al + a    (a = 0,1 SU(2)_L)
    SU(4) generators T (Hermitian, Tr T T = 1/2) act as T on 4 and as -T^T on 4bar; SU(2)'s as tau/2.
    Charges (checked below): Q = T3L + T3R + (B-L)/2, B-L = sqrt(8/3) T15 on the 4.
        F^c: i = 0 -> T3R = +1/2 (d^c, e^c), i = 1 -> T3R = -1/2 (u^c, nu^c);  al = 3 -> lepton.
        F  : a = 0 -> T3L = +1/2 (u_L, nu_L), a = 1 -> (d_L, e_L).
  * Delta_R = (10,1,3), complex: the tensor D^{al be, i j}, symmetric in (al,be) and in (i,j), coupled as
        L_Y = -(1/2) f_D sum_{ordered al,be,i,j} F^c_{al i} F^c_{be j} D^{al be i j} + h.c.
    with canonical kinetic term sum_{ordered} |d D^{al be i j}|^2.  Canonical components delta_I = sqrt(mult_I) D[class],
    so each delta_I couples through a symmetric matrix T^I with unit Frobenius norm (orthonormal basis of the (10bar,3)
    subspace of Sym^2(8)).  This is the standard LR-model normalisation (Delta = [[d+/sqrt2, d++],[d0, -d+/sqrt2]],
    -(1/2) f psi^T C i sigma_2 Delta psi) and the critic's normalisation (it gives Y2 = (30/8) f_D^2).
  * Delta_L = (10,3,1) likewise on F.
  * The engine's reduced h_u: a complex doublet H_b (H = h_u-tilde), -y(al) eps^{ab} F_{al a} F^c_{al 1} H_b,
    y(al<3) = y_t, y(3) = y_nu.  The engine's h = sqrt2 Re H_1 (the component coupling nu_L nu^c).
  * Real scalars: every complex z = (x + i y)/sqrt2.  Weyl/real-scalar general one-loop formulas (Luo-Wang-Xiao,
    hep-ph/0211440, kappa = 1/2), L = -(1/2) Y^a_ij psi_i psi_j phi_a, V = lambda_abcd phi^4/4!:
      16pi^2 beta_Y^a = 1/2[Y2(F)^T Y^a + Y^a Y2(F)] + 2 Y^b Y^a+ Y^b + Y^b Re Tr(Y^b+ Y^a) - 3[C2(F)^T Y^a + Y^a C2(F)]
      Y2(F) = sum_b Y^b+ Y^b ;  Y2(S)_ab = Re Tr(Y^a+ Y^b)
      16pi^2 beta_abcd = Lambda2 - 8 kappa H + 3 A + LambdaY - 3 LambdaS,
      H_abcd = 1/4 sum_perms Tr(Y^a Y^b+ Y^c Y^d+),  A_abcd = 1/8 sum_perms {th^A,th^B}_ab {th^A,th^B}_cd
    Two-loop gauge Yukawa trace: (1/d(G_a)) Tr[C2_a(F) sum_b Y^b Y^b+].
  * ENGINE UNITS: s = sqrt2 Re delta^0 real canonical, <s> = w, L = -f s N N/2 (M_N = f w), V4 = (lam_h h^4 +
    2 lam_hs h^2 s^2 + lam_s s^4)/4, so lam_ssss = 6 lam_s, lam_hhss = 2 lam_hs, lam_hhhh = 6 lam_h.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, math, itertools
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

np.set_printoptions(precision=6, suppress=True, linewidth=150)
rng = np.random.default_rng(20260927)
R2 = math.sqrt(2.0)


def hdr(s):
    print('\n' + '=' * 110 + '\n' + s + '\n' + '=' * 110, flush=True)


# ------------------------------------------------------------------------------------------------------------------
# 0. Lie algebra data (own implementation)
# ------------------------------------------------------------------------------------------------------------------
def gellmann(n):
    """Hermitian generators of SU(n), Tr(T^A T^B) = delta/2; last one = diagonal with largest index."""
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; out.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; out.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for l in range(k):
            m[l, l] = 1.0
        m[k, k] = -k
        m *= 1.0 / math.sqrt(2 * k * (k + 1))
        out.append(m)
    return out


T4 = gellmann(4)        # 15; T4[-1] = diag(1,1,1,-3)/(2 sqrt6) = T15
T2 = gellmann(2)        # tau/2
I2, I4 = np.eye(2), np.eye(4)
assert all(abs(np.trace(a @ b) - 0.5 * (ia == ib)) < 1e-14 for ia, a in enumerate(T4) for ib, b in enumerate(T4))

NF = 16
def Fc(al, i): return 2 * al + i
def Ff(al, a): return 8 + 2 * al + a


def embed(block, which):
    M = np.zeros((NF, NF), complex)
    if which == 'Fc':
        M[:8, :8] = block
    else:
        M[8:, 8:] = block
    return M


G4 = [embed(np.kron(t, I2), 'F') + embed(np.kron(-t.T, I2), 'Fc') for t in T4]
GL = [embed(np.kron(I4, t), 'F') for t in T2]
GR = [embed(np.kron(I4, t), 'Fc') for t in T2]
GROUPS = dict(SU4=G4, SU2L=GL, SU2R=GR)
DIMG = dict(SU4=15, SU2L=3, SU2R=3)


def C2F(g4=1.0, gL=1.0, gR=1.0):
    return sum(g4 ** 2 * G @ G for G in G4) + sum(gL ** 2 * G @ G for G in GL) + sum(gR ** 2 * G @ G for G in GR)


# ------------------------------------------------------------------------------------------------------------------
# 1. the symmetric (10,3) tensors on F^c and on F; closure-derived and tensor-rule generators
# ------------------------------------------------------------------------------------------------------------------
def sym_classes():
    cl = []
    for al in range(4):
        for be in range(al, 4):
            for i in range(2):
                for j in range(i, 2):
                    tups = set()
                    for (a1, b1) in {(al, be), (be, al)}:
                        for (i1, j1) in {(i, j), (j, i)}:
                            tups.add((a1, b1, i1, j1))
                    cl.append(((al, be, i, j), sorted(tups)))
    return cl


CLASSES = sym_classes()
assert len(CLASSES) == 30


def T_basis(which):
    idx = Fc if which == 'Fc' else Ff
    Ts = []
    for (rep, tups) in CLASSES:
        M = np.zeros((NF, NF), complex)
        c = 1.0 / math.sqrt(len(tups))
        for (a1, b1, i1, j1) in tups:
            M[idx(a1, i1), idx(b1, j1)] += c
        Ts.append(M)
    return Ts


TR = T_basis('Fc')      # Delta_R couplings
TL = T_basis('F')       # Delta_L couplings
ip = lambda X, Y: np.trace(X.conj().T @ Y)


def closure_generators(Ts, Glist):
    """t_{IJ} = -<T^I, G^T T^J + T^J G>; returns list of t and the max closure residual."""
    out, res = [], 0.0
    for G in Glist:
        t = np.zeros((30, 30), complex)
        for J, TJ in enumerate(Ts):
            M = G.T @ TJ + TJ @ G
            col = np.array([ip(TI, M) for TI in Ts])
            t[:, J] = -col
            resid = M - sum(col[I] * Ts[I] for I in range(30))
            res = max(res, np.abs(resid).max())
        out.append(t)
    return out, res


def tensor_rule_generators(side):
    """Generators on the canonical delta_I from the index rule for D^{al be i j}.
    Delta_R (conjugate of Sym^2 F^c): SU(4) acts as T on each upper index, SU(2)_R as -tau^T/2 on each index.
    Delta_L (conjugate of Sym^2 F):   SU(4) acts as -T^T on each index,     SU(2)_L as -tau^T/2 on each index."""
    def to_tensor(vec):
        D = np.zeros((4, 4, 2, 2), complex)
        for I, (rep, tups) in enumerate(CLASSES):
            for tp in tups:
                D[tp] = vec[I] / math.sqrt(len(tups))
        return D

    def to_vec(D):
        v = np.zeros(30, complex)
        for I, (rep, tups) in enumerate(CLASSES):
            v[I] = D[rep] * math.sqrt(len(tups))
        return v

    def act4(t, D):
        return np.einsum('ag,gbij->abij', t, D) + np.einsum('bg,agij->abij', t, D)

    def act2(t, D):
        return np.einsum('ik,abkj->abij', t, D) + np.einsum('jk,abik->abij', t, D)

    s4 = [t for t in T4] if side == 'R' else [-t.T for t in T4]
    s2 = [-t.T for t in T2]
    g4, g2 = [], []
    for t in s4:
        g4.append(np.array([to_vec(act4(t, to_tensor(np.eye(30)[J]))) for J in range(30)]).T)
    for t in s2:
        g2.append(np.array([to_vec(act2(t, to_tensor(np.eye(30)[J]))) for J in range(30)]).T)
    return g4, g2, to_tensor, to_vec


hdr('1. EXPLICIT COMPONENT CONSTRUCTION')
# charges
BmL4 = math.sqrt(8.0 / 3.0) * T4[-1]
print('B-L on the 4 (diag):', np.real(np.diag(BmL4)))
Qf = embed(np.kron(I4, T2[2]), 'F') + embed(np.kron(I4, T2[2]), 'Fc') + 0.5 * (embed(np.kron(BmL4, I2), 'F')
                                                                             + embed(np.kron(-BmL4.T, I2), 'Fc'))
names = {}
for al in range(4):
    for i in range(2):
        names[Fc(al, i)] = (('d^c', 'u^c')[i] + str(al)) if al < 3 else ('e^c', 'nu^c')[i]
        names[Ff(al, i)] = (('u_L', 'd_L')[i] + str(al)) if al < 3 else ('nu_L', 'e_L')[i]
print('fermion charges Q:', {names[k]: round(float(np.real(Qf[k, k])), 6) for k in range(NF)})

for side, Ts, Gs in (('R', TR, G4 + GR), ('L', TL, G4 + GL)):
    frob = max(abs(ip(Ta, Tb) - (ia == ib)) for ia, Ta in enumerate(Ts) for ib, Tb in enumerate(Ts))
    sym = max(np.abs(T - T.T).max() for T in Ts)
    tcl, res = closure_generators(Ts, Gs)
    herm = max(np.abs(t - t.conj().T).max() for t in tcl)
    g4t, g2t, _, _ = tensor_rule_generators(side)
    diff = max(np.abs(a - b).max() for a, b in zip(tcl, g4t + g2t))
    print('Delta_%s: 30 components; orthonormality dev %.1e, symmetry dev %.1e, closure residual (span of the 30 is'
          ' invariant) %.1e, closure generators Hermitian dev %.1e, |closure - tensor-rule generators| %.1e'
          % (side, frob, sym, res, herm, diff))

tR_all, _ = closure_generators(TR, G4 + GR)
tR4, tRR = tR_all[:15], tR_all[15:]
tL_all, _ = closure_generators(TL, G4 + GL)
tL4, tLL = tL_all[:15], tL_all[15:]

I0 = [k for k, (rep, tups) in enumerate(CLASSES) if rep == (3, 3, 1, 1)][0]     # nu^c nu^c  (Delta_R)
IL0 = [k for k, (rep, tups) in enumerate(CLASSES) if rep == (3, 3, 0, 0)][0]    # nu_L nu_L  (Delta_L)
print('delta^0 = class', CLASSES[I0][0], ': T^0 nonzero entries',
      [(names[p], names[q], TR[I0][p, q].real) for p, q in zip(*np.nonzero(TR[I0]))])
Q_D = tRR[2] + 0.5 * math.sqrt(8.0 / 3.0) * tR4[-1]
print('Delta_R charges (T3R, B-L, Q) of delta^0: (%.4f, %.4f, %.4f)'
      % (tRR[2][I0, I0].real, math.sqrt(8 / 3) * tR4[-1][I0, I0].real, Q_D[I0, I0].real),
      ' | Q eigen-multiset of Delta_R:', sorted(np.round(np.real(np.diag(Q_D)), 4).tolist()))
print('delta_L^0 = class', CLASSES[IL0][0], ': T nonzero entries',
      [(names[p], names[q], TL[IL0][p, q].real) for p, q in zip(*np.nonzero(TL[IL0]))])


# vector masses: three routes (closure generators in complex form, real form, direct tensor index rule)
def real_form(t):
    """delta z = i t z with z = (x + i y)/sqrt2  ->  delta phi = R phi on phi = (x, y)."""
    return np.block([[-t.imag, -t.real], [t.real, -t.imag]])


def M2_complex(tlists, gs, z):
    th = [g * (t @ z) for (tl, g) in zip(tlists, gs) for t in tl]
    return np.array([[2 * np.real(np.vdot(a, b)) for b in th] for a in th])


def M2_real(tlists, gs, phi):
    th = [g * (real_form(t) @ phi) for (tl, g) in zip(tlists, gs) for t in tl]
    return np.array([[np.dot(a, b) for b in th] for a in th])


g4t, g2t, to_tensor, to_vec = tensor_rule_generators('R')
s4_rule, s2_rule = [t for t in T4], [-t.T for t in T2]


def M2_tensor(gs, z):
    D = to_tensor(z)
    th = []
    for t in s4_rule:
        th.append(gs[0] * (np.einsum('ag,gbij->abij', t, D) + np.einsum('bg,agij->abij', t, D)))
    for t in s2_rule:
        th.append(gs[1] * (np.einsum('ik,abkj->abij', t, D) + np.einsum('jk,abik->abij', t, D)))
    return np.array([[2 * np.real(np.vdot(a.ravel(), b.ravel())) for b in th] for a in th])


mc = 0.0
for trial in range(200):
    z = rng.normal(size=30) + 1j * rng.normal(size=30)
    g4v, gRv = rng.uniform(0.3, 1.2, 2)
    A = M2_complex([tR4, tRR], [g4v, gRv], z)
    B = M2_real([tR4, tRR], [g4v, gRv], np.concatenate([R2 * z.real, R2 * z.imag]))
    C = M2_tensor([g4v, gRv], z)
    mc = max(mc, np.abs(A - B).max() / np.abs(A).max(), np.abs(A - C).max() / np.abs(A).max())
print('Monte-Carlo random complex Delta_R vev (200 draws): max rel. diff of M_V^2 between complex-form, real-form and'
      ' tensor-index routes = %.1e' % mc)

w = 1.0
z0 = np.zeros(30, complex); z0[I0] = w / R2          # s = sqrt2 Re delta0 = w
g4v, gRv = 0.7, 0.45
M2 = M2_tensor([g4v, gRv], z0)
ev = np.sort(np.linalg.eigvalsh(M2))
print('vector mass^2 at <s> = w = 1 (g4 = %.2f, gR = %.2f), tensor route:' % (g4v, gRv), np.round(ev, 8))
print('   expected: 8+2 zero; W_R^+- 2 x gR^2 w^2/2 = %.8f; leptoquarks 6 x g4^2 w^2/2 = %.8f; Z\' w^2 (gR^2 + 3/2 g4^2)'
      ' = %.8f' % (gRv ** 2 / 2, g4v ** 2 / 2, gRv ** 2 + 1.5 * g4v ** 2))
MR2 = M2_tensor([0.0, gRv], z0)
evR = np.sort(np.linalg.eigvalsh(MR2[15:, 15:]))
print('   SU(2)_R block alone: eigenvalues', np.round(evR, 10), '-> charged pair M_WR^2 = %.10f = gR^2 w^2/2 ->'
      ' M_WR = gR w / sqrt2, cW = %.10f' % (evR[1], math.sqrt(evR[1]) / gRv))
# Majorana mass map
f_D = 1.3
Ys_complex0 = f_D * TR[I0]
Yre, Yim = Ys_complex0 / R2, 1j * Ys_complex0 / R2
MF = Yre * w                                             # <x> = <s> = w, <y> = 0
MN = MF[Fc(3, 1), Fc(3, 1)].real
print('Majorana mass: -(1/2) f_D nu^c nu^c delta^0, delta^0 = (s + i a)/sqrt2, <s> = w: M_N = %.10f = f_D w / sqrt2'
      ' (f_D = %.2f) -> f_engine = f_D/sqrt2 = %.10f;  r = M_N/M_WR = f_D/gR' % (MN, f_D, f_D / R2))


# ------------------------------------------------------------------------------------------------------------------
# 2. Yukawa sector: scalar lists (real basis), beta functions, Y2
# ------------------------------------------------------------------------------------------------------------------
def H_structs():
    """complex H_b, b = 0,1: -y(al) eps^{ab} F_{al a} F^c_{al 1} H_b ; returns per b the (yt part, ynu part)."""
    eps = np.array([[0, 1], [-1, 0]])
    out = []
    for b in range(2):
        St, Sn = np.zeros((NF, NF), complex), np.zeros((NF, NF), complex)
        for al in range(4):
            for a in range(2):
                if eps[a, b] == 0:
                    continue
                p, q = Ff(al, a), Fc(al, 1)
                S = St if al < 3 else Sn
                S[p, q] += eps[a, b]; S[q, p] += eps[a, b]
        out.append((St, Sn))
    return out


HS = H_structs()


def scalars(yt, yn, f, variant, fL=None):
    """Real-scalar Yukawa list [(label, Y)].  variant: 'singlet' (engine: only s = sqrt2 Re delta0),
    'cplx0' (delta0 complex only), 'R' (all of Delta_R), 'P' (Delta_R + Delta_L with coupling fL, default fL = f).
    f is in ENGINE units (M_N = f w): f_D = sqrt2 f."""
    fD = R2 * f
    fLD = R2 * (f if fL is None else fL)
    L = []
    for b, (St, Sn) in enumerate(HS):
        Yc = yt * St + yn * Sn
        L.append(('H%d_re' % b, Yc / R2)); L.append(('H%d_im' % b, 1j * Yc / R2))
    if variant == 'singlet':
        L.append(('s', f * TR[I0]))
    elif variant == 'cplx0':
        L.append(('s', fD * TR[I0] / R2)); L.append(('a', 1j * fD * TR[I0] / R2))
    else:
        for I in range(30):
            L.append(('s' if I == I0 else 'DR%d_re' % I, fD * TR[I] / R2))
            L.append(('a' if I == I0 else 'DR%d_im' % I, 1j * fD * TR[I] / R2))
        if variant == 'P':
            for I in range(30):
                L.append(('sL' if I == IL0 else 'DL%d_re' % I, fLD * TL[I] / R2))
                L.append(('aL' if I == IL0 else 'DL%d_im' % I, 1j * fLD * TL[I] / R2))
    return L


def Y2F(L):
    return sum(Y.conj().T @ Y for (_, Y) in L)


def beta_Y(L, a_label, C2=None, parts=False):
    Ys = [Y for (_, Y) in L]
    Ya = dict(L)[a_label]
    Y2 = Y2F(L)
    legs = 0.5 * (Y2.T @ Ya + Ya @ Y2)
    vert = 2 * sum(Yb @ Ya.conj().T @ Yb for Yb in Ys)
    wf = sum(Yb * np.real(np.trace(Yb.conj().T @ Ya)) for Yb in Ys)
    gauge = -3 * (C2.T @ Ya + Ya @ C2) if C2 is not None else 0 * Ya
    if parts:
        return legs, vert, wf, gauge
    return legs + vert + wf + gauge


def proj(S, B):
    c = np.real(ip(S, B)) / np.real(ip(S, S))
    r = np.abs(B - c * S).max() / max(np.abs(B).max(), 1e-300)
    return c, r


STRUCT = {'yt': HS[1][0] / R2, 'ynu': HS[1][1] / R2, 'f': TR[I0], 'fL': TL[IL0]}
ALAB = {'yt': 'H1_re', 'ynu': 'H1_re', 'f': 's', 'fL': 'sL'}


def fit_coeffs(variant, coupling, npts=9):
    """16pi^2 beta_c / c = sum_k coef_k m_k with monomials yt^2, ynu^2, f^2, [fL^2], g4^2, gL^2, gR^2."""
    mons = ['yt^2', 'ynu^2', 'f^2', 'fL^2', 'g4^2', 'gL^2', 'gR^2']
    rows, rhs, resmax = [], [], 0.0
    for k in range(npts):
        yt, yn, f, fL = rng.uniform(0.3, 1.2, 4)
        g4, gL, gR = rng.uniform(0.3, 1.0, 3)
        if variant != 'P':
            fL_use = None
        else:
            fL_use = fL
        L = scalars(yt, yn, f, variant, fL_use)
        B = beta_Y(L, ALAB[coupling], C2F(g4, gL, gR))
        cval = dict(yt=yt, ynu=yn, f=f, fL=fL)[coupling]
        S = STRUCT[coupling]
        # for yt and ynu project on the complementary structures (both live in Y^{H1_re})
        c, r = proj(S, B)
        if coupling in ('yt', 'ynu'):
            other = STRUCT['ynu' if coupling == 'yt' else 'yt']
            B2 = B - c * S
            c2, r2 = proj(other, B2)
            r = np.abs(B2 - c2 * other).max() / np.abs(B).max()
        resmax = max(resmax, r)
        rows.append([yt ** 2, yn ** 2, f ** 2, (fL ** 2 if variant == 'P' else 0.0), g4 ** 2, gL ** 2, gR ** 2])
        rhs.append(c / cval)
    A, b = np.array(rows), np.array(rhs)
    keep = [j for j in range(7) if np.abs(A[:, j]).max() > 0]
    sol, *_ = np.linalg.lstsq(A[:, keep], b, rcond=None)
    fitres = np.abs(A[:, keep] @ sol - b).max()
    co = {mons[j]: sol[i] for i, j in enumerate(keep)}
    return co, resmax, fitres


def fmt(co):
    return '  '.join('%+.10f %s' % (v, k) for k, v in co.items() if abs(v) > 1e-9)


hdr('2a. Y2 FOR EVERY FERMION COMPONENT (f_D = 1, y_t = y_nu = 0): Delta_R alone, Delta_L alone')
for lab, Ts in (('Delta_R', TR), ('Delta_L', TL)):
    L = [(str(I) + 're', Ts[I] / R2) for I in range(30)] + [(str(I) + 'im', 1j * Ts[I] / R2) for I in range(30)]
    Y2 = Y2F(L)
    d = np.real(np.diag(Y2))
    print(lab, ': Y2 diag =', {names[k]: round(float(d[k]), 12) for k in range(NF)})
    off = np.abs(Y2 - np.diag(np.diag(Y2))).max()
    blk = slice(0, 8) if lab == 'Delta_R' else slice(8, 16)
    print('   off-diagonal max %.1e; spread on its 8 fields %.1e; value %.12f = 30/8 = %.12f'
          % (off, d[blk].max() - d[blk].min(), d[blk].mean(), 30 / 8))
print('Y2(u^c) - Y2(nu^c) with Delta_R: %.1e' % (np.real(Y2F([(str(I), TR[I] / R2) for I in range(30)] +
      [(str(I) + 'i', 1j * TR[I] / R2) for I in range(30)]))[Fc(0, 1), Fc(0, 1)] - np.real(Y2F(
      [(str(I), TR[I] / R2) for I in range(30)] + [(str(I) + 'i', 1j * TR[I] / R2) for I in range(30)]))[Fc(3, 1), Fc(3, 1)]))
print('Hand count for nu^c [by hand]: (nu nu) 1 + (nu e) 1/2 + (nu u_b) 3 x 1/2 + (nu d_b) 3 x 1/4 = 15/4 = 30/8')

hdr('2b. ONE-LOOP BETA FUNCTIONS IN ENGINE UNITS (f = f_engine, M_N = f w)')
print('Decomposition for the f coupling at y_t = y_nu = 0, f = 1, gauge off  (legs | vertex | scalar wave function):')
for var in ('singlet', 'cplx0', 'R', 'P'):
    L = scalars(0.0, 0.0, 1.0, var)
    legs, vert, wf, _ = beta_Y(L, 's', None, parts=True)
    cl, _ = proj(TR[I0], legs); cv, _ = proj(TR[I0], vert); cw, _ = proj(TR[I0], wf)
    print('   %-8s legs %+.10f  vertex %+.10f  wf %+.10f  total %+.10f   (f_D units: total/2 = %.10f)'
          % (var, cl, cv, cw, cl + cv + cw, (cl + cv + cw) / 2))
for var in ('singlet', 'R', 'P'):
    print('--- variant', var)
    for c in (('yt', 'ynu', 'f', 'fL') if var == 'P' else ('yt', 'ynu', 'f')):
        co, rp, rf = fit_coeffs(var, c)
        print('   16pi^2 beta_%-3s / %-3s = %s    [structure residual %.1e, fit residual %.1e]' % (c, c, fmt(co), rp, rf))
print('ENGINE (pt_engine.ps_rhs): beta_yt/yt = 9/2 yt^2 + ynu^2 - (45/4 g4^2 + 9/4 gL^2 + 9/4 gR^2);'
      ' beta_ynu/ynu = 5/2 ynu^2 + 3 yt^2 + 1/2 f^2 - (...); beta_f/f = 4 f^2 + 2 ynu^2 - (45/4 g4^2 + 9/2 gR^2)')

hdr('3. OTHER f-DEPENDENT TERMS OF ps_rhs: H (fermion box) and Y2(S) (scalar wave function)')


def H_comp(L, labs):
    """H_{abcd} = 1/4 sum_perms Tr(Y^a Y^b+ Y^c Y^d+) for the index tuple labs (labels)."""
    D = dict(L)
    tot = 0.0
    for p in itertools.permutations(range(4)):
        a, b, c, d = [D[labs[k]] for k in p]
        tot += np.trace(a @ b.conj().T @ c @ d.conj().T)
    return 0.25 * tot


def Y2S(L, la, lb):
    D = dict(L)
    return float(np.real(np.trace(D[la].conj().T @ D[lb])))


yt, yn, f = 0.61, 0.83, 1.07
for var in ('singlet', 'R', 'P'):
    L = scalars(yt, yn, f, var)
    Hs = H_comp(L, ['s'] * 4); Hhs = H_comp(L, ['H1_re', 'H1_re', 's', 's']); Hh = H_comp(L, ['H1_re'] * 4)
    others = [lab for (lab, _) in L if lab.startswith('D') or lab in ('a', 'sL', 'aL')]
    y2off = max([abs(Y2S(L, 's', o)) for o in others] + [abs(Y2S(L, 's', 'H1_re'))])
    y2diag = [Y2S(L, o, o) for o in others if o.startswith('DR') or o == 'a']
    print('%-8s  -8k H_ssss/6 = %+.10f (-4 f^4 = %+.10f) | -8k H_hhss/2 = %+.10f (-4 f^2 ynu^2 = %+.10f) | '
          '-8k H_hhhh/6 = %+.10f (-6yt^4-2ynu^4 = %+.10f)'
          % (var, -4 * Hs.real / 6, -4 * f ** 4, -4 * Hhs.real / 2, -4 * f * f * yn * yn, -4 * Hh.real / 6,
             -6 * yt ** 4 - 2 * yn ** 4))
    print('          Y2(S)_ss = %.10f (f^2 = %.10f), Y2(S)_hh = %.10f (3yt^2+ynu^2 = %.10f), max |Y2(S)_{s,other}| = %.1e,'
          ' Y2(S) on the other Delta_R reals: %s'
          % (Y2S(L, 's', 's'), f * f, Y2S(L, 'H1_re', 'H1_re'), 3 * yt * yt + yn * yn, y2off,
             ('min %.10f max %.10f' % (min(y2diag), max(y2diag))) if y2diag else 'n/a'))
print('=> ls*4f^2 = 4 Y2_ss ls ; lhs*2f^2 = 2 Y2_ss lhs ; -4 f^4 and -4 f^2 ynu^2 are H components with external s and h'
      ' only: all identical for singlet, R and P.')

hdr('4. TWO-LOOP GAUGE-BETA YUKAWA TRACE (1/d(G_a)) Tr[C2_a(F) sum_b Y^b Y^b+]  (engine units)')
for var in ('singlet', 'R', 'P'):
    out = {}
    for c, (yt_, yn_, f_) in (('yt^2', (1, 0, 0)), ('ynu^2', (0, 1, 0)), ('f^2', (0, 0, 1))):
        L = scalars(yt_, yn_, f_, var)
        YY = sum(Y @ Y.conj().T for (_, Y) in L)
        out[c] = [float(np.real(np.trace(sum(G @ G for G in GROUPS[g]) @ YY)) / DIMG[g]) for g in ('SU4', 'SU2L', 'SU2R')]
    print('%-8s  (SU4, SU2L, SU2R):  yt^2 %s   ynu^2 %s   f^2 %s' % (var, np.round(out['yt^2'], 10),
          np.round(out['ynu^2'], 10), np.round(out['f^2'], 10)))
print('ENGINE: PS_YUK2 = (3/2 yt^2 + 1/2 ynu^2) in each factor; yuk2_f = (F/8, 0, F/4).')

hdr('5. GAUGE DATA OF THE RADIAL delta^0 MODE (engine normalisation)')
# bidoublet (1,2,2): Phi_{a i}, SU(2)_L tau/2 on a, SU(2)_R tau/2 on i; complex index 2a + i
tP_L = [np.kron(t, I2) for t in T2]
tP_R = [np.kron(I2, t) for t in T2]
Z4 = np.zeros((4, 4))
QP = np.real(np.diag(tP_L[2] + tP_R[2]))
print('bidoublet component charges Q = T3L + T3R:', QP, '-> h = sqrt2 Re Phi_{a=0,i=1} (index 1), neutral')


def real_block_gens(with_L):
    """real generators on the scalar space [Delta_R (60) | Phi (8) | Delta_L (60, optional)] for SU4, SU2L, SU2R."""
    blocks = [('DR', 30), ('P', 4)] + ([('DL', 30)] if with_L else [])
    n = sum(2 * d for _, d in blocks)
    def assemble(parts):
        R = np.zeros((n, n))
        off = 0
        for (nm, d) in blocks:
            t = parts.get(nm)
            if t is not None:
                R[off:off + 2 * d, off:off + 2 * d] = real_form(t)
            off += 2 * d
        return R
    S4 = [assemble({'DR': tR4[A], 'DL': tL4[A] if with_L else None}) for A in range(15)]
    SL = [assemble({'P': tP_L[a], 'DL': tLL[a] if with_L else None}) for a in range(3)]
    SR = [assemble({'DR': tRR[a], 'P': tP_R[a]}) for a in range(3)]
    idx = dict(s=I0, h=60 + 1)            # real part of delta0; real part of Phi_{01}
    return S4, SL, SR, idx, n


def boxes(with_L):
    S4, SL, SR, idx, n = real_block_gens(with_L)
    es, eh = np.zeros(n), np.zeros(n); es[idx['s']] = 1; eh[idx['h']] = 1
    def A_comp(g4, gL, gR):
        th = [g4 * R for R in S4] + [gL * R for R in SL] + [gR * R for R in SR]
        vs = [R @ es for R in th]; vh = [R @ eh for R in th]
        Ns = np.array([[-2 * np.dot(a, b) for b in vs] for a in vs])      # {R_A,R_B}_ss
        Nh = np.array([[-2 * np.dot(a, b) for b in vh] for a in vh])
        Nhs = np.array([[-np.dot(a, b) - np.dot(b, a) for b in vs] for a in vh])   # {R_A,R_B}_hs = 0 (different blocks)
        # A_abcd = sum over the 3 pairings of {}_{..}{}_{..} (the 1/8 sum over 24 perms)
        A_ssss = 3 * np.sum(Ns * Ns)
        A_hhss = np.sum(Nh * Ns) + 2 * np.sum(Nhs * Nhs)
        A_hhhh = 3 * np.sum(Nh * Nh)
        C2s = -sum(np.dot(R @ R @ es, es) for R in th)
        C2h = -sum(np.dot(R @ R @ eh, eh) for R in th)
        TrM4 = np.sum((np.array([[np.dot(a, b) for b in vs] for a in vs])) ** 2)
        return dict(ls=3 * A_ssss / 6, lhs=3 * A_hhss / 2, lh=3 * A_hhhh / 6, C2s=C2s, C2h=C2h, sixTrM4=6 * TrM4)
    r = {}
    for lab, gg in (('44', (1, 0, 0)), ('RR', (0, 0, 1)), ('LL', (0, 1, 0)), ('4R', (1, 0, 1)), ('LR', (0, 1, 1))):
        r[lab] = A_comp(*gg)
    a44, aRR = r['44']['ls'], r['RR']['ls']
    a4R = r['4R']['ls'] - a44 - aRR
    out = dict(c4s=r['44']['C2s'], cRs=r['RR']['C2s'], cLs=r['LL']['C2s'], a44=a44, a4R=a4R, aRR=aRR,
               aLL_s=r['LL']['ls'], hRR=r['RR']['lhs'], hLL=r['LL']['lhs'], h44=r['44']['lhs'],
               hLR=r['LR']['lhs'] - r['LL']['lhs'] - r['RR']['lhs'],
               box_h_LL=r['LL']['lh'], box_h_RR=r['RR']['lh'], box_h_LR=r['LR']['lh'] - r['LL']['lh'] - r['RR']['lh'],
               C2h_L=r['LL']['C2h'], C2h_R=r['RR']['C2h'],
               sixTrM4_44=r['44']['sixTrM4'], sixTrM4_RR=r['RR']['sixTrM4'],
               sixTrM4_4R=r['4R']['sixTrM4'] - r['44']['sixTrM4'] - r['RR']['sixTrM4'])
    return out


for with_L in (False, True):
    b = boxes(with_L)
    print('content %s:' % ('Delta_R + Phi + Delta_L' if with_L else 'Delta_R + Phi'))
    print('   C2(s) = %.10f g4^2 + %.10f gR^2 + %.10f gL^2    [engine general: c4s = 4.5, cRs = 2]'
          % (b['c4s'], b['cRs'], b['cLs']))
    print('   16pi^2 beta_lam_s gauge box = %.10f g4^4 + %.10f g4^2 gR^2 + %.10f gR^4 (+ %.1e gL^4)   [engine: 45/2, 18, 9]'
          % (b['a44'], b['a4R'], b['aRR'], b['aLL_s']))
    print('   6 Tr M_V^4 / w^4 route                     = %.10f g4^4 + %.10f g4^2 gR^2 + %.10f gR^4'
          % (b['sixTrM4_44'], b['sixTrM4_4R'], b['sixTrM4_RR']))
    print('   16pi^2 beta_lam_hs gauge box = %.10f gR^4 + %.1e gL^4 + %.1e g4^4 + %.1e gL^2 gR^2   [engine: hRR = 3]'
          % (b['hRR'], b['hLL'], b['h44'], b['hLR']))
    print('   control h: C2(h) = %.6f gL^2 + %.6f gR^2 [3/4, 3/4]; box_h = %.6f gL^4 + %.6f gR^4 + %.6f gL^2 gR^2'
          ' [engine 3/8(2gL^4+2gR^4+(gL^2+gR^2)^2) = 9/8, 9/8, 3/4]'
          % (b['C2h_L'], b['C2h_R'], b['box_h_LL'], b['box_h_RR'], b['box_h_LR']))
print('by hand [Tr M^4 route]: W_R^+- 2 x (gR^2/2)^2 + LQ 6 x (g4^2/2)^2 + Z\' (gR^2 + 3/2 g4^2)^2 = 15/4 g4^4 + 3 g4^2 gR^2'
      ' + 3/2 gR^4; x 6 = 45/2, 18, 9.')
print('\ndone.')
