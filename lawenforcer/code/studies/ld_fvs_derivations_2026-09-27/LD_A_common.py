"""LD_A_common.py -- explicit component construction for the Test LD derivation (method A).

CONVENTIONS
- Gauge group SU(4) x SU(2)_L x SU(2)_R. Generators: generalised Gell-Mann matrices, Hermitian, tr(T^a T^b) = delta/2.
- One family of left-handed Weyl fermions, 16 components:
    F   = (4,2,1)    index 2*alpha + a       (alpha = 0..3, alpha = 3 the lepton; a = SU(2)_L index)
    F^c = (4bar,1,2) index 8 + 2*alpha + i   (i = SU(2)_R index; i = 0 is the up-type slot u^c, nu^c)
  Fermion generators (delta psi = i theta t psi): F: T4 x 1, 1 x T2 ; F^c: -T4* x 1, 1 x (-T2*).
  Named components: Q_{c a} = 2c + a, L_a = 6 + a (nu_L = L_0), u^c_c = 8 + 2c, d^c_c = 9 + 2c, nu^c = 14, e^c = 15.
- Yukawa convention (Luo-Wang-Xiao hep-ph/0211440, pt_engine header): real scalars phi_a, L = -(1/2) Y^a_ij psi_i psi_j
  phi_a + h.c., Y^a complex symmetric 16 x 16.
- Complex scalar components z = (x + i y)/sqrt2; real form of a complex generator t (delta z = i t z) is
  R = [[-Im t, -Re t], [Re t, -Im t]] (as pt_engine.real_form). Real ordering: all x first, then all y.
- Bidoublet Phi (1,2,2): 2 x 2 complex, vec index 2a + r, Phi -> U_L Phi U_R^+. h_u = column r = 0 (vec 0 and 2).
  Reduced Dirac sector of the engine: L = -y_t sum_{c<3, a} Q_{ca} h_a^* u^c_c - y_nu sum_a L_a h_a^* nu^c + h.c.
  (Phi_{a0} = h_a; only h_u couples; y_t != y_nu breaks SU(4), the restriction to r = 0 breaks SU(2)_R.)
- Delta_R: complex 30 = Sym^2(4bar) x Sym^2(2) part of Sym^2(F^c); orthonormal Clebsch basis
  C_B = S4_{alpha beta} x S2_{ij} (S_{kk} = E_kk, S_{kl} = (E_kl + E_lk)/sqrt2), tr(C_B^+ C_C) = delta_BC.
  Yukawa -(1/2) f_Delta Delta_B (C_B)_ij psi_i psi_j + h.c.  => Y^{x_B} = f_Delta C_B/sqrt2, Y^{y_B} = i f_Delta C_B/sqrt2.
  Delta's own generators are induced so that sum_B Delta_B C_B transforms as psi psi^T's dual:
  (t_Delta)_{BC} = -tr(C_B^+ (t^T C_C + C_C t)).  delta^0 = the component with C = E_{nu^c nu^c}.
  Delta_L: the same construction on the F block (the (10,3,1) of the text; strictly the conjugate 10, irrelevant here).
- ENGINE UNITS. The engine's f is defined by M_N = f w with <s> = w. Here s = x_{delta0} = sqrt2 Re delta^0, so
  Y^{s} = (f_Delta/sqrt2) E_{nu nu} = f E_{nu nu}:  f_engine = f_Delta / sqrt2  (checked numerically in LD_A_derive).
  All tensors below are built from the ENGINE f (and f_L for Delta_L's nu_L nu_L-component coupling, same units).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, math, itertools
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

SQ2 = math.sqrt(2.0)


def gellmann(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            a = np.zeros((n, n), complex); a[i, j] = a[j, i] = 0.5; out.append(a)
            a = np.zeros((n, n), complex); a[i, j] = -0.5j; a[j, i] = 0.5j; out.append(a)
    for k in range(1, n):
        a = np.zeros((n, n), complex)
        a[np.arange(k), np.arange(k)] = 1.0 / math.sqrt(2 * k * (k + 1)); a[k, k] = -k / math.sqrt(2 * k * (k + 1))
        out.append(a)
    return out


T4 = gellmann(4)          # 15
T2 = gellmann(2)          # 3
I2, I4, I8 = np.eye(2), np.eye(4), np.eye(8)
Z8 = np.zeros((8, 8))
GROUPS = ('4', 'L', 'R')
DIMG = {'4': 15, 'L': 3, 'R': 3}

# fermion indices
Q = lambda c, a: 2 * c + a
Lf = lambda a: 6 + a
UC = lambda c: 8 + 2 * c
DC = lambda c: 9 + 2 * c
NUC, EC, NUL = 14, 15, 6
FLABELS = ['Q%d%d' % (c, a) for c in range(3) for a in range(2)] + ['L0(nuL)', 'L1(eL)'] + \
          sum([['u^c%d' % c, 'd^c%d' % c] for c in range(3)], []) + ['nu^c', 'e^c']


def blk(A, B):
    return np.block([[A, np.zeros((8, 8), complex)], [np.zeros((8, 8), complex), B]])


def fermion_gens():
    g = {'4': [blk(np.kron(T, I2), np.kron(-T.conj(), I2)) for T in T4],
         'L': [blk(np.kron(I4, T), Z8) for T in T2],
         'R': [blk(Z8, np.kron(I4, -T.conj())) for T in T2]}
    return g


def casimir_F(gens, grp):
    return sum(t @ t for t in gens[grp])


def real_form(t):
    return np.block([[-t.imag, -t.real], [t.real, -t.imag]])


# ---------------------------------------------------------------- Clebsch bases
def sym_basis(n):
    """orthonormal symmetric n x n basis with labels (k, l), k <= l."""
    out = []
    for k in range(n):
        for l in range(k, n):
            S = np.zeros((n, n))
            if k == l:
                S[k, k] = 1.0
            else:
                S[k, l] = S[l, k] = 1.0 / SQ2
            out.append(((k, l), S))
    return out


def delta_basis(side):
    """30 orthonormal symmetric 16 x 16 Clebsches of the (10,3) part of Sym^2 of F (side 'L') or F^c (side 'R')."""
    off = 8 if side == 'R' else 0
    Cs, labels = [], []
    for (ab, S4m) in sym_basis(4):
        for (ij, S2m) in sym_basis(2):
            M = np.zeros((16, 16), complex)
            M[off:off + 8, off:off + 8] = np.kron(S4m, S2m)
            Cs.append(M); labels.append((ab, ij))
    return Cs, labels


def induced_gens(Cs, fgens):
    """(t_Delta)_{BC} = -tr(C_B^+ (t^T C_C + C_C t)); also the residual of the image outside span(C)."""
    out = {}
    res = 0.0
    for g in GROUPS:
        lst = []
        for t in fgens[g]:
            M = np.zeros((len(Cs), len(Cs)), complex)
            for c, Cc in enumerate(Cs):
                img = -(t.T @ Cc + Cc @ t)
                coef = np.array([np.trace(Cb.conj().T @ img) for Cb in Cs])
                M[:, c] = coef
                res = max(res, float(np.linalg.norm(img - sum(k * Cb for k, Cb in zip(coef, Cs)))))
            lst.append(M)
        out[g] = lst
    return out, res


def phi_gens():
    """bidoublet: vec index 2a + r; Phi -> U_L Phi U_R^+ : t_L = T x 1, t_R = 1 x (-T^T)."""
    return {'4': [np.zeros((4, 4), complex) for _ in T4], 'L': [np.kron(T, I2) for T in T2],
            'R': [np.kron(I2, -T.T) for T in T2]}


def x412_gens():
    """(4,1,2) complex X, vec index 2 alpha + i: T4 x 1, 1 x T2 (Test M's X_R / the composite carrier)."""
    return {'4': [np.kron(T, I2) for T in T4], 'L': [np.zeros((8, 8), complex) for _ in T2],
            'R': [np.kron(I4, T) for T in T2]}


# ---------------------------------------------------------------- the model
class Model:
    """Real-scalar / Weyl-fermion tensors.  blocks: list of names among 'Phi', 'DR', 'DL', 'S' (the engine's single real
    s = x_delta0 alone), 'DR0' (delta^0 complex alone: s and its pseudoscalar)."""

    def __init__(self, blocks=('Phi', 'DR')):
        self.fg = fermion_gens()
        self.CR, self.labR = delta_basis('R')
        self.CL, self.labL = delta_basis('L')
        self.gR_, self.resR = induced_gens(self.CR, self.fg)
        self.gL_, self.resL = induced_gens(self.CL, self.fg)
        self.i0R = self.labR.index(((3, 3), (0, 0)))      # delta^0: lepton-lepton, i = j = 0 -> C = E_{nu^c nu^c}
        self.i0L = self.labL.index(((3, 3), (0, 0)))      # delta_L^0: C = E_{nu_L nu_L}
        self.blocks = list(blocks)
        # scalar bookkeeping: list of (block, complex generators dict, n_complex, keep-mask of real components)
        self.sl = {}
        n = 0
        self.rgens = {g: [] for g in GROUPS}
        parts = []
        for b in self.blocks:
            if b == 'Phi':
                cg, nc = phi_gens(), 4
            elif b in ('DR', 'S', 'DR0'):
                cg, nc = self.gR_, 30
            elif b == 'DL':
                cg, nc = self.gL_, 30
            elif b == 'X412':
                cg, nc = x412_gens(), 8
            else:
                raise ValueError(b)
            keep = np.ones(2 * nc, bool)
            if b == 'S':
                keep[:] = False; keep[self.i0R] = True
            if b == 'DR0':
                keep[:] = False; keep[self.i0R] = True; keep[30 + self.i0R] = True
            idx = np.where(keep)[0]
            self.sl[b] = (n, n + len(idx), idx, nc)
            parts.append((b, cg, idx))
            n += len(idx)
        self.nS = n
        for g in GROUPS:
            for A in range(DIMG[g]):
                R = np.zeros((n, n))
                for (b, cg, idx) in parts:
                    s0, s1 = self.sl[b][0], self.sl[b][1]
                    Rf = real_form(cg[g][A])
                    R[s0:s1, s0:s1] = Rf[np.ix_(idx, idx)]
                self.rgens[g].append(R)

    def ridx(self, block, comp, part='x'):
        """position in the real scalar vector of the x (or y) part of complex component comp of block."""
        s0, s1, idx, nc = self.sl[block]
        full = comp + (0 if part == 'x' else nc)
        return s0 + int(np.where(idx == full)[0][0])

    def yukawas(self, f=0.0, fL=0.0, yt=0.0, yn=0.0, phi_full_r=False):
        """Y^a for all real scalars a (array nS x 16 x 16).  f, fL in ENGINE units (M_N = f w)."""
        Y = np.zeros((self.nS, 16, 16), complex)
        fD, fDL = SQ2 * f, SQ2 * fL
        for b in self.blocks:
            s0, s1, idx, nc = self.sl[b]
            if b == 'Phi':
                for a in range(2):
                    for r in ((0, 1) if phi_full_r else (0,)):
                        k = 2 * a + r
                        M = np.zeros((16, 16), complex)
                        for c in range(3):
                            M[Q(c, a), 8 + 2 * c + r] = M[8 + 2 * c + r, Q(c, a)] = yt
                        M[Lf(a), 8 + 6 + r] = M[8 + 6 + r, Lf(a)] = yn
                        # Phi^*_k = (x_k - i y_k)/sqrt2
                        for (full, fac) in ((k, 1.0 / SQ2), (k + 4, -1j / SQ2)):
                            if full in idx:
                                Y[s0 + int(np.where(idx == full)[0][0])] = fac * M
            elif b in ('DR', 'DL', 'S', 'DR0'):
                Cs = self.CL if b == 'DL' else self.CR
                ff = fDL if b == 'DL' else fD
                for B in range(30):
                    for (full, fac) in ((B, 1.0 / SQ2), (B + 30, 1j / SQ2)):
                        if full in idx:
                            Y[s0 + int(np.where(idx == full)[0][0])] = fac * ff * Cs[B]
        return Y


# ---------------------------------------------------------------- general one-loop formulas
def Y2F(Y):
    return np.einsum('aji,ajk->ik', Y.conj(), Y)          # sum_a Y^a+ Y^a


def beta_Y_parts(Y, a, C2F):
    """16 pi^2 beta of Y^a, split: legs, vertex, scalar wave function, gauge."""
    Y2 = Y2F(Y)
    Ya = Y[a]
    legs = 0.5 * (Y2.T @ Ya + Ya @ Y2)
    vert = 2.0 * np.einsum('bij,jk,bkl->il', Y, Ya.conj().T, Y)
    tr = np.real(np.einsum('bji,ji->b', Y.conj(), Ya))      # Re tr(Y^b+ Y^a)
    wf = np.einsum('b,bij->ij', tr, Y)
    gauge = -3.0 * (C2F.T @ Ya + Ya @ C2F)
    return dict(legs=legs, vert=vert, wf=wf, gauge=gauge)


def C2F_total(fg, g4, gL, gR):
    return g4 ** 2 * casimir_F(fg, '4') + gL ** 2 * casimir_F(fg, 'L') + gR ** 2 * casimir_F(fg, 'R')


def two_loop_trace(Y, fg, grp):
    """(1/d(G_a)) Tr[C2_a(F) sum_b Y^b Y^b+]."""
    YY = np.einsum('aij,akj->ik', Y, Y.conj())
    return float(np.real(np.trace(casimir_F(fg, grp) @ YY))) / DIMG[grp]


def Y2S(Y):
    """2 kappa Y2(S)_{ab} = Re tr(Y^a+ Y^b) (kappa = 1/2)."""
    return np.real(np.einsum('aji,bji->ab', Y.conj(), Y))


def H_elem(Y, a, b, c, d):
    """H_abcd = (1/4) sum_perms tr(Y^p1 Y^p2+ Y^p3 Y^p4+) (Machacek-Vaughn)."""
    s = 0.0
    for p in itertools.permutations((a, b, c, d)):
        s += np.trace(Y[p[0]] @ Y[p[1]].conj().T @ Y[p[2]] @ Y[p[3]].conj().T)
    return 0.25 * float(np.real(s))


def box_elem(rg, pair_groups, a, b, c, d):
    """3 A_abcd restricted to gauge generator pairs (A in G1, B in G2) summed over the ordered pairs listed, unit
    couplings: 3 sum_AB (K_ab K_cd + K_ac K_bd + K_ad K_bc), K = {R^A, R^B}."""
    tot = 0.0
    for (g1, g2) in pair_groups:
        for RA in rg[g1]:
            for RB in rg[g2]:
                K = RA @ RB + RB @ RA
                tot += K[a, b] * K[c, d] + K[a, c] * K[b, d] + K[a, d] * K[b, c]
    return 3.0 * tot


def casimir_S(rg, grp, a):
    return float(-sum(R @ R for R in rg[grp])[a, a])


def fit_monomials(fun, names, mono, npts=40, seed=1):
    """least-squares coefficients of fun(vals) = sum_m c_m mono_m(vals) over random points; returns (coef, rel_res)."""
    rng = np.random.default_rng(seed)
    A, b = [], []
    for _ in range(npts):
        v = dict(zip(names, rng.uniform(0.3, 1.2, len(names))))
        A.append([m(v) for m in mono.values()]); b.append(fun(v))
    A, b = np.array(A), np.array(b)
    c, *_ = np.linalg.lstsq(A, b, rcond=None)
    rel = float(np.linalg.norm(A @ c - b) / max(np.linalg.norm(b), 1e-300))
    return dict(zip(mono.keys(), c)), rel
