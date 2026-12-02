"""tsc_boxes.py -- Test TSC (normalisation NORM = 8 calibrated on the SM box; see NORM): one-loop gauge contributions to the reduced quartics (lam_h, lam_hs, lam_s) and the scalar
Casimirs, computed numerically from explicit generators with the general one-loop formula (Machacek-Vaughn / Luo-Wang-Xiao,
real scalars phi_a, V = lambda_abcd phi^4/4!):
    16 pi^2 beta_abcd  ⊃  3 A_abcd - 3 (Lambda^S_a + Lambda^S_b + Lambda^S_c + Lambda^S_d) lambda_abcd ,
    A_abcd = 1/8 sum_{A,B} ( {th^A,th^B}_ab {th^A,th^B}_cd + {..}_ac {..}_bd + {..}_ad {..}_bc ),  Lambda^S = -sum_A th^A th^A
with th^A = g_A t^A real antisymmetric on the real fields. With V4 = (lam_h h^4 + 2 lam_hs h^2 s^2 + lam_s s^4)/4:
    lambda_hhhh = 6 lam_h, lambda_hhss = 2 lam_hs, lambda_ssss = 6 lam_s, so the gauge boxes are
    dlam_h ⊃ A_hhhh/2, dlam_hs ⊃ 3 A_hhss/2, dlam_s ⊃ A_ssss/2   (times 1/16 pi^2), and C2(phi) = Lambda^S_phiphi.
Controls (run as a script): the SM Higgs box 3/8 [2 g^4 + (g^2 + g'^2)^2] and Test A's coefficients for the PS 'general'
carrier (10,1,3) (pt_engine.CONTENTS['general']: c4s 9/2, cRs 2, a44 45/2, a4R 18, aRR 9, hRR 3). Then the G_3221 values
for h in the bidoublet (1,2,2)_0 and s the neutral component of Delta_R = (1,1,3) with SU(4)-normalised B-L charge
q = sqrt(3/8) (B-L) = sqrt(3/2)."""
import sys
import math
import itertools
import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent / '_deps'))
import numpy as np


def su_gens(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            a = np.zeros((n, n), complex); a[i, j] = a[j, i] = 0.5; out.append(a)
            a = np.zeros((n, n), complex); a[i, j] = -0.5j; a[j, i] = 0.5j; out.append(a)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1.0; d[k] = -k
        out.append(np.diag(d / math.sqrt(2.0 * k * (k + 1))).astype(complex))
    return out


def spin1():
    s = 1 / math.sqrt(2)
    Jx = np.array([[0, s, 0], [s, 0, s], [0, s, 0]], complex)
    Jy = np.array([[0, -1j * s, 0], [1j * s, 0, -1j * s], [0, 1j * s, 0]], complex)
    Jz = np.diag([1, 0, -1]).astype(complex)
    return [Jx, Jy, Jz]


def sym_rep(gens, n):
    """Generators on Sym^2(C^n) in an orthonormal basis."""
    basis = []
    for i in range(n):
        for j in range(i, n):
            v = np.zeros((n, n), complex)
            if i == j:
                v[i, i] = 1.0
            else:
                v[i, j] = v[j, i] = 1 / math.sqrt(2)
            basis.append(v.reshape(-1))
    Bm = np.array(basis).T                      # n^2 x d
    out = []
    for t in gens:
        T2 = np.kron(t, np.eye(n)) + np.kron(np.eye(n), t)
        out.append(Bm.conj().T @ T2 @ Bm)
    return out, Bm


def realify(tc):
    """Complex hermitian generator t acting on C^d (phi -> i t phi) -> real antisymmetric on R^2d (Re, Im)."""
    M = 1j * tc                                  # anti-hermitian
    return np.block([[M.real, -M.imag], [M.imag, M.real]])


def assemble(blocks):
    """blocks: list of (list of real gens per gauge factor index -> matrix or None) for each field; returns per-factor
    block-diagonal real generators on the full real field space."""
    return blocks


def A_tensor(thetas, idx):
    """A_abcd restricted to the field indices idx (list of 4 indices), thetas: list of real antisymmetric matrices."""
    a, b, c, d = idx
    tot = 0.0
    for TA in thetas:
        for TB in thetas:
            S = TA @ TB + TB @ TA
            tot += S[a, b] * S[c, d] + S[a, c] * S[b, d] + S[a, d] * S[b, c]
    return tot / 8.0


def casimir(thetas, a):
    L = -sum(T @ T for T in thetas)
    return L[a, a]


NORM = 8.0   # calibrated on the SM Higgs box (control 1); Test A's four PS coefficients then check it (control 2)


def boxes(thetas, ih, is_):
    out = {}
    if ih is not None:
        out['h'] = NORM * A_tensor(thetas, [ih] * 4) / 2.0
        out['C2h'] = casimir(thetas, ih)
    if is_ is not None:
        out['s'] = NORM * A_tensor(thetas, [is_] * 4) / 2.0
        out['C2s'] = casimir(thetas, is_)
    if ih is not None and is_ is not None:
        out['hs'] = 1.5 * NORM * A_tensor(thetas, [ih, ih, is_, is_])
    return out


def block_diag_real(mats_per_field):
    """mats_per_field: list of real matrices (one per field, same generator), returns block-diagonal."""
    dims = [m.shape[0] for m in mats_per_field]
    N = sum(dims)
    out = np.zeros((N, N))
    o = 0
    for m in mats_per_field:
        k = m.shape[0]
        out[o:o + k, o:o + k] = m
        o += k
    return out


# ------------------------------------------------------------------------------------------------ the SM control
def sm_thetas(g, gp):
    gens2 = [s / 2 for s in [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]]
    th = [g * realify(t.astype(complex)) for t in gens2] + [gp * realify(0.5 * np.eye(2, dtype=complex))]
    return th          # real fields: (Re H1, Re H2, Im H1, Im H2); h = sqrt2 Re H2 -> index 1 (real unit vector)


def sm_control():
    rows = []
    for g, gp in ((0.7, 0.4), (0.5, 0.9), (1.1, 0.3)):
        b = boxes(sm_thetas(g, gp), 1, None)
        target = 3 / 8 * (2 * g ** 4 + (g * g + gp * gp) ** 2)
        rows.append((g, gp, b['h'], target, b['C2h'], 0.75 * g * g + 0.25 * gp * gp))
    return rows


# ------------------------------------------------------------------------------------------------ fields
def bidoublet_thetas_part(gL, gR):
    """Bidoublet Phi (2x2 complex, Phi -> U_L Phi U_R^dag): returns (SU2L gens, SU2R gens) as real 8x8 matrices."""
    pa = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
    tL, tR = [], []
    for p in pa:
        t = (p / 2).astype(complex)
        tL.append(gL * realify(np.kron(t, np.eye(2))))             # vec(Phi) row-major: Phi_ij -> index 2i+j
        tR.append(gR * realify(np.kron(np.eye(2), -t.T)))          # Phi U_R^dag: generator -t^T on the right index
    return tL, tR


def fit_poly(fun, monos, ncoef):
    """Fit fun(g1, g2) = sum c_k mono_k(g1, g2) by least squares on random points; return coefficients."""
    rng = np.random.default_rng(1)
    X, Y = [], []
    for _ in range(12):
        g1, g2 = rng.uniform(0.3, 1.2, 2)
        X.append([m(g1, g2) for m in monos])
        Y.append(fun(g1, g2))
    c, *_ = np.linalg.lstsq(np.array(X), np.array(Y), rcond=None)
    return c


def ps_general(g4, gR, gL=0.6):
    """PS 'general' control: h in the bidoublet (1,2,2), s the nu_R nu_R component of (10,1,3). Real fields ordered
    [bidoublet (8) | (10,1,3) (60)]. Returns thetas and the indices of h and s."""
    d10gens, Bm = sym_rep(su_gens(4), 4)
    J = spin1()
    n10, n3 = 10, 3
    # SU(4) on (10,1,3): t10 x 1_3 ; SU(2)_R: 1_10 x J
    t4 = [np.kron(t, np.eye(n3)) for t in d10gens]
    tRD = [np.kron(np.eye(n10), j) for j in J]
    bL, bR = bidoublet_thetas_part(gL, gR)
    z8 = np.zeros((8, 8))
    z60 = np.zeros((60, 60))
    thetas = []
    for t in t4:
        thetas.append(block_diag_real([z8, g4 * realify(t)]))
    for k in range(3):
        thetas.append(block_diag_real([bL[k], z60]))
        thetas.append(block_diag_real([bR[k], gR * realify(tRD[k])]))
    # h: Re Phi_11 (index 0 of the bidoublet's real part); s: Re of (e4 e4) x (T3R = +1) component of the (10,1,3)
    ih = 0
    # index of the (4,4) basis element in the Sym^2 basis: basis enumerates i<=j; (3,3) is the last
    i10 = n10 - 1
    is_ = 8 + i10 * n3 + 0          # T3R = +1 is the first component of spin1 (Jz = diag(1,0,-1))
    return thetas, ih, is_


def g3221(g3, gL, gR, gBL):
    """G_3221: h in the bidoublet (1,2,2)_0; s the neutral component of Delta_R = (1,1,3) with B-L charge q = sqrt(3/2)
    (only SU(2)_R and U(1)_BL act on it). Colour does not act on h or s (g3 does not enter the boxes)."""
    J = spin1()
    q = math.sqrt(1.5)
    bL, bR = bidoublet_thetas_part(gL, gR)
    z8 = np.zeros((8, 8))
    z6 = np.zeros((6, 6))
    thetas = []
    for k in range(3):
        thetas.append(block_diag_real([bL[k], z6]))
        thetas.append(block_diag_real([bR[k], gR * realify(J[k])]))
    thetas.append(block_diag_real([z8, gBL * q * realify(np.eye(3, dtype=complex))]))
    ih = 0
    is_ = 8 + 0                     # Re of the T3R = +1 component (neutral for (B-L)/2 = -1 with T3R = +1)
    return thetas, ih, is_


def g3221_coeffs():
    """Fit the G_3221 boxes and Casimirs as polynomials in (gR, gBL) (gL enters only lam_h and C2h)."""
    def get(key, gR, gBL):
        th, ih, is_ = g3221(1.0, 0.6, gR, gBL)
        return boxes(th, ih, is_)[key]
    mon4 = [lambda a, b: a ** 4, lambda a, b: a * a * b * b, lambda a, b: b ** 4]
    mon2 = [lambda a, b: a * a, lambda a, b: b * b]
    return dict(s=fit_poly(lambda a, b: get('s', a, b), mon4, 3),
                hs=fit_poly(lambda a, b: get('hs', a, b), mon4, 3),
                C2s=fit_poly(lambda a, b: get('C2s', a, b), mon2, 2))


def ps_coeffs():
    def get(key, g4, gR):
        th, ih, is_ = ps_general(g4, gR)
        return boxes(th, ih, is_)[key]
    mon4 = [lambda a, b: a ** 4, lambda a, b: a * a * b * b, lambda a, b: b ** 4]
    mon2 = [lambda a, b: a * a, lambda a, b: b * b]
    return dict(s=fit_poly(lambda a, b: get('s', a, b), mon4, 3),
                hs=fit_poly(lambda a, b: get('hs', a, b), mon4, 3),
                C2s=fit_poly(lambda a, b: get('C2s', a, b), mon2, 2))


if __name__ == '__main__':
    print('SM control (g, gp, box, target, C2h, target):')
    for r in sml if (sml := sm_control()) else []:
        print('  %.2f %.2f  box %.10f  target %.10f  C2h %.10f  target %.10f' % r)
    pc = ps_coeffs()
    print('PS general control: lam_s box (g4^4, g4^2 gR^2, gR^4) =', np.round(pc['s'], 8), ' expected (22.5, 18, 9)')
    print('                    lam_hs box (g4^4, g4^2 gR^2, gR^4) =', np.round(pc['hs'], 8), ' expected (0, 0, 3)')
    print('                    C2s (g4^2, gR^2) =', np.round(pc['C2s'], 8), ' expected (4.5, 2)')
    gc = g3221_coeffs()
    print('G3221: lam_s box (gR^4, gR^2 gBL^2, gBL^4) =', np.round(gc['s'], 8))
    print('       lam_hs box (gR^4, gR^2 gBL^2, gBL^4) =', np.round(gc['hs'], 8))
    print('       C2s (gR^2, gBL^2) =', np.round(gc['C2s'], 8), ' expected (2, 1.5)')
