# Check XV, control of the first-order running used in xv_engine.py.
# (1) xv_engine's line "A^(m): max fit residual 9.4e-01" used a residual normalised column by column, so a column that
#     is identically zero (rounding noise) reads as O(1). Here the residual is normalised by the largest column of the
#     same coupling; closure of V0_ij d_i d_j I_k on span(R^4, R^2L^2, L^4) is tested for each of the 37 couplings and
#     along the actual trajectory at W.
# (2) Normalisation of the scalar term against the engine itself: for an X-NEUTRAL perturbation dc the engine's own
#     linearised flow, Gm(c, dc) (symmetrised), must equal Hess V_c : Hess V_dc as a polynomial. Same code path
#     (4-point Hessian stencil on FastV2 gradients) as used for the X-charged invariants.
import sys, pathlib, math, pickle
import numpy as np
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
sys.path.insert(0, str(NOTES / 'b1_tolerance_2026-11-10' / 'b1t'))
from b1t_lib import B1T                                           # noqa: E402
sys.path.insert(0, str(NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'))
from fastv2 import FastV2                                         # noqa: E402
P = lambda *a: print(*a, flush=True)
b = B1T(); u = b.u; w = b.w; C = w.C; n = C.n
rng = np.random.default_rng(20261113 + 9)
dense = pickle.load(open(HERE / 'xv_dense.pkl', 'rb'))
T4m = dense['R^4'][1].reshape(900, 900); T22m = dense['R^2L^2'][1].reshape(900, 900)
oR, oL = C.off['R'], C.off['L']

def Ival_grad(Phi):
    zR = (Phi[:, oR:oR + 30] + 1j * Phi[:, oR + 30:oR + 60]) / math.sqrt(2)
    zL = (Phi[:, oL:oL + 30] + 1j * Phi[:, oL + 30:oL + 60]) / math.sqrt(2); B = len(Phi)
    WR = (zR[:, :, None] * zR[:, None, :]).reshape(B, 900); WL = (zL[:, :, None] * zL[:, None, :]).reshape(B, 900)
    aR = WR @ T4m; aL = WL @ T4m; bR = WR @ T22m; bL = WL @ T22m.T
    V = np.stack([np.sum(aR * WR, 1), np.sum(bR * WL, 1), np.sum(aL * WL, 1)], 1)
    gR = np.zeros((B, 3, 30), complex); gL = np.zeros((B, 3, 30), complex)
    gR[:, 0] = 4 * np.einsum('bkl,bl->bk', aR.reshape(B, 30, 30), zR); gL[:, 2] = 4 * np.einsum('bkl,bl->bk', aL.reshape(B, 30, 30), zL)
    gR[:, 1] = 2 * np.einsum('bkl,bl->bk', bL.reshape(B, 30, 30), zR); gL[:, 1] = 2 * np.einsum('bkl,bl->bk', bR.reshape(B, 30, 30), zL)
    return V, gR, gL
def realgrad(gzR, gzL):
    G = np.zeros((len(gzR), n))
    G[:, oR:oR + 30] = gzR.real / math.sqrt(2); G[:, oR + 30:oR + 60] = -gzR.imag / math.sqrt(2)
    G[:, oL:oL + 30] = gzL.real / math.sqrt(2); G[:, oL + 30:oL + 60] = -gzL.imag / math.sqrt(2)
    return G
def hess(gfun, q):
    h = 0.37; E = np.eye(n)
    return (8 * (gfun(q[None, :] + h * E) - gfun(q[None, :] - h * E)) - (gfun(q[None, :] + 2 * h * E) - gfun(q[None, :] - 2 * h * E))) / (12 * h)
def gI(k, c):
    return lambda Phi: (lambda V, gR, gL: realgrad(c * gR[:, k], c * gL[:, k]))(*Ival_grad(Phi))
pts = rng.normal(size=(7, n)) / math.sqrt(n)            # all fields, Phi included (xv_engine used Phi = 0 points)
HI = np.array([[hess(gI(k, 1.0), q) + 1j * hess(gI(k, -1j), q) for k in range(3)] for q in pts])
Ipts = Ival_grad(pts)[0]
def Amat(c):
    f = FastV2(w, c)
    HV = np.array([hess(lambda Ph: f.val_grad(Ph)[1], q) for q in pts])
    G = np.einsum('pij,pkij->pk', HV, HI); A = np.linalg.lstsq(Ipts, G, rcond=None)[0]
    return A, np.abs(Ipts @ A - G).max() / max(np.abs(G).max(), 1e-300), np.abs(G).max(), HV
P('(1) closure, residual normalised by the largest entry of G for the same coupling; points with all fields non-zero')
worst = 0.0; nz = 0; cplx = []
Am = []
for m in range(b.K):
    cm = np.zeros(b.K); cm[m] = 1.0; A, r, gmax, _ = Amat(cm); Am.append(A)
    if gmax > 1e-10:
        nz += 1; worst = max(worst, r)
        if np.abs(A.imag).max() > 1e-9 * np.abs(A).max(): cplx.append(m)
Am = np.array(Am)
P('    couplings acting on the X = 8 invariants: %d of 37; worst closure residual %.1e' % (nz, worst))
P('    couplings with a complex A (CP-odd basis elements, "im" parts): %s ; parity of each from the engine: Pm' % cplx)
c0 = b.cN * 1.0; sol, L = b.flow(c0, 0.5, 'D')
for x in (0.0, 1.0, 2.5, 4.0, 4.958192):
    c = sol.sol(x); A, r, gmax, _ = Amat(c); A2 = np.einsum('m,mkl->kl', c, Am)
    P('    x = %.3f: A(c(x)) = diag(%s) ; off-diagonal %.1e ; |Im| %.1e ; closure residual %.1e ; vs sum_m c_m A^(m): %.1e'
      % (x, ', '.join('%.4f' % A[k, k].real for k in range(3)), np.abs(A - np.diag(np.diag(A))).max(), np.abs(A.imag).max(), r, np.abs(A - A2).max()))
P('    CP-odd and parity-odd components of c along the flow: max |c_m| over the complex-A couplings: %.1e' %
  max([abs(sol.sol(x)[m]) for x in np.linspace(0, 4.958, 30) for m in cplx] + [0.0]))

P('\n(2) the engine\'s own linearised scalar flow against the Hessian contraction (X-neutral perturbation):')
Gs = 0.5 * (b.Gm + b.Gm.transpose(0, 2, 1))
for trial in range(3):
    c = sol.sol([0.5, 2.0, 4.5][trial]); dc = b.Q @ rng.normal(size=b.Q.shape[1]); dc *= np.linalg.norm(c) / np.linalg.norm(dc)
    lhs_c = np.einsum('mkl,k,l->m', Gs, c, dc)
    f1 = FastV2(w, c); f2 = FastV2(w, dc); dev = 0.0; sc = 0.0
    for q in pts[:3]:
        H1 = hess(lambda Ph: f1.val_grad(Ph)[1], q); H2 = hess(lambda Ph: f2.val_grad(Ph)[1], q)
        rhs = np.sum(H1 * H2); lhs = w.M.B.val(q) @ lhs_c
        dev = max(dev, abs(lhs - rhs)); sc = max(sc, abs(rhs))
    P('    trial %d: max |Gm(c,dc).I(phi) - Hess V_c : Hess V_dc| / scale = %.1e' % (trial + 1, dev / sc))
P('done')
