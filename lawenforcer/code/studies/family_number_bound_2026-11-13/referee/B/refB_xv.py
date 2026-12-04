# Referee B, item 2 (XV). Own construction of the X = +8 invariants; D5 defined from the record's orbit definition
# (Takagi rank one, stabiliser 12), not from the authors' script; engine (W1 via B1T's library) imported read-only.
# Stages: A invariants, B Taylor data at D5, C rank / product checks, D engine control and eps_crit(mu*),
#         E first-order running (own Hessian contraction), F exact one-loop coupled flow with the eps^2 feedback.
import sys, pathlib, itertools, math, time, json
import numpy as np
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
sys.path.insert(0, str(NOTES / 'b1_tolerance_2026-11-10' / 'b1t'))
from b1t_lib import B1T, MR, LB                                   # noqa: E402
sys.path.insert(0, str(NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'))
from fastv2 import FastV2                                         # noqa: E402
from scipy.optimize import brentq, minimize                       # noqa: E402
from scipy.integrate import solve_ivp                             # noqa: E402
t0 = time.time()
def P(*a): print(*a, flush=True)
K16 = 16 * math.pi ** 2
rng = np.random.default_rng(777)
b = B1T(); u = b.u; w = b.w; C = w.C; n = C.n
P('engine loaded: n = %d, K = %d (%.0f s)' % (n, b.K, time.time() - t0))
oR, oL = C.off['R'], C.off['L']
B10 = C.basis['R']                                   # (30,4,2,4,2) orthonormal decuplet basis (record's coordinates)

# ------------------------------------------------------------------ A. invariants
E2 = np.array([[0.0, 1.0], [-1.0, 0.0]])
E4 = np.zeros((4, 4, 4, 4))
for p in itertools.permutations(range(4)):
    E4[p] = round(np.linalg.det(np.eye(4)[list(p)]))
def matchings(items):
    if not items:
        yield []; return
    a = items[0]
    for k in range(1, len(items)):
        for m in matchings(items[1:k] + items[k + 1:]):
            yield [(a, items[k])] + m
splits = [(0,) + c for c in itertools.combinations(range(1, 8), 3)]          # colour index 2s+p -> first epsilon
letters = 'abcdefgh'; sl = 'ijklmnop'
def colour_contract(ops, split):
    """ops: 4 arrays (Z,4,2,4,2). returns (Z, 2 x 8) with SU(2) indices in order (slot0 a, slot0 b, slot1 a, ...)."""
    comp = tuple(i for i in range(8) if i not in split)
    spec = ','.join('z' + letters[2 * s] + sl[2 * s] + letters[2 * s + 1] + sl[2 * s + 1] for s in range(4))
    spec += ',' + ''.join(letters[i] for i in split) + ',' + ''.join(letters[i] for i in comp) + '->z' + sl
    return np.einsum(spec, *ops, E4, E4, optimize=True)
def su2_contract(X, match):
    spec = 'z' + sl + ',' + ','.join(sl[i] + sl[j] for i, j in match) + '->z'
    return np.einsum(spec, X, *[E2] * len(match), optimize=True)
def su2_patterns(kind):
    if kind == 'R4' or kind == 'L4':
        return list(matchings(list(range(8))))
    return [m1 + m2 for m1 in matchings([0, 1, 2, 3]) for m2 in matchings([4, 5, 6, 7])]   # R,R | L,L
npt = 8
ptsR = rng.normal(size=(npt, 4, 2, 4, 2)) + 1j * rng.normal(size=(npt, 4, 2, 4, 2))
def proj10(H):
    """project arbitrary tensors onto the decuplet (10, 3) with the record's basis."""
    z = np.einsum('kiajb,ziajb->zk', B10.conj(), H)
    return np.einsum('zk,kiajb->ziajb', z, B10)
HR = proj10(ptsR); HL = proj10(rng.normal(size=(npt, 4, 2, 4, 2)) + 1j * rng.normal(size=(npt, 4, 2, 4, 2)))
def rand_su(d):
    A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)); A = A + A.conj().T; A -= np.trace(A) / d * np.eye(d)
    wv, v = np.linalg.eigh(A); return (v * np.exp(1j * wv)) @ v.conj().T
U4, UL, UR = rand_su(4), rand_su(2), rand_su(2)
def gact(H, U2): return np.einsum('ij,ab,zjbkc,lk,dc->ziald', U4, U2, H, U4, U2)
chosen = {}
for kind, ops, opsg in (('R4', [HR] * 4, [gact(HR, UR)] * 4), ('R2L2', [HR, HR, HL, HL], [gact(HR, UR)] * 2 + [gact(HL, UL)] * 2)):
    vals = []; valsg = []; lab = []
    pats = su2_patterns(kind)
    for sp in splits:
        X = colour_contract(ops, sp); Xg = colour_contract(opsg, sp)
        for m in pats:
            vals.append(su2_contract(X, m)); valsg.append(su2_contract(Xg, m)); lab.append((sp, m))
    V = np.array(vals); Vg = np.array(valsg); nrm = np.linalg.norm(V, axis=1); ok = nrm > 1e-9
    sv = np.linalg.svd(V[ok] / nrm[ok, None], compute_uv=False)
    k = int(np.argmax(nrm))
    P('A. %-5s patterns %d, non-zero %d, singular values %s -> rank %d ; gauge invariance (random finite element) %.1e'
      % (kind, len(lab), int(ok.sum()), ' '.join('%.2e' % x for x in sv[:3]), int((sv > 1e-9 * sv[0]).sum()),
         np.abs(Vg[ok] - V[ok]).max() / np.abs(V[ok]).max()))
    chosen[kind] = lab[k]
# controls: types with no invariant (R^3 L) and X-charge check under U(1)_X: I -> e^{4 i th} per construction (degree 4, holomorphic)
Xc = colour_contract([HR, HR, HR, HL], splits[0]); P('   (R^3L needs an odd number of SU(2)_L indices: no pattern exists)')
def dense(kind):
    sp, m = chosen[kind]
    comp = tuple(i for i in range(8) if i not in sp)
    idx = {}
    for s in range(4): idx[s] = [letters[2 * s], sl[2 * s], letters[2 * s + 1], sl[2 * s + 1]]
    ops = [B10.copy() for _ in range(4)]
    # absorb SU(2) epsilons: replace index j by i on the operand carrying j
    for (i, j) in m:
        s = j // 2; ax = 2 if j % 2 == 0 else 4
        ops[s] = np.moveaxis(np.tensordot(ops[s], E2, axes=([ax], [1])), -1, ax)
        idx[s][1 if j % 2 == 0 else 3] = sl[i]
    spec = ','.join('WXYZ'[s] + ''.join(idx[s]) for s in range(4)) + ',' + ''.join(letters[i] for i in sp) + ',' + \
        ''.join(letters[i] for i in comp) + '->WXYZ'
    T = np.einsum(spec, *ops, E4, E4, optimize='greedy')
    if kind == 'R4':
        T = sum(T.transpose(p) for p in itertools.permutations(range(4))) / 24
    else:
        T = 0.5 * (T + T.transpose(1, 0, 2, 3)); T = 0.5 * (T + T.transpose(0, 1, 3, 2))
    return T
T4 = dense('R4'); T22 = dense('R2L2')
zR = np.einsum('kiajb,ziajb->zk', B10.conj(), HR); zL = np.einsum('kiajb,ziajb->zk', B10.conj(), HL)
v4 = np.einsum('klmn,zk,zl,zm,zn->z', T4, zR, zR, zR, zR, optimize=True)
v22 = np.einsum('klmn,zk,zl,zm,zn->z', T22, zR, zR, zL, zL, optimize=True)
X4 = su2_contract(colour_contract([HR] * 4, chosen['R4'][0]), chosen['R4'][1])
X22 = su2_contract(colour_contract([HR, HR, HL, HL], chosen['R2L2'][0]), chosen['R2L2'][1])
P('   dense tensors vs contraction: R^4 %.1e, R^2L^2 %.1e' % (np.abs(v4 - X4).max() / np.abs(X4).max(), np.abs(v22 - X22).max() / np.abs(X22).max()))
T4m = T4.reshape(900, 900); T22m = T22.reshape(900, 900)
def zs(Phi):
    return ((Phi[:, oR:oR + 30] + 1j * Phi[:, oR + 30:oR + 60]) / math.sqrt(2), (Phi[:, oL:oL + 30] + 1j * Phi[:, oL + 30:oL + 60]) / math.sqrt(2))
def Ivals(Phi):
    """raw (I_R4, I_R2L2, I_L4) and holomorphic gradients w.r.t. z_R, z_L."""
    zR, zL = zs(Phi); Bn = len(Phi)
    WR = (zR[:, :, None] * zR[:, None, :]).reshape(Bn, 900); WL = (zL[:, :, None] * zL[:, None, :]).reshape(Bn, 900)
    aR = WR @ T4m; aL = WL @ T4m; bR = WR @ T22m; bL = WL @ T22m.T
    V = np.stack([np.sum(aR * WR, 1), np.sum(bR * WL, 1), np.sum(aL * WL, 1)], 1)
    gR = np.zeros((Bn, 3, 30), complex); gL = np.zeros((Bn, 3, 30), complex)
    gR[:, 0] = 4 * np.einsum('bkl,bl->bk', aR.reshape(Bn, 30, 30), zR); gL[:, 2] = 4 * np.einsum('bkl,bl->bk', aL.reshape(Bn, 30, 30), zL)
    gR[:, 1] = 2 * np.einsum('bkl,bl->bk', bL.reshape(Bn, 30, 30), zR); gL[:, 1] = 2 * np.einsum('bkl,bl->bk', bR.reshape(Bn, 30, 30), zL)
    return V, gR, gL
def hessC(phi, e):
    """complex n x n matrix Hc with Hess Re(c * sum_k e_k I_k) = Re(c Hc), at one point phi."""
    zR, zL = zs(phi[None, :]); zR = zR[0]; zL = zL[0]
    fRR = e[0] * 12 * np.einsum('klmn,m,n->kl', T4, zR, zR) + e[1] * 2 * np.einsum('klmn,m,n->kl', T22, zL, zL)
    fLL = e[2] * 12 * np.einsum('klmn,m,n->kl', T4, zL, zL) + e[1] * 2 * np.einsum('mnkl,m,n->kl', T22, zR, zR)
    fRL = e[1] * 4 * np.einsum('kmln,m,n->kl', T22, zR, zL)
    F = np.zeros((60, 60), complex); F[:30, :30] = fRR; F[30:, 30:] = fLL; F[:30, 30:] = fRL; F[30:, :30] = fRL.T
    Hc = np.zeros((n, n), complex)
    ix = np.concatenate([np.arange(oR, oR + 30), np.arange(oL, oL + 30)]); iy = ix + 30
    Hc[np.ix_(ix, ix)] = 0.5 * F; Hc[np.ix_(ix, iy)] = 0.5j * F; Hc[np.ix_(iy, ix)] = 0.5j * F; Hc[np.ix_(iy, iy)] = -0.5 * F
    return Hc
def realgrad(gzR, gzL):
    G = np.zeros((len(gzR), n))
    G[:, oR:oR + 30] = gzR.real / math.sqrt(2); G[:, oR + 30:oR + 60] = -gzR.imag / math.sqrt(2)
    G[:, oL:oL + 30] = gzL.real / math.sqrt(2); G[:, oL + 30:oL + 60] = -gzL.imag / math.sqrt(2)
    return G
def absI(Phi, e):
    V, gR, gL = Ivals(Phi); I = V @ e; a = np.abs(I); ph = np.conj(I) / np.maximum(a, 1e-300)
    return a, realgrad(ph[:, None] * np.einsum('bkz,k->bz', gR, e), ph[:, None] * np.einsum('bkz,k->bz', gL, e))
# gradient / Hessian self-check by differences
x0 = rng.normal(size=n); d0 = rng.normal(size=n); h = 1e-5; e_t = np.array([0.3 + 0.4j, -0.7 + 0.1j, 0.2 - 0.6j])
f = lambda x: (Ivals(x[None, :])[0][0] @ e_t).real
num2 = (f(x0 + h * d0) - 2 * f(x0) + f(x0 - h * d0)) / h ** 2
P('   Hessian formula vs second difference: rel. dev %.1e' % (abs(num2 - d0 @ hessC(x0, e_t).real @ d0) / abs(num2)))

# ------------------------------------------------------------------ B. D5 (own definition) : value, gradient, Hessian
def unit(H, name='R'):
    v = C.assemble({name: H}); return v / np.linalg.norm(v)
cv = rng.normal(size=4) + 1j * rng.normal(size=4); sv_ = rng.normal(size=2) + 1j * rng.normal(size=2)
e8 = np.kron(cv, sv_)                                          # a general decomposable vector colour (x) SU(2)
for nm, H in (('D5: colour e4, isospin up', np.outer(np.eye(8)[6], np.eye(8)[6])), ('D5: random colour (x) random isospin', np.outer(e8, e8))):
    for side in ('R', 'L'):
        phi = unit(H.reshape(4, 2, 4, 2), side)
        Hm = C.tensor(phi, side).reshape(8, 8); svd = np.linalg.svd(Hm, compute_uv=False)
        stab = int((np.linalg.svd(C.t @ phi, compute_uv=False) < 1e-9).sum())
        V, gR, gL = Ivals(phi[None, :])
        hmax = max(np.abs(hessC(phi, np.eye(3)[k])).max() for k in range(3))
        # cubic Taylor coefficient along a random direction, as a non-vanishing control
        dd = rng.normal(size=n); dd /= np.linalg.norm(dd); tt = 1e-2
        c3 = [abs((Ivals((phi + s * tt * dd)[None, :])[0][0]).sum()) for s in (1, 2)]
        P('B. %-38s side %s: Takagi rank %d, stabiliser %d | max |I| %.1e, |grad| %.1e, |Hess| %.1e (3 invariants) ; |I(phi+t d)| at t, 2t: %.2e %.2e (ratio %.2f; 8 = cubic)'
          % (nm, side, int((svd > 1e-9 * svd[0]).sum()), stab, np.abs(V).max(), max(np.abs(gR).max(), np.abs(gL).max()), hmax, c3[0], c3[1], c3[1] / max(c3[0], 1e-300)))

# ------------------------------------------------------------------ C. rank and product-direction checks
S8 = unit(np.eye(8).reshape(4, 2, 4, 2))
sR4 = abs(Ivals(S8[None, :])[0][0][0]) * 4
P('C. |I_R4| at S8_R (unit phi) = %.6f ; x4 = %.6f (my raw normalisation; candidate s)' % (sR4 / 4, sR4))
def ratio(H):
    phi = unit(H.reshape(4, 2, 4, 2)); return abs(Ivals(phi[None, :])[0][0][0]) * 4 / sR4, np.linalg.matrix_rank(C.tensor(phi, 'R').reshape(8, 8), tol=1e-9)
for nm, M, q in (('1_4 x 1_2', np.eye(4), np.eye(2)), ('diag(1,1,1,.3) x 1_2', np.diag([1, 1, 1, .3]), np.eye(2)), ('1_4 x diag(1,.3)', np.eye(4), np.diag([1, .3])),
                 ('random sym x random sym', (lambda A: A + A.T)(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))), (lambda A: A + A.T)(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))))):
    r, rk = ratio(np.kron(M, q)); pred = 64 * abs(np.linalg.det(M)) * abs(np.linalg.det(q)) ** 2 / (np.linalg.norm(M) ** 4 * np.linalg.norm(q) ** 4)
    P('   product %-26s rank %d: |Ihat|/N = %.6f ; 64|detM||detq|^2/(|M|^4|q|^4) = %.6f' % (nm, rk, r, pred))
for nm, H in (('diag(1,1,0,0)x diag(1,0) + diag(0,0,1,1)x diag(0,1)', np.kron(np.diag([1., 1, 0, 0]), np.diag([1., 0])) + np.kron(np.diag([0., 0, 1, 1]), np.diag([0., 1]))),
              ('diag(1,1,0,0)x diag(1,0) + diag(0,0,1,0)x diag(0,1)', np.kron(np.diag([1., 1, 0, 0]), np.diag([1., 0])) + np.kron(np.diag([0., 0, 1, 0]), np.diag([0., 1]))),
              ('diag(1,1,1,0)x diag(1,0) + diag(0,0,0,1)x diag(0,1)', np.kron(np.diag([1., 1, 1, 0]), np.diag([1., 0])) + np.kron(np.diag([0., 0, 0, 1]), np.diag([0., 1]))),
              ('diag(1,1,0,0)x 1_2 + diag(0,0,1,1) x sigma_1', np.kron(np.diag([1., 1, 0, 0]), np.eye(2)) + np.kron(np.diag([0., 0, 1, 1]), np.array([[0, 1.], [1, 0]])))):
    r, rk = ratio(H); P('   NON-product %-52s 8x8 rank %d: |Ihat_R4|/N = %.6f' % (nm, rk, r))
# minimal rank with non-zero I_R4: random search over rank-r decuplet elements is not a linear condition; use the examples above.

# ------------------------------------------------------------------ D. engine control and eps_crit(mu*)
lamN, fm, pat = 1.0, 0.5, 'D'
c0 = lamN * b.cN
sol, Lx = b.flow(c0, fm, pat)
def find_xD(sol_, comp=slice(None)):
    xend = float(sol_.t[-1]); grid = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, xend, 400)]))
    vD = lambda x: float((b.ID5 @ sol_.sol(x)[comp]).min())
    vals = np.array([vD(x) for x in grid]); k = np.nonzero(vals <= 0)[0]
    if not len(k): return None
    return brentq(vD, grid[k[0] - 1], grid[k[0]], xtol=1e-14, rtol=1e-12)
xD = find_xD(sol); mustar = LB * math.exp(-xD)
P('\nD. CONTROL: x_D5 = %.6f, mu* = %.4e GeV (record 7.03e13)' % (xD, mustar))
val, xneg = b.neg_search(sol.sol(0.999 * xD), [], np.random.default_rng(5))
P('   B1T search at 0.999 x_D5: %s' % ('no negative direction (D5-FIRST)' if xneg is None else 'NEGATIVE FOUND'))
myD5 = unit(np.outer(np.eye(8)[6], np.eye(8)[6]).reshape(4, 2, 4, 2))
fv = FastV2(w, sol.sol(xD))
P('   V0 at x_D5: my D5 %.2e ; my S8_R %.6f ; start value on S8 (x=0) %.6f' % (fv.val_grad(myD5[None, :])[0][0], fv.val_grad(S8[None, :])[0][0],
                                                                         FastV2(w, c0).val_grad(S8[None, :])[0][0]))
def sphere_opt(fobj, starts, maxiter=3000):
    out = []
    for s in starts:
        def obj(p):
            r = math.sqrt(p @ p); q = p / r
            v, gr = fobj(q[None, :]); v = v[0]; gr = gr[0]
            return v + (r * r - 1) ** 2, (gr - (gr @ q) * q) / r + 4 * (r * r - 1) * p
        res = minimize(obj, s / np.linalg.norm(s), jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter, gtol=1e-10, ftol=1e-15))
        q = res.x / np.linalg.norm(res.x); out.append((fobj(q[None, :])[0][0], q))
    out.sort(key=lambda z: z[0]); return out
def rstarts(m, kind):
    S = rng.normal(size=(m, n))
    if kind == 'R': S[:, oL:] = 0
    if kind == 'RL': S[:, C.off['P']:] = 0
    return S
eR = np.array([1, 0, 0], complex); eRL = np.array([1, 0, 1], complex); e22 = np.array([0, 1, 0], complex)
res = sphere_opt(lambda Ph: (lambda a, g: (-a, -g))(*absI(Ph, eR)), rstarts(24, 'R'))
supR4 = -res[0][0]
P('   sup |I_R4| on the unit sphere (24 starts in R): %.6f (S8: %.6f) ; all within 1e-6: %s' % (supR4, sR4 / 4, all(abs(-r[0] - supR4) < 1e-6 for r in res)))
res = sphere_opt(lambda Ph: (lambda a, g: (-a, -g))(*absI(Ph, e22)), rstarts(24, 'RL'))
sup22 = -res[0][0]; q22 = res[0][1]
P('   sup |I_R2L2| on the unit sphere (24 starts in R, L): %.6f ; ratio to sup|I_R4|: %.4f (authors: 0.5)' % (sup22, sup22 / supR4))
s4 = 4 * supR4; s22 = 4 * sup22
V0S8 = fv.val_grad(S8[None, :])[0][0]
P('   eps_crit(mu*) for R^4 from S8 alone = V0(S8)/(|Ihat(S8)|) = %.6f / 0.25 = %.5f   (authors: 0.0935)' % (V0S8, V0S8 / 0.25))
def make_rho(fvx, e_raw):
    def f(Phi):
        a, ga = absI(Phi, e_raw); v, gv = fvx.val_grad(Phi)
        v = np.maximum(v, 1e-300); a = np.maximum(a, 1e-300)
        return -(np.log(a) - np.log(v)), -(ga / a[:, None] - gv / v[:, None])
    return f
starts = np.vstack([S8[None, :] + 0.05 * rng.normal(size=(4, n)), q22[None, :], rstarts(20, 'all'), rstarts(20, 'RL'), rstarts(12, 'R')])
for nm, e_raw in (('R^4+L^4', eRL / s4), ('R^2L^2', e22 / s22)):
    r = sphere_opt(make_rho(fv, e_raw), starts); rho = np.exp(-np.array([z[0] for z in r])); q = r[0][1]
    lab, sig, info = u.label(q)
    P('   max over the sphere of |Ihat|/V0 at x_D5, %-8s: %.4f -> eps_crit(mu*) = %.5f ; maximiser %s ; %d of %d starts at the max'
      % (nm, rho[0], 1 / rho[0], sig, int((rho > rho[0] * (1 - 1e-4)).sum()), len(rho)))

# ------------------------------------------------------------------ E. first-order running, own Hessian contraction
def hessV(c, phi):
    f = FastV2(w, c); hh = 0.31; E = np.eye(n)
    g = lambda X: f.val_grad(X)[1]
    return (8 * (g(phi[None, :] + hh * E) - g(phi[None, :] - hh * E)) - (g(phi[None, :] + 2 * hh * E) - g(phi[None, :] - 2 * hh * E))) / (12 * hh)
pg = rstarts(1, 'RL')[0] / math.sqrt(n); pg2 = rstarts(1, 'all')[0] / math.sqrt(n)
Ipg = Ivals(pg[None, :])[0][0]; Ipg2 = Ivals(pg2[None, :])[0][0]
Hc = [hessC(pg, np.eye(3)[k]) for k in range(3)]; Hc2 = [hessC(pg2, np.eye(3)[k]) for k in range(3)]
def Aof(c, second=False):
    HV = hessV(c, pg2 if second else pg)
    return np.array([np.sum(HV * (Hc2 if second else Hc)[k]) / (Ipg2 if second else Ipg)[k] for k in range(3)])
A0 = Aof(b.cN); A0b = Aof(b.cN, True)
P('\nE. A = V0_ij I_ij / I at c = cN (two generic points): %s | %s  (expected 24)' % (np.round(A0, 6), np.round(A0b, 6)))
Am = np.array([Aof(np.eye(b.K)[m]) for m in range(b.K)])                      # (K,3)
P('   A_m for the 37 basis couplings computed (%.0f s); max |Im A_m| = %.2e ; linearity at cN: %.1e' % (time.time() - t0, np.abs(Am.imag).max(), np.abs(b.cN @ Am - A0).max()))
cmid = sol.sol(0.6 * xD)
P('   closure at c(0.6 x_D5): A from point 1 %s ; from point 2 %s' % (np.round(Aof(cmid), 5), np.round(Aof(cmid, True), 5)))
su = b.up(fm, pat); tL = math.log(LB)
def gam(x):
    g, fam = w.unpack(su.sol(tL - x)); out = {}
    for gname in ('R', 'L'):
        y2 = sum(w.Y2[(gname, s)] * sum(cp[s] ** 2 for cp in fam) for s in ('f', 'y'))
        c2 = sum(w.C2[(gname, f_)] * g[f_] ** 2 for f_ in ('4', 'L', 'R'))
        out[gname] = y2 - 3.0 * c2
    return out, g, fam
gm0, g0, fam0 = gam(0.0)
P('   gamma_R at Lambda_b = %.5f (Y2 part %.4f, gauge part %.4f) ; engine deg vector entries: %s' %
  (gm0['R'], gm0['R'] + 3 * sum(w.C2[('R', f_)] * g0[f_] ** 2 for f_ in ('4', 'L', 'R')), -3 * sum(w.C2[('R', f_)] * g0[f_] ** 2 for f_ in ('4', 'L', 'R')),
   sorted(set(tuple(int(v) for v in row) for row in np.asarray(w.deg)))[:6]))
P('   C2 table (R field): %s ; g at Lambda_b: %s' % ({k: round(v, 4) for k, v in w.C2.items() if k[0] == 'R'}, {k: round(v, 4) for k, v in g0.items()}))
Ar = Am.real
def rhs1(x, y):
    c = sol.sol(x); gm, _, _ = gam(x)
    return -np.array([(c @ Ar[:, 0] + 4 * gm['R']) * y[0], (c @ Ar[:, 1] + 2 * gm['R'] + 2 * gm['L']) * y[1]]) / K16
s1 = solve_ivp(rhs1, (0, xD), [1.0, 1.0], method='LSODA', rtol=1e-10, atol=1e-14)
gr4, gr22 = s1.y[0, -1], s1.y[1, -1]
P('   first-order growth of eps from Lambda_b to mu*: R^4 x %.4f, R^2L^2 x %.4f  (authors: 1.656, 1.637)' % (gr4, gr22))
P('   first-order eps_crit at Lambda_b: R^4 %.5f (authors 0.0565)' % (V0S8 / 0.25 / gr4))
# is S8 monotone? scan V0(S8;x) - eps(x) 0.25 at the first-order threshold
s1d = solve_ivp(rhs1, (0, xD), [1.0, 1.0], method='LSODA', rtol=1e-10, atol=1e-14, dense_output=True)
ec = V0S8 / 0.25 / gr4; xs = np.linspace(0, xD, 41)
marg = [FastV2(w, sol.sol(x)).val_grad(S8[None, :])[0][0] - ec * s1d.sol(x)[0] * 0.25 for x in xs]
P('   first order, eps0 = eps_crit: V(S8; x) over x in [0, x_D5]: min %.3e at x/x_D5 = %.3f ; monotone decreasing: %s' %
  (min(marg), xs[int(np.argmin(marg))] / xD, bool(np.all(np.diff(marg) < 1e-12))))

# ------------------------------------------------------------------ F. exact one-loop: eps^2 feedback on the neutral couplings
# beta of V: 1/2 V_ij V_ij with V = V0 + dV, dV = Re(e (I_R4 + I_L4)) (raw e; parity-tied). The dV dV term is X-neutral:
def Qfun(phi, ph=1.0):
    H = (ph * (hessC(phi, eRL))).real
    return 0.5 * np.sum(H * H)
pts = [rng.normal(size=n) for _ in range(6)]
P('\nF. 1/2 dV_ij dV_ij: dependence on the phase of eps at 3 points (holomorphic cross term must vanish): %s' %
  ' '.join('%.1e' % (abs(Qfun(p, np.exp(0.7j)) - Qfun(p)) / Qfun(p)) for p in pts[:3]))
dQ = w.expand(lambda p: Qfun(p))
chk = [abs(float(FastV2(w, dQ).val_grad(p[None, :])[0][0]) - Qfun(p)) / Qfun(p) for p in pts]
P('   expansion of Q = 1/2 dV_ij dV_ij (raw e = 1) on the 37 neutral invariants: max rel. residual at 6 new points %.1e' % max(chk))
P('   Q on unit directions (raw e = 1 -> multiply by (eps/s)^2): D5 %.3e ; S8_R %.5f ; Phi_diag %.3e ; for scale 1/2 V_ij V_ij of N (lambda_N = 1): 68'
  % (Qfun(myD5), Qfun(S8), Qfun(u.sp['Phi_diag'])))
P('   in normalised units: Q(S8)/s^2 = %.3f per eps^2 ; one-loop shift of V0(S8) over x_D5 at eps ~ 0.075: ~ %.4f (V0(S8) = %.4f)'
  % (Qfun(S8) / s4 ** 2, Qfun(S8) / s4 ** 2 * 0.075 ** 2 * xD / K16, V0S8))
def coupled(eps0, feedback=True):
    e0 = eps0 / s4
    def rhs(x, y):
        c = y[:-1]; e = y[-1]; gm, g, fam = gam(x)
        dc = -(w.beta_c(c, g, fam) + (e * e * dQ / K16 if feedback else 0.0))
        de = -(c @ Ar[:, 0] + 4 * gm['R']) * e / K16
        return np.concatenate([dc, [de]])
    cap = lambda x, y: np.linalg.norm(y[:-1]) - 1e6
    cap.terminal = True
    return solve_ivp(rhs, (0.0, Lx), np.concatenate([c0, [e0]]), method='LSODA', rtol=1e-9, atol=1e-12, dense_output=True, events=cap)
def margin(eps0, feedback=True, nscan=60, search=False):
    so = coupled(eps0, feedback); xd = find_xD(so, slice(0, b.K))
    if xd is None: return dict(xD=None)
    xs = np.linspace(0.0, xd, nscan + 1); m = []
    for x in xs:
        y = so.sol(x); m.append(FastV2(w, y[:-1]).val_grad(S8[None, :])[0][0] - y[-1] * sR4 / 4)
    out = dict(xD=xd, mS8_end=m[-1], mS8_min=min(m), x_at_min=xs[int(np.argmin(m))] / xd, e_end=so.sol(xd)[-1] * s4, V0S8=FastV2(w, so.sol(xd)[:-1]).val_grad(S8[None, :])[0][0])
    if search:
        y = so.sol(0.999 * xd); fvx = FastV2(w, y[:-1]); e = y[-1]
        def fobj(Ph):
            a, ga = absI(Ph, eRL); v, gv = fvx.val_grad(Ph); return v - e * a, gv - e * ga
        st = np.vstack([S8[None, :] + 0.03 * rng.normal(size=(3, n)), u.spS, rstarts(14, 'all'), rstarts(10, 'RL'), rstarts(8, 'R')])
        r = sphere_opt(fobj, st, maxiter=2000); lab, sig, info = u.label(r[0][1])
        out.update(min_sphere=r[0][0], sig=sig, vD5=float(fvx.val_grad(myD5[None, :])[0][0]))
    return out
P('   control, no feedback: eps0 = first-order threshold %.5f -> S8 margin at x_D5 %.2e (must be ~0), x_D5 %.6f' % ((lambda r: (ec, r['mS8_end'], r['xD']))(margin(ec, False))))
P('   eps0     x_D5(eps)   mu* [GeV]    eps(mu*)   V0(S8;mu*)   V(S8) at x_D5   min_x V(S8)   at x/x_D5')
for e0 in (0.0, 0.02, 0.03, 0.04, 0.045, 0.05, 0.0565):
    r = margin(e0)
    if r['xD'] is None: P('   %.4f   D5 never flat above m_R' % e0); continue
    P('   %.4f   %.6f   %.4e   %.5f    %.5f      %+.5f        %+.5f      %.3f' % (e0, r['xD'], LB * math.exp(-r['xD']), r['e_end'], r['V0S8'], r['mS8_end'], r['mS8_min'], r['x_at_min']))
fm_ = lambda e0: margin(e0)['mS8_min']
lo, hi = 0.0, ec
if fm_(hi) < 0:
    ex = brentq(fm_, 1e-4, hi, xtol=1e-5)
    P('   EXACT one-loop threshold on S8 (first x <= x_D5 at which S8 dips below zero): eps_crit(Lambda_b) = %.5f ; first order: %.5f ; ratio %.3f' % (ex, ec, ex / ec))
    for fac in (0.9, 1.1):
        r = margin(fac * ex, search=True)
        P('   sphere search at 0.999 x_D5, eps0 = %.2f x exact threshold: min over 46 starts of V0 - |eps I| = %+.3e (%s) ; D5 there %.2e ; x_D5 = %.5f'
          % (fac, r['min_sphere'], r['sig'], r['vD5'], r['xD']))
else:
    P('   S8 margin still positive at the first-order threshold with feedback: %.3e' % fm_(hi))
P('\ndone in %.0f s' % (time.time() - t0))
