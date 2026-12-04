# Check XV, step 4: threshold for the X = +-8 quartics at the record's reference point W (B1T: Lambda_b = 1e16 GeV,
# lambda_N = 1, Majorana (0.5, D); W1 content Delta_R, Delta_L, Phi, 128 real scalars, 37 X-neutral couplings).
# W1's engine, IRU's and B1T's libraries are imported READ-ONLY. Steps:
#  (0) reproduce the recorded control K-0 at W (mu* = 7.03e13 GeV, D5 first) before anything else;
#  (1) the neutral quartic V0 at the D5 flat point x_D5, on the special directions and on the sphere;
#  (2) normalise the X = 8 invariants: Ihat = I / sup_sphere(|I|/N), N = (sum Tr F^dag F)^2 (the record's cN), so that
#      delta V = Re(eps Ihat) is bounded by |eps| N and eps is directly comparable with lambda_N;
#  (3) rho_max = max over the unit sphere of |sum_k e_k Ihat_k| / V0  at x_D5 (and 0.9 x_D5): the X-charged term,
#      after the phase of the condensate is aligned, lowers the direction n by |e . Ihat(n)|; a direction is below
#      D5 (which stays at zero) iff |e| rho > 1. eps_crit(mu*) = 1/rho_max.
#  (4) first-order running of e from Lambda_b to mu*: 16 pi^2 d(dV)/dt = V0_ij dV_ij + 4 gamma_Delta dV (own derivation
#      from the engine's own form of the one-loop flow, 1/2 V_ij V_ij + (deg.gamma) c; the g^4 and y^4 terms are
#      X-neutral and do not enter at first order). Checked on the O(128) point: eigenvalue 24 (record: 24/272).
import sys, pathlib, math, pickle, json, time
import numpy as np
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
sys.path.insert(0, str(NOTES / 'b1_tolerance_2026-11-10' / 'b1t'))
from b1t_lib import B1T, MR, LB                                   # noqa: E402
from scipy.optimize import brentq, minimize                       # noqa: E402
from scipy.integrate import solve_ivp                             # noqa: E402
sys.path.insert(0, str(NOTES / 'gauge_loop_so77_2026-11-05' / 'w1'))
from fastv2 import FastV2                                         # noqa: E402
from w1_rg import orbit_info                                      # noqa: E402

t0 = time.time()
P = lambda *a: print(*a, flush=True)
b = B1T(); u = b.u; w = b.w; C = w.C; n = C.n
rng = np.random.default_rng(20261113)
K16 = 16 * math.pi ** 2
P('engine loaded (%.0f s): n = %d real scalars, K = %d couplings' % (time.time() - t0, n, b.K))

# ---------------- (0) control K-0 at W ----------------
lamN, fm, pat = 1.0, 0.5, 'D'
c0 = lamN * b.cN
sol, L = b.flow(c0, fm, pat)
xend = float(sol.t[-1])
grid = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, xend, 400)]))
vD = lambda x: float((b.ID5 @ sol.sol(x)).min())
vals = np.array([vD(x) for x in grid]); k = np.nonzero(vals <= 0)[0][0]
xD = brentq(vD, grid[k - 1], grid[k], xtol=1e-14, rtol=1e-12)
mustar = LB * math.exp(-xD)
P('CONTROL K-0 at W: x_D5 = %.6f, mu* = %.4e GeV   (record: B1T_PROTOCOL R1, mu* = 7.03e13 GeV; IRU K-B1 7.01e13)' % (xD, mustar))
ok0 = abs(mustar / 7.03e13 - 1) < 0.01
val, xneg = b.neg_search(sol.sol(0.999 * xD), [], np.random.default_rng(1))
P('   negative direction at 0.999 x_D5 (B1T search): %s (lowest relative value %.3e)  -> %s' %
  ('none' if xneg is None else 'FOUND', val, 'D5-FIRST reproduced' if xneg is None else 'NOT reproduced'))
if not (ok0 and xneg is None):
    P('CONTROL FAILED: stop.'); sys.exit(1)

# ---------------- X = 8 invariants ----------------
dense = pickle.load(open(HERE / 'xv_dense.pkl', 'rb'))
T4 = dense['R^4'][1]; T22 = dense['R^2L^2'][1]
P('R^2L^2 tensor under R <-> L (parity image): |T[klmn] - T[mnkl]| / |T| = %.1e ; +: %.1e' %
  (np.abs(T22 - T22.transpose(2, 3, 0, 1)).max() / np.abs(T22).max(), np.abs(T22 + T22.transpose(2, 3, 0, 1)).max() / np.abs(T22).max()))
T4m = T4.reshape(900, 900); T22m = T22.reshape(900, 900)
oR, oL = C.off['R'], C.off['L']

def zsplit(Phi):
    zR = (Phi[:, oR:oR + 30] + 1j * Phi[:, oR + 30:oR + 60]) / math.sqrt(2)
    zL = (Phi[:, oL:oL + 30] + 1j * Phi[:, oL + 30:oL + 60]) / math.sqrt(2)
    return zR, zL

def Ival_grad(Phi):
    """values (B,3) of raw (I_R4, I_R2L2, I_L4) and complex z-gradients gR, gL of shape (B,3,30). L^4 := R^4 tensor on z_L."""
    zR, zL = zsplit(Phi); B = len(Phi)
    WR = (zR[:, :, None] * zR[:, None, :]).reshape(B, 900); WL = (zL[:, :, None] * zL[:, None, :]).reshape(B, 900)
    aR = WR @ T4m; aL = WL @ T4m; bR = WR @ T22m; bL = WL @ T22m.T
    V = np.stack([np.sum(aR * WR, 1), np.sum(bR * WL, 1), np.sum(aL * WL, 1)], 1)
    gR = np.zeros((B, 3, 30), complex); gL = np.zeros((B, 3, 30), complex)
    gR[:, 0] = 4 * np.einsum('bkl,bl->bk', aR.reshape(B, 30, 30), zR)
    gL[:, 2] = 4 * np.einsum('bkl,bl->bk', aL.reshape(B, 30, 30), zL)
    gR[:, 1] = 2 * np.einsum('bkl,bl->bk', bL.reshape(B, 30, 30), zR)
    gL[:, 1] = 2 * np.einsum('bkl,bl->bk', bR.reshape(B, 30, 30), zL)
    return V, gR, gL

def realgrad(gzR, gzL):
    """real-coordinate gradient (B, n) of Re(f) for holomorphic f with z-gradients gzR, gzL (B,30)."""
    G = np.zeros((len(gzR), n))
    G[:, oR:oR + 30] = gzR.real / math.sqrt(2); G[:, oR + 30:oR + 60] = -gzR.imag / math.sqrt(2)
    G[:, oL:oL + 30] = gzL.real / math.sqrt(2); G[:, oL + 30:oL + 60] = -gzL.imag / math.sqrt(2)
    return G

def absI(Phi, e):
    """|sum_k e_k I_k| and its real gradient."""
    V, gR, gL = Ival_grad(Phi)
    I = V @ e; a = np.abs(I); ph = np.conj(I) / np.maximum(a, 1e-300)
    return a, realgrad(ph[:, None] * np.einsum('bkz,k->bz', gR, e), ph[:, None] * np.einsum('bkz,k->bz', gL, e)), I

# finite-difference check of the gradient
x = rng.normal(size=(1, n)); e = np.array([0.7 + 0.2j, -0.4 + 0.9j, 0.3 - 0.5j]); d = rng.normal(size=n); h = 1e-6
a0, g0, _ = absI(x, e); ap, _, _ = absI(x + h * d, e); am, _, _ = absI(x - h * d, e)
P('gradient of |e.I| against central differences: rel. dev %.1e' % (abs((ap - am)[0] / (2 * h) - g0[0] @ d) / abs(g0[0] @ d)))

def sphere_opt(fobj, starts, maxiter=4000):
    """minimise fobj (value, grad; homogeneous of degree 0 after normalisation) on the unit sphere from each start."""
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

# ---------------- (2) normalisation: sup over the unit sphere of |I| / N, N = (phi.phi)^2/4 = 1/4 ----------------
P('\nNORMALISATION. sup over the unit sphere |phi| = 1 of |I| (raw contraction), and s = sup |I| / N with N = 1/4:')
sup = {}
for name, e in (('R^4', [1, 0, 0]), ('R^2L^2', [0, 1, 0]), ('R^4+L^4', [1, 0, 1])):
    e = np.array(e, complex)
    f = lambda Phi, e=e: (lambda a, g, I: (-a, -g))(*absI(Phi, e))
    res = sphere_opt(f, np.vstack([rstarts(40, 'R' if name == 'R^4' else 'RL'), rstarts(8, 'all')]))
    vals = np.array([-r[0] for r in res]); q = res[0][1]; info = orbit_info(w, q)
    sup[name] = vals[0]
    P('   %-8s sup|I| = %.6f  (N-normalised s = %.6f); %d of %d starts within 1e-6; maximiser: |R| %.3f |L| %.3f |P| %.3f, '
      'rankR %d rankL %d (of 8), stabiliser dim %d, Takagi R %s' % (name, vals[0], 4 * vals[0], int((vals > vals[0] * (1 - 1e-6)).sum()),
      len(vals), info['normR'], info['normL'], info['normP'], info['rankR'], info['rankL'], info['stab'],
      ' '.join('%.3f' % t for t in np.linalg.svd(C.tensor(q, 'R').reshape(8, 8), compute_uv=False))))
    P('            other local maxima reached: %s' % ' '.join('%.4f' % v for v in sorted(set(np.round(vals, 4)), reverse=True)[:8]))
    np.save(HERE / ('xv_maximiser_%s.npy' % name.replace('^', '').replace('+', '_')), q)
sR4 = 4 * sup['R^4']; s22 = 4 * sup['R^2L^2']
P('   R^4+L^4 sup equals R^4 sup: %s (so parity-tied R^4 + L^4 is normalised by the R^4 factor)' % (abs(sup['R^4+L^4'] / sup['R^4'] - 1) < 1e-5))
NRM = np.array([sR4, s22, sR4])          # Ihat_k = I_k / NRM_k

# ---------------- (1) V0 at x_D5 ----------------
cS = sol.sol(xD); fv = FastV2(w, cS)
P('\nNEUTRAL QUARTIC AT THE D5 FLAT POINT (x_D5; mu* = %.3e GeV), per unit field |phi| = 1 (N = 1/4 there):' % mustar)
P('   lambda_N-equivalent of the start: V0 = lambda_N/4 = 0.25 on every direction at Lambda_b.')
P('   %-16s %12s %12s %12s %12s   %s' % ('direction', 'V0(x_D5)', '|Ihat_R4+L4|', '|Ihat_R2L2|', 'V0(0.9x_D5)', 'label'))
fv9 = FastV2(w, sol.sol(0.9 * xD))
rows = {}
for name, s in u.sp.items():
    v = fv.val_grad(s[None, :])[0][0]; v9 = fv9.val_grad(s[None, :])[0][0]
    I = Ival_grad(s[None, :])[0][0] / NRM
    lab, sig, _ = u.label(s)
    rows[name] = dict(V0=float(v), V0_09=float(v9), Ia=float(abs(I[0] + I[2])), Ib=float(abs(I[1])), label=sig)
    P('   %-16s %12.5e %12.5e %12.5e %12.5e   %s' % (name, v, abs(I[0] + I[2]), abs(I[1]), v9, sig))
for nm in ('R4', 'R2L2'):
    q = np.load(HERE / ('xv_maximiser_%s.npy' % nm)); v = fv.val_grad(q[None, :])[0][0]; v9 = fv9.val_grad(q[None, :])[0][0]
    I = Ival_grad(q[None, :])[0][0] / NRM
    rows['max|I_%s|' % nm] = dict(V0=float(v), V0_09=float(v9), Ia=float(abs(I[0] + I[2])), Ib=float(abs(I[1])))
    P('   %-16s %12.5e %12.5e %12.5e %12.5e   %s' % ('max|I_%s|' % nm, v, abs(I[0] + I[2]), abs(I[1]), v9, u.label(q)[1]))
# global minimum of V0 at x_D5 and spherical Hessian floor (context)
lib = u.LibI @ cS
P('   library (20011 directions): min V0 = %.3e, median %.4f, max %.4f' % (lib.min(), np.median(lib), lib.max()))

# ---------------- (4) first-order running of e ----------------
def hess_from_grad(gfun, q):
    """exact Hessian (n x n) of a quartic from its cubic gradient: 4-point stencil."""
    h = 0.37; E = np.eye(n)
    gp = gfun(q[None, :] + h * E); gm = gfun(q[None, :] - h * E); gp2 = gfun(q[None, :] + 2 * h * E); gm2 = gfun(q[None, :] - 2 * h * E)
    return (8 * (gp - gm) - (gp2 - gm2)) / (12 * h)

pts = rstarts(6, 'RL') / math.sqrt(n)
def gI(k, part):
    def f(Phi):
        V, gR, gL = Ival_grad(Phi)
        c = 1.0 if part == 're' else -1j          # Re(I) or Im(I) = Re(-i I)
        return realgrad(c * gR[:, k], c * gL[:, k])
    return f
HI = np.array([[hess_from_grad(gI(k, 're'), q) + 1j * hess_from_grad(gI(k, 'im'), q) for k in range(3)] for q in pts])   # (pts,3,n,n)
Ipts = Ival_grad(pts)[0]                                                                                                # (pts,3)
P('\nFIRST-ORDER RUNNING. harmonicity: |trace Hess I_k| / |Hess I_k| = %.1e (X-charged quartics are traceless)' %
  (np.abs(np.einsum('pkii->pk', HI)).max() / np.abs(HI).max()))
def Amat(c):
    f = FastV2(w, c); A = np.zeros((3, 3), complex); res = 0.0
    HV = np.array([hess_from_grad(lambda Ph: f.val_grad(Ph)[1], q) for q in pts])
    G = np.einsum('pij,pkij->pk', HV, HI)                 # V0_ij I_k,ij at each point
    for k in range(3):
        sol_, *_ = np.linalg.lstsq(Ipts, G[:, k], rcond=None); A[:, k] = sol_
        res = max(res, np.abs(Ipts @ sol_ - G[:, k]).max() / max(np.abs(G[:, k]).max(), 1e-300))
    return A, res, HV
A_N, resN, HVN = Amat(b.cN)
P('   check at the O(128) point c = cN: A = V0_ij d_i d_j on (R^4, R^2L^2, L^4) = diag(%s), off-diagonal max %.1e, fit residual %.1e'
  % (', '.join('%.6f' % A_N[k, k].real for k in range(3)), np.abs(A_N - np.diag(np.diag(A_N))).max(), resN))
P('   expected 24 (record: transverse eigenvalue 24/272);  1/2 V_ij V_ij at |phi|=1 for cN: %.4f (expected 68 = 272/4 x phi^4)'
  % (0.5 * np.sum(HVN[0] ** 2) / (pts[0] @ pts[0]) ** 2))
Am = []; rmax = 0.0
for m in range(b.K):
    cm = np.zeros(b.K); cm[m] = 1.0
    A, r, _ = Amat(cm); Am.append(A); rmax = max(rmax, r if np.abs(A).max() > 1e-9 else 0.0)
Am = np.array(Am)
P('   A^(m) for the 37 basis couplings: max fit residual %.1e ; max |Im A| %.1e ; closure on span(R^4, R^2L^2, L^4) holds'
  % (rmax, np.abs(Am.imag).max()))
P('   linear-combination check at cN: |sum cN_m A^(m) - A(cN)| = %.1e' % np.abs(np.einsum('m,mkl->kl', b.cN, Am) - A_N).max())
su = b.up(fm, pat); tL = math.log(LB)
def gammaR(x):
    g, fam = w.unpack(su.sol(tL - x)); out = {}
    for gname in ('R', 'L'):
        y2 = sum(w.Y2[(gname, s)] * sum(cp[s] ** 2 for cp in fam) for s in ('f', 'y'))
        c2 = sum(w.C2[(gname, f)] * g[f] ** 2 for f in ('4', 'L', 'R'))
        out[gname] = y2 - 3.0 * c2
    return out
g0_ = gammaR(0.0); g1_ = gammaR(xD)
P('   gamma_R = gamma_L (parity): at Lambda_b %.5f / %.5f ; at mu* %.5f / %.5f   (16 pi^2 d ln e/dt contains 4 gamma)' %
  (g0_['R'], g0_['L'], g1_['R'], g1_['L']))
def rhs(x, y):
    e = y[:3] + 1j * y[3:]; A = np.einsum('m,mkl->kl', sol.sol(x), Am); gm = gammaR(x)
    D = np.diag([4 * gm['R'], 2 * gm['R'] + 2 * gm['L'], 4 * gm['L']])
    de = -(A + D) @ e / K16
    return np.concatenate([de.real, de.imag])
def run_e(e0, x1):
    s = solve_ivp(rhs, (0.0, x1), np.concatenate([np.real(e0), np.imag(e0)]).astype(float), method='LSODA', rtol=1e-9, atol=1e-13)
    return s.y[:3, -1] + 1j * s.y[3:, -1]
P('   transfer of the RAW coefficients (R^4, R^2L^2, L^4) from Lambda_b to x: columns = unit starts')
TR = {}
for frac in (0.9, 1.0):
    M = np.array([run_e(np.eye(3)[k], frac * xD) for k in range(3)]).T; TR[frac] = M
    P('   x = %.3f x_D5:\n%s' % (frac, '\n'.join('      ' + '  '.join('%+.5f%+.5fi' % (z.real, z.imag) for z in row) for row in M)))
# pieces: scalar-only and gauge/Yukawa-only growth of R^4
def rhs_parts(which):
    def f(x, y):
        A = np.einsum('m,mkl->kl', sol.sol(x), Am)[0, 0].real if which != 'gamma' else 0.0
        D = 4 * gammaR(x)['R'] if which != 'scalar' else 0.0
        return -(A + D) * y / K16
    return f
for which in ('scalar', 'gamma'):
    s = solve_ivp(rhs_parts(which), (0.0, xD), [1.0], method='LSODA', rtol=1e-9, atol=1e-13)
    P('   R^4 diagonal growth factor to x_D5 from the %s term alone: %.4f' % (which, s.y[0, -1]))

# ---------------- (3) rho_max ----------------
def make_rho(fvx, e):
    def f(Phi):
        a, ga, _ = absI(Phi, e); v, gv = fvx.val_grad(Phi)
        v = np.maximum(v, 1e-300); a = np.maximum(a, 1e-300)
        return -(np.log(a) - np.log(v)), -(ga / a[:, None] - gv / v[:, None])
    return f
P('\nTHRESHOLDS. delta V = Re(sum_k eps_k Ihat_k), Ihat normalised to sup|Ihat|/N = 1. rho = |e.Ihat| / V0 on the unit sphere.')
P('A direction lies below D5 (V = 0) once |eps| rho > 1. eps_crit = 1 / rho_max. Starts: 11 special + 60 random (all fields) +')
P('60 random in (R, L) + 40 random in R only + the two maximisers of |I|.')
extra = [np.load(HERE / 'xv_maximiser_R4.npy'), np.load(HERE / 'xv_maximiser_R2L2.npy'), np.load(HERE / 'xv_maximiser_R4_L4.npy')]
S = np.vstack([u.spS + 0.05 * rng.normal(size=u.spS.shape) / math.sqrt(n), rstarts(60, 'all'), rstarts(60, 'RL'), rstarts(40, 'R'), np.array(extra)])
results = {}
cases = [('R^4+L^4 (parity-tied)', np.array([1, 0, 1], complex)), ('R^2L^2', np.array([0, 1, 0], complex)),
         ('R^4 alone (no parity)', np.array([1, 0, 0], complex))]
for frac in (1.0, 0.9):
    fvx = fv if frac == 1.0 else fv9
    for cname, ehat in cases:
        for where in ('at mu (coefficient defined at this scale)', 'at Lambda_b (run to this scale at first order)'):
            if where.startswith('at mu'):
                e_raw = ehat / NRM
            else:
                e_raw = TR[frac] @ (ehat / NRM)
            res = sphere_opt(make_rho(fvx, e_raw), S)
            rho = np.exp(-np.array([r[0] for r in res])); q = res[0][1]
            lab, sig, info = u.label(q)
            v = fvx.val_grad(q[None, :])[0][0]; a = absI(q[None, :], e_raw)[0][0]
            key = '%s | %s | x=%.1f' % (cname, where[:12], frac)
            results[key] = dict(rho_max=float(rho[0]), eps_crit=float(1 / rho[0]), V0=float(v), absI=float(a), sig=sig,
                                normR=info['normR'], normL=info['normL'], normP=info['normP'], nconv=int((rho > rho[0] * (1 - 1e-4)).sum()),
                                q=[float(z) for z in q])
            P('  x = %.1f x_D5  %-22s eps %-13s rho_max = %8.4f  eps_crit = %.4e | at the maximiser V0 = %.4e, |e.Ihat| = %.4e,'
              % (frac, cname, where[:12], rho[0], 1 / rho[0], v, a))
            P('        |R| %.3f |L| %.3f |P| %.3f  sig %s ; %d of %d starts within 1e-4; next values %s' %
              (info['normR'], info['normL'], info['normP'], sig, results[key]['nconv'], len(rho), ' '.join('%.3f' % r for r in sorted(set(np.round(rho, 3)), reverse=True)[1:5])))
# direct confirmation at x_D5 for the parity-tied case: minimise V0 - |eps| |Ihat| at 0.8 and 1.25 eps_crit
P('\nDIRECT CONFIRMATION at x_D5 (minimum over the sphere of V0 - |eps| |e.Ihat|; 80 starts):')
for cname, ehat in cases[:2]:
    key = '%s | %s | x=1.0' % (cname, 'at mu (coeff')
    ec = results[key]['eps_crit']; e_raw = ehat / NRM
    for fac in (0.8, 1.25):
        def f(Phi, fac=fac, e_raw=e_raw, ec=ec):
            a, ga, _ = absI(Phi, e_raw); v, gv = fv.val_grad(Phi)
            return v - fac * ec * a, gv - fac * ec * ga
        res = sphere_opt(f, np.vstack([S[:40], S[-3:], np.array([results[key]['q']])]), maxiter=3000)
        P('   %-22s eps = %.2f eps_crit(mu*): min = %+.4e  (%s)' % (cname, fac, res[0][0], 'D5 lowest' if res[0][0] > -1e-9 else 'a direction below D5'))
json.dump(dict(xD=xD, mustar=mustar, sup=sup, rows=rows, results=results, TR={str(k): [[[z.real, z.imag] for z in r] for r in v] for k, v in TR.items()}),
          open(HERE / 'xv_engine_output.json', 'w'), indent=1)
P('\ndone in %.0f s' % (time.time() - t0))
