"""Referee check A: F1 cone beta, independent evaluation.
Imports only the field/generator construction (fg_fields.Content) and the Yukawa structures (fg_model) and the
engine's run-up (for the Yukawas at Lambda_b); the gauge couplings at Lambda_b are recomputed here with my own b's.
beta(n) = dV4/dln mu along a unit real direction n on the tree-flat cone, computed from
16 pi^2 beta = 1/2 tr V''^2 + 3/2 tr M_V^4 - sum_fam tr (M M^dag)^2 + gamma terms (zero: grad V = 0 on the cone),
with V'' from MY OWN finite-difference Hessian of V = lam Q2^2 + lam |P|^4 (Q2 = |R|^2+|L|^2+|X|^2-|S|^2, |.|^2 = sum|z|^2).
Also: a rigorous lower bound on the gauge box over the cone (Cauchy-Schwarz: tr M^4 >= (tr M^2)^2 / rank) and an
upper bound on the fermion term (tr (MM^+)^2 <= (tr MM^+)^2), so beta > 0 on the WHOLE cone follows without search.
"""
import sys, math, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
FIB = pathlib.Path(__file__).resolve().parents[1] / 'fibre'
sys.path.insert(0, str(FIB))
import fg_rg as R          # only for run_up (Yukawas) and Content / Yukawa structures
PI = math.pi; K16 = 16 * PI * PI

fo = R.FG('RLPSX', load_fit=False); C = fo.C
mR_, mL_, mX_, mS_, mP_ = (C.mask(k) for k in 'RLXSP')
mplus = mR_ | mL_ | mX_
eta = np.zeros(C.n); eta[mplus] = 1; eta[mS_] = -1

def V(x, lam):
    Q2 = 0.5 * np.sum(eta * x * x)              # |X|^2 = half sum of squares
    P2 = 0.5 * np.sum(x[mP_] ** 2)
    return lam * Q2 ** 2 + lam * P2 ** 2

def hess_fd(x, lam, h=1e-4):
    n = len(x); H = np.zeros((n, n)); E = np.eye(n)
    # V is a quartic polynomial: central 2nd differences are exact up to O(h^2) * 4th derivative (constant) -> use
    # the exact identity for quartics: d2 f = [f(x+h ei+h ej) - f(x+h ei-h ej) - f(x-h ei+h ej) + f(x-h ei-h ej)]/4h^2 - O(h^2)
    # Do it only on the support of x plus a few others is too clever; brute force on the full 392 is 154k evals: fine.
    f0 = V(x, lam)
    fp = np.array([V(x + h * E[i], lam) for i in range(n)]); fm = np.array([V(x - h * E[i], lam) for i in range(n)])
    for i in range(n):
        H[i, i] = (fp[i] - 2 * f0 + fm[i]) / h ** 2
    # off-diagonal: V = lam/4 (x.eta.x)^2 + lam/4 (x_P.x_P)^2 -> mixed partials only within supports; use polarisation
    sup = np.where((np.abs(x) > 0) | mP_)[0]
    for a, i in enumerate(sup):
        xp = x + h * E[i]; xm = x - h * E[i]
        for j in sup[a + 1:]:
            H[i, j] = H[j, i] = (V(xp + h * E[j], lam) - V(xp - h * E[j], lam) - V(xm + h * E[j], lam)
                                 + V(xm - h * E[j], lam)) / (4 * h ** 2)
    return H

def gauge_couplings(Lb):
    """my own one-loop gauge running m_R -> Lb with b from hand counting (content R, L, P, S, X + 3 families)."""
    # b = 11/3 C_A - 2/3 sum_Weyl T - 1/3 sum_complex-scalar T
    # SU(4): fermions 3 x [(4,2,1)+(4b,1,2)] -> sum T = 3*4*1/2 = 6 ; scalars: R 3*T(10)=9, L 9, S 4*T(15)=16, X T(6)=1
    b4 = 11 / 3 * 4 - 2 / 3 * 6 - 1 / 3 * (9 + 9 + 16 + 1)
    # SU(2)_L: fermions 3 x 4 doublets -> 6; scalars: L 10*T(3)=20, P 2*1/2=1, S 15*2*1/2=15
    b2 = 11 / 3 * 2 - 2 / 3 * 6 - 1 / 3 * (20 + 1 + 15)
    G0 = R.G0; t = math.log(Lb / R.MR)
    g = {}
    for f, b in (('4', b4), ('L', b2), ('R', b2)):
        inv = 1 / G0[f] ** 2 + 2 * b * t / K16    # d g/dt = -b g^3/16pi^2 -> 1/g^2 grows by 2 b t/16pi^2
        g[f] = 1 / math.sqrt(inv)
    return g, dict(b4=b4, b2=b2)

def beta_dir(n, lam, g, fam, H=None):
    if H is None:
        H = hess_fd(n, lam)
    s = 0.5 * np.trace(H @ H)
    gv = np.array([g[{0: '4', 1: 'L', 2: 'R'}[f]] for f in C.factor])
    U = (C.t @ n) * gv[:, None]                    # rows g_A t_A n
    M2 = U @ U.T
    v = 1.5 * np.trace(M2 @ M2)
    fer = 0.0
    for cp in fam:
        MF = sum(cp[k] * fo.M.ys[k](n) for k in fo.ysn)
        A = MF @ MF.conj().T; fer += np.real(np.trace(A @ A))
    return (s + v - fer) / K16, dict(scal=s / K16, gauge=v / K16, ferm=fer / K16, grad=np.linalg.norm(lam * 0.5 * np.sum(eta * n * n) * eta * n))

def cone(p_parts, q_parts):
    """cone point from tensor parts: plus-block parts dict, minus (Sigma) parts dict, each normalised to real norm 1/sqrt2."""
    a = C.assemble(p_parts); b = C.assemble(q_parts)
    return a / np.linalg.norm(a) / math.sqrt(2) + b / np.linalg.norm(b) / math.sqrt(2)

if __name__ == '__main__':
    import fg_fields as ff
    lam_list = (1.0, 0.1)
    Lb = 1e16
    gmy, bs = gauge_couplings(Lb)
    print('my b:', bs, 'engine b:', fo.b)
    F05 = R.gr.fit_F(0.5)
    fam0 = [{'f': 0.5681, 'y': F05['y'] if i == 2 else 0.0, 's': F05['s'] if i == 2 else 0.0} for i in range(3)]
    su = fo.run_up(R.G0, fam0, Lb)
    geng, fam = fo.unpack(su.sol(math.log(Lb)))
    print('g at Lb mine', gmy, ' engine', geng)
    print('fam3 at Lb', fam[2], 'fam1', fam[0])
    g = gmy
    sp = fo.sp; D5R = sp['D5_R']; D5L = sp['D5_L']
    xs = R.sextet_dirs(C); ss = R.sigma_dirs(C)
    def unit_part(v, m):
        w = np.where(m, v, 0.0); return w / np.linalg.norm(w)
    dirs = {}
    for a_name, a in (('D5_R', D5R), ('D5_L', D5L), ('X_cl', xs['X_cl']), ('X_cc', xs['X_cc']), ('X_symp', xs['X_symp'])):
        for b_name, b in ss.items():
            dirs[f'{a_name}(+){b_name}'] = (unit_part(a, mplus) + unit_part(b, mS_)) / math.sqrt(2)
    # D5 + sextet mixture in the plus block (+) Sigma
    for th in (0.3, 0.7):
        pv = math.cos(th) * unit_part(D5R, mplus) + math.sin(th) * unit_part(xs['X_symp'], mplus)
        dirs[f'cos{th}D5R+sinX_symp(+)Sig_LQ1'] = (pv / np.linalg.norm(pv) + unit_part(ss['Sig_LQ1'], mS_)) / math.sqrt(2)
    rng = np.random.default_rng(2026)
    for k in range(6):
        p = rng.normal(size=C.n) * mplus; q = rng.normal(size=C.n) * mS_
        dirs[f'random{k}'] = p / np.linalg.norm(p) / math.sqrt(2) + q / np.linalg.norm(q) / math.sqrt(2)
    # Saved engine directions (argmax, argmin, deepest)
    sv = np.load(FIB / 'cone_dir_1.0_D0.5681_F.npy')
    for nm, v in zip(('eng_argmax', 'eng_argmin', 'eng_deepest'), sv):
        dirs[nm] = v
    for lam in lam_list:
        print(f'\n=== lam {lam}, Lb 1e16, D 0.5681, F(0.5), my g ===')
        res = []
        for nm, n in dirs.items():
            Q2 = 0.5 * np.sum(eta * n * n); assert abs(Q2) < 1e-12 and abs(n @ n - 1) < 1e-12, (nm, Q2, n @ n)
            H = hess_fd(n, lam)
            # check V'' = 2 lam (eta n)(eta n)^T on the cone
            Hth = 2 * lam * np.outer(eta * n, eta * n)
            b, parts = beta_dir(n, lam, g, fam, H)
            res.append((nm, b, parts, np.abs(H - Hth).max()))
            print(f'{nm:32s} beta {b:+.5e}  scal {parts["scal"]:.4e} gauge {parts["gauge"]:.4e} ferm {parts["ferm"]:.3e}  |gradV| {parts["grad"]:.1e}  |V\'\'-2lam(en)(en)^T| {res[-1][3]:.1e}')
        # engine-g comparison on the saved argmax
        b_e, _ = beta_dir(dirs['eng_argmax'], lam, geng, fam)
        print(f'eng_argmax with engine g: {b_e:+.6e}')
        # rigorous bounds over the WHOLE cone
        gv = np.array([g[{0: '4', 1: 'L', 2: 'R'}[f]] for f in C.factor])
        cas = {}
        for k, m in (('R', mR_), ('L', mL_), ('X', mX_), ('S', mS_)):
            idx = np.where(m)[0]
            T = C.t[:, :, idx][:, idx, :] if False else C.t[:, idx][:, :, idx]
            cas[k] = -np.einsum('Aab,Abc,A->ac', T, T, gv ** 2)   # sum_A g_A^2 (-t_A^2) on the block
            ev = np.linalg.eigvalsh(cas[k]); cas[k] = (ev.min(), ev.max())
        # tr M_V^2 = n^T (sum g^2 (-t^2)) n >= 1/2 min_plus + 1/2 min_S   (|n_plus|^2 = |n_S|^2 = 1/2)
        trM2_min = 0.5 * min(cas['R'][0], cas['L'][0], cas['X'][0]) + 0.5 * cas['S'][0]
        gauge_lb = 1.5 * trM2_min ** 2 / 21 / K16
        # fermion upper bound: per family tr(MM^+)^2 <= (|M|_F^2)^2, |M|_F^2 = n^T Q n with Q from the Yukawa structures
        ferm_ub = 0.0
        for cp in fam:
            Y = sum(cp[k] * fo.M.Ya[k] for k in fo.ysn)      # (n,16,16)
            Qm = np.real(np.einsum('aij,bij->ab', Y, Y.conj()))
            # restrict to the cone support (Phi = 0): max over n with |n|=1 of n^T Q n
            sup = ~mP_
            ferm_ub += np.linalg.eigvalsh(Qm[np.ix_(sup, sup)]).max() ** 2
        ferm_ub /= K16
        print(f'block Casimir ranges (sum g^2 C2): { {k: tuple(round(x, 4) for x in v) for k, v in cas.items()} }')
        print(f'RIGOROUS over the whole cone: scalar = {2 * lam**2 / K16:.4e}, gauge >= {gauge_lb:.4e}, fermion <= {ferm_ub:.4e}'
              f'  => beta >= {2 * lam**2 / K16 + gauge_lb - ferm_ub:+.4e}')
