"""Referee check C7, input (ii): which Phi column is up-type, where the column split comes from, its sign and size.
(a) Own Hessians at the unit D5 point, in the Phi block, of the gauge functional 3/2 tr M_V^4 and of the fermion
    functional tr (M_F M_F^dag)^2 (finite differences of the referee's own M_V, M_F): the gauge block must be
    proportional to the identity; the fermion block must act on column 0 only.
(b) Leading-order split from the box, integrated along the referee's own up-run:
        split(LL) = (2/16pi^2) int_{t_R}^{t_b} f_3(t)^2 y(t)^2 dt   (per unit real field; up minus down),
    compared with the grid records (P2 Phi block at D5_R) at lambda_N = 0 (Class A) and at the other lambda_N.
(c) Which fermion pairs with nu^c through column 0: printed from the Dirac mass matrix at Phi = diag(1, 0)."""
import sys, json, glob, math, pathlib
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_rg_gw as R
C = R.C; nD5 = R.nD5
K16 = 16 * math.pi**2
offP = C.off['P']; up = [0, 2, 4, 6]; dn = [1, 3, 5, 7]
def block_hess(fun, h=1e-3):
    H = np.zeros((8, 8))
    E = np.eye(C.n)
    base = nD5
    for i in range(8):
        for j in range(i, 8):
            ei = h * E[offP + i]; ej = h * E[offP + j]
            v = (fun(base + ei + ej) - fun(base + ei - ej) - fun(base - ei + ej) + fun(base - ei - ej)) / (4 * h * h)
            H[i, j] = H[j, i] = v
    return H
g = R.G0
Hg = block_hess(lambda p: 1.5 * np.sum(R.MV2(p, g)**2))
f3, y3 = 0.5681, R.Y3
def ferm(p):
    M = R.MF(p, f3, y3); A = M @ M.conj().T; return np.trace(A @ A).real
Hf = block_hess(ferm)
print('(a) gauge-functional Hessian in the Phi block at unit D5 (g at m_R): eigenvalues', np.round(np.linalg.eigvalsh(Hg), 10),
      '; deviation from a multiple of 1:', f'{np.abs(Hg - np.trace(Hg) / 8 * np.eye(8)).max():.1e}',
      '; expected 3 gR^4 =', round(3 * g['R']**4, 10))
print('    fermion-functional Hessian (f3 = 0.5681, y = 0.45848): up block eigs', np.round(np.linalg.eigvalsh(Hf[np.ix_(up, up)]), 10),
      ' down block eigs', np.round(np.linalg.eigvalsh(Hf[np.ix_(dn, dn)]), 10), ' up-down max', f'{np.abs(Hf[np.ix_(up, dn)]).max():.1e}',
      '; expected up = 2 f^2 y^2 =', round(2 * f3**2 * y3**2, 10))
# (c) Dirac partner of nu^c
Pup = C.assemble({'P': np.array([[1, 0], [0, 0]], complex)})
M = R.MF(Pup, 0.0, 1.0)
nz = np.argwhere(np.abs(M) > 1e-12)
lab = lambda k: (f"psi_L(colour {k // 2}, al {k % 2})" if k < 8 else f"psi^c(colour {(k - 8) // 2}, a {(k - 8) % 2})")
pairs = sorted({tuple(sorted((a, b))) for a, b in nz})
print('(c) Dirac pairs with Phi = diag(1,0) (column 0 only):', [(lab(a), lab(b)) for a, b in pairs])
print('    nu^c = psi^c(colour 3, a 0) is the slot of the D5 Majorana mass (H_R = e_6 e_6^T, e_6 = (colour 3, a 0)).')
# (b) integrated box along own up-run
recs = []
for fn in sorted(glob.glob(str(R.W1DIR / 'w1_scan_out' / '*.jsonl'))):
    for l in open(fn, encoding='utf-8'):
        recs.append(json.loads(l))
def split_of(r):
    Bk = np.array(r['P2']['Phi_block'])
    return np.linalg.eigvalsh(Bk[np.ix_(up, up)]).mean() - np.linalg.eigvalsh(Bk[np.ix_(dn, dn)]).mean()
print('(b) split up - down: grid record vs own leading-order integral (2/16pi^2) int f3^2 y^2 dt')
for fm in (1e-5, 1e-3, 0.03, 0.3, 0.5681):
  for pat in ('S', 'D'):
    mult = R.PATS[pat]
    v0 = np.array([R.G0['4'], R.G0['L'], R.G0['R'], fm * mult[0], fm * mult[1], fm * mult[2], R.Y3])
    ts, ys = R.rk4(lambda t, v: R.beta_up(v), v0, math.log(R.MR), math.log(2.435e18), 6000)
    for Lb in (1e16, 2.435e18):
        sel = ts <= math.log(Lb) + 1e-12
        integrand = ys[sel, 5]**2 * ys[sel, 6]**2
        tt = ts[sel]
        I = np.trapezoid(integrand, tt) + (math.log(Lb) - tt[-1]) * integrand[-1]
        ll = 2 * I / K16
        for lN in (0.0, 0.01, 1.0):
            if True:
                rr = [r for r in recs if r['Lb'] == Lb and r['lambdaN'] == lN and r['fmax'] == fm and r['pattern'] == pat and 'Phi_block' in r['P2']]
                if rr:
                    s = split_of(rr[0])
                    print(f'    f_max {fm:<7} {pat} Lb {Lb:.3e} lambda_N {lN:<5}: grid {s:+.4e}   own LL {ll:+.4e}   ratio {s / ll:.4f}')
