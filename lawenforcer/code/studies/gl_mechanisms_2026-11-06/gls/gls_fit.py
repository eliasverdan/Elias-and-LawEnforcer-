"""GL-S machinery (pre-freeze): fit the one-loop beta-functional structure constants of the GL-S model onto its
PQ-neutral basis (W1's betacore.Model.fit, unchanged), with the Yukawa structures f, y and (with Sigma) s.
Also: the parity matrix on the basis, the expansions of the norms N (with and without Sigma), and a direct check of
the fitted beta functional against 1/2 tr V''^2 + 3/2 tr M_V^4 - sum tr (M_F M_F^dag)^2 + sum gamma_X phi_X.grad_X V
at random coefficients, couplings and field points.
Usage: python gls_fit.py sigma|rlp   -> gls_fit_<tag>.npz, gls_fit_<tag>_meta.json"""
import sys, time, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gls_model as gm

tag = sys.argv[1]
with_sigma = tag == 'sigma'
t0 = time.time()
M = gm.build(with_sigma=with_sigma)
C = M.C
K = M.B.K
M.fit(npts=2 * K + 16, seed=101)
print(f'fit done in {time.time() - t0:.0f} s; worst residual {max(M.res.values()):.2e}', flush=True)
print('residuals:', {k: f'{v:.1e}' for k, v in M.res.items()}, flush=True)
# parity matrix and norm expansions
rng = np.random.default_rng(7)
pts = [rng.normal(size=C.n) for _ in range(2 * K + 16)]
V = np.array([M.B.val(p) for p in pts]); VP = np.array([M.B.val(C.parity(p)) for p in pts])
Pm, *_ = np.linalg.lstsq(V, VP, rcond=None); Pm = Pm.T
pres = np.linalg.norm(V @ Pm.T - VP) / np.linalg.norm(VP)
print(f'parity fit residual {pres:.1e}; |P^2 - 1| {np.abs(Pm @ Pm - np.eye(K)).max():.1e}', flush=True)
mask_rlp = np.zeros(C.n, bool)
for nm in ('R', 'L', 'P'):
    mask_rlp[C.off[nm]:C.off[nm] + 2 * C.nc[nm]] = True
def expand(fn):
    c, *_ = np.linalg.lstsq(V, np.array([fn(p) for p in pts]), rcond=None)
    r = np.linalg.norm(V @ c - np.array([fn(p) for p in pts])) / np.linalg.norm([fn(p) for p in pts])
    return c, r
cN, rN = expand(lambda p: (p @ p)**2 / 4.0)
cNr, rNr = expand(lambda p: (p[mask_rlp] @ p[mask_rlp])**2 / 4.0)
print(f'norm expansions: N residual {rN:.1e}, N_RLP residual {rNr:.1e}; N parity-even: {np.abs(Pm @ cN - cN).max():.1e}', flush=True)
names = list(M.ys)
np.savez(HERE / f'gls_fit_{tag}.npz', Gm=M.Gm, Tkeys=np.array([f'{a}{b}' for (a, b) in M.Tm]), Tvals=np.array(list(M.Tm.values())),
         Fkeys=np.array([''.join(k) for k in M.Fm]), Fvals=np.array(list(M.Fm.values())), Pm=Pm, deg=M.B.deg,
         groups=np.array(M.B.groups), cN=cN, cN_RLP=cNr)
json.dump({'Y2': {f'{g}|{s}': v for (g, s), v in M.Y2.items()}, 'C2': {f'{g}|{f}': v for (g, f), v in M.C2.items()},
           'res': M.res, 'K': K, 'structures': names, 'parity_res': pres, 'basis_sha256': gm.sha256(gm.BASIS_FILE if with_sigma else gm.BASIS_FILE_NOSIG)},
          open(HERE / f'gls_fit_{tag}_meta.json', 'w'), indent=1)
print('Y2:', {k: round(float(v), 12) for k, v in M.Y2.items()}); print('C2:', {k: round(float(v), 12) for k, v in M.C2.items()})

# ---- direct check of the beta functional at random points (machinery, not physics) ----
def direct_beta(c, g, fam, phi):
    H = np.tensordot(c, M.B.hess(phi), axes=1)
    out = 0.5 * np.sum(H * H)
    MV = C.mass2(phi, {0: g['4'], 1: g['L'], 2: g['R']})
    out += 1.5 * np.sum(MV * MV)
    for cp in fam:
        MF = sum(cp[s] * M.ys[s](phi) for s in names)
        A = MF @ MF.conj().T
        out -= np.real(np.trace(A @ A))
    grad = c @ M.B.grad(phi)
    for i, gname in enumerate(M.B.groups):
        sl = M.gs[gname]
        y2 = sum(M.Y2[(gname, s)] * sum(cp[s]**2 for cp in fam) for s in names)
        c2 = sum(M.C2[(gname, f)] * g[f]**2 for f in ('4', 'L', 'R'))
        out += (y2 - 3 * c2) * (phi[sl] @ grad[sl])
    return out
rs = np.random.default_rng(99)
worst = 0.0
for trial in range(3):
    c = rs.normal(size=K)
    g = {'4': 0.6, 'L': 0.5, 'R': 0.55}
    fam = [{s: rs.normal() * 0.3 for s in names} for _ in range(3)]
    ysum4 = {}
    for key in M.Fm:
        ysum4[key] = sum(np.prod([cp[s] for s in key]) for cp in fam)
    ysum2 = {s: sum(cp[s]**2 for cp in fam) for s in names}
    bc = M.beta_c(c, g, ysum4, ysum2)
    for _ in range(2):
        phi = rs.normal(size=C.n)
        a = bc @ M.B.val(phi); b = direct_beta(c, g, fam, phi)
        worst = max(worst, abs(a - b) / abs(b))
print(f'direct beta-functional check (6 random points, random c, g, Yukawas): worst relative difference {worst:.2e}')
print(f'total {time.time() - t0:.0f} s')
