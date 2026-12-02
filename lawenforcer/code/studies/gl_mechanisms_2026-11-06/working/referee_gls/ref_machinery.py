"""Referee (GL-S), items 1 and 5 (machinery): with OWN content, coordinates, generators and fermion structures:
(a) the 83 (and 21) basis elements: linear independence (numerical rank on random points), gauge invariance under own
    generators (infinitesimal and finite), U(1)_X and U(1)_PQ neutrality (finite phase rotations), parity closure;
(b) Yukawa structures: gauge invariance; the colour-singlet (B-L) Sigma direction couples quarks / leptons with
    kq = 1/sqrt12, kl = -3/sqrt12 per unit s; Y2 and C2;
(c) own one-loop structure constants on own random points; comparison with GL-S's gls_fit_sigma.npz / _rlp.npz;
(d) gauge b's.
Writes ref_beta_sigma.pkl, ref_beta_rlp.pkl (own structure constants). Usage: python ref_machinery.py"""
import sys, time, json, pathlib
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.linalg import expm
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ref_lib as rl

t00 = time.time()
for with_sigma in (True, False):
    tag = 'sigma' if with_sigma else 'rlp'
    print(f'================ {tag} ================', flush=True)
    C = rl.Content(with_sigma=with_sigma)
    terms = rl.load_terms(rl.GLSDIR / ('basis_sigma_pq.pkl' if with_sigma else 'basis_rlp_pq.pkl'))
    inv = rl.Invariants(C, terms)
    K = inv.K
    rng = np.random.default_rng(42)
    X = rng.normal(size=(3 * K, C.n))
    V = inv.val_batch(X)
    sv = np.linalg.svd(V / np.linalg.norm(V, axis=0), compute_uv=False)
    print(f'K = {K}; singular values of the normalised value matrix on {3 * K} random points: max {sv[0]:.3e}, '
          f'min {sv[-1]:.3e}, ratio {sv[-1] / sv[0]:.2e}  -> numerical rank {int((sv > 1e-10 * sv[0]).sum())}')
    # gauge invariance (infinitesimal): grad . t_A phi = 0
    worst_inf = 0.0; worst_fin = 0.0
    for p in range(3):
        phi = rng.normal(size=C.n)
        G = inv.grad(phi)
        v0 = inv.val(phi)
        for A in range(C.t.shape[0]):
            d = G @ (C.t[A] @ phi)
            worst_inf = max(worst_inf, np.abs(d).max() / (np.abs(G).max() * np.linalg.norm(C.t[A] @ phi)))
            v1 = inv.val(expm(0.37 * C.t[A]) @ phi)
            worst_fin = max(worst_fin, np.abs(v1 - v0).max() / np.abs(v0).max())
    print(f'gauge invariance under own generators: infinitesimal {worst_inf:.1e}, finite (exp(0.37 t_A)) {worst_fin:.1e}')
    # PQ and X neutrality: finite phase rotations of the complex coordinates of each field
    def rotate(phi, charges, ang):
        out = phi.copy()
        for f, q in charges.items():
            if f not in C.nc:
                continue
            z = C.z(phi, f) * np.exp(1j * q * ang)
            seg = np.zeros(2 * C.nc[f]); seg[0::2] = np.sqrt(2) * z.real; seg[1::2] = np.sqrt(2) * z.imag
            out[C.sl(f)] = seg
        return out
    PQ = {'R': 0, 'L': 2, 'P': 1, 'S': 1}; XC = {'R': 1, 'L': 1, 'P': 0, 'S': 0}
    worst_pq = 0.0; worst_x = 0.0
    for p in range(3):
        phi = rng.normal(size=C.n); v0 = inv.val(phi)
        worst_pq = max(worst_pq, np.abs(inv.val(rotate(phi, PQ, 0.71)) - v0).max() / np.abs(v0).max())
        worst_x = max(worst_x, np.abs(inv.val(rotate(phi, XC, 0.53)) - v0).max() / np.abs(v0).max())
    print(f'U(1)_PQ neutrality {worst_pq:.1e}; U(1)_X neutrality {worst_x:.1e}')
    # parity closure: Delta_R <-> Delta_L, Phi -> Phi^dag, Sigma[i,j,al,a] -> conj Sigma[j,i,a,al]
    def parity(phi):
        parts = {'R': C.tensor(phi, 'L'), 'L': C.tensor(phi, 'R'), 'P': C.tensor(phi, 'P').conj().T}
        if with_sigma:
            parts['S'] = np.einsum('jiba->ijab', C.tensor(phi, 'S').conj())
        return C.assemble(parts)
    Xp = np.array([parity(x) for x in X])
    Vp = inv.val_batch(Xp)
    Pm, *_ = np.linalg.lstsq(V, Vp, rcond=None)
    print(f'parity closure: residual {np.linalg.norm(V @ Pm - Vp) / np.linalg.norm(Vp):.1e}; |P^2 - 1| {np.abs(Pm @ Pm - np.eye(K)).max():.1e}')
    # fermion structures
    fe = rl.Fermions(C)
    print('Yukawa gauge invariance (relative):', {k: f'{v:.1e}' for k, v in fe.gauge_check().items()})
    if with_sigma:
        # colour-singlet B-L direction of Sigma: Sigma = diag(1,1,1,-3)/sqrt12 (x) E, E[al,a] unit
        Sg = np.einsum('ij,ab->ijab', np.diag([1, 1, 1, -3]) / np.sqrt(12), np.array([[1, 0], [0, 0]]))
        phiS = C.assemble({'S': Sg})
        Ms = fe.M('s', phiS)
        D = Ms[8:, :8]   # rows psi_L (i,al), cols psi^c (j,a)
        q = D[2 * 0 + 0, 2 * 0 + 0]; l = D[2 * 3 + 0, 2 * 3 + 0]
        print(f'Sigma colour-singlet (unit-norm field) Dirac entries per unit s: quark {q.real:+.6f}, lepton {l.real:+.6f}; '
              f'1/sqrt12 = {1 / np.sqrt(12):.6f}, -3/sqrt12 = {-3 / np.sqrt(12):.6f}; norm of the field tensor {np.linalg.norm(Sg):.6f}')
    t0 = time.time()
    B = rl.Beta(C, inv, fe).fit(npts=2 * K + 30, seed=2468, verbose=True)
    print(f'own structure-constant fit in {time.time() - t0:.0f} s; worst residual {max(B.res.values()):.1e}')
    print('Y2:', {f'{k[0]}|{k[1]}': round(v, 10) for k, v in B.Y2.items()})
    print('C2:', {f'{k[0]}|{k[1]}': round(v, 10) for k, v in B.C2.items()})
    print('gauge b:', {k: round(v, 10) for k, v in rl.gauge_b(C).items()})
    import pickle
    pickle.dump(dict(seed=2024, K=K, Gm=B.Gm, Tm=B.Tm, Fm=B.Fm, Y2=B.Y2, C2=B.C2, res=B.res),
                open(pathlib.Path(__file__).resolve().parent / f'ref_beta_{tag}.pkl', 'wb'))
    # comparison with GL-S's fitted structure constants (their npz, read-only)
    d = np.load(rl.GLSDIR / f'gls_fit_{tag}.npz', allow_pickle=True)
    meta = json.load(open(rl.GLSDIR / f'gls_fit_{tag}_meta.json'))
    dG = np.abs(d['Gm'] - B.Gm).max() / np.abs(B.Gm).max()
    Tm_g = {(k[0], k[1]): v for k, v in zip(d['Tkeys'], d['Tvals'])}
    dT = max(np.abs(Tm_g[k] - B.Tm[k]).max() / max(np.abs(B.Tm[k]).max(), 1e-300) for k in B.Tm)
    Fm_g = {tuple(k): v for k, v in zip(d['Fkeys'], d['Fvals'])}
    keysF = set(Fm_g) | set(B.Fm)
    dF = max(np.abs(Fm_g.get(k, 0) - B.Fm.get(k, 0)).max() / max(np.abs(B.Fm.get(k, Fm_g.get(k))).max(), 1e-300) for k in keysF)
    Y2g = {tuple(k.split('|')): v for k, v in meta['Y2'].items()}; C2g = {tuple(k.split('|')): v for k, v in meta['C2'].items()}
    dY = max(abs(Y2g[k] - B.Y2[k]) for k in B.Y2); dC = max(abs(C2g[k] - B.C2[k]) for k in B.C2)
    # norm expansion
    Vn = inv.val_batch(X)
    cN, *_ = np.linalg.lstsq(Vn, np.array([(x @ x) ** 2 / 4 for x in X]), rcond=None)
    dN = np.abs(cN - d['cN']).max() / np.abs(cN).max()
    print(f'GL-S vs own (relative max differences): Gm {dG:.1e}; T {dT:.1e}; F {dF:.1e} (keys GL-S {len(Fm_g)}, own {len(B.Fm)}); '
          f'Y2 {dY:.1e}; C2 {dC:.1e}; N expansion {dN:.1e}')
    # GL-S's parity matrix orientation: their gls_fit printout checks Pm @ cN; the invariance of N means Pm^T cN = cN
    Pg = d['Pm']
    print(f"GL-S parity matrix on N: |Pm cN - cN| = {np.abs(Pg @ d['cN'] - d['cN']).max():.2e} (their printed check), "
          f"|Pm^T cN - cN| = {np.abs(Pg.T @ d['cN'] - d['cN']).max():.2e} (the correct orientation)")
print(f'total {time.time() - t00:.0f} s')
