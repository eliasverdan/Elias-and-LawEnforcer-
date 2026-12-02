"""GL-S machinery (pre-freeze): enumerate the X- and PQ-neutral PS-invariant real quartic basis of
(Delta_R, Delta_L, Phi, Sigma) and of (Delta_R, Delta_L, Phi) (control), check the counts against the exact
Racah-Speiser numbers (gls_count.py: 83 and 21), gauge invariance, and the Yukawa gauge invariance; save the bases and
their sha256. Usage: python gls_basis.py"""
import sys, time, pickle, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.linalg import expm
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gls_model as gm

def check_inv(C, terms, npts=3, seed=5):
    B = gm.Basis(C, terms, gm.EPS)
    rng = np.random.default_rng(seed); worst = 0.0
    for _ in range(npts):
        phi = rng.normal(size=C.n); v0 = B.val(phi)
        for A in range(C.t.shape[0]):
            v1 = B.val(expm(0.3 * C.t[A]) @ phi)
            worst = max(worst, np.abs(v1 - v0).max() / (np.abs(v0).max() + 1e-300))
    return worst

for with_sigma, fn, expect in ((False, gm.BASIS_FILE_NOSIG, 21), (True, gm.BASIS_FILE, 83)):
    t0 = time.time()
    C = gm.Content(with_sigma=with_sigma)
    fields = ['R', 'L', 'P'] + (['S'] if with_sigma else [])
    basis = gm.build_basis_pq(C, fields)
    print(f'with_sigma={with_sigma}: {len(basis)} invariants (Racah-Speiser count {expect}) in {time.time() - t0:.0f} s', flush=True)
    assert len(basis) == expect, 'count mismatch'
    pickle.dump(basis, open(fn, 'wb'))
    print(f'  saved {fn.name}, sha256 {gm.sha256(fn)}', flush=True)
    print(f'  gauge invariance (worst relative change under exp(0.3 t_A)): {check_inv(C, basis):.2e}', flush=True)
    print(f'  PQ charges of the selected slot types: {sorted(set(gm.pq_charge(b[0]) for b in basis))}', flush=True)
M = gm.build(with_sigma=True)
print('Yukawa gauge invariance (relative residual per structure):', {k: f'{v:.1e}' for k, v in gm.yukawa_gauge_check(M).items()})
