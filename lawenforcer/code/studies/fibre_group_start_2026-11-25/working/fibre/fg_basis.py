"""Test FG machinery: quartic bases (X-, PQ-, sextet-number-neutral) for the contents RLP, RLPS, RLPX, RLPSX; exact
Racah-Speiser counts; gauge invariance. Output: basis_<tag>.pkl. Usage: py -3.11 fg_basis.py"""
import sys, time, pickle, pathlib, hashlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.linalg import expm
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fg_fields as ff
from betacore import Basis

def check_inv(C, terms, npts=2, seed=5):
    B = Basis(C, terms, ff.EPS)
    rng = np.random.default_rng(seed); worst = 0.0
    for _ in range(npts):
        phi = rng.normal(size=C.n); v0 = B.val(phi)
        for A in range(C.t.shape[0]):
            v1 = B.val(expm(0.3 * C.t[A]) @ phi)
            worst = max(worst, np.abs(v1 - v0).max() / (np.abs(v0).max() + 1e-300))
    return worst

for tag in sys.argv[1:] or ['RLP', 'RLPX', 'RLPS', 'RLPSX']:
    t0 = time.time()
    names = list(tag)
    exp = ff.count(names)
    C = ff.Content(names)
    basis = ff.build_basis(C, names, verbose=False)
    fn = HERE / f'basis_{tag}.pkl'
    pickle.dump(basis, open(fn, 'wb'))
    print(f'{tag}: n = {C.n}, selected {len(basis)}, Racah-Speiser count {exp} -> {"OK" if len(basis) == exp else "MISMATCH"}'
          f'; sha256 {hashlib.sha256(fn.read_bytes()).hexdigest()[:16]}; {time.time() - t0:.0f} s', flush=True)
    print(f'   gauge invariance (worst relative change under exp(0.3 t_A)): {check_inv(C, basis):.2e}', flush=True)
    types = sorted(set(''.join(f + ('~' if cj else '') for f, cj in b[0]) for b in basis if any(f == 'X' for f, _ in b[0])))
    if types:
        nX = sum(1 for b in basis if any(f == 'X' for f, _ in b[0]))
        print(f'   {nX} terms involve the sextet; types {types}', flush=True)
