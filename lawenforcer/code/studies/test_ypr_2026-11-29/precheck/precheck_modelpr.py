_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys; sys.path.insert(0, str(_REPO / "code/scripts"))
import ty_common as T
Base = T.Model
import typr_common as P
import numpy as np
print('K-PR', P.kpr_hermiticity()['ok'])
# consistency: positive H, masked comps zero -> ModelPR == Test Y Model(real_vev=True)
rng = np.random.default_rng(1); data = T.data_at(T.MR)
mp = P.ModelPR('V2'); mb = Base('V2', real_vev=True)
xs = [P.start_random_pr(mp, rng) for _ in range(50)]
mx = 0.0
for x in xs:
    xb = x.copy(); h = np.abs(P.h_of_x(x[0:3])); xb[0:3] = np.log(h); xb[mp.mask] = 0.0
    xp = x.copy(); xp[0:3] = P.x_of_h(h)
    a = mp.matrices(xp); b = mb.matrices(xb)
    for k in ('Mu','Md','Me','MD','mlight'):
        mx = max(mx, float(np.max(np.abs(a[k]-b[k]))/max(np.max(np.abs(b[k])),1e-300)))
print('consistency with Test Y Model (positive H): max rel diff %.2e' % mx)
# finite observables from both generators, sign variety
bad = 0; signs = set()
for i in range(400):
    x = P.start_informed_pr(mp, data, rng) if i % 2 else P.start_random_pr(mp, rng)
    o, e = mp.observables(x[None, :])
    bad += int(not np.all(np.isfinite(o)))
    signs.add(tuple(np.sign(P.h_of_x(x[0:3])).astype(int)))
    if i % 2 == 1:
        mm = e['mm']; d = mm['Md'][0]
        assert np.allclose(d, d.conj().T, atol=1e-14*np.abs(d).max())
print('non-finite rows %d of 400 ; H sign patterns seen %d' % (bad, len(signs)))
# informed start quality: d and e spectra roughly reproduced (G scaled down, so approximate)
r = []
for _ in range(200):
    x = P.start_informed_pr(mp, data, rng); o, e = mp.observables(x[None, :])
    r.append(np.log10(o[0, 3:9] / data['vals'][3:9]))
print('informed start: median |log10 ratio| d,s,b,e,mu,tau =', np.round(np.median(np.abs(r), axis=0), 2))
