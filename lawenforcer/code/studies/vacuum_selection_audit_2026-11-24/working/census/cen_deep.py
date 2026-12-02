"""cen_deep.py -- deeper search for counterexamples in the cases whose status is NUMERICAL (hw wins in the plain multistart).

Structured seeds (the plain random multistart can miss maxima with small basins, e.g. SO(10) 210' whose real SO(9)-invariant
direction beats the highest weight but was not found from 12 random complex starts):
  sparse   random combinations of 2..12 weight vectors
  extremal random combinations of weight vectors in the Weyl orbit of lambda
  string   random combinations of weight vectors on a line lambda - t*alpha through lambda (alpha a positive root)
  real     (real representations) random real vectors and sparse real vectors
  alt      alternating maximisation H -> top eigenvector of sum_ab M_ab(H) T_a T_b, then L-BFGS polish
The result is written into the case's JSON file under the key 'deep'.
"""
import glob, json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cen_lie import group, build_rep
from cen_core import Engine, spectrum_string, stabiliser, real_structure
from cen_case import fconst
from cen_extra import alt_max

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cen_results')


def deep(r, rng):
    typ, n, lam = r['typ'], r['n'], tuple(r['lam'])
    rs = group(typ, n)
    rep = build_rep(rs, lam)
    eng = Engine(rep['Ts'])
    d = eng.d
    Fh = eng.F(rep['hw'])
    wv = rep['wvec'].astype(float)
    G = np.array([[float(x) for x in row] for row in rs.G])
    norms = np.einsum('ij,jk,ik->i', wv, G, wv)
    ext = np.nonzero(np.abs(norms - norms[0]) < 1e-9)[0]
    budget = 150 if d <= 60 else (80 if d <= 130 else (40 if d <= 260 else 16))
    seeds, kinds = [], []

    def cvec(idx):
        H = np.zeros(d, complex)
        H[idx] = rng.normal(size=len(idx)) + 1j * rng.normal(size=len(idx))
        return H / np.linalg.norm(H)
    nsp = int(budget * 0.4)
    for i in range(nsp):
        s = int(rng.choice([2, 2, 3, 3, 4, 5, 6, 8, 12]))
        seeds.append(cvec(rng.choice(d, min(s, d), replace=False))); kinds.append('sparse')
    for i in range(int(budget * 0.2)):
        s = int(rng.choice([2, 3, 4, 6, len(ext)]))
        seeds.append(cvec(rng.choice(ext, min(s, len(ext)), replace=False))); kinds.append('extremal')
    # strings through lambda
    A = np.array(rs.A, float)
    for i in range(int(budget * 0.15)):
        b = rs.posroots[rng.integers(rs.npos)]
        alpha = np.array(b, float) @ A                                  # Dynkin labels of the root
        idx = [j for j in range(d) if np.linalg.matrix_rank(np.vstack([alpha, wv[0] - wv[j]]), tol=1e-9) <= 1]
        seeds.append(cvec(np.array(idx))); kinds.append('string')
    U = None
    if rep['reality'] == 'real':
        U, S, err = real_structure(eng, float(rep['CV']))
        for i in range(int(budget * 0.25)):
            x = rng.normal(size=d)
            if i % 2:
                mask = rng.random(d) < min(1.0, 4.0 / d)
                mask[rng.integers(d)] = True
                x = x * mask
            seeds.append(U @ (x / np.linalg.norm(x))); kinds.append('real')
        # real parts of sparse complex seeds
        for i in range(int(budget * 0.15)):
            H = cvec(rng.choice(d, min(3, d), replace=False))
            x = np.real(U.conj().T @ H)
            seeds.append(U @ (x / np.linalg.norm(x))); kinds.append('real-sparse')
    nalt = max(3, int(budget * 0.08))
    for i in range(nalt):
        H0 = rng.normal(size=d) + 1j * rng.normal(size=d)
        seeds.append(alt_max(eng, H0, iters=150)[1]); kinds.append('alt')
    ms = eng.maximise(nstart=len(seeds), seeds=seeds, noise=0.02, seed=int(rng.integers(1 << 30)))
    best = ms[0]
    vals = np.array([m[0] for m in ms])
    out = dict(nstarts=len(seeds), best_ratio=float(best[0] / Fh), n_at_hw=int(np.sum(np.abs(vals - Fh) < 1e-7 * Fh)),
               n_above=int(np.sum(vals > Fh * (1 + 1e-7))), ends=sorted(set(np.round(vals / Fh, 6).tolist()), reverse=True)[:8],
               kinds={k: kinds.count(k) for k in set(kinds)})
    if best[0] > Fh * (1 + 1e-7):
        M = eng.M(best[1])
        spec, nz = spectrum_string(M)
        st = stabiliser(M, fconst(typ, n))
        out.update(found_better=True, spectrum=spec, unbroken=nz, subgroup=st['name'], mu2_ratio=eng.moment2(best[1]) / float(rep['lam2']))
        if U is not None:
            x = U.conj().T @ best[1]
            ph = np.exp(-1j * np.angle(x[np.argmax(np.abs(x))]))
            out['is_real_direction'] = bool(np.abs(np.imag(x * ph)).max() < 1e-6)
    else:
        out['found_better'] = False
    return out


if __name__ == '__main__':
    rng = np.random.default_rng(101)
    only = sys.argv[1:]
    for fn in sorted(glob.glob(os.path.join(OUT, '*.json'))):
        r = json.load(open(fn))
        if not isinstance(r, dict) or 'complex' not in r or r['complex'].get('status') != 'NUMERICAL' or 'deep' in r:
            continue
        if only and r['label'] not in only:
            continue
        if r['dim'] > 480 and not only:
            continue
        t0 = time.time()
        try:
            out = deep(r, rng)
        except Exception as e:
            print('!!!', r['label'], e, flush=True)
            continue
        r['deep'] = out
        json.dump(r, open(fn, 'w'), indent=1, default=str)
        msg = f'{r["label"]:12s} dim {r["dim"]:4d}: {out["nstarts"]} structured starts, best/F(hw) = {out["best_ratio"]:.8f}, ' \
              f'{out["n_at_hw"]} end at F(hw), {out["n_above"]} above; ends {out["ends"][:5]}'
        if out['found_better']:
            msg += f'\n      BETTER VECTOR: unbroken {out["unbroken"]} [{out["subgroup"]}], masses {out["spectrum"]}, real direction: {out.get("is_real_direction")}'
        print(msg + f'   [{time.time() - t0:.0f}s]', flush=True)
    print('DEEP DONE')
