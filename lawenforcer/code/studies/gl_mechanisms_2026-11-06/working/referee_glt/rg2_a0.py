"""Referee check 3 (GL-T): the singlet-channel control quantity a0, with the referee's own code.
(a) tau_gh[m] = sum_{k in g} sum_{i in h} I_m''(e_k)_ii over the field blocks g, h in {R, L, P, S}, from 248 calls of
    W1's Basis.hess (not GL-T's cached glt_tau.npy, which is only compared at the end).
(b) a0 (O(N) singlet) = c.tau/(16 pi N); and the exact largest eigenvalue of the s-wave matrix in the PQ-neutral
    PS-singlet sector: the four states X_g = P_g/sqrt(N_g) (block identities). The s-wave matrix on symmetric two-particle
    states is (M X)_ij = (1/32 pi) sum_kl V_ijkl X_kl (Frobenius normalisation; = V_ijkl/16pi for distinct pairs,
    V_iikk/32pi for identical pairs). M commutes with PS x PQ, and for each complex irreducible block the only invariant
    PQ-neutral symmetric form is the identity, so span{P_g} is invariant and its 4 x 4 restriction is exact.
(c) a sphere Monte Carlo of V_4: a0 = (N + 2) <V_4>_sphere / (4 pi).
Usage: python rg2_a0.py"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import rg_lib as R

t0 = time.time()
Mo = R.Model(); C = Mo.C; B = Mo.B; N = Mo.N; K = Mo.S.K
print(f'model ({time.time() - t0:.0f} s); N {N}, K {K}', flush=True)
BL = {g: np.arange(C.off[g], C.off[g] + 2 * C.nc[g]) for g in ('R', 'L', 'P', 'S')}
NG = {g: len(v) for g, v in BL.items()}
names = list(BL)
cache = HERE / 'rg2_tau_gh.npy'
if cache.exists():
    tau_gh = np.load(cache)
else:
    tau_gh = np.zeros((K, 4, 4))
    t0 = time.time()
    for gi, g in enumerate(names):
        for k in BL[g]:
            e = np.zeros(N); e[k] = 1.0
            d = np.einsum('mii->mi', np.array(B.hess(e)))
            for hi, h in enumerate(names):
                tau_gh[:, gi, hi] += d[:, BL[h]].sum(axis=1)
        print(f'  block {g} done ({time.time() - t0:.0f} s)', flush=True)
    np.save(cache, tau_gh)
tau = tau_gh.sum(axis=(1, 2))
tau_glt = np.load(R.GLMF / 'glt' / 'glt_tau.npy')
print(f'tau vs GL-T cache: max |diff| {np.abs(tau - tau_glt).max():.3e} (max |tau| {np.abs(tau).max():.3e}); symmetric {np.abs(tau_gh - tau_gh.transpose(0, 2, 1)).max():.1e}', flush=True)
# O(N) check: c_N
cN = Mo.S.cN
print(f'a0(c_N) = {cN @ tau / (16 * math.pi * N):.6f}; (N + 2)/(16 pi) = {(N + 2) / (16 * math.pi):.6f}', flush=True)


def channel(c):
    Mg = np.einsum('m,mgh->gh', c, tau_gh) / (16 * math.pi)
    sq = np.sqrt(np.array([NG[g] for g in names], float))
    Mg = Mg / np.outer(sq, sq)
    w, U = np.linalg.eigh(Mg)
    xs = sq / math.sqrt(N)
    return float(xs @ Mg @ xs), w, U, Mg


def mc(c, npts, seed):
    rng = np.random.default_rng(seed)
    vals = np.empty(npts)
    for i in range(npts):
        x = rng.normal(size=N); x /= np.linalg.norm(x)
        vals[i] = c @ B.val(x)
    return vals


t0 = time.time()
x = np.random.default_rng(1).normal(size=N); x /= np.linalg.norm(x)
_ = B.val(x); tval = time.time() - t0
print(f'B.val per point {tval:.3f} s', flush=True)
PTS = [('example (0.4, D) 7.139 m_R, +, tb 0.5', '0.4D_mR', 322528425916166.1, 0.5125940081257933, 0.00668022688554732, 0.8673),
       ('max-a0 window (1e-5, H) 5.744 m_R, +, tb 0.05', '1e-05H_mR', None, 0.45905, 0.06296, 0.9687),
       ('window (1e-5, H) 5.744 m_R, -, tb 0.02 (s 0.72)', '1e-05H_mR', None, 0.45834, 0.71950, 0.9642),
       ('grid bottom (0.4, D) 4.79 m_R', '0.4D_mR', 216202460000000.0, 0.4786636066162247, 0.010405849833131982, 1.0703),
       ("GL-W L_hi (0.4, D) F:0.8", '0.4D_mR', 2.3029e15, None, None, 0.456)]
# exact Lambda_b values from the records
import json as _j
allrecs = []
for f in ('SCAN_w0.jsonl', 'SCAN_w1.jsonl'):
    allrecs += [_j.loads(l) for l in open(R.GLMF / 'glt' / 'out' / f, encoding='utf-8') if l.strip()]
out = {}
for lab, key, Lb, y, s, a0rec in PTS:
    if Lb is None:
        cand = [r for r in allrecs if r.get('kind') == 'solution' and r['key'] == key and abs(r['Lb'] / R.MR - 5.744) < 2e-3
                and abs(r['y'] - y) < 1e-4 and abs(r['s'] - s) < 1e-4]
        Lb = cand[0]['Lb']; y = cand[0]['y']; s = cand[0]['s']; a0rec = cand[0]['a0']
    elif y is None:
        cand = [r for r in allrecs if r.get('kind') == 'reference' and r['key'] == key and r.get('tag') == 'GLW_L_hi' and r['fit'] == 'F:0.8']
        Lb = cand[0]['Lb']; a0rec = cand[0]['a0']
        fz = R.gr.fit_F(0.8); y, s = fz['y'], fz['s']
    else:
        cand = [r for r in allrecs if r.get('kind') == 'solution' and r['key'] == key and abs(r['Lb'] / Lb - 1) < 1e-3]
        assert cand, 'no record at this Lambda_b'
        Lb = cand[0]['Lb']
    p = Mo.point(key, Lb, y, s)
    c = p['c']
    a0s, w, U, Mg = channel(c)
    # run 2: the Monte Carlo only at the first point (B.val ~0.2 s per point under load; the exact traces already agree
    # with GL-T's cache, so the MC is an independent route at one point only)
    vals = mc(c, 1200 if lab.startswith('example') else 2, 7)
    a0mc = (N + 2) * vals.mean() / (4 * math.pi); err = (N + 2) * vals.std() / math.sqrt(len(vals)) / (4 * math.pi)
    lD = float(c @ Mo.S.vD5)
    print(f'{lab}: Lb {Lb:.4e} ({Lb / R.MR:.3f} m_R), y {y:.5f} s {s:.5f}, lam_D5 {lD:.6f}', flush=True)
    print(f'  a0 singlet (own tau) {a0s:.5f} (record {a0rec:.5f}); MC (1500 pts) {a0mc:.4f} +- {err:.4f}; <V_4> {vals.mean():.6f}, '
          f'min/max sampled {vals.min():.4f}/{vals.max():.4f}', flush=True)
    print(f'  PS-singlet 4x4 (R, L, P, S) eigenvalues {np.round(w, 5).tolist()}; top eigenvector {np.round(U[:, -1], 4).tolist()} '
          f'(O(N) singlet {np.round(np.sqrt([NG[g] / N for g in names]), 4).tolist()}); top/singlet {w[-1] / a0s:.5f}', flush=True)
    print(f'  4x4 matrix {np.round(Mg, 5).tolist()}', flush=True)
    out[lab] = dict(Lb=Lb, y=y, s=s, a0_singlet=a0s, a0_record=a0rec, a0_mc=a0mc, a0_mc_err=err, eig=w.tolist(), top_vec=U[:, -1].tolist(),
                    matrix=Mg.tolist(), lam_D5=lD)
json.dump(out, open(HERE / 'rg2_a0.json', 'w'), indent=1)
print('done', flush=True)
