# c1_s5_checks.py -- Test CFO / C1, script 5: two follow-up checks on script 3.
# WHY: (1) script 3 reported 12 of 299 Dirac-type solutions with a Jacobian-rank bound on the local dimension of
# 5, 4, 3 or 0. The locus contains the 6-dimensional torus orbit through each of them (cross-ratios = 1), so a bound
# below 6 cannot be right; I take it to be a scaling artefact of the fixed finite-difference step (1e-6) on solutions
# with very unequal weights. (2) the signature of K(e^0) was computed only on the gamma x 1 orbit.
# EXPECTATIONS (written before the first run):
#  G1  gamma x 1 moved by random torus elements of growing spread stays Dirac type (residual ~ 0); with a step
#      scaled to each weight the Jacobian rank is 4 (local dim <= 6) at every spread, while with the fixed step of
#      script 3 the reported rank goes wrong (above 4) at large spread.
#  G2  For random invariant Hermitian kinetic forms K (all 10 real parameters on), K(e^0) is nondegenerate with
#      signature (16,16) every time; never definite (forced by F5: a and d isotropic, 14 dimensions).
# Output: out_s5_checks.txt
import numpy as np, sys, os
here = os.path.dirname(os.path.abspath(__file__))
out = open(os.path.join(here, 'out_s5_checks.txt'), 'w')
def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True); out.write(s + '\n'); out.flush()
Z = np.load(os.path.join(here, 'data_s2b.npz'))
E, enames, c0, Bs = Z['E'], [str(x) for x in Z['enames']], Z['c0'], Z['Bs']
ne = len(enames)
rng = np.random.default_rng(23)
def sym(w): return np.tensordot(w, E, axes=(0, 0))
def dirac_res(w):
    s = sym(w); s0i = np.linalg.inv(s[0]); M = [s0i @ s[i] for i in (1, 2, 3)]
    return np.concatenate([(M[i] @ M[j] + M[j] @ M[i] - 2 * (i == j) * np.eye(32)).reshape(-1) for i in range(3) for j in range(i, 3)])
def jac_rank(w, scaled):
    cols = []
    for i in range(ne):
        h = 1e-6 * (max(abs(w[i]), 1e-3 * np.abs(w).max()) if scaled else 1.0)
        d = np.zeros(ne, dtype=complex); d[i] = h
        col = (dirac_res(w + d) - dirac_res(w - d)) / (2 * h)
        cols.append(col * (h / 1e-6) if scaled else col)     # scaled: derivative w.r.t. log-like coordinates
    sv = np.linalg.svd(np.array(cols).T, compute_uv=False)
    return int((sv > 1e-5 * sv[0]).sum())
P('G1 gamma x 1 moved along its torus orbit: w_e -> h_t w_e / g_x, log|g|,log|h| ~ spread * N(0,1)')
for spread in (0.0, 0.5, 1.0, 2.0, 3.0, 4.0):
    rows = []
    for t in range(5):
        g = {x: np.exp(spread * rng.normal() + 1j * rng.normal()) for x in 'abcd'}
        h = {x: np.exp(spread * rng.normal() + 1j * rng.normal()) for x in 'pqrs'}
        w = np.array([c0[i] * h[e[1]] / g[e[0]] for i, e in enumerate(enames)])
        rows.append((np.abs(dirac_res(w)).max(), jac_rank(w, False), jac_rank(w, True)))
    P('   spread %.1f : max Dirac residual %.1e ; Jacobian rank with fixed step %s ; with scaled step %s' %
      (spread, max(r[0] for r in rows), [r[1] for r in rows], [r[2] for r in rows]))
P('G2 signature of K(e^0) for random Hermitian invariant kinetic forms')
B = sum((rng.normal() + 1j * rng.normal()) * b for b in Bs)
sigs = {}
for t in range(500):
    c = rng.normal(size=ne) + 1j * rng.normal(size=ne)
    K0 = B @ sym(c)[0]
    Kall = np.array([B @ sym(c)[m] for m in range(4)])
    H = Kall + np.conj(np.transpose(Kall, (0, 2, 1)))        # Hermitian part; stays in the invariant space (F4)
    ev = np.linalg.eigvalsh(H[0])
    key = (int((ev > 1e-9).sum()), int((ev < -1e-9).sum()))
    sigs[key] = sigs.get(key, 0) + 1
P('   500 random forms, signatures (n+, n-): %s' % sigs)
# sub-families: only the gamma x 1 edges; only b,c edges
for name, keep in (('edges of gamma x 1 only', ['ap', 'aq', 'bp', 'bq', 'cr', 'cs', 'dr', 'ds']), ('b,c edges only (bp bs cp cs)', ['bp', 'bs', 'cp', 'cs'])):
    sigs = {}
    for t in range(200):
        c = np.array([(rng.normal() + 1j * rng.normal()) if e in keep else 0 for e in enames])
        Kall = np.array([B @ sym(c)[m] for m in range(4)])
        H = Kall + np.conj(np.transpose(Kall, (0, 2, 1)))
        ev = np.linalg.eigvalsh(H[0])
        key = (int((ev > 1e-9).sum()), int((ev < -1e-9).sum()))
        sigs[key] = sigs.get(key, 0) + 1
    P('   %-30s: %s' % (name, sigs))
out.close()
