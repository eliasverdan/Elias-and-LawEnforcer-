"""Referee checks for Test RV, part 2 (numeric). Run: py -3.11 ref_rv_numeric.py > ref_rv_numeric_output.txt
Reuses the module generators of wn_check.py and cov_basis of rv_check.py (definitions only, no search).

(A) Linear-space rank test: for EVERY covariant degree-2 polynomial (not only projector structures) the rank at a
    null k is bounded; computed as the maximal rank over the whole linear space (random coefficients). This is
    independent of the least-squares search and of its convergence rate.
(B) Helicity-refined weight bound sum_{a,h} min(dim T_{a,h}, dim T_{a+2,h}).
(C) The complement structure k^2 - Pi_dD on Y+1: satisfies (F1)-(F3), null image = k(.)V, generic rank 6.
(D) Lemma (null limit plane => constant rank), tested on the rank-dropping structures: KR, complement, Maxwell+KR.
(E) Degree 4 and degree 1,3 weight bounds (limits).
"""
import pathlib, io, contextlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
src = (HERE.parent / 'rv_check.py').read_text(encoding='utf-8')
cut = src.index("# ------------------------------------------------------------------------------------------------ controls")
g = {'__file__': str(HERE.parent / 'rv_check.py')}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], 'rv_defs', 'exec'), g)
IRREPS, dsum, inv_forms, cov_basis, kk_coords, ETA, GV, SB = (g[n] for n in ['IRREPS', 'dsum', 'inv_forms', 'cov_basis', 'kk_coords', 'ETA', 'GV', 'SB'])
rng = np.random.default_rng(4711)
FAILS = []
def check(name, cond, info=''):
    print(f"  [{'PASS' if cond else 'FAIL'}] {name} {info}", flush=True)
    if not cond:
        FAILS.append(name)

DIMS = {n: IRREPS[n][0].shape[0] for n in IRREPS}
parts = ['W', 'Y', 'S3', 'L2', 'V', 'M', '1']
modules = []
def rec(rem, start, cur):
    if rem == 0:
        modules.append(tuple(cur)); return
    for i in range(start, len(parts)):
        if DIMS[parts[i]] <= rem:
            rec(rem - DIMS[parts[i]], i, cur + [parts[i]])
rec(10, 0, [])
modules = [m for m in modules if set(m) != {'1'}]
k0 = np.array([1., 0, 0, 1])

# identify generators: which index is H (H k0 = k0) and J (rotation about z, J k0 = 0, compact)
def find_HJ():
    H = J = None
    for i, gv in enumerate(GV):
        if np.allclose(gv @ k0, k0): H = i
        if np.allclose(gv @ k0, 0) and np.allclose(gv, -gv.T): J = i
    return H, J
iH, iJ = find_HJ()
print(f"generators: H = G[{iH}], J = G[{iJ}]")

print("=== (A) maximal rank at null k over the whole linear space of covariant quadratics; (B) refined bound")
note_bound = {'W': 6, 'Y+1': 4, 'S3+1+1': 4, 'L2+V': 3, 'L2+M': 2, 'L2+1+1+1+1': 2, 'V+V+1+1': 2, 'V+M+1+1': 1,
              'V+1+1+1+1+1+1': 1, 'M+M+1+1': 0, 'M+1+1+1+1+1+1': 0}
for mod in modules:
    name = '+'.join(mod)
    G, _ = dsum(mod)
    basis = cov_basis(G)
    kkn = kk_coords(k0)
    mats = [b @ kkn for b in basis]
    mr = 0
    for _ in range(40):
        M = sum(c * m for c, m in zip(rng.normal(size=len(mats)), mats))
        mr = max(mr, int(np.linalg.matrix_rank(M, tol=1e-9)))
    # weights
    wH = np.linalg.eigvals(G[iH]); wJ = np.linalg.eigvals(G[iJ])
    # joint (boost weight, |helicity|-signed) via simultaneous diagonalisation of H + i*c*J
    ev, vec = np.linalg.eig(G[iH] + 0.37 * G[iJ])
    pairs = [(round(e.real * 2) / 2, round((e.imag / 0.37) * 2) / 2) for e in ev]   # J eigenvalue is i*h
    from collections import Counter
    cnt = Counter(pairs)
    coarse = Counter(a for a, h in pairs)
    b_coarse = sum(min(coarse[a], coarse.get(a + 2, 0)) for a in coarse)
    b_fine = sum(min(cnt[(a, h)], cnt.get((a + 2, h), 0)) for (a, h) in cnt)
    ok = (b_coarse == note_bound[name]) and mr <= b_fine <= b_coarse
    check(f"{name:16s} basis dim {len(basis):2d}; NOTE bound {note_bound[name]}; recomputed {b_coarse}; helicity-refined {b_fine};"
          f" max rank over the linear space at null k: {mr}", ok)

print("\n=== (C) complement structure on Sym^2 (own tensor construction)")
pairs_s = [(i, j) for i in range(4) for j in range(i, 4)]
def tov(h): return np.array([h[i, j] for i, j in pairs_s])
def fromv(v):
    h = np.zeros((4, 4))
    for c, (i, j) in enumerate(pairs_s):
        h[i, j] = v[c]; h[j, i] = v[c]
    return h
def opm(f): return np.array([tov(f(fromv(e))) for e in np.eye(10)]).T
def Gform(lam):
    return np.array([[np.trace(ETA @ fromv(a) @ ETA @ fromv(b)) + lam * np.trace(ETA @ fromv(a)) * np.trace(ETA @ fromv(b))
                      for b in np.eye(10)] for a in np.eye(10)])
def Pi_dD(k):
    ku = ETA @ k
    return opm(lambda h: np.outer(k, h @ ku) + np.outer(h @ ku, k) - np.outer(k, k) * np.trace(ETA @ h))
def ksq(k): return float(k @ ETA @ k)
B = Gform(-0.5)
def Pi_c(k): return ksq(k) * np.eye(10) - Pi_dD(k)
kg = rng.normal(size=4)
check("complement: Pi'^2 = k^2 Pi'", np.allclose(Pi_c(kg) @ Pi_c(kg), ksq(kg) * Pi_c(kg)))
check("complement: B Pi' symmetric", np.allclose(B @ Pi_c(kg), (B @ Pi_c(kg)).T))
rg = np.linalg.matrix_rank(Pi_c(kg), tol=1e-9); rn = np.linalg.matrix_rank(Pi_c(k0), tol=1e-9)
print(f"    generic rank {rg}, null rank {rn}")
U = np.linalg.svd(Pi_c(k0))[0][:, :4]
kV = np.array([tov(np.outer(k0, e) + np.outer(e, k0)) for e in np.eye(4)]).T
check("complement: im Pi'(k) at null k is k(.)V, dim 4 (so it satisfies every stated hypothesis of Theorem RV)",
      rn == 4 and np.linalg.matrix_rank(np.hstack([U, kV]), tol=1e-9) == 4)
check("complement: generic rank is 6, so K' = k^2 B - B Pi' = B Pi_dD is the de Donder term itself, not Fierz-Pauli", rg == 6)

print("\n=== (D) lemma: limit plane null <=> rank does not drop")
def limit_plane(Pi, k, t, r, eps=1e-5):
    U, s, _ = np.linalg.svd(Pi(k + eps * t))
    return U[:, :r]
def gram_norm(P, Bm): return np.abs(P.T @ Bm @ P).max()
# de Donder (constant rank 4): limit plane null
t = rng.normal(size=4)
P = limit_plane(Pi_dD, k0, t, 4)
print(f"    de Donder: |B| on limit plane {gram_norm(P, B):.1e} (rank at null k: {np.linalg.matrix_rank(Pi_dD(k0), tol=1e-9)})")
check("de Donder: limit plane null, rank constant", gram_norm(P, B) < 1e-3)
P = limit_plane(Pi_c, k0, t, 6)
print(f"    complement: |B| on 6-dim limit plane {gram_norm(P, B):.2f} (rank drops 6 -> 4)")
check("complement: limit plane not null, rank drops", gram_norm(P, B) > 1e-2)
# Kalb-Ramond
ap = [(i, j) for i in range(4) for j in range(i + 1, 4)]
def atov(b): return np.array([b[i, j] for i, j in ap])
def afromv(v):
    b = np.zeros((4, 4))
    for c, (i, j) in enumerate(ap):
        b[i, j] = v[c]; b[j, i] = -v[c]
    return b
def aop(f): return np.array([atov(f(afromv(e))) for e in np.eye(6)]).T
def Pi_KR(k):
    ku = ETA @ k
    return aop(lambda b: np.outer(k, -(b @ ku)) - np.outer(-(b @ ku), k))
BKR = np.array([[-np.trace(ETA @ afromv(a) @ ETA @ afromv(b)) / 2 for b in np.eye(6)] for a in np.eye(6)])
check("KR: Pi^2 = k^2 Pi and B Pi symmetric", np.allclose(Pi_KR(kg) @ Pi_KR(kg), ksq(kg) * Pi_KR(kg)) and np.allclose(BKR @ Pi_KR(kg), (BKR @ Pi_KR(kg)).T))
P = limit_plane(Pi_KR, k0, t, 3)
print(f"    KR: generic rank {np.linalg.matrix_rank(Pi_KR(kg), tol=1e-9)}, null rank {np.linalg.matrix_rank(Pi_KR(k0), tol=1e-9)},"
      f" |B| on limit plane {gram_norm(P, BKR):.2f}")
check("KR: limit plane (k^V) not null, rank drops 3 -> 2", gram_norm(P, BKR) > 1e-2)
# Maxwell + KR: quotient signature with P = im Pi(k)
Bt = np.zeros((10, 10)); Bt[:4, :4] = ETA; Bt[4:, 4:] = BKR
def Pi_MKR(k):
    M = np.zeros((10, 10)); M[:4, :4] = np.outer(k, ETA @ k); M[4:, 4:] = Pi_KR(k); return M
w = np.linalg.eigvalsh(Bt)
print(f"    Maxwell + KR: signature ({(w > 0).sum()},{(w < 0).sum()})")
Pim = np.linalg.svd(Pi_MKR(k0))[0][:, :3]
from scipy.linalg import null_space
Pperp = null_space(Pim.T @ Bt)
C = null_space(Pim.T @ Pperp); comp = Pperp @ C
wq = np.linalg.eigvalsh(comp.T @ Bt @ comp)
print(f"    Maxwell + KR with P = im Pi(k) (dim 3): P^perp/P has dim {comp.shape[1]}, signature ({(wq > 1e-9).sum()},{(wq < -1e-9).sum()})")
check("Maxwell + KR: fails (N3b+) only through the negative-norm reducible gauge mode k^l", (wq > 1e-9).sum() == 3 and (wq < -1e-9).sum() == 1)

print("\n=== (E) other degrees d: helicity-refined bound sum min(dim T_{a,h}, dim T_{a+d,h}) (limits, not errors)")
for mod in modules:
    name = '+'.join(mod)
    G, _ = dsum(mod)
    ev = np.linalg.eigvals(G[iH] + 0.37 * G[iJ])
    from collections import Counter
    cnt = Counter((round(e.real * 2) / 2, round((e.imag / 0.37) * 2) / 2) for e in ev)
    row = {d: sum(min(cnt[(a, h)], cnt.get((a + d, h), 0)) for (a, h) in cnt) for d in (1, 2, 3, 4)}
    print(f"    {name:16s} degree 1: {row[1]}, degree 2: {row[2]}, degree 3: {row[3]}, degree 4: {row[4]}")

print(f"\nFAILS: {len(FAILS)} {FAILS}")
