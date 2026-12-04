"""Referee check 2: trace/traceless grading (not scanned in K56).
EXPECTATION (before running): grading weights (singlets h00,tr h: w; spatial-shift 3: w; traceless 5: w-a), boosts scaled
c^a, a>0, c->0 keeps only the 3->5 block of each boost. Limit boosts abelian, nilpotent. The so(2) rotating the singlet
pair (h00, tr h) commutes with rotations and limit boosts: compact centraliser u(1), rank 1 (< PS rank 5). Leading form
c^p D^T G D is the 5-block only (degenerate on singlets+3), so the u(1) preserves it. At c>0 the u(1) does not commute.
"""
import numpy as np, importlib.util, os
spec = importlib.util.spec_from_file_location('r', os.path.join(os.path.dirname(__file__), 'ref_k5_check.py'))
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    r = importlib.util.module_from_spec(spec); spec.loader.exec_module(r)
# adapted basis: singlets s1=h00, s2=tr h ; 3 = shifts h0i ; 5 = traceless spatial
cols = [r.vec(r.sym(0, 0)), r.vec(np.diag([0, 1, 1, 1.]))] + [r.vec(r.sym(0, i)) for i in (1, 2, 3)] + \
       [r.vec(r.sym(1, 2)), r.vec(r.sym(1, 3)), r.vec(r.sym(2, 3)), r.vec(np.diag([0, 1, -1, 0.])), r.vec(np.diag([0, 1, 1, -2.]))]
P = np.array(cols).T; Pi = np.linalg.inv(P)
blk = np.array([0, 0, 1, 1, 1, 2, 2, 2, 2, 2])
def lim_boost(i):
    K = Pi @ r.rep(r.boost(i)) @ P
    M = np.zeros_like(K)
    for a in range(10):
        for b in range(10):
            if blk[a] == 2 and blk[b] == 1: M[a, b] = K[a, b]   # keep 3 -> 5 only
    return M
Kl = [lim_boost(i) for i in (1, 2, 3)]
Rl = [Pi @ x @ P for x in r.R]
print("limit boosts nonzero:", [round(np.linalg.norm(k), 3) for k in Kl],
      " abelian:", all(np.allclose(a @ b, b @ a) for a in Kl for b in Kl), " nilpotent (K^2=0):", all(np.allclose(k @ k, 0) for k in Kl))
print("rotations block-diagonal:", all(np.allclose(x[np.ix_(blk == 0, blk != 0)], 0) for x in Rl))
# closure: [K,K]=0 and [R,K] in span K (contracted algebra = Carroll-type iso(3) image)
span = np.array([k.ravel() for k in Kl]).T
ok = all(np.linalg.lstsq(span, (x @ k - k @ x).ravel(), rcond=None)[1].sum() < 1e-12 if True else 0 for x in Rl for k in Kl)
print("[R,K] in span(K):", ok)
J = np.zeros((10, 10)); J[0, 1] = -1; J[1, 0] = 1
print("u(1) J commutes with R and limit K:", all(np.allclose(J @ x, x @ J) for x in Rl + Kl),
      "; eigenvalues", np.round(np.linalg.eigvals(J)[:2], 3))
C = r.commutant(Rl + Kl, r.glbasis)
print("commutant dim in gl(V):", len(C))
G = P.T @ r.Gform() @ P
F1 = np.zeros_like(G); F1[np.ix_(blk == 2, blk == 2)] = G[np.ix_(blk == 2, blk == 2)]
print("leading form = 5-block, signature", np.sign(np.round(np.linalg.eigvalsh(F1), 9)).astype(int).tolist())
print("J preserves F1:", np.allclose(J.T @ F1 + F1 @ J, 0), "; limit boosts preserve F1:",
      all(np.allclose(k.T @ F1 + F1 @ k, 0) for k in Kl), "; J preserves G (c>0 form):", np.allclose(J.T @ G + G @ J, 0))
Kc = [Pi @ r.rep(r.boost(i)) @ P for i in (1, 2, 3)]
print("J commutes with c=1 boosts:", all(np.allclose(J @ k, k @ J) for k in Kc))
# invariant symmetric forms of the limit action, and which ones J preserves (added after first run)
Sb = []
for a in range(10):
    for b in range(a, 10):
        S = np.zeros((10, 10)); S[a, b] = S[b, a] = 1; Sb.append(S)
rows = [np.concatenate([(x.T @ S + S @ x).ravel() for x in Rl + Kl]) for S in Sb]
N = r.null(np.array(rows).T)
inv = [sum(N[k, j] * Sb[k] for k in range(len(Sb))) for j in range(N.shape[1])]
print("invariant symmetric forms of limit action: dim", len(inv))
for F in inv:
    print("  sig", np.sign(np.round(np.linalg.eigvalsh(F), 9)).astype(int).tolist(), " J-invariant:", np.allclose(J.T @ F + F @ J, 0))
rows = [np.concatenate([(x.T @ S + S @ x).ravel() for x in Rl + Kl + [J]]) for S in Sb]
print("forms invariant under limit action AND J: dim", r.null(np.array(rows).T).shape[1])
