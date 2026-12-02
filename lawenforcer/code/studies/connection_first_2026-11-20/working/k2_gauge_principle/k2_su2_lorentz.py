"""K2 script 1 (Scoping CF2, 20 Nov 2026): the two-form space of g = su(2) at the Lorentzian background.
Run: py -3.11 k2_su2_lorentz.py     (writes out_k2_su2_lorentz.txt)

DEFINITIONS. eta = diag(-1,1,1,1). Sigma^i = i dt^dx^i + (1/2) eps^{ijk} dx^j^dx^k (the record's gf_fermion.py).
W = Lambda^2_C (x) C^3 (18 complex dims). Stabiliser of B0 = Sigma: the Lorentz algebra acting on the form indices
with the compensating so(3,C) rotation of the internal index. Wedge form Q(B,B') = eps^{abcd} B^i_ab B'^i_cd.
Diffeomorphism symbol s(k,xi) = k ^ iota_xi Sigma^i. Internal rotation orbit: eps^{ijk} theta^j Sigma^k.

EXPECTED OUTCOME (written before the first run, from a hand analysis by characters):
 E1  W = (2,0)+(1,0)+(0,0)+(1,1) under the stabiliser, complex dims 5+3+1+9; holomorphic invariant symmetric forms:
     4; real invariant symmetric forms on the 36-dim realification: 10.
 E2  metric variations lie in (0,0)+(1,1); internal rotations = the (1,0) block; diffeo symbols have no (2,0) part.
 E3  Q on metric variations = -2i [tr h^2 - (tr h)^2]: lambda = -1 in h = delta g; lambda = -1/3 in the densitised
     variable of Urbantke's formula (h + (1/2) tr h eta).
 E4  (P) at null k on forms c5 q5 + c3 q3 + c1 q1 + c9 q9 (q_b = Q on block b): ONE linear condition,
     2 c3 - 3 c1 + c9 = 0, c5 free: a 3-parameter family, not a selection. For all k: two conditions, leaving
     (c3,c1,c9) proportional to (1,1,1) (the wedge form) and c5 free.
 E5  With the internal-rotation block null as well (c3 = 0): c9 = 3 c1, which is lambda = -1/2 on the metric block.
     With c3 free the induced lambda on the metric block takes every value, and both signs of 1 + 4 lambda.
 E6  Signatures: metric slice (10 real): Re Q = 0, Im Q of type (6,4)/(4,6). Tetrad slice (16 real): Im Q (7,9) or
     (9,7). Real two-forms: (9,9). Realification: (18,18). A further slice: (18,0).
 E7  The 9-dim space {k ^ a} is totally Q-null for every k. On the tetrad slice with P = diffeo symbols (4 dims),
     P-perp/P has signature (5,3) up to overall sign: not definite.
 E8  T* (x) su(2) = (3/2,1/2)+(1/2,1/2): 2 holomorphic invariant forms; k (x) eps is null for both at null k.
"""
import itertools, os
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
out = open(os.path.join(here, "out_k2_su2_lorentz.txt"), "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    print(s); out.write(s + "\n")

rng = np.random.default_rng(2026112001)

def perm_sign(p):
    s = 1; p = list(p)
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    return s
eps4 = np.zeros((4, 4, 4, 4)); eps3 = np.zeros((3, 3, 3))
for p in itertools.permutations(range(4)): eps4[p] = perm_sign(p)
for p in itertools.permutations(range(3)): eps3[p] = perm_sign(p)

eta = np.diag([-1.0, 1, 1, 1])
Sig = np.zeros((3, 4, 4), dtype=complex)
for i in range(3):
    Sig[i, 0, i + 1] = 1j; Sig[i, i + 1, 0] = -1j
    for j in range(3):
        for k in range(3):
            Sig[i, j + 1, k + 1] += eps3[i, j, k]

pairs = [(m, n) for m in range(4) for n in range(m + 1, 4)]
def vec(B):
    return np.array([B[i, m, n] for i in range(3) for (m, n) in pairs])
def ten(v):
    B = np.zeros((3, 4, 4), dtype=complex)
    for i in range(3):
        for p_, (m, n) in enumerate(pairs):
            B[i, m, n] = v[i * 6 + p_]; B[i, n, m] = -v[i * 6 + p_]
    return B
basis_t = [ten(np.eye(18)[I]) for I in range(18)]
Qw = np.array([[np.einsum('abcd,iab,icd->', eps4, x, y) for y in basis_t] for x in basis_t])
Gm = np.array([[np.einsum('ma,nb,imn,iab->', eta, eta, x, y) for y in basis_t] for x in basis_t])

def sig(G, tol=1e-8):
    G = np.real_if_close(G)
    ev = np.linalg.eigvalsh((G + G.T) / 2)
    sc = max(1.0, abs(ev).max())
    return int((ev > tol * sc).sum()), int((ev < -tol * sc).sum()), int((abs(ev) <= tol * sc).sum())

# ------------------------------------------------------------------ stabiliser
lor = []
for (a, b) in pairs:
    A = np.zeros((4, 4)); A[a, b] = 1; A[b, a] = -1
    lor.append(A @ eta)                      # Lambda_mu^rho ; acts on lower-index tensors
def act6(L):
    M = np.zeros((6, 6))
    for p_, (m, n) in enumerate(pairs):
        E = np.zeros((4, 4)); E[m, n] = 1; E[n, m] = -1
        R = L @ E + E @ L.T
        M[:, p_] = [R[x, y] for (x, y) in pairs]
    return M
Sv = np.array([[Sig[i, m, n] for (m, n) in pairs] for i in range(3)]).T     # 6 x 3
D = []; Xs = []
worst = 0.0
for L in lor:
    M6 = act6(L)
    c, *_ = np.linalg.lstsq(Sv, M6 @ Sv, rcond=None)
    worst = max(worst, np.abs(Sv @ c - M6 @ Sv).max())
    X = -c.T
    Xs.append(X)
    D.append(np.kron(X, np.eye(6)) + np.kron(np.eye(3), M6))
B0 = vec(Sig)
P("S0  Lambda^+ = span(Sigma) Lorentz-invariant: residual %.1e ; compensator antisymmetric: %.1e ; D_a B0: %.1e"
  % (worst, max(np.abs(X + X.T).max() for X in Xs), max(np.abs(d @ B0).max() for d in D)))
P("    Q invariant: %.1e ; metric form Gm invariant: %.1e"
  % (max(np.abs(d.T @ Qw + Qw @ d).max() for d in D), max(np.abs(d.T @ Gm + Gm @ d).max() for d in D)))

def n_inv_sym(gens):
    n = gens[0].shape[0]
    idx = [(a, b) for a in range(n) for b in range(a, n)]
    cols = []
    for (a, b) in idx:
        S = np.zeros((n, n)); S[a, b] = 1; S[b, a] = 1
        cols.append(np.concatenate([(g.T @ S + S @ g).ravel() for g in gens]))
    A = np.array(cols).T
    sv = np.linalg.svd(A, compute_uv=False)
    return int((sv < 1e-9 * sv[0]).sum()) + max(0, len(idx) - len(sv))
def realify(M):
    return np.block([[M.real, -M.imag], [M.imag, M.real]])
P("\nE1  holomorphic invariant symmetric forms on W: %d ; real invariant symmetric forms on the realification: %d"
  % (n_inv_sym(D), n_inv_sym([realify(d) for d in D])))

Kb = [D[0], D[1], D[2]]; Jr = [D[5], -D[4], D[3]]
Ap = [0.5 * (Jr[i] + 1j * Kb[i]) for i in range(3)]; Am = [0.5 * (Jr[i] - 1j * Kb[i]) for i in range(3)]
P("    [A+,A-] = 0: %.1e" % max(np.abs(Ap[i] @ Am[j] - Am[j] @ Ap[i]).max() for i in range(3) for j in range(3)))
Cp = -sum(a @ a for a in Ap); Cm = -sum(a @ a for a in Am)
w, V = np.linalg.eig(0.731 * Cp + 0.413 * Cm); Vi = np.linalg.inv(V)
cp = np.diag(Vi @ Cp @ V).real; cm = np.diag(Vi @ Cm @ V).real
keys = {}
for I in range(18):
    keys.setdefault((round(cp[I], 5), round(cm[I], 5)), []).append(I)
jof = lambda c: (-1 + np.sqrt(1 + 4 * abs(c))) / 2
Pr = {}
for key, idx in sorted(keys.items()):
    Pr[len(idx)] = V[:, idx] @ Vi[idx, :]
    P("    block: Casimirs (%.3f, %.3f) -> spins (%.1f, %.1f), complex dim %d" % (key[0], key[1], jof(key[0]), jof(key[1]), len(idx)))
order = [5, 3, 1, 9]
q = {b: Pr[b].T @ Qw @ Pr[b] for b in order}
P("    sum of block forms = Q: %.1e ; block forms invariant: %.1e"
  % (np.abs(sum(q.values()) - Qw).max(), max(np.abs(d.T @ q[b] + q[b] @ d).max() for d in D for b in order)))
rat = {}
for b in order:
    x = Pr[b] @ (rng.normal(size=18) + 1j * rng.normal(size=18))
    rat[b] = (x @ Gm @ x) / (x @ Qw @ x)
P("    metric (Hodge-type) form Gm = sum_b r_b q_b with r_b:", {b: np.round(rat[b], 6) for b in order},
  " residual %.1e" % np.abs(Gm - sum(rat[b] * q[b] for b in order)).max())

# ------------------------------------------------------------------ E2, E3
def dS(h):
    hm = h @ eta
    return 0.5 * (np.einsum('mc,icn->imn', hm, Sig) + np.einsum('nc,imc->imn', hm, Sig))
def rot(th):
    return np.einsum('ijk,j,kmn->imn', eps3, th, Sig)
def sym(k_low, xi_up):
    a = np.einsum('r,irn->in', xi_up, Sig)
    return np.einsum('m,in->imn', k_low, a) - np.einsum('n,im->imn', k_low, a)
def nullk():
    kv = rng.normal(size=3)
    return np.concatenate([[np.linalg.norm(kv)], kv])
def content(v):
    return {b: float(np.linalg.norm(Pr[b] @ v)) for b in order}
h = rng.normal(size=(4, 4)); h = h + h.T
P("\nE2  block content (norms) of a metric variation dSigma(h):", {b: round(x, 10) for b, x in content(vec(dS(h))).items()})
th = rng.normal(size=3) + 1j * rng.normal(size=3)
P("    of an internal rotation:", {b: round(x, 10) for b, x in content(vec(rot(th))).items()})
k = nullk(); xi = rng.normal(size=4)
P("    of a diffeo symbol, null k:", {b: round(x, 10) for b, x in content(vec(sym(k, xi))).items()})
kg = rng.normal(size=4)
P("    of a diffeo symbol, generic k:", {b: round(x, 10) for b, x in content(vec(sym(kg, xi))).items()})
target = vec(dS(np.outer(kg, eta @ xi) + np.outer(eta @ xi, kg)))
proj = (Pr[1] + Pr[9]) @ vec(sym(kg, xi))
cfit = (target.conj() @ proj) / (target.conj() @ target)
P("    metric part of s(k,xi) = c * dSigma(k.xi), c = %s, residual %.1e" % (np.round(cfit, 6), np.linalg.norm(proj - cfit * target)))

def fit(form, w=0.0):
    rows, vals = [], []
    for _ in range(40):
        h = rng.normal(size=(4, 4)); h = h + h.T
        v = vec(dS(h))
        ht = h + w * np.trace(h @ eta) * eta
        hm = ht @ eta
        rows.append([np.trace(hm @ hm), np.trace(hm) ** 2]); vals.append(v @ form @ v)
    rows = np.array(rows, dtype=complex); vals = np.array(vals)
    co, *_ = np.linalg.lstsq(rows, vals, rcond=None)
    return co, np.linalg.norm(rows @ co - vals) / np.linalg.norm(vals)
co, r = fit(Qw)
P("\nE3  Q(dSigma(h)) = a tr h^2 + b (tr h)^2: a = %s, b = %s, lambda = %s (residual %.1e)" % (np.round(co[0], 6), np.round(co[1], 6), np.round(co[1] / co[0], 6), r))
ab = {}
for b in (1, 9):
    ab[b], r = fit(q[b])
    P("    block %d form on metric variations: a = %s, b = %s (residual %.1e)" % (b, np.round(ab[b][0], 6), np.round(ab[b][1], 6), r))

def urb(B):
    return np.einsum('ijk,abcd,ima,jbc,kdn->mn', eps3, eps4, B, B, B)
g0 = urb(Sig)
P("    Urbantke at the background: gt = (%s) * eta, residual %.1e" % (np.round(g0[1, 1], 6), np.abs(g0 - g0[1, 1] * eta).max()))
def lin(dB):
    return (urb(Sig + dB) - urb(Sig - dB)) / 2 - urb(dB)
spairs = [(m, n) for m in range(4) for n in range(m, 4)]
Ju = np.array([[lin(bt)[m, n] for (m, n) in spairs] for bt in basis_t]).T      # 10 x 18
svJ = np.linalg.svd(Ju, compute_uv=False)
P("    linearised Urbantke map: rank %d ; norm on block 5: %.1e, block 3: %.1e, block 1: %.2f, block 9: %.2f"
  % (int((svJ > 1e-9 * svJ[0]).sum()), np.abs(Ju @ Pr[5]).max(), np.abs(Ju @ Pr[3]).max(), np.abs(Ju @ Pr[1]).max(), np.abs(Ju @ Pr[9]).max()))
rows, vals = [], []
for _ in range(6):
    h = rng.normal(size=(4, 4)); h = h + h.T
    rows.append(np.array([[h[m, n] for (m, n) in spairs], [np.trace(h @ eta) * eta[m, n] for (m, n) in spairs]]).T)
    vals.append(Ju @ vec(dS(h)))
A = np.vstack(rows).astype(complex); y = np.concatenate(vals)
cu, *_ = np.linalg.lstsq(A, y, rcond=None)
wU = (cu[1] / cu[0]).real
P("    delta gt = c1 h + c2 tr(h) eta: c1 = %s, c2 = %s, residual %.1e ; densitised variable h~ = h + %.4f tr(h) eta"
  % (np.round(cu[0], 6), np.round(cu[1], 6), np.linalg.norm(A @ cu - y), wU))
for wname, wv in (("0 (h = delta g)", 0.0), ("Urbantke weight %.4f" % wU, wU), ("(sqrt3 - 1)/4", (np.sqrt(3) - 1) / 4)):
    co, r = fit(Qw, wv)
    P("    lambda of Q in the variable h + w tr(h) eta, w = %-22s: %.6f  (1+4 lambda = %.6f)" % (wname, (co[1] / co[0]).real, 1 + 4 * (co[1] / co[0]).real))

# ------------------------------------------------------------------ E4, E5
def pmatrix(null, n=60):
    rows = []
    for _ in range(n):
        kk = nullk() if null else rng.normal(size=4)
        s1 = vec(sym(kk, rng.normal(size=4))); s2 = vec(sym(kk, rng.normal(size=4)))
        rows.append([s1 @ q[b] @ s2 for b in order])
    return np.array(rows)
for null in (True, False):
    Mx = pmatrix(null)
    U, sv, Vh = np.linalg.svd(Mx)
    rk = int((sv > 1e-9 * sv[0]).sum())
    P("\nE4  (P) on the 4-parameter family, %s k: singular values %s ; rank %d ; solution space dim %d"
      % ("null" if null else "generic", np.round(sv, 8), rk, 4 - rk))
    for r_ in range(rk):
        n_ = Vh[r_]; n_ = n_ / n_[np.argmax(abs(n_))]
        P("    condition %d on (c5,c3,c1,c9): %s . c = 0" % (r_ + 1, np.round(n_, 6)))
    P("    wedge form (1,1,1,1) satisfies it: %.1e" % np.abs(Mx @ np.ones(4)).max())
    if null:
        nP = Vh[0] / Vh[0][3]
        P("    normalised to the c9 entry: %s   [expected (0, 2, -3, 1)]" % np.round(nP.real, 6))
lam = lambda c1, c9: ((c1 * ab[1][1] + c9 * ab[9][1]) / (c1 * ab[1][0] + c9 * ab[9][0])).real
P("\nE5  induced DeWitt lambda on the metric block for (P)-forms c9 = 3 c1 - 2 c3 (c1 = 1):")
for c3 in (0.0, 0.5, 1.0, 1.4, 1.6, 2.0, -1.0):
    c9 = 3 - 2 * c3
    l = lam(1.0, c9)
    P("    c3 = %5.2f  c9 = %5.2f  lambda = %8.4f  1+4 lambda = %8.4f  %s" % (c3, c9, l, 1 + 4 * l, "(6,4) type" if 1 + 4 * l < 0 else "(7,3) type"))
R3 = np.array([vec(rot(np.eye(3)[i])) for i in range(3)]).T
P("    Gram of the internal-rotation orbit under Q:\n", np.round(R3.T @ Qw @ R3, 6))
P("    so the orbit is Q-nondegenerate; it is null for c5 q5 + c3 q3 + c1 q1 + c9 q9 iff c3 = 0.")

# ------------------------------------------------------------------ E6 signatures on real slices
P("\nE6  signatures (pos, neg, zero)")
Hb = []
for (m, n) in spairs:
    h = np.zeros((4, 4)); h[m, n] = 1; h[n, m] = 1; Hb.append(h)
Vm = np.array([vec(dS(h)) for h in Hb]).T
Gmet = Vm.T @ Qw @ Vm
P("    metric slice (10 real): max |Re Q| = %.1e ; Im Q: %s ; -Im Q: %s" % (np.abs(Gmet.real).max(), sig(Gmet.imag), sig(-Gmet.imag)))
Tb = []
for c in range(4):
    for mu in range(4):
        m_ = np.zeros((4, 4)); m_[c, mu] = 1
        Tb.append(np.einsum('cm,icn->imn', m_, Sig) + np.einsum('cn,imc->imn', m_, Sig))
Vt = np.array([vec(t) for t in Tb]).T
Gt = Vt.T @ Qw @ Vt
P("    tetrad slice (16 real = 10 metric + 6 local Lorentz): Re Q: %s ; Im Q: %s" % (sig(Gt.real), sig(Gt.imag)))
w5, V5 = np.linalg.eig(Pr[5]); V5 = V5[:, np.abs(w5 - 1) < 1e-6]
Vp = np.hstack([Vt, V5, 1j * V5]); Gp = Vp.T @ Qw @ Vp
P("    Plebanski slice (26 real = tetrad + realified (2,0)): Re Q: %s ; Im Q: %s" % (sig(Gp.real), sig(Gp.imag)))
Vc = np.hstack([Vm, V5, 1j * V5]); Gc = Vc.T @ Qw @ Vc
P("    complement of the rotation block in it (20 real = metric + realified (2,0)): Im Q: %s" % (sig(Gc.imag),))
P("    real two-forms (18 real; B0 is not in this slice): Q real, %s" % (sig(Qw.real),))
Vr = np.hstack([np.eye(18), 1j * np.eye(18)]); Gr = Vr.T @ Qw @ Vr
P("    realification (36 real): Re Q: %s ; Im Q: %s" % (sig(Gr.real), sig(Gr.imag)))
Sb = Sig.conj()
V18 = []
for i in range(3):
    for j in range(3):
        B = np.zeros((3, 4, 4), dtype=complex); B[i] = np.exp(-1j * np.pi / 4) * Sig[j]; V18.append(vec(B))
        B = np.zeros((3, 4, 4), dtype=complex); B[i] = np.exp(1j * np.pi / 4) * Sb[j]; V18.append(vec(B))
V18 = np.array(V18).T; G18 = V18.T @ Qw @ V18
P("    slice spanned by e^{-i pi/4} Sigma and e^{+i pi/4} Sigma-bar (18 real): max |Im Q| = %.1e ; Re Q: %s" % (np.abs(G18.imag).max(), sig(G18.real)))

# ------------------------------------------------------------------ E7 gauge planes
kg = rng.normal(size=4)
KA = []
for i in range(3):
    for mu in range(4):
        a = np.zeros((3, 4)); a[i, mu] = 1
        KA.append(vec(np.einsum('m,in->imn', kg, a) - np.einsum('n,im->imn', kg, a)))
KA = np.array(KA).T
P("\nE7  space {k ^ a}, generic k: rank %d ; max |Q| on it: %.1e" % (np.linalg.matrix_rank(KA, tol=1e-9), np.abs(KA.T @ Qw @ KA).max()))
def nullspace(A, tol=1e-9):
    U, s, Vh = np.linalg.svd(A)
    rk = int((s > tol * s[0]).sum()) if s.size else 0
    return Vh[rk:].T
def plane_report(name, F, Pm):
    rk = np.linalg.matrix_rank(Pm, tol=1e-9)
    Gpp = Pm.T @ F @ Pm
    Nperp = nullspace(Pm.T @ F)
    P("    %s: dim P = %d ; max |F| on P = %.2e ; dim P-perp = %d ; F on P-perp: %s" % (name, rk, np.abs(Gpp).max(), Nperp.shape[1], sig(Nperp.T @ F @ Nperp)))
F16 = -Gt.imag
k = nullk()
Pd = np.array([np.outer(np.eye(4)[c], k).ravel() for c in range(4)]).T            # m[c,mu] = xi^c k_mu
chk = np.abs(Vt @ Pd[:, 0] - vec(sym(k, np.eye(4)[0]))).max()
P("    tetrad-slice coordinates of s(k,xi) are m = xi (x) k: %.1e" % chk)
Ll = []
for (a, b) in pairs:
    A = np.zeros((4, 4)); A[a, b] = 1; A[b, a] = -1
    Ll.append((eta @ A).ravel())
Ll = np.array(Ll).T
P("    form F = -Im Q on the tetrad slice, signature %s, null k:" % (sig(F16),))
plane_report("P = diffeo symbols", F16, Pd)
plane_report("P = diffeo symbols + local Lorentz", F16, np.hstack([Pd, Ll]))
Pmet = np.array([(np.outer(k, np.eye(4)[c]) + np.outer(np.eye(4)[c], k))[[m for m, n in spairs], [n for m, n in spairs]] for c in range(4)]).T
F10w = -Gmet.imag
F10s = -(Vm.T @ (q[1] + 3 * q[9]) @ Vm).imag
P("    metric slice, wedge form (lambda = -1), signature %s:" % (sig(F10w),))
plane_report("P = k.xi", F10w, Pmet)
P("    metric slice, form q1 + 3 q9 (lambda = %.4f), signature %s:" % (lam(1.0, 3.0), sig(F10s)))
plane_report("P = k.xi", F10s, Pmet)

# ------------------------------------------------------------------ E8 connection space
Dc = [np.kron(Xs[a], np.eye(4)) + np.kron(np.eye(3), lor[a]) for a in range(6)]
Nf = np.kron(np.eye(3), eta)
P("\nE8  T* (x) su(2), 12 complex dims: holomorphic invariant symmetric forms: %d ; eta (x) delta invariant: %.1e"
  % (n_inv_sym(Dc), max(np.abs(d.T @ Nf + Nf @ d).max() for d in Dc)))
Kb = [Dc[0], Dc[1], Dc[2]]; Jr = [Dc[5], -Dc[4], Dc[3]]
Ap = [0.5 * (Jr[i] + 1j * Kb[i]) for i in range(3)]; Am = [0.5 * (Jr[i] - 1j * Kb[i]) for i in range(3)]
Cp = -sum(a @ a for a in Ap); Cm = -sum(a @ a for a in Am)
w, V = np.linalg.eig(0.731 * Cp + 0.413 * Cm); Vi = np.linalg.inv(V)
cp = np.diag(Vi @ Cp @ V).real; cm = np.diag(Vi @ Cm @ V).real
keys = {}
for I in range(12):
    keys.setdefault((round(cp[I], 5), round(cm[I], 5)), []).append(I)
for key, idx in sorted(keys.items()):
    Pb = V[:, idx] @ Vi[idx, :]
    nb = Pb.T @ Nf @ Pb
    wn = wg = 0.0
    for _ in range(20):
        e1 = rng.normal(size=3) + 1j * rng.normal(size=3); e2 = rng.normal(size=3) + 1j * rng.normal(size=3)
        kk = nullk(); wn = max(wn, abs(np.kron(e1, kk) @ nb @ np.kron(e2, kk)))
        kk = rng.normal(size=4); wg = max(wg, abs(np.kron(e1, kk) @ nb @ np.kron(e2, kk)))
    P("    block spins (%.1f, %.1f), dim %d: max |form| on k (x) eps at null k: %.1e ; at generic k: %.2f"
      % (jof(key[0]), jof(key[1]), len(idx), wn, wg))
out.close()
