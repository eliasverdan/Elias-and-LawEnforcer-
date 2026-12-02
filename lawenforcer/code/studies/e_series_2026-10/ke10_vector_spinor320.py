"""K(E10) chirality kill test, part 2: the vector-spinor V (x) S = C^320 and every union of its level-zero components
(NOTE.md sec. 3). No formula for the level-one generator is assumed: it is solved for.

1. Level zero on V (x) S: x_i -> x_i^vec (x) 1 + 1 (x) S(x_i).  Decompose into so(10)_C components (Casimir and Omega).
2. Solve for X = x_10 on C^320: [X, x_i] = 0 (i in 1..6, 8, 9), (ad x_7)^2 X = -s_7 X, [X, [X, x_7]] = -s_10 x_7.
3. For every solution: all relation residuals, Omega X Omega^-1 = -X, K(E10) commutant, every invariant subspace
   (as a union of level-zero components) and its so(10) and su(4)+su(2)_L+su(2)_R content.
4. The same search on every union of the four level-zero components (16, 16bar, 144, 144bar).
"""
import itertools
import time

import numpy as np
from scipy.linalg import expm

from ke10_common import (berman_residuals, comm, e10, generators_32, highest_weights, K, null_space, nrm, placement,
                         programme_gammas, sign_character, spin, su4_dim, su4_label, torus_commutant, vec_level0,
                         weyl_dim_D)

np.set_printoptions(precision=4, suppress=True, linewidth=150)
T0 = time.time()
rng = np.random.default_rng(20261007)


def hdr(t):
    print("\n" + "=" * 110 + "\n" + t + "\n" + "=" * 110)


P = programme_gammas()
Gam, gF, chi_p, chi_m = P["Gam"], P["gF"], P["chi_p"], P["chi_m"]
roots, A = e10()
pi, eps = placement([0, 1, 2, 3])
s = sign_character(eps, roots)
X32, Gp = generators_32(Gam, pi, eps)
xv = vec_level0(s)
I10, I32 = np.eye(10), np.eye(32)
n = 320


def rep(Y):
    """Level-zero element Y in so(eta) (10x10) acting on V (x) S."""
    return np.kron(Y, I32) + np.kron(I10, spin(Y, Gp, eps))


L0 = [np.kron(xv[i], I32) + np.kron(I10, X32[i]) for i in range(9)]
planes = [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)]
so10 = [K(a, b, eps) for a in range(10) for b in range(a + 1, 10)]
ps = [K(a, b, eps) for a in range(10) for b in range(a + 1, 10) if eps[a] == eps[b]]
ps_planes = [(4, 5), (6, 7), (8, 9), (0, 1), (2, 3)]
N73 = (0, 1, 2, 3, 4, 5, 7, 8)       # so(7) + so(3): nodes 1-6, 8, 9
TOR4 = (0, 2, 4, 8)                  # J_12, J_34, J_56, J_9,10  (compact Cartan of so(7)+so(3))
TOR5 = (0, 2, 4, 6, 8)               # plus J_78 = x_7          (compact Cartan of so(10))
assert all(s[i] == 1 for i in TOR5)

hdr("1. Level zero on V (x) S = C^320")
print(f"eps = {eps.tolist()}, s = {s.tolist()}")
print(f"level-zero relations on C^320 (nodes 1-9): adj/non-adj residuals {berman_residuals(L0, A[:9, :9], s[:9])}")
hom = max(nrm(comm(rep(xv[i]), rep(xv[j])) - rep(comm(xv[i], xv[j]))) for i in range(9) for j in range(9))
print(f"homomorphism check on level zero: {hom:.1e}")
C2 = sum(-eps[a] * eps[b] * rep(K(a, b, eps)) @ rep(K(a, b, eps)) for a in range(10) for b in range(a + 1, 10))
Om = expm(np.pi * sum(rep(K(a, b, eps)) for a, b in planes))
Om32 = expm(np.pi * sum(spin(K(a, b, eps), Gp, eps) for a, b in planes))
c_ = np.trace(np.linalg.solve(gF, Om32)) / 32
print(f"Omega on the 32 = c gamma_F with c = {c_:.4f};  on C^320, Omega = (-1)_V (x) Omega_32: "
      f"{nrm(Om - np.kron(-I10, Om32)):.1e};  [C2, Omega] = {nrm(comm(C2, Om)):.1e}; C2 Hermitian: {nrm(C2 - C2.conj().T):.1e}")
gFeff = Om / c_          # the fibre-chirality type of each level-zero irrep: +1 on 16-type, -1 on 16bar-type
print(f"gamma_F-type operator Omega/c is Hermitian with square 1: {nrm(gFeff - gFeff.conj().T):.1e}, "
      f"{nrm(gFeff @ gFeff - np.eye(n)):.1e}")
# simultaneous eigenspaces of the commuting Hermitian operators C2 and gFeff
Hsep = C2 + 0.37 * ((gFeff + gFeff.conj().T) / 2)
w, V = np.linalg.eigh((Hsep + Hsep.conj().T) / 2)
comps, start = [], 0
for k in range(1, n + 1):
    if k == n or abs(w[k] - w[start]) > 1e-7:
        comps.append(V[:, start:k])
        start = k
info = []
for Qc in comps:
    c2 = np.trace(Qc.conj().T @ C2 @ Qc).real / Qc.shape[1]
    g = np.trace(Qc.conj().T @ gFeff @ Qc).real / Qc.shape[1]
    hw = highest_weights(rep, Qc, so10, planes, eps)
    info.append(dict(Q=Qc, dim=Qc.shape[1], C2=c2, gF=g, hw=hw))
names = {}
for k, d in enumerate(info):
    (wt, m), = d["hw"].items()
    base = str(weyl_dim_D(wt))
    nm = base if d["gF"] > 0 else base + "bar"
    if base == "144":
        nm = "144" if d["gF"] < 0 else "144bar"     # name the 144 by analogy: 144 inside 10 x 16 has gamma_F-type -1
    d["name"] = nm
    print(f"  component {k}: dim {d['dim']:3d}, C2 = {d['C2']:.4f}, gamma_F-type {d['gF']:+.0f}, so(10) highest weight "
          f"{wt} (multiplicity {m}, Weyl dim {weyl_dim_D(wt)})  -> called {nm}")
assert sum(d["dim"] for d in info) == n
print("  (each component is one irreducible so(10)_C module: the level-zero module is multiplicity-free, so every")
print("   K(E10)-invariant subspace is a union of these components)")
# calibration for Pati-Salam names (as in part 1): 4 = chi_+ = +1, 2_L = chi_- = +1 on the 32
Vm, Vp = [d for d in range(10) if eps[d] < 0], [d for d in range(10) if eps[d] > 0]
rep32 = lambda Y: spin(Y, Gp, eps)
Q4, _, _ = np.linalg.svd((I32 + chi_p) / 2)
four_wt = sorted(highest_weights(rep32, Q4[:, :16], [K(a, b, eps) for a in Vp for b in Vp if a < b], [(4, 5), (6, 7), (8, 9)], eps))[0]
QL, _, _ = np.linalg.svd((I32 + chi_m) / 2)
L_wt = sorted(highest_weights(rep32, QL[:, :16], [K(a, b, eps) for a in Vm for b in Vm if a < b], [(0, 1), (2, 3)], eps))[0]
four = su4_label(four_wt)
L_is_plus = (L_wt[0] + L_wt[1]) != 0
print(f"  calibration: the programme's 4 has so(6) highest weight {four_wt} = su(4) {four}; 2_L has so(4) weight {L_wt}")


def ps_name(wt):
    l = su4_label(wt[:3])
    dimc = su4_dim(l)
    if l[0] == l[2]:
        nm = f"{dimc}"
    else:
        nm = f"{dimc}" if (l[0] > l[2]) == (four[0] > four[2]) else f"{dimc}bar"
    ja, jb = (wt[3] + wt[4]) / 2, (wt[3] - wt[4]) / 2
    jL, jR = (ja, jb) if L_is_plus else (jb, ja)
    return f"({nm},{int(2 * jL + 1)},{int(2 * jR + 1)})"


for d in info:
    hwps = highest_weights(rep, d["Q"], ps, ps_planes, eps)
    d["ps"] = sorted([(ps_name(wt), m) for wt, m in hwps.items()])
    print(f"  {d['name']:7s} -> su(4)+su(2)_L+su(2)_R: " + " + ".join(f"{m}x{nm}" if m > 1 else nm for nm, m in d["ps"]))


# ------------------------------------------------------------------------------------------------------------------
def search(Q, label, nstarts=60, verbose=True):
    """All level-one generators on the level-zero module spanned by the columns of Q (a union of components)."""
    Xm = [Q.conj().T @ x @ Q for x in L0]
    m = Q.shape[1]
    Bs, meta = torus_commutant([Xm[i] for i in N73], [Xm[i] for i in TOR4])
    x7 = Xm[6]
    if Bs:
        Lc = np.array([(comm(x7, comm(x7, b)) + s[6] * b).ravel() for b in Bs]).T
        Nc, _ = null_space(Lc)
        Bp = [sum(Nc[r, k] * Bs[r] for r in range(len(Bs))) for k in range(Nc.shape[1])]
    else:
        Bp = []
    out = dict(label=label, m=m, dimB=len(Bs), dimBp=len(Bp), sols=[])
    if verbose:
        print(f"  [{label}] dim {m}: so(7)+so(3) commutant dim {len(Bs)} (torus method: {meta['unknowns']} unknowns, "
              f"{meta['equations']} equations, null/next eigenvalue {meta['gap'][0]:.1e}/{meta['gap'][1]:.1e}); "
              f"after (ad x_7)^2 = -s_7: dim {len(Bp)}")
    if not Bp:
        if verbose:
            print(f"      no non-zero candidate; X = 0 fails [X,[X,x_7]] = -s_10 x_7 (|x_7| = {nrm(x7):.3f}): NO level-one generator")
        return out
    k = len(Bp)
    # orthonormalise the candidate space (Frobenius)
    Mb = np.array([b.ravel() for b in Bp]).T
    Qb, _ = np.linalg.qr(Mb)
    Bp = [Qb[:, j].reshape(m, m) for j in range(k)]
    pairs = [(r, t) for r in range(k) for t in range(r, k)]
    cols = []
    for (r, t) in pairs:
        q = comm(Bp[r], comm(Bp[t], x7))
        if r != t:
            q = q + comm(Bp[t], comm(Bp[r], x7))
        cols.append(q.ravel())
    cols.append(s[9] * x7.ravel())
    W = np.array(cols).T
    svm = np.linalg.svd(W[:, :-1], compute_uv=False)
    sva = np.linalg.svd(W, compute_uv=False)
    rk_mono = int(np.sum(svm > 1e-9 * sva[0]))
    rk_all = int(np.sum(sva > 1e-9 * sva[0]))
    out.update(rk_mono=rk_mono, rk_all=rk_all)
    if rk_all > rk_mono:
        # certificate: F(c) - s_10 x_7 lies in the span of the monomial columns for every c, and s_10 x_7 does not
        resid = np.linalg.lstsq(W[:, :-1], -W[:, -1], rcond=None)
        dist = nrm(W[:, :-1] @ resid[0] + W[:, -1])
        if verbose:
            print(f"      quadratic relation: {len(pairs)} monomials span rank {rk_mono}; adding s_10 x_7 raises the rank to "
                  f"{rk_all} (distance of s_10 x_7 from the monomial span {dist:.3f}):")
            print(f"      LINEAR CERTIFICATE - no choice of the monomials, hence no X, solves it: NO level-one generator on {label}")
        out["certificate"] = True
        return out
    Qw, Rw = np.linalg.qr(W)

    def F(c):
        mono = np.array([c[r] * c[t] for (r, t) in pairs] + [1.0])
        return Rw @ mono

    def Jac(c):
        Jm = np.zeros((Rw.shape[0], k), complex)
        for idx, (r, t) in enumerate(pairs):
            Jm[:, r] += Rw[:, idx] * c[t]
            Jm[:, t] += Rw[:, idx] * c[r]
        return Jm

    sols = []
    for trial in range(nstarts):
        c = (rng.normal(size=k) + 1j * rng.normal(size=k)) * rng.uniform(0.2, 2.0)
        f = F(c)
        nf, mu = np.linalg.norm(f), 1e-2
        for it in range(3000):          # damped (Levenberg-Marquardt) complex Gauss-Newton
            if nf < 1e-14:
                break
            Jm = Jac(c)
            dc = np.linalg.solve(Jm.conj().T @ Jm + mu * np.eye(k), -(Jm.conj().T @ f))
            c2 = c + dc
            f2 = F(c2)
            if np.linalg.norm(f2) < nf:
                c, f, nf, mu = c2, f2, np.linalg.norm(f2), max(mu / 3, 1e-15)
            else:
                mu *= 4
                if mu > 1e14:
                    break
        if nf < 1e-11:
            sols.append(sum(c[j] * Bp[j] for j in range(k)))
    out["sols"] = sols
    out["Bp"] = Bp
    if verbose:
        print(f"      quadratic relation: {len(pairs)} monomials, rank {rk_mono} (with s_10 x_7: {rk_all}, no linear "
              f"certificate); {len(sols)} of {nstarts} damped random starts converge to a solution")
        if not sols:
            print(f"      no solution found by the solver (not a proof) on {label}")
    return out


hdr("2. Every level-one generator on C^320 (no formula assumed)")
naive = np.kron(I10, X32[9])
adj, nonadj = berman_residuals(L0 + [naive], A, s)
print(f"the naive assignment x_10 -> 1 (x) (1/2)Gamma^8910 (spinor index only) fails: adj residual {adj:.3f}, non-adj {nonadj:.1e}")
res320 = search(np.eye(n, dtype=complex), "M = 320 = V (x) S", nstarts=200)

hdr("3. The solutions on C^320: relations, chirality, commutant, invariant subspaces, content")
Qall = [d["Q"] for d in info]
labels = [d["name"] for d in info]


def block_pattern(Xs):
    pat = np.zeros((len(info), len(info)))
    for I, QI in enumerate(Qall):
        for J, QJ in enumerate(Qall):
            pat[J, I] = nrm(QJ.conj().T @ Xs @ QI)
    return pat


def invariant_unions(Xs):
    """All unions of level-zero components that x_10 maps into themselves."""
    pat = block_pattern(Xs) > 1e-9
    out = []
    for r in range(1, len(info) + 1):
        for S in itertools.combinations(range(len(info)), r):
            if all(not pat[J, I] for I in S for J in range(len(info)) if J not in S):
                out.append(S)
    return out


classes = {}
for Xs in res320["sols"]:
    full = L0 + [Xs]
    a_, n_ = berman_residuals(full, A, s)
    om = nrm(Om @ Xs @ np.linalg.inv(Om) + Xs)
    gfa = nrm(np.kron(I10, gF) @ Xs + Xs @ np.kron(I10, gF))
    pat = block_pattern(Xs)
    unions = invariant_unions(Xs)
    # gauge-invariant round trips I -> J -> I (normalised traces)
    rt = {}
    for I in range(len(info)):
        for J in range(len(info)):
            if I < J:
                v = np.trace(Qall[I].conj().T @ Xs @ Qall[J] @ Qall[J].conj().T @ Xs @ Qall[I]) / info[I]["dim"]
                rt[(I, J)] = v
    key = (tuple(tuple(r) for r in (pat > 1e-9).astype(int)), tuple(np.round([rt[k_].real for k_ in sorted(rt)], 6)),
           tuple(np.round([rt[k_].imag for k_ in sorted(rt)], 6)))
    classes.setdefault(key, []).append(dict(X=Xs, adj=a_, nonadj=n_, om=om, gfa=gfa, unions=unions, rt=rt))
print(f"{len(res320['sols'])} solutions fall into {len(classes)} classes (block pattern + gauge-invariant round trips)")
for ci, (key, lst) in enumerate(classes.items()):
    ex = lst[0]
    print(f"\n  class {ci}: {len(lst)} solutions; max relation residuals adj {max(e['adj'] for e in lst):.1e}, "
          f"non-adj {max(e['nonadj'] for e in lst):.1e}; max |Omega x_10 Omega^-1 + x_10| = {max(e['om'] for e in lst):.1e}; "
          f"max |{{1 (x) gamma_F, x_10}}| = {max(e['gfa'] for e in lst):.1e}")
    pat = np.array(key[0])
    print("    non-zero blocks x_10: component(col) -> component(row), order " + ", ".join(labels))
    for J in range(len(info)):
        print("      " + " ".join(str(v) for v in pat[J]))
    print("    round trips tr(X_IJ X_JI)/dim_I: " + ", ".join(f"{labels[I]}<->{labels[J]}: {ex['rt'][(I, J)]:.4f}"
                                                      for (I, J) in sorted(ex["rt"]) if abs(ex["rt"][(I, J)]) > 1e-9))
    print("    K(E10)-invariant subspaces (unions of components): " +
          "; ".join("+".join(labels[i] for i in S) for S in ex["unions"]))
    # commutant of the whole K(E10) image on C^320
    Cs, meta = torus_commutant(L0 + [ex["X"]], [L0[i] for i in TOR5])
    print(f"    commutant of the K(E10) image on C^320: dim {len(Cs)} (torus method, {meta['unknowns']} unknowns, "
          f"null/next {meta['gap'][0]:.1e}/{meta['gap'][1]:.1e})")
    for S in ex["unions"]:
        content = " + ".join(labels[i] for i in S)
        pscont = []
        for i in S:
            pscont += info[i]["ps"]
        gsum = sorted(set(int(round(info[i]["gF"])) for i in S))
        print(f"      invariant subspace {content} (dim {sum(info[i]['dim'] for i in S)}): gamma_F-types present {gsum}")
        print("        su(4)+su(2)_L+su(2)_R: " + " + ".join(f"{m}x{nm}" if m > 1 else nm for nm, m in pscont))

hdr("4. The search on every union of level-zero components")
print("A union with only one gamma_F-type cannot carry x_10 (Omega-odd); the others are searched.")
summary = []
for r in range(1, len(info) + 1):
    for S in itertools.combinations(range(len(info)), r):
        Q = np.hstack([Qall[i] for i in S])
        lab = "+".join(labels[i] for i in S)
        types = sorted(set(int(round(info[i]["gF"])) for i in S))
        out = search(Q, lab, nstarts=200, verbose=True)
        verdict = ("exists" if out["sols"] else ("none: linear certificate" if out.get("certificate")
                   else ("none: no candidate" if out["dimBp"] == 0 else "none found (solver; not a proof)")))
        summary.append((lab, sum(info[i]["dim"] for i in S), types, out["dimB"], out["dimBp"], out.get("rk_mono", "-"),
                        out.get("rk_all", "-"), len(out["sols"]), verdict))
print("\nsummary: union | dim | gamma_F-types | so(7)+so(3) commutant | after linear | monomial rank | with constant |"
      " solutions (of 200) | verdict")
for row in summary:
    print(f"  {row[0]:22s} {row[1]:4d}  {str(row[2]):8s} {row[3]:4d} {row[4]:4d} {str(row[5]):>4s} {str(row[6]):>4s} "
          f"{row[7]:4d}   {row[8]}")

# ------------------------------------------------------------------------------------------------------------------
hdr("5. Cross-check against the published vector-spinor (DKN 2006 eq. (2.26))")
print("(J^{abc} psi)_d = (1/2) Gamma^{abc} psi_d + 4 delta_d^[a Gamma^b psi^c] - Gamma_d^[ab psi^c]  (unit-weight [ ]),")
print("level zero (J^{ab} psi)_c = (1/2) Gamma^{ab} psi_c + 2 delta_c^[a psi^b];  here (a, b, c) = directions (8, 9, 10).")


def dkn_level_one(Gs, et, lower_d):
    """DKN level-one operator for J^{8 9 10} on psi^d (d = 0..9), indices raised/lowered with et (all +1: compact).
    lower_d: use Gamma_d = et_d Gamma^d in the third term (literal index placement) or Gamma^d."""
    a, b, c = 7, 8, 9
    M = np.zeros((10, 10, 32, 32), complex)
    for d in range(10):
        M[d, d] += 0.5 * Gs[a] @ Gs[b] @ Gs[c]
    for perm in itertools.permutations((a, b, c)):
        sg = np.linalg.det(np.eye(3)[[(a, b, c).index(x) for x in perm]])
        p, q, r = perm
        M[p, r] += (4.0 / 6.0) * sg * et[p] * Gs[q]                    # 4 delta_d^[p Gamma^q psi^r], raised with et
        for d in range(10):
            if d in (p, q):
                continue
            Gd = et[d] * Gs[d] if lower_d else Gs[d]
            M[d, r] += -(1.0 / 6.0) * sg * et[d] * (Gd @ Gs[p] @ Gs[q])  # - Gamma_d^[pq psi^r], result raised with et
    return M.transpose(0, 2, 1, 3).reshape(320, 320)


def round_trips(Xs, comps):
    out = {}
    for I in range(len(comps)):
        for J in range(I + 1, len(comps)):
            QI, QJ = comps[I], comps[J]
            out[(I, J)] = np.trace(QI.conj().T @ Xs @ QJ @ QJ.conj().T @ Xs @ QI) / QI.shape[1]
    return out


# (a) compact: eps = +1 everywhere, Gamma^a -> i Gamma^a on V- so that all square to +1
epsc = np.ones(10, int)
sc = sign_character(epsc, roots)
Gc = [Gp[a] * (1j if eps[a] < 0 else 1) for a in range(10)]
print(f"compact gammas: Clifford relations {{G^a,G^b}} = 2 delta: "
      f"{max(nrm(Gc[a] @ Gc[b] + Gc[b] @ Gc[a] - 2 * (a == b) * I32) for a in range(10) for b in range(10)):.1e}")
xvc = vec_level0(sc)
L0c = [np.kron(xvc[i], I32) + np.kron(I10, 0.5 * Gc[i] @ Gc[i + 1]) for i in range(9)]
for lower_d in (True, False):
    Xd = dkn_level_one(Gc, epsc, lower_d)
    print(f"  compact K(E10), DKN level one: relation residuals adj/non-adj {berman_residuals(L0c + [Xd], A, sc)}")
    break
# compact components (C2 and Omega) and round trips of DKN's operator
repc = lambda Y: np.kron(Y, I32) + np.kron(I10, spin(Y, Gc, epsc))
C2c = sum(-repc(K(a_, b_, epsc)) @ repc(K(a_, b_, epsc)) for a_ in range(10) for b_ in range(a_ + 1, 10))
Omc = expm(np.pi * sum(repc(K(a_, b_, epsc)) for a_, b_ in planes))
Om32c = expm(np.pi * sum(spin(K(a_, b_, epsc), Gc, epsc) for a_, b_ in planes))
cc = np.trace(np.linalg.solve(gF, Om32c)) / 32
print(f"  compact Omega on the 32 = {cc:.4f} gamma_F (residual {nrm(Om32c - cc * gF):.1e})")
gFc = Omc / cc
Hc = C2c + 0.37 * ((gFc + gFc.conj().T) / 2)
wc, Vc = np.linalg.eigh((Hc + Hc.conj().T) / 2)
compsc, st = [], 0
for k_ in range(1, n + 1):
    if k_ == n or abs(wc[k_] - wc[st]) > 1e-7:
        compsc.append(Vc[:, st:k_])
        st = k_
orderc = []
for Qc in compsc:
    c2 = np.trace(Qc.conj().T @ C2c @ Qc).real / Qc.shape[1]
    g_ = np.trace(Qc.conj().T @ gFc @ Qc).real / Qc.shape[1]
    orderc.append((round(c2, 3), int(round(g_))))
# match the compact components to the twisted ones by (C2, gamma_F-type)
tw_keys = [(round(d["C2"], 3), int(round(d["gF"]))) for d in info]
perm_c = [orderc.index(kk) for kk in tw_keys]
compsc = [compsc[j] for j in perm_c]
Xd = dkn_level_one(Gc, epsc, True)
rt_dkn = round_trips(Xd, compsc)
print("  round trips of DKN's operator (compact): " + ", ".join(f"{labels[I]}<->{labels[J]}: {v.real:+.4f}"
                                                        for (I, J), v in sorted(rt_dkn.items()) if abs(v) > 1e-9))
if res320["sols"]:
    rt_tw = round_trips(res320["sols"][0], Qall)
    print("  round trips of the solved twisted operator: " + ", ".join(f"{labels[I]}<->{labels[J]}: {v.real:+.4f}"
                                                              for (I, J), v in sorted(rt_tw.items()) if abs(v) > 1e-9))
    dev = max(abs(rt_dkn[k_] - rt_tw[k_]) for k_ in rt_dkn)
    print(f"  max difference {dev:.1e}  (x_10's directions 8, 9, 10 lie in V+, so the complex conjugation that relates the")
    print("   twisted and compact algebras leaves x_10 unscaled and the round trips must agree)")
# (b) twisted, DKN's formula with the (6,4) metric in place of delta (KN 2006 sec. 3.4). Our level zero pairs the
# vector index with Gamma^a (S(x) Gamma(v) S(x)^-1-type relation [S(x), v^a Gamma^a] = (x v)^a Gamma^a), i.e. our
# components are DKN's LOWER-index components psi_d; reading them as upper-index components is an index mismatch.
print("  twisted, DKN's formula with eta in place of delta:")
for lower_d, desc in ((False, "our vector index read as DKN's lower index (third term -eta_dd Gamma^{d[ab} psi^{c]})"),
                      (True, "our vector index read as DKN's upper index (index mismatch with our level zero)")):
    Xt = dkn_level_one(Gp, eps, lower_d)
    a_, n_ = berman_residuals(L0 + [Xt], A, s)
    print(f"    {desc}: relation residuals adj {a_:.1e}, non-adj {n_:.1e}; |{{Omega/c, x_10}}| = "
          f"{nrm(gFeff @ Xt + Xt @ gFeff):.1e}")
    if max(a_, n_) < 1e-10 and res320["sols"]:
        rt_t = round_trips(Xt, Qall)
        print(f"      round trips equal those of the solved operator: max difference "
              f"{max(abs(rt_t[k_] - rt_tw[k_]) for k_ in rt_t):.1e}")

print(f"\nrun time {time.time() - T0:.1f} s")
