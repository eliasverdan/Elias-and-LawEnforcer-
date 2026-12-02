"""Referee check of the H10 blindness lemma (H10 note sec. 2), independent code (ref_common.py).

R1  so(6,4) + ONE level-one 4-form (i/2) G_I: real Lie algebra generated on the Weyl 16.
    Random real 4-form; coordinate 4-forms with m4 = 0, 1, 2, 3, 4 V4 indices.
R2  For the generated algebra: invariant Hermitian forms (dimension, signature); equality with
    su(8,8)_A = {X : X^dag A + A X = 0, tr X = 0}; containment of ALL of su(8) on each A-half, element by element.
R3  6-forms on the 16: G_I = r_I G_{I^c}; the value set of r_I; closure with (i/2) G_I(6) and with (1/2) G_I(6).
R4  2-forms: closure with a random real (i/2)-combination; equality with so(6,4) + i so(6,4); invariant Hermitian
    forms; intersection with su(8) on each half; so(10,C) orbit dimensions on the 16 (density).
R5  Irreducibility of Lambda^4 V under so(6,4): commutant of the 45 generators acting on the 210 4-form elements
    (ansatz: the commutant of the compact part, then the boosts), and cyclic modules from each PS piece.
R6  Complex-coefficient level-one element (not in the su(8,8) real form): closure and su(8) containment.
Run: py -3.11 -B ref_h10_lemma.py > ref_h10_lemma_output.txt
"""
import itertools
import time
import numpy as np
from ref_common import (Clifford64, V4, V6, ETA, m4, lie_closure, to_vec, to_mat, RealSpan, su_on_half,
                        invariant_hermitian_forms, signature, span_intersection_dim)

t0 = time.time()
rng = np.random.default_rng(91109)
C = Clifford64()
L0 = C.level0()
out = []
P = out.append
P(f"Construction: V4 = {V4} (timelike), V6 = {V6}; Weyl 16 = (G11 = +1); A = product of the four V4 Euclidean gammas")
P(f"  A on the 16: Hermitian, A^2 = 1, signature {signature(C.A)}")
ok = all(np.allclose(X.conj().T @ C.A + C.A @ X, 0) for X in L0)
P(f"  level zero (1/2) G_a G_b preserves psi^dag A psi: {ok}")

four = list(itertools.combinations(range(10), 4))
Y4 = {I: C.r16(0.5j * C.prod(I)) for I in four}


def su88_space():
    # real basis of {X: X^dag A + A X = 0, tr X = 0}: solve linearly on gl(16,C)_R
    basis = []
    for i in range(16):
        for j in range(16):
            for ph in (1.0, 1j):
                e = np.zeros((16, 16), complex)
                e[i, j] = ph
                basis.append(e)
    rows = []
    for Bk in basis:
        rows.append(np.concatenate([to_vec([Bk.conj().T @ C.A + C.A @ Bk])[0], [np.trace(Bk).real, np.trace(Bk).imag]]))
    Mx = np.array(rows).T
    u, s, vt = np.linalg.svd(Mx)
    null = vt[np.sum(s > 1e-9):]
    return null  # coordinates in the e_ij basis == to_vec coordinates up to ordering


def vec_from_eij(null):
    mats = []
    for v in null:
        M = np.zeros((16, 16), complex)
        k = 0
        for i in range(16):
            for j in range(16):
                M[i, j] = v[k] + 1j * v[k + 1]
                k += 2
        mats.append(M)
    return to_vec(mats)


SU88 = vec_from_eij(su88_space())
P(f"  dim_R su(8,8)_A (A-antiHermitian, traceless) = {SU88.shape[0]}")


def report_closure(label, gens, check_form=True):
    t = time.time()
    S = lie_closure(gens)
    line = f"  {label:58s}: dim_R = {S.dim():3d}"
    if check_form:
        nform, forms = invariant_hermitian_forms(gens)
        line += f"; invariant Hermitian forms: {nform}"
        if nform == 1:
            line += f" (signature {signature(forms[0])}, proportional to A: "
            B = forms[0]
            lam = np.trace(B @ C.A) / 16
            line += f"{np.allclose(B, lam * C.A, atol=1e-8)})"
    in88 = np.max(np.abs([np.linalg.norm(X.conj().T @ C.A + C.A @ X) for X in to_mat(S.Q)]))
    line += f"; max |X^dag A + A X| = {in88:.1e}"
    resp = S.residual(to_vec(su_on_half(C.Wp))).max()
    resm = S.residual(to_vec(su_on_half(C.Wm))).max()
    line += f"; su(8) on A=+1 half: max residual {resp:.1e}; on A=-1 half: {resm:.1e}"
    line += f"  [{time.time() - t:.0f}s]"
    P(line)
    return S


P("")
P("R1/R2  so(6,4) + one level-one 4-form element (i/2) G_I")
c = rng.normal(size=len(four))
x_rand = sum(ci * Y4[I] for ci, I in zip(c, four))
S_rand = report_closure("random real combination of the 210 (i/2) G_I", L0 + [x_rand])
SU = RealSpan(512)
SU.add(SU88)
SU.add(S_rand.Q)
P(f"    span(closure) + su(8,8)_A has dim {SU.dim()} (equal spaces iff 255)")
reps = {}
for I in four:
    reps.setdefault(m4(I), I)
for k in sorted(reps):
    report_closure(f"coordinate 4-form G_{reps[k]} (m4 = {k})", L0 + [Y4[reps[k]]], check_form=(k in (0, 1)))
P("  level zero alone: dim_R = " + str(lie_closure(L0).dim()))

# ------------------------------------------------------------------ R3: 6-forms
P("")
P("R3  6-forms on the 16")
six = list(itertools.combinations(range(10), 6))
ratios = set()
exact = True
for I in six:
    Ic = tuple(a for a in range(10) if a not in I)
    Ma, Mb = C.r16(C.prod(I)), C.r16(C.prod(Ic))
    r = np.trace(np.linalg.solve(Mb, Ma)) / 16
    exact &= np.allclose(Ma, r * Mb, atol=1e-10)
    ratios.add(complex(np.round(r, 8)))
P(f"  G_I = r_I G_(I^c) exactly on the 16 for all 210 six-sets: {exact}; values of r_I: {sorted(ratios, key=lambda z: (z.real, z.imag))}")
I6 = (0, 1, 2, 4, 6, 7)
report_closure(f"(i/2) G_{I6} (the 4-form's phase copied; m4 = {m4(I6)})", L0 + [C.r16(0.5j * C.prod(I6))], check_form=False)
report_closure(f"(1/2) G_{I6} (phase i removed)", L0 + [C.r16(0.5 * C.prod(I6))], check_form=False)
I6b = (0, 3, 1, 2, 4, 6)
I6b = tuple(sorted(I6b))
report_closure(f"(i/2) G_{I6b} (m4 = {m4(I6b)})", L0 + [C.r16(0.5j * C.prod(I6b))], check_form=False)
report_closure(f"(1/2) G_{I6b}", L0 + [C.r16(0.5 * C.prod(I6b))], check_form=False)

# ------------------------------------------------------------------ R4: 2-forms
P("")
P("R4  2-forms (k = 2, the finite D10 case)")
two = sorted(C.L)
c2 = rng.normal(size=len(two))
x2 = sum(ci * 1j * C.L[k] for ci, k in zip(c2, two))  # (i/2) G_a G_b combination
S2 = lie_closure(L0 + [x2])
P(f"  so(6,4) + random (i/2)-combination of 2-forms: dim_R = {S2.dim()}")
SoC = RealSpan(512)
SoC.add(to_vec(L0 + [1j * X for X in L0]))
SB = RealSpan(512)
SB.add(S2.Q)
SB.add(SoC.Q)
P(f"  span(so(6,4) + i so(6,4)) has dim {SoC.dim()}; joint span with the closure {SB.dim()} (equal iff 90)")
nform, _ = invariant_hermitian_forms(L0 + [x2])
P(f"  invariant Hermitian forms of the 2-form algebra: {nform}")
P(f"  dim(closure cap su(8) on A=+1 half) = {span_intersection_dim(S2, to_vec(su_on_half(C.Wp)))}; "
  f"on A=-1 half: {span_intersection_dim(S2, to_vec(su_on_half(C.Wm)))} (su(2) of that half would give 3)")


# so(10,C) orbit dimensions on the 16 and purity
def tangent_dim(gens, v):
    T = np.array([X @ v for X in gens])
    return np.linalg.matrix_rank(np.concatenate([T.real, T.imag], axis=1), tol=1e-9)


def annihilator_dim(v16):
    v32 = C.W @ v16
    Mv = np.array([C.G[a] @ v32 for a in range(10)]).T  # 32 x 10 complex
    return 10 - np.linalg.matrix_rank(Mv, tol=1e-9)


# pure spinors: Fock vacua of isotropic pairs (V4 pairs with V4, V6 pairs with V6)
pairs = [(0, 3), (5, 8), (1, 2), (4, 6), (7, 9)]
vacua = {}
for signs in itertools.product((1, -1), repeat=5):
    ns = [0.5 * (C.G[p] + 1j * s * C.G[q]) for (p, q), s in zip(pairs, signs)]
    Mx = np.vstack(ns)
    u, s_, vt = np.linalg.svd(Mx)
    null = vt[np.sum(s_ > 1e-9):].conj().T
    assert null.shape[1] == 1
    v = null[:, 0]
    g11 = np.real(v.conj() @ C.G11 @ v)
    a = np.real(v.conj() @ C.A32 @ v)
    vacua[signs] = (v, round(g11), round(a))
inR = [s for s, (v, g, a) in vacua.items() if g == 1 and a == -1]
inL = [s for s, (v, g, a) in vacua.items() if g == 1 and a == 1]
s0 = inR[0]
v0 = C.W.conj().T @ vacua[s0][0]
# a second pure weight vector in the same half, differing in BOTH a V6 pair pattern (two flips) and the V4 pattern (two flips)
s1 = tuple(-x for x in s0[:2]) + (-s0[2], -s0[3], s0[4])
v1 = C.W.conj().T @ vacua[s1][0]
assert vacua[s1][1] == 1 and vacua[s1][2] == -1
w = (v0 + v1) / np.sqrt(2)
gens_soC = L0 + [1j * X for X in L0]
P(f"  pure spinor v0 (D5-type, A = -1 half): annihilator dim {annihilator_dim(v0)}; entangled w = (v0 + v1)/sqrt2 "
  f"(E-type, same half): annihilator dim {annihilator_dim(w)}; v1 annihilator dim {annihilator_dim(v1)}")
vr = rng.normal(size=16) + 1j * rng.normal(size=16)
P(f"  real orbit dimension under so(10,C)_R at v0: {tangent_dim(gens_soC, v0)}, at w: {tangent_dim(gens_soC, w)}, "
  f"at a random v: {tangent_dim(gens_soC, vr)} (of 32)")
P(f"  real orbit dimension under so(6,4) at v0: {tangent_dim(L0, v0)}, at w: {tangent_dim(L0, w)}")
P(f"  under su(8,8): at v0: {tangent_dim(to_mat(S_rand.Q), v0)}, at w: {tangent_dim(to_mat(S_rand.Q), w)}")

# ------------------------------------------------------------------ R5: irreducibility of Lambda^4 V under so(6,4)
P("")
P("R5  Lambda^4 V under so(6,4), realised on the 210 Clifford 4-forms (adjoint action on the 32)")
F4 = np.array([C.prod(I) for I in four])          # 210 x 32 x 32, trace-orthogonal, tr(F^dag F) = 32
F4v = F4.reshape(210, -1)


def coeffs(M):
    return (F4v.conj() @ M.ravel()) / 32.0


def ad_matrix(T):
    imgs = np.einsum('ij,njk->nik', T, F4) - np.einsum('nij,jk->nik', F4, T)
    return (F4v.conj() @ imgs.reshape(210, -1).T) / 32.0   # column n = coefficients of [T, F_n]


Rgen = {}
for k, Lk in C.L32.items():
    R = ad_matrix(Lk)
    assert np.allclose(R.imag, 0)
    Rgen[k] = R.real
recon = max(np.linalg.norm(np.einsum('i,ijk->jk', Rgen[k][:, j], F4) - (C.L32[k] @ F4[j] - F4[j] @ C.L32[k]))
            for k in list(Rgen)[:3] for j in range(0, 210, 37))
P(f"  the adjoint action closes on the 4-forms (reconstruction residual {recon:.1e})")
su4 = [Rgen[(a, b)] for a, b in itertools.combinations(V6, 2)]
boosts = [Rgen[(a, b)] for a, b in itertools.combinations(range(10), 2) if (a in V4) != (b in V4)]
# su(2)_+ and su(2)_-: tau = (L_ab +- L_ab A32)/2 for a, b in V4 (L_ab A32 is again an so(4) generator)
taup, taum = [], []
for a, b in itertools.combinations(V4, 2):
    La = C.L32[(a, b)]
    for sgn, lst in ((1, taup), (-1, taum)):
        T = 0.5 * (La + sgn * La @ C.A32)
        lst.append(ad_matrix(T).real)
cas4 = -sum(R @ R for R in su4) / 2.0          # su(4) Casimir, C2(4) = 15/8 scale
casp = -sum(R @ R for R in taup) / 2.0         # j(j+1), each su(2) generator counted twice in the six tau's
casm = -sum(R @ R for R in taum) / 2.0
for M_ in (cas4, casp, casm):
    assert np.allclose(M_, M_.T)
wv, Uv = np.linalg.eigh(cas4 + 1e2 * casp + 1e4 * casm)
keys = np.round(wv, 6)
blocks = []
for kk in sorted(set(keys)):
    Q = Uv[:, keys == kk]
    lab = tuple(round(float(np.mean(np.diag(Q.T @ M_ @ Q))), 4) for M_ in (cas4, casp, casm))
    blocks.append((lab, Q))
P("  PS blocks of Lambda^4 V (C2 su4, j(j+1)_+, j(j+1)_-) : dim  -> " +
  "; ".join(f"{lab}: {Q.shape[1]}" for lab, Q in blocks))
# commutant of the compact part: one projector per block, plus the complex structure on the complex-type block.
# J = left multiplication by the V6 volume element (commutes with so(6) + so(4), squares to -1, preserves m4 = 1 forms)
vol6 = np.linalg.multi_dot([C.G[a] for a in V6])
Jm = np.array([coeffs(vol6 @ Fi) for Fi in F4]).T
idx1_chk = [n for n, I in enumerate(four) if m4(I) == 1]
J_closes = np.allclose(np.einsum('i,ijk->jk', Jm[:, idx1_chk[0]], F4), vol6 @ F4[idx1_chk[0]])
idx1 = [n for n, I in enumerate(four) if m4(I) == 1]
J1 = np.zeros((210, 210))
J1[np.ix_(idx1, idx1)] = Jm.real[np.ix_(idx1, idx1)]
cands = [Q @ Q.T for lab, Q in blocks] + [J1]
comp_ok = max(np.linalg.norm(Ck @ R - R @ Ck) for Ck in cands for R in su4 + taup + taum)
J_ok = np.allclose(J1 @ J1, -sum(Q @ Q.T for lab, Q in blocks if Q.shape[1] == 80))
P(f"  {len(cands)} candidate commutant elements of so(6)+so(4) (6 projectors + J on the 80-dim block); "
  f"max commutator with the compact generators {comp_ok:.1e}; J^2 = -1 on the 80: {J_ok}; "
  f"J maps m4 = 1 four-forms to four-forms: {J_closes}")
Mx = np.vstack([np.array([(Ck @ R - R @ Ck).ravel() for Ck in cands]).T for R in boosts])
sv = np.linalg.svd(Mx, compute_uv=False)
P(f"  singular values of the boost constraints on the 7 coefficients: {np.round(sv, 6)}")
P(f"  commutant of all of so(6,4) on Lambda^4 V: real dimension {int(np.sum(sv < 1e-8))} (1 = absolutely irreducible)")


def cyclic_dim(v):
    S = RealSpan(210)
    new = S.add(v[None, :])
    gens = list(Rgen.values())
    while new.shape[0]:
        cand = np.vstack([new @ R.T for R in gens])
        new = S.add(cand)
    return S.dim()


cyc = {}
for I in four:
    cyc.setdefault(m4(I), cyclic_dim(np.eye(210)[four.index(I)]))
P(f"  so(6,4)-module generated by one coordinate 4-form, by m4: {cyc}")

# ------------------------------------------------------------------ R6: a complex-coefficient level-one element
P("")
P("R6  level-one element with a non-real overall phase (outside the su(8,8) real form)")
report_closure("so(6,4) + exp(i pi/5) x (random real 4-form)", L0 + [np.exp(1j * np.pi / 5) * x_rand], check_form=True)
P(f"  (dim_R sl(16,C) = 510)")
P("")
P(f"total time {time.time() - t0:.0f}s")
print("\n".join(out))
