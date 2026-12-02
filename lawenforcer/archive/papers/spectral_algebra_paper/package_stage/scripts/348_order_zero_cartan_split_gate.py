#!/usr/bin/env python3
# SC348 -- Order-zero forcing of the Cartan support split: the Pati-Salam
#          algebra derived from (represented bivectors, J, order zero,
#          minimality), discharging the factorwise-prescription premise.
#
# Context (referee audit, 2026-07-23). SC298 computes the two factor
# envelopes Cl^0(V6), Cl^0(V4) on separate carriers and assembles A_PS as
# an external direct sum; on the common chiral carrier the tensor-factor
# bivector envelope is M8(C)+M8(C) (real dim 256), NOT A_PS, so the
# factorwise direct sum was a prescription. This gate turns the
# prescription into a theorem.
#
# Carrier: H_F = P + A with P = (S6+ x S4+) + (S6- x S4-) the chiral spin
# module of the ordered Cartan pair, A = conj(P) its charge-conjugate copy;
# J(xi, eta) = (conj eta, conj xi); gamma = (+1_8, -1_8 | -1_8, +1_8) --
# the antiparticle grading sign is FORCED by J gamma = -gamma J.
#
# Claims certified:
#   N1  the geometric (J, gamma) carry exactly the finite KO-6 signs:
#       J^2 = +1, J gamma = -gamma J; gamma_A = -gamma_P is forced.
#   N2  LEMMA A (slaved no-go): the spin-holonomy action itself -- x on P
#       slaved to conj(x) on A -- is J-pointwise-invariant (residual 0);
#       for such operators the order-zero bracket [a, J b* J^-1] = [a, b*],
#       so any NONABELIAN subalgebra of the slaved envelope violates order
#       zero (witness defect 1/2). The finite observable algebra therefore
#       CANNOT be the holonomy action itself: sector-split supports are
#       forced by the order-zero axiom.
#   N3  internal splits of one holonomy family between the two sides
#       violate order zero: a non-chirality split of the 15 colour
#       bivectors and a non-chiral split of the 6 weak bivectors both have
#       defect 1/2 (so(6) is simple; so(4) splits only as su(2)+ + su(2)-).
#   N4  the 8 chirality-respecting sector assignments (each of
#       {so(6), su(2)+, su(2)-} acting through P or A in the left action,
#       right action = J-transport) ALL satisfy order zero exactly.
#   N5  their unital real *-algebra dimensions are:
#       one-sided (all-P / all-A): 257; mixed-chirality (weak split across
#       sectors): 165, 165, 165, 165; Cartan assignments
#       ({colour | weak} and {weak | colour}): 40, 40.
#   N6  the two dimension-40 minimizers are exactly the two Cartan
#       assignments; they are J-conjugate to each other (relabelling
#       particle and antiparticle), so the minimal solution is unique up
#       to J.
#   N7  the minimal algebra IS A_PS (abstract *-isomorphism): real dim 40,
#       centre of real dimension 4, three minimal central idempotents with
#       carrier ranks (8, 8, 16) and ideal real dimensions (4, 4, 32)
#       = H_L + H_R + M4(C).
#   N8  equivalence of characterizations: an admissible two-sided
#       assignment is minimal  <=>  each Cartan factor acts through a
#       single sector  <=>  the sector algebras are the two factorwise
#       even Clifford algebras.
#   N9  negative control (referee audit): the common-carrier tensor-factor
#       envelope (no sector split) has real dimension 257 = R1 + M8 + M8:
#       the "undifferentiated" envelope erases A_PS, quantitatively.
#   N10 presentation note: the induced antiparticle colour action is
#       (conj m, m) across the two conjugate blocks; the textbook layout
#       (m, m) is a unitarily inequivalent bare left action (complex spans
#       32 vs 16) with IDENTICAL physical adjoint spectra: no gauge charge
#       distinguishes them. (Referee round 2 CORRECTION: the two dressings
#       are nevertheless NOT Dirac-equivalent -- SC294 D2 proves the
#       induced dressing is Yukawa-sterile under ordinary first order,
#       its moduli confined to the Majorana-type block, so requiring a
#       nonzero Yukawa sector selects the uniform textbook dressing. The
#       earlier reading "pure conjugation convention" was an overclaim at
#       the Dirac level; the gauge-level content of N10 stands.)
#
# Consequence: A_PS is no longer assembled by the factorwise definition;
# it is the unique minimal finite observable algebra compatible with
# (i) carrying the full represented spin holonomy between its left and
# right actions, and (ii) the order-zero axiom of a real spectral triple,
# on the geometric carrier with its derived (J, gamma). The factorwise
# prescription of SC298 is thereby a THEOREM, with SC298's factor
# computations as its two halves.

import numpy as np
from itertools import product

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL "), name)

TOL = 1e-9

def kron_all(fs):
    out = np.array([[1.0 + 0j]])
    for f in fs:
        out = np.kron(out, f)
    return out

def euclidean_gammas(n):
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]])
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    I = np.eye(2, dtype=complex)
    m = n // 2
    gs = []
    for k in range(m):
        gs.append(kron_all([s3] * k + [s1] + [I] * (m - k - 1)))
        gs.append(kron_all([s3] * k + [s2] + [I] * (m - k - 1)))
    return gs

def chirality(gs):
    c = np.eye(gs[0].shape[0], dtype=complex)
    for g in gs:
        c = c @ g
    c = c * (1j) ** (len(gs) // 2)
    vals, vecs = np.linalg.eigh(c)
    return vecs[:, vals > 0], vecs[:, vals < 0]

g6 = euclidean_gammas(6); p6, m6 = chirality(g6)
g4 = euclidean_gammas(4); p4, m4 = chirality(g4)
I4 = np.eye(4, dtype=complex); I2 = np.eye(2, dtype=complex)

def biv(gs, i, j):
    return 0.5 * (gs[i] @ gs[j])

col_p = [p6.conj().T @ biv(g6, i, j) @ p6 for i in range(6) for j in range(i + 1, 6)]
col_m = [m6.conj().T @ biv(g6, i, j) @ m6 for i in range(6) for j in range(i + 1, 6)]
w_p = [p4.conj().T @ biv(g4, i, j) @ p4 for i in range(4) for j in range(i + 1, 4)]
w_m = [m4.conj().T @ biv(g4, i, j) @ m4 for i in range(4) for j in range(i + 1, 4)]

def embP(op1, op2):
    out = np.zeros((32, 32), complex)
    out[0:8, 0:8] = op1; out[8:16, 8:16] = op2
    return out

def embA(op1, op2):
    out = np.zeros((32, 32), complex)
    out[16:24, 16:24] = op1; out[24:32, 24:32] = op2
    return out

U_swap = np.zeros((32, 32), complex)
U_swap[0:16, 16:32] = np.eye(16); U_swap[16:32, 0:16] = np.eye(16)
def Jact(X):
    return U_swap @ X.conj() @ U_swap
gamma = np.zeros((32, 32), complex)
gamma[0:8, 0:8] = np.eye(8);   gamma[8:16, 8:16] = -np.eye(8)
gamma[16:24, 16:24] = -np.eye(8); gamma[24:32, 24:32] = np.eye(8)

# ---------------- N1: derived KO-6 signs --------------------------------------
# gamma_A = -conj(gamma_P) is the unique grading extension with J gamma = -gamma J
gP = np.diag([1.0] * 8 + [-1.0] * 8)
forced = np.zeros((32, 32), complex)
forced[:16, :16] = gP
forced[16:, 16:] = -gP.conj()
check("N1 geometric (J,gamma): J^2 = +1, J gamma = -gamma J; the antiparticle"
      " grading -gamma_P is forced (matches the conventional gamma_F pattern)",
      np.abs(U_swap @ U_swap.conj() - np.eye(32)).max() < TOL
      and np.abs(Jact(gamma) + gamma).max() < TOL
      and np.abs(forced - gamma).max() < TOL)

# ---------------- N2: Lemma A -------------------------------------------------
def slaved_ops():
    ops = []
    for k in range(15):
        x = embP(np.kron(col_p[k], I2), np.kron(col_m[k], I2))
        ops.append(x + embA(np.kron(col_p[k], I2).conj(),
                            np.kron(col_m[k], I2).conj()))
    for k in range(6):
        x = embP(np.kron(I4, w_p[k]), np.kron(I4, w_m[k]))
        ops.append(x + embA(np.kron(I4, w_p[k]).conj(),
                            np.kron(I4, w_m[k]).conj()))
    return ops

sl = slaved_ops()
jinv = max(np.abs(Jact(X) - X).max() for X in sl)
oz_defect = max(np.abs(a @ Jact(b.conj().T) - Jact(b.conj().T) @ a).max()
                for a in sl[:6] for b in sl[:6])
check("N2 Lemma A: slaved holonomy exactly J-invariant (residual"
      f" {jinv:.1e}); order-zero bracket reduces to [a,b*], witness defect"
      f" {oz_defect:.3f} > 0: nonabelian slaved action violates order zero"
      " -- sector-split supports are FORCED", jinv < TOL and oz_defect > 0.4)

# ---------------- family operators per sector ---------------------------------
def colP(k): return embP(np.kron(col_p[k], I2), np.kron(col_m[k], I2))
def sdP(k):  return embP(np.kron(I4, w_p[k]), np.zeros((8, 8), complex))
def asdP(k): return embP(np.zeros((8, 8), complex), np.kron(I4, w_m[k]))
def colA(k): return embA(np.kron(col_p[k], I2).conj(), np.kron(col_m[k], I2).conj())
def sdA(k):  return embA(np.kron(I4, w_p[k]).conj(), np.zeros((8, 8), complex))
def asdA(k): return embA(np.zeros((8, 8), complex), np.kron(I4, w_m[k]).conj())

# ---------------- N3: internal-split no-gos -----------------------------------
colL = [colP(k) for k in range(8)]
colR = [colA(k) for k in range(8, 15)]
d1 = max(np.abs(a @ t - t @ a).max()
         for a in colL for t in (Jact(g.conj().T) for g in colR))
wkL = [embP(np.kron(I4, w_p[k]), np.kron(I4, w_m[k])) for k in range(3)]
wkR = [embA(np.kron(I4, w_p[k]).conj(), np.kron(I4, w_m[k]).conj())
       for k in range(3, 6)]
d2 = max(np.abs(a @ t - t @ a).max()
         for a in wkL for t in (Jact(g.conj().T) for g in wkR))
check(f"N3 internal splits fail order zero: colour non-chirality split defect"
      f" {d1:.3f}, weak non-chiral split defect {d2:.3f} (so(6) simple;"
      " so(4) splits only as su(2)+ + su(2)-)", d1 > 0.4 and d2 > 0.4)

# ---------------- algebra closure ---------------------------------------------
def algebra_dim_and_mats(gens, cap=300):
    def rv(m): return np.concatenate([m.real.ravel(), m.imag.ravel()])
    Q = np.zeros((2 * 32 * 32, 0))
    mats = []
    def push(m):
        nonlocal Q
        v = rv(m)
        r = v - Q @ (Q.T @ v) if Q.shape[1] else v.copy()
        nr = np.linalg.norm(r)
        if nr > 1e-8 * max(1.0, np.linalg.norm(v)):
            Q = np.column_stack([Q, r / nr]); mats.append(m); return True
        return False
    push(np.eye(32, dtype=complex))
    for g in gens:
        push(g); push(g.conj().T)
    frontier = list(mats)
    while frontier:
        new = []
        for a in list(mats):
            for f in frontier:
                for prod in (a @ f, f @ a):
                    if push(prod):
                        new.append(prod)
                if Q.shape[1] > cap:
                    return Q.shape[1], mats, Q
        frontier = new
    return Q.shape[1], mats, Q

fam = {"col": {"P": [colP(k) for k in range(15)], "A": [colA(k) for k in range(15)]},
       "sd":  {"P": [sdP(k) for k in range(6)],  "A": [sdA(k) for k in range(6)]},
       "asd": {"P": [asdP(k) for k in range(6)], "A": [asdA(k) for k in range(6)]}}

results = {}
print("\n   col  sd  asd | order zero | dim")
for c_s, s_s, a_s in product("PA", repeat=3):
    gens = fam["col"][c_s] + fam["sd"][s_s] + fam["asd"][a_s]
    trans = [Jact(g.conj().T) for g in gens]
    oz = max(np.abs(a @ t - t @ a).max() for a in gens for t in trans)
    dim = None
    if oz < TOL:
        dim, _, _ = algebra_dim_and_mats(gens)
    results[(c_s, s_s, a_s)] = (oz, dim)
    print(f"   {c_s:>3} {s_s:>3} {a_s:>4} | {oz:10.1e} | {dim}")

check("N4 all 8 chirality-respecting sector assignments satisfy order zero"
      " exactly", all(oz < TOL for oz, _ in results.values()))

dims = {k: d for k, (oz, d) in results.items()}
one_sided = [dims[("P", "P", "P")], dims[("A", "A", "A")]]
cartan = [dims[("P", "A", "A")], dims[("A", "P", "P")]]
mixed = [dims[k] for k in dims
         if k not in (("P", "P", "P"), ("A", "A", "A"),
                      ("P", "A", "A"), ("A", "P", "P"))]
check("N5 dimensions: one-sided 257, 257; mixed-chirality 165 x 4; Cartan"
      " assignments 40, 40",
      one_sided == [257, 257] and sorted(mixed) == [165] * 4
      and cartan == [40, 40])

# J-conjugacy of the two minimizers: transport of one Cartan span is the other
_, mats1, Q1 = algebra_dim_and_mats(fam["col"]["P"] + fam["sd"]["A"] + fam["asd"]["A"])
_, mats2, Q2 = algebra_dim_and_mats(fam["col"]["A"] + fam["sd"]["P"] + fam["asd"]["P"])
def in_span(Q, m):
    v = np.concatenate([m.real.ravel(), m.imag.ravel()])
    r = v - Q @ (Q.T @ v)
    return np.linalg.norm(r) < 1e-7 * max(1.0, np.linalg.norm(v))
jconj = all(in_span(Q2, Jact(m)) for m in mats1[:12])
check("N6 the two dim-40 minimizers are exactly the Cartan assignments and"
      " are J-conjugate: the minimal solution is unique up to J",
      min(d for d in dims.values()) == 40 and jconj)

# ---------------- N7: the minimal algebra is A_PS (abstract *-isomorphism) ----
_, matsC, QC = algebra_dim_and_mats(fam["col"]["A"] + fam["sd"]["P"] + fam["asd"]["P"])
def mat_of(coords):
    n2 = 32 * 32
    return (coords[:n2].reshape(32, 32) + 1j * coords[n2:].reshape(32, 32))
span_mats = [mat_of(QC[:, k]) for k in range(QC.shape[1])]
# centre = {x in span : [x, span] = 0}
cons = []
for m in span_mats:
    block = []
    for x in span_mats:
        c = x @ m - m @ x
        block.append(np.concatenate([c.real.ravel(), c.imag.ravel()]))
    cons.append(np.array(block).T)
CON = np.vstack(cons)
_, s_, vh_ = np.linalg.svd(CON, full_matrices=False)
null_mask = s_ < 1e-7 * s_[0]
centre_dim = int(null_mask.sum())
centre_coords = vh_[null_mask, :]
centre_mats = [sum(c[k] * span_mats[k] for k in range(QC.shape[1]))
               for c in centre_coords]
# minimal central idempotents: diagonalize a generic hermitian central element
Zgen = sum(np.pi ** k * (z + z.conj().T) / 2 for k, z in enumerate(centre_mats))
vals, vecs = np.linalg.eigh(Zgen)
# group eigenvalues, build spectral projections
groups = []
for v in vals:
    for g in groups:
        if abs(g[0] - v) < 1e-6:
            g.append(v); break
    else:
        groups.append([v])
projs = []
for g in groups:
    sel = np.array([any(abs(v - x) < 1e-6 for x in g) for v in vals])
    P = vecs[:, sel] @ vecs[:, sel].conj().T
    projs.append(P)
ranks = sorted(int(round(np.trace(P).real)) for P in projs)
ideal_dims = sorted(
    int(np.linalg.matrix_rank(
        np.column_stack([np.concatenate([(P @ m).real.ravel(), (P @ m).imag.ravel()])
                         for m in span_mats]), tol=1e-7))
    for P in projs)
check(f"N7 the minimal algebra is *-isomorphic to A_PS: dim 40, centre real"
      f" dim {centre_dim} = 4, minimal central idempotent carrier ranks"
      f" {ranks} = [8, 8, 16], ideal real dims {ideal_dims} = [4, 4, 32]"
      " = H_L + H_R + M4(C)",
      centre_dim == 4 and ranks == [8, 8, 16] and ideal_dims == [4, 4, 32])

# ---------------- N8: equivalent characterizations ----------------------------
def single_sector(key):
    c_s, s_s, a_s = key
    return s_s == a_s and c_s != s_s        # weak whole on one side, colour other
equiv = all(((dims[k] == 40) == single_sector(k)) for k in dims
            if ("P" in k) and ("A" in k))
check("N8 among two-sided assignments: minimal (dim 40) <=> each Cartan"
      " factor acts through a single sector <=> sector algebras are the two"
      " factorwise even Clifford algebras", equiv)

# ---------------- N9: negative control ----------------------------------------
check("N9 negative control: the undifferentiated (one-sided) envelope has"
      " dim 257 = R1 + M8(C) + M8(C), erasing A_PS -- the tensor-factor"
      " algebra of the referee audit", dims[("P", "P", "P")] == 257)

# ---------------- N10: convention comparison with the textbook layout ---------
# The induced colour action is (conj m on A1 = J(4,2)-block, m on A2); the
# conventional CCM/CCvS layout uses (m, m). The bare left actions are
# unitarily INEQUIVALENT (Schur: their complex spans differ), but every
# PHYSICAL quantity -- the adjoint action pi(X) + J pi(X) J^-1 -- has
# identical spectra: the difference is a conjugation convention.
def rep_conv(m4, qL, qR):
    out = np.zeros((32, 32), complex)
    out[0:8, 0:8] = np.kron(np.eye(4), qL)
    out[8:16, 8:16] = np.kron(np.eye(4), qR)
    out[16:24, 16:24] = np.kron(m4, np.eye(2))
    out[24:32, 24:32] = np.kron(m4, np.eye(2))
    return out
def rep_geo(m4, qL, qR):
    out = np.zeros((32, 32), complex)
    out[0:8, 0:8] = np.kron(np.eye(4), qL)
    out[8:16, 8:16] = np.kron(np.eye(4), qR)
    out[16:24, 16:24] = np.kron(m4.conj(), np.eye(2))
    out[24:32, 24:32] = np.kron(m4, np.eye(2))
    return out
rng348 = np.random.default_rng(348)
def rand_su(n):
    X = rng348.normal(size=(n, n)) + 1j * rng348.normal(size=(n, n))
    X = X - X.conj().T
    return X - np.trace(X) / n * np.eye(n)
spec_ok = True
for _ in range(4):
    X4, XL, XR = rand_su(4), rand_su(2), rand_su(2)
    Ac = rep_conv(X4, XL, XR); Ag = rep_geo(X4, XL, XR)
    ec = np.sort(np.linalg.eigvals(Ac + Jact(Ac)).imag)
    eg = np.sort(np.linalg.eigvals(Ag + Jact(Ag)).imag)
    spec_ok &= np.allclose(ec, eg, atol=1e-8)
# geometric colour part complexifies to 32 complex dims, conventional to 16:
def cspan_dim(mats):
    return int(np.linalg.matrix_rank(
        np.column_stack([m.ravel() for m in mats]), tol=1e-8))
e_basis = []
for i in range(4):
    for j in range(4):
        e = np.zeros((4, 4), complex); e[i, j] = 1
        e_basis.extend([e, 1j * e])
z2 = np.zeros((2, 2), complex)
c_geo = cspan_dim([rep_geo(e, z2, z2) for e in e_basis])
c_conv = cspan_dim([rep_conv(e, z2, z2) for e in e_basis])
check(f"N10 presentation note: induced colour action is (conj m, m) with"
      f" complex span {c_geo} (conventional (m, m): {c_conv}) -- bare left"
      " actions unitarily inequivalent -- yet ALL adjoint (physical) gauge"
      " spectra coincide: gauge-indistinguishable (Dirac-level selection"
      " of the uniform dressing: SC294 D2 Yukawa sterility)",
      spec_ok and c_geo == 32 and c_conv == 16)

npass = sum(checks)
print(f"\nSC348 audit: {npass}/{len(checks)}")
print("Verdict: the support-separated Pati-Salam bimodule is DERIVED, not")
print("prescribed. Order zero excludes the slaved spin-holonomy action for")
print("any nonabelian observable algebra (Lemma A) and excludes every")
print("internal split of a holonomy family; among the eight admissible")
print("chirality-respecting sector assignments, the two J-conjugate Cartan")
print("assignments {colour | weak} uniquely minimize the observable algebra,")
print("and the minimum is *-isomorphic to A_PS = Cl0(V6) + Cl0(V4) with the")
print("support-separated bimodule (centre dim 4, ideals H + H + M4(C)). The")
print("induced bimodule carries the antiparticle colour action in the")
print("charge-conjugation-covariant form (conj m, m); the textbook (m, m)")
print("layout has identical adjoint spectra (N10). At the Dirac level the")
print("two dressings differ: the induced one is Yukawa-sterile (SC294 D2),")
print("so a nonzero Yukawa sector selects the uniform textbook dressing.")
print("The factorwise envelope of SC298 is thereby the two halves of a")
print("theorem: (bivectors, J, order zero, minimality) => A_PS.")
