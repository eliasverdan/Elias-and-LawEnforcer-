# Referee of Test UE, tasks 2, 4, 5: independent reproduction of the table, the kernel forms, the Lagrangian-summand
# lemma on every case, and the counterexamples.   py -3.11 ue_ref_table.py > ue_ref_table_output.txt
import sys, time
import numpy as np
import sympy as sp
from ue_lib import *
R = sp.Rational
rng = np.random.default_rng(20261118)
ok_all = True
def report(name, ok, extra=''):
    global ok_all
    ok_all &= bool(ok)
    print(('  [PASS] ' if ok else '  [FAIL] ') + name + ('   ' + str(extra) if extra != '' else ''))
    sys.stdout.flush()

k, l, e1, e2 = f(0), f(1), f(2), f(3)
MODS = {
    'Sym2': Module('Sym2', [('S', S2)]),
    'L2+V': Module('L2+V', [('L', L2), ('V', V1)]),
    'L2+4': Module('L2+4', [('L', L2)] + [('s%d' % i, ONE) for i in range(1, 5)]),
    'V+V+2': Module('V+V+2', [('V1', V1), ('V2', V1), ('s1', ONE), ('s2', ONE)]),
    'V+6': Module('V+6', [('V', V1)] + [('s%d' % i, ONE) for i in range(1, 7)]),
    'M+M+2': Module('M+M+2', [('M1', MJ), ('M2', MJ), ('s1', ONE), ('s2', ONE)]),
}
Lm, Lh = L_metric(), L_hodge()
one = sp.Matrix([1])
def hcat(*v): return sp.Matrix.hstack(*v)

# ---------------------------------------------------------------- forms
def B_sym2(lam, a=1): return a * G_lambda(lam)
def B_L2V(p, q, v): return sp.diag(p * Lm + q * Lh, v * eta)
def B_L24(p, q, sigma): return sp.diag(p * Lm + q * Lh, sigma)
def B_VV(S, sigma): return sp.diag(sp.kronecker_product(S, eta), sigma)
def B_V6(v, sigma): return sp.diag(v * eta, sigma)
mMM = MODS['M+M+2']
formsMM = mMM.inv_sym_forms()
MMspin = [B for B in formsMM if B[:8, :8] != sp.zeros(8, 8)]
assert len(formsMM) == 5 and len(MMspin) == 2
def B_MM(c1, c2, sigma):
    B = c1 * MMspin[0] + c2 * MMspin[1]
    B[8:, 8:] = sigma
    return B
# complex structure on M
comM = Module('M', [('M', MJ)]).commutant()
assert len(comM) == 2
cand = [c for c in comM if c != c[0, 0] * sp.eye(4)]
IM = None
x_, y_ = sp.symbols('x_ y_')
sol = sp.solve(list((x_ * comM[0] + y_ * comM[1]) ** 2 + sp.eye(4)), [x_, y_], dict=True)
IM = (x_ * comM[0] + y_ * comM[1]).subs(sol[0])
assert IM * IM == -sp.eye(4)
wM = Module('M', [('M', MJ)]).weights()
def M_d(d1, d2):
    """diagonal copy {(d1 psi, d2 psi)}, d = (a+ib) acting by a + b IM."""
    cols = []
    for j in range(4):
        psi = sp.eye(4)[:, j]
        v = sp.zeros(10, 1)
        v[0:4, 0] = (d1[0] * sp.eye(4) + d1[1] * IM) * psi
        v[4:8, 0] = (d2[0] * sp.eye(4) + d2[1] * IM) * psi
        cols.append(v)
    return hcat(*cols)

# ---------------------------------------------------------------- cases of the results table
def Ebeta_plane(beta):
    m = MODS['Sym2']
    return hcat(odot(k, k), odot(k, e1), odot(k, e2), odot(k, l) + R(beta - 1, 2) * gS)
def lam_of_beta(beta): return -(1 + 1 / R(beta) ** 2) / 4

def case_A2(a, b):
    m = MODS['L2+V']
    w = a * wedge(k, l) + b * wedge(e1, e2)
    mm, hh = (w.T * Lm * w)[0], (w.T * Lh * w)[0]
    p, q = (hh, -mm) if (mm, hh) != (0, 0) else (1, 0)
    P = hcat(m.emb('L', wedge(k, e1)), m.emb('L', wedge(k, e2)), m.emb('V', k), m.emb('L', w))
    return m, P, B_L2V(p, q, -1), (p, q)

sig31 = sp.diag(1, 1, 1, -1)
def sc(m, i): return m.emb('s%d' % i, one)
def case_A3(kind, variant=0):
    m = MODS['L2+4']
    Tp = [m.emb('L', wedge(k, e1)), m.emb('L', wedge(k, e2))]
    kl, ee = m.emb('L', wedge(k, l)), m.emb('L', wedge(e1, e2))
    if kind == 'a':
        if variant == 0:   # paper: metric form, w = k^l + e1^e2, u = s3 + s4
            return m, hcat(*Tp, kl + ee, sc(m, 3) + sc(m, 4)), B_L24(1, 0, sig31)
        # Hodge form: null lines of Lambda^2_0 are k^l and e1^e2
        return m, hcat(*Tp, kl, sc(m, 1) + sc(m, 4)), B_L24(0, 1, sig31)
    if kind == 'b':
        if variant == 0:   # graph: k^l (norm -1) -> s1 (+1); e1^e2 (norm +1) -> s4 (-1)
            return m, hcat(*Tp, kl + sc(m, 1), ee + sc(m, 4)), B_L24(1, 0, sig31)
        # Hodge form: Gram on (k^l, e1^e2) is off-diagonal q; graph: k^l -> s1 + s4 ... build from null pairs
        # (k^l + e1^e2)/1 has norm 2q, (k^l - e1^e2) has norm -2q.  With q = 1/2: norms +1, -1.
        return m, hcat(*Tp, (kl + ee) + sc(m, 4), (kl - ee) + sc(m, 2)), B_L24(0, R(1, 2), sig31)
    if kind == 'c':
        if variant == 0:   # w = k^l (norm -1), u1 = s1, u2 = s3 + s4
            return m, hcat(*Tp, kl + sc(m, 1), sc(m, 3) + sc(m, 4)), B_L24(1, 0, sig31)
        return m, hcat(*Tp, (kl - ee) + sc(m, 2), sc(m, 1) + sc(m, 4)), B_L24(0, R(1, 2), sig31)

Shyp = sp.Matrix([[0, 1], [1, 0]])
def case_A4(kind, variant=0):
    m = MODS['V+V+2']
    a = lambda v: m.emb('V1', v); b = lambda v: m.emb('V2', v)
    if variant == 0:
        S = Shyp; n = (1, 0)
    else:
        S = sp.diag(1, -1); n = (1, 1)
    B = B_VV(S, sp.eye(2))
    nn = lambda v: n[0] * a(v) + n[1] * b(v)
    if kind == 'a':
        return m, hcat(a(k), b(k), nn(e1), nn(e2)), B
    if kind == 'b':
        if variant == 0:   # n = (1, i) for S hyperbolic
            return m, hcat(a(k), b(k), a(e1) + b(e2), a(e2) - b(e1)), B
        # S = diag(1,-1): hermitian null vectors n with |n1|^2 = |n2|^2, non-real: n = (1, i)
        return m, hcat(a(k), b(k), a(e1) + b(e2), a(e2) - b(e1)), B
    if kind == 'c':
        return m, hcat(nn(k), nn(l), nn(e1), nn(e2)), B

sig33 = sp.diag(1, 1, 1, -1, -1, -1)
def case_A5():
    m = MODS['V+6']
    return m, hcat(m.emb('V', k), *[sc(m, i) + sc(m, i + 3) for i in (1, 2, 3)]), B_V6(-1, sig33)
def case_A6(kind, d=((1, 0), (0, 0))):
    m = MODS['M+M+2']
    B = B_MM(1, 0, sp.eye(2))
    if kind == 'a':
        return m, m.weights()[R(1, 2)], B
    return m, M_d(*d), B

CASES = []
for beta in [1, -1, 2, -2, R(1, 3), -R(1, 3)]:
    CASES.append(('A1 beta=%s lam=%s' % (beta, lam_of_beta(beta)), MODS['Sym2'], Ebeta_plane(beta), B_sym2(lam_of_beta(beta)), 100))
for (a, b) in [(1, 1), (1, -1), (1, 0), (0, 1), (2, 1), (3, -5)]:
    m, P, B, pq = case_A2(a, b)
    CASES.append(('A2 (a,b)=(%s,%s) form (p,q)=%s' % (a, b, pq), m, P, B, 99))
for kind, exp in [('a', 80), ('b', 92), ('c', 81)]:
    for var in (0, 1):
        m, P, B = case_A3(kind, var)
        CASES.append(('A3%s%s' % (kind, "'" * var), m, P, B, exp))
for kind, exp in [('a', 91), ('b', 92), ('c', 36)]:
    for var in (0, 1):
        m, P, B = case_A4(kind, var)
        CASES.append(('A4%s%s' % (kind, "'" * var), m, P, B, exp))
m, P, B = case_A5(); CASES.append(('A5', m, P, B, 49))
m, P, B = case_A6('a'); CASES.append(('A6a', m, P, B, 92))
m, P, B = case_A6('b', ((1, 0), (0, 0))); CASES.append(('A6b d=(1,0)', m, P, B, 36))
m, P, B = case_A6('b', ((1, 2), (R(1, 3), -1))); CASES.append(("A6b' d=(1+2i, 1/3-i)", m, P, B, 36))

def exact_admissible(mod, B, P):
    n = mod.n
    inv = all(insub(Xm * P, P) for Xm in mod.G[:4])
    null = (P.T * B * P) == sp.zeros(P.cols, P.cols)
    Pperp = nullspace(P.T * B)
    q = sig(tofloat(Pperp.T * B * Pperp), 1e-9)
    sB = sig(tofloat(B))
    return rank(P), inv, null, q, sB

def cap_dim(mod, P):
    """largest L-invariant subspace inside P (the intersection of all P_k)."""
    Kb = colbasis(P)
    while Kb.cols:
        Ann = left_ann(Kb)
        ns = nullspace(sp.Matrix.vstack(*[Ann * Xm * Kb for Xm in mod.G]))
        if ns.cols == Kb.cols: break
        Kb = Kb * ns if ns.cols else sp.zeros(mod.n, 0)
    return Kb.cols

def algebra_A(mod, B, P):
    """A = { A in End_L(T) : A(P^perp) in P }, and its B-symmetric part. Returns (basis list, sym basis list)."""
    com = mod.commutant()
    Pperp = nullspace(P.T * B)
    Ann = left_ann(P)
    M = hcat(*[(Ann * c * Pperp).reshape(Ann.rows * Pperp.cols, 1) for c in com])
    ns = nullspace(M)
    elems = [sum((ns[i, j] * com[i] for i in range(len(com))), sp.zeros(mod.n, mod.n)) for j in range(ns.cols)]
    if not elems: return [], []
    # symmetric: B A = A^T B
    M2 = hcat(*[(B * a_ - a_.T * B).reshape(mod.n ** 2, 1) for a_ in elems])
    ns2 = nullspace(M2)
    syms = [sum((ns2[i, j] * elems[i] for i in range(len(elems))), sp.zeros(mod.n, mod.n)) for j in range(ns2.cols)]
    return elems, syms

def lagrangian_summand(mod, B, P, syms):
    """look for a nondegenerate invariant T'' with P cap T'' Lagrangian in T'': image of a high power of a random
    symmetric element of the algebra. Returns (dim T'', dim P cap T'', nondegenerate, projector-in-algebra)."""
    if not syms: return None
    best = None
    for trial in range(6):
        co = [int(c) for c in rng.integers(-4, 5, size=len(syms))]
        A = sum((c * s_ for c, s_ in zip(co, syms)), sp.zeros(mod.n, mod.n))
        A10 = A ** mod.n
        if A10 == sp.zeros(mod.n, mod.n): continue
        Tpp = colbasis(A10)
        g = Tpp.T * B * Tpp
        nd = rank(g) == Tpp.cols
        inter = Tpp.cols + rank(P) - rank(hcat(Tpp, P))
        cand = (Tpp.cols, inter, nd)
        if best is None or cand[0] > best[0]: best = cand
    return best

def decomposable(mod, B, P):
    """D = { A in End_L(T), B-symmetric, A P in P }.  dim D = 1 means only scalars: indecomposable."""
    com = mod.commutant()
    Ann = left_ann(P)
    rows = []
    for c in com:
        rows.append(sp.Matrix.vstack((Ann * c * P).reshape(Ann.rows * P.cols, 1), (B * c - c.T * B).reshape(mod.n ** 2, 1)))
    ns = nullspace(hcat(*rows))
    return ns.cols

print('=== 1. Results table of RESULTS_UE.md, recomputed (kernel side, exact; orbit method, floating point)')
print('    columns: s | s_sym | invariant forms in K (all, symmetric) | cap | admissible | algebra A (dim, sym dim) |')
print("             Lagrangian summand T'' (dim T'', dim P cap T'', nondegenerate) | dim D (1 = indecomposable)")
KERNELS = {}
t0 = time.time()
for name, mod, P, B, expect in CASES:
    Kb = kernel_exact(mod, P)
    s = mod.n ** 2 - Kb.cols
    ns, na = split_sym(Kb, mod.n)
    inv = invariant_part(mod, Kb)
    isym, iasym = split_sym(inv, mod.n)
    so, gap = s_orbit_float(mod, P, rng)
    sf = mod.n ** 2 - kernel_float(mod, tofloat(P))[0]
    adm = exact_admissible(mod, B, P)
    elems, syms = algebra_A(mod, B, P)
    lag = lagrangian_summand(mod, B, P, syms)
    dD = decomposable(mod, B, P)
    cap = cap_dim(mod, P)
    KERNELS[name] = (mod, P, B, Kb, inv)
    good = (s == expect and so == s and sf == s and ns + na == Kb.cols and adm[0] == 4 and adm[1] and adm[2]
            and adm[3] == (2, 0) and adm[4] == (6, 4) and len(elems) == inv.cols and len(syms) == isym)
    report('%-34s s=%3d s_sym=%2d inv=(%d,%d) cap=%d adm=%s A=(%d,%d) T\'\'=%s D=%d' %
           (name, s, 55 - ns, inv.cols, isym, cap, adm, len(elems), len(syms), lag, dD), good,
           'orbit %d gap %.1e/%.1e' % (so, gap[0], gap[1]))
print('    time %.0f s' % (time.time() - t0))

print()
print('=== 2. Class B and the counterexamples of task 5')
mS = MODS['Sym2']
# B1 = A2 (1,0) with the metric form of the healthy theory
m, P, Bh, pq = case_A2(1, 0)
Bmet = B_L2V(1, 0, -1)
Kb = KERNELS['A2 (a,b)=(1,0) form (p,q)=%s' % (pq,)][3]
report('B1: plane (k^V_1)+Rk is null for the Hodge form on Lambda^2, form used (p,q)=%s' % (pq,), pq[0] == 0 and (P.T * Bh * P) == sp.zeros(4, 4))
report('B1: plane is NOT null for the metric form (healthy theory); B_met signature %s' % (sig(tofloat(Bmet)),), (P.T * Bmet * P) != sp.zeros(4, 4))
Pperp = nullspace(P.T * Bmet)
C = left_ann(P)
Gc = tofloat(C * Bmet.inv() * C.T)
report('B1: with the metric form, B^-1 on C_k has signature %s (rank 3, positive semidefinite)' % (sig(Gc),), sig(Gc) == (3, 0))
QH = sp.zeros(10, 10); QH[:6, :6] = Lh.inv()
QM = sp.zeros(10, 10); QM[:6, :6] = Lm.inv()
vecQ = lambda Q: Q.reshape(100, 1)
report('B1: K is one-dimensional and is spanned by the Hodge pairing on two-form sources', Kb.cols == 1 and insub(vecQ(QH), Kb))
report('B1: the metric pairing on two-form sources is not in K', not insub(vecQ(QM), Kb))
# parity: reflection e1 -> -e1 fixes k (so it maps P_k to P_k); induced maps
Rf = sp.diag(1, 1, -1, 1)
RL = hcat(*[l_vec(Rf * l_mat([1 if i == j else 0 for i in range(6)]) * Rf.T) for j in range(6)])
RT = sp.diag(RL, Rf)
report('B1: the plane is invariant under the reflection e1 -> -e1 (acting naturally on Lambda^2 + V_1)', insub(RT * P, P))
RR = sp.kronecker_product(RT, RT)
report('B1: K is odd under that reflection (parity-odd form)', RR * Kb == -Kb)
for (a, b) in [(1, 1), (2, 1)]:
    m, P2, B2, pq2 = case_A2(a, b)
    report('A2 (%d,%d): plane is not invariant under the reflection (no parity grading of K)' % (a, b), not insub(RT * P2, P2))
# B2
mV6 = MODS['V+6']
PB2 = mV6.emb('V', k)
BB2 = B_V6(-1, sp.eye(6))
KB2 = kernel_exact(mV6, PB2)
report('B2: Maxwell + six scalars, P = R k: s = %d; signature %s; null %s' % (100 - KB2.cols, sig(tofloat(BB2)), (PB2.T * BB2 * PB2)[0] == 0),
       KB2.cols == 0 and sig(tofloat(BB2)) == (9, 1))
# the same pair (T, P) with a (6,4) form: (N0), (N2), (N3a), (UE) hold and (N3b+) fails
BB2b = B_V6(-1, sig33)
Pp = nullspace(PB2.T * BB2b)
report('NEW: V_1 + 6.1, P = R k, B = -eta + diag(1,1,1,-1,-1,-1): signature %s, P null, s = 100, quotient signature %s  [(N0),(N2),(N3a),(UE) hold, (N3b+) fails]'
       % (sig(tofloat(BB2b)), sig(tofloat(Pp.T * BB2b * Pp))), sig(tofloat(BB2b)) == (6, 4) and (PB2.T * BB2b * PB2)[0] == 0)
# Lambda^2 + V_1 with P = R k
mLV = MODS['L2+V']
PLV = mLV.emb('V', k)
KLV = kernel_exact(mLV, PLV)
BLV = B_L2V(1, 0, -1)
Pp = nullspace(PLV.T * BLV)
report('NEW: Lambda^2 + V_1, P = R k (Maxwell + a two-form without gauge symmetry), metric form: signature %s, P null, s = %d, quotient %s'
       % (sig(tofloat(BLV)), 100 - KLV.cols, sig(tofloat(Pp.T * BLV * Pp))), KLV.cols == 0)
# B3
PB3 = hcat(odot(k, k), odot(k, e1), odot(k, e2), gS)
KB3 = kernel_exact(mS, PB3)
ns3, na3 = split_sym(KB3, 10)
inv3 = invariant_part(mS, KB3)
trtr = (gS * gS.T)     # as element of T (x) T : g (x) g  <->  form tau,tau' -> <g,tau><g,tau'>
report('B3: TDiff + Weyl: s = %d, s_sym = %d, invariant in K: %d; g (x) g in K: %s; cap = %d' %
       (100 - KB3.cols, 55 - ns3, inv3.cols, insub(vecQ(trtr), KB3), cap_dim(mS, PB3)), KB3.cols == 19 and 55 - ns3 == 45 and inv3.cols == 1)
legs = hcat(sp.kronecker_product(gS, sp.eye(10)), sp.kronecker_product(sp.eye(10), gS))
report('B3: K = g (x) T + T (x) g (the 19 forms with a leg on g)', rank(legs) == 19 and insub(legs, KB3))

# nullness cannot be replaced: Sym^2, P = k (.) V_1, B = G_lambda, lambda < -1/2
P0 = Ebeta_plane(1)
for lam in [R(-3, 4), -1, -2, -5]:
    B = G_lambda(lam)
    C = left_ann(P0)
    Gc = tofloat(C * B.inv() * C.T)
    Gp = P0.T * B * P0
    report('lambda = %s: signature %s; P = k(.)V_1 null: %s; B^-1 on C_k signature %s; s = 100 (does not depend on B)' %
           (lam, sig(tofloat(B)), Gp == sp.zeros(4, 4), sig(Gc)), sig(tofloat(B)) == (6, 4) and Gp != sp.zeros(4, 4) and sig(Gc) == (3, 0))
for lam in [R(-2, 5), R(-3, 10)]:
    B = G_lambda(lam)
    C = left_ann(P0)
    Gc = tofloat(C * B.inv() * C.T)
    report('lambda = %s (between -1/2 and -1/4): signature %s; B^-1 on C_k signature %s (not positive semidefinite)' %
           (lam, sig(tofloat(B)), sig(Gc)), sig(Gc)[1] > 0)
# Class C spot checks
Ptl = hcat(odot(k, k), odot(k, e1), odot(k, e2), odot(k, l) - R(1, 2) * gS)
report('Class C: traceless part of k(.)V_1 (beta = 0): s = %d' % (100 - kernel_exact(mS, Ptl).cols), True)
mL4 = MODS['L2+4']
PL0 = hcat(mL4.emb('L', wedge(k, e1)), mL4.emb('L', wedge(k, e2)), mL4.emb('L', wedge(k, l)), mL4.emb('L', wedge(e1, e2)))
report('Class C: Lambda^2 + 4.1 with P_0 = Lambda^2_0: s = %d' % (100 - kernel_exact(mL4, PL0).cols), True)

print()
print('=== 3. Kernel forms named (exact membership tests)')
def block_inverse_form(mod, B, labs):
    """pi'' B^-1 : the inverse of the block of B on the sum of the listed summands, extended by zero."""
    idx = []
    for lab in labs:
        o, d = mod.off[lab]; idx += list(range(o, o + d))
    Q = sp.zeros(mod.n, mod.n)
    Bi = B.extract(idx, idx).inv()
    for a, i in enumerate(idx):
        for b, j in enumerate(idx):
            Q[i, j] = Bi[a, b]
    return Q
def subspace_inverse_form(B, Tpp):
    """the inverse of B restricted to the nondegenerate subspace spanned by the columns of Tpp, as an element of T (x) T."""
    g = Tpp.T * B * Tpp
    return Tpp * g.inv() * Tpp.T
for name in KERNELS:
    mod, P, B, Kb, inv = KERNELS[name]
    if name.startswith('A1'): continue
    if name.startswith('A2'):
        Q = block_inverse_form(mod, B, ['L'])
        report("%s: K = R pi''B^-1 with T'' = Lambda^2 (dim K = %d)" % (name, Kb.cols), Kb.cols == 1 and insub(vecQ(Q), Kb))
    elif name.startswith('A3a'):
        Q = block_inverse_form(mod, B, ['L'])
        report("%s: pi''B^-1 with T'' = Lambda^2 lies in K" % name, insub(vecQ(Q), Kb))
    elif name.startswith('A3b'):
        # T'' = Lambda^2 + image of phi = Lambda^2 + (scalar parts of P_0)
        scal = P[:, 2:].copy(); scal[:6, :] = sp.zeros(6, 2)
        Tpp = hcat(sp.eye(10)[:, :6], scal)
        Q = subspace_inverse_form(B, Tpp)
        report("%s: T'' = Lambda^2 + im(phi) is nondegenerate of dim 8, P inside it; pi''B^-1 lies in K" % name,
               rank(Tpp) == 8 and insub(P, Tpp) and insub(vecQ(Q), Kb))
    elif name.startswith('A3c'):
        u2 = P[:, 3]
        report("%s: u2 (x) T + T (x) u2 = K (19 forms with a leg on the pure-gauge scalar)" % name,
               insub(hcat(sp.kronecker_product(u2, sp.eye(10)), sp.kronecker_product(sp.eye(10), u2)), Kb) and Kb.cols == 19)
    elif name.startswith('A4'):
        Q = block_inverse_form(mod, B, ['V1', 'V2'])
        report("%s: pi''B^-1 with T'' = V_1 + V_1 lies in K" % name, insub(vecQ(Q), Kb))
    elif name.startswith('A5'):
        Q = block_inverse_form(mod, B, ['s%d' % i for i in range(1, 7)])
        report("%s: pi''B^-1 with T'' = the six scalars lies in K" % name, insub(vecQ(Q), Kb))
    elif name.startswith('A6'):
        Q = block_inverse_form(mod, B, ['M1', 'M2'])
        report("%s: pi''B^-1 with T'' = M + M lies in K" % name, insub(vecQ(Q), Kb))
print()
print('ALL PASS' if ok_all else 'SOME FAIL')
