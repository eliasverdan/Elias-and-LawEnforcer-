# wmc_check.py -- comparison of S4's "real mass shell" classification with the referee's worldline mass computation (18 Nov 2026).
# One set of matrices for both settings. Exploratory, unrefereed.
# Run:  py -3.11 wmc_check.py > wmc_check_output.txt
#
# Conventions (S4.tex): V = V_+ (+) V_-, inertia (6,4), v^2 = G(v,v); Gamma_a Hermitian (a<=5), anti-Hermitian (a>=6);
# chi_+ = chi_6 (x) 1, chi_- = 1 (x) chi_4, gamma_F = chi_+ chi_-; J_+ commutes with every Gamma_a, J_- = gamma_F J_+;
# base Cl(1,3), eta = (+,-,-,-), chi_M = -i g0 g1 g2 g3, beta_M = -gamma^0, J_M commutes with every i gamma^mu, J_M^2 = 1;
# product rule: chi = chi_M (x) gamma_F, J = J_M (x) J_F gamma_F, beta = beta_M (x) beta_F gamma_F, D = D_M (x) 1 + chi_M (x) D_F.
# An antiunitary J = C K (K complex conjugation) is stored as its unitary matrix C.
import numpy as np, itertools, sys

rng = np.random.default_rng(20261118)
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
NFAIL = [0]

def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
def eq(A, B): return np.allclose(A, B, atol=1e-9)
def comm(A, B): return eq(A @ B, B @ A)
def acomm(A, B): return eq(A @ B, -B @ A)
def herm(A): return eq(A, A.conj().T)
def aherm(A): return eq(A, -A.conj().T)
def check(name, ok):
    if not ok: NFAIL[0] += 1
    print(f'   [{"ok" if ok else "FAIL"}] {name}')
    return ok
def jw(n):
    out = []
    for j in range(n):
        out.append(kron(*([sz] * j + [sx] + [s0] * (n - 1 - j)))); out.append(kron(*([sz] * j + [sy] + [s0] * (n - 1 - j))))
    return out
def prod(lst, dim):
    M = np.eye(dim, dtype=complex)
    for x in lst: M = M @ x
    return M
# ---- antiunitaries J = C K ----
def Jconj(C, X): return C @ X.conj() @ C.conj().T            # J X J^{-1}
def Jsq(C):                                                   # J^2 = C conj(C), a scalar +-1 when J is a real structure
    S = C @ C.conj(); z = S[0, 0]
    return int(round(z.real)) if eq(S, z * np.eye(len(C))) and abs(z.imag) < 1e-9 else None
def Jsign(C, X):                                              # +1 if J X = X J, -1 if J X = -X J, 0 otherwise
    Y = Jconj(C, X)
    return 1 if eq(Y, X) else (-1 if eq(Y, -X) else 0)
def LJ(L, C): return L @ C                                    # the antiunitary L J (L linear)
def prop(A, B):                                               # A = z B with |z| = 1 ?  return z or None
    z = np.trace(B.conj().T @ A) / len(A)
    return z if (abs(abs(z) - 1) < 1e-9 and eq(A, z * B)) else None
def solve_antiunitary(gens, signs):
    """Unitary C with C conj(G_a) = s_a G_a C for all a (J = CK, J G_a J^-1 = s_a G_a); None if there is none. Unique up to phase when the G_a act irreducibly."""
    n = len(gens[0]); X = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    for G, s in zip(gens, signs): X = 0.5 * (X + s * G @ X @ np.linalg.inv(G.conj()))
    nrm = np.linalg.norm(X) / np.sqrt(n)
    if nrm < 1e-9: return None
    X = X / nrm
    assert eq(X @ X.conj().T, np.eye(n)) and all(eq(X @ G.conj(), s * G @ X) for G, s in zip(gens, signs))
    return X
def intertwiner(A, B):
    """Unitary T with T B_a = A_a T for two irreducible realisations of the same Clifford algebra."""
    n = len(A[0]); X = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    for a, b in zip(A, B): X = 0.5 * (X + a @ X @ np.linalg.inv(b))
    X = X / (np.linalg.norm(X) / np.sqrt(n))
    assert eq(X @ X.conj().T, np.eye(n)) and all(eq(X @ b, a @ X) for a, b in zip(A, B))
    return X

print('=' * 110); print('A. THE FIBRE: Cl(6,4) on S = C^32, as in S4 Section 3'); print('=' * 110)
g6 = jw(3); g4 = [1j * x for x in jw(2)]
chi6 = 1j * prod(g6, 8); chi4 = prod(g4, 4)
Gam = [kron(x, np.eye(4)) for x in g6] + [kron(chi6, x) for x in g4]
sgV = np.array([1.0] * 6 + [-1.0] * 4)
I32 = np.eye(32, dtype=complex)
chip = kron(chi6, np.eye(4)); chim = kron(np.eye(8), chi4); gF = chip @ chim
check('Clifford relations Gamma_a Gamma_b + Gamma_b Gamma_a = 2 G_ab, G = diag(+6, -4)', all(eq(Gam[a] @ Gam[b] + Gam[b] @ Gam[a], 2 * (sgV[a] if a == b else 0) * I32) for a in range(10) for b in range(10)))
check('Gamma_a Hermitian for a<=5, anti-Hermitian for a>=6', all(herm(Gam[a]) for a in range(6)) and all(aherm(Gam[a]) for a in range(6, 10)))
check('chi_+, chi_-, gamma_F commuting Hermitian involutions; gamma_F = i Gamma_0...Gamma_9', all(herm(x) and eq(x @ x, I32) for x in (chip, chim, gF)) and comm(chip, chim) and eq(gF, 1j * prod(Gam, 32)))
check('chi_- = Gamma_6 Gamma_7 Gamma_8 Gamma_9 (the product P_- of the four negative generators); chi_+ = i Gamma_0...Gamma_5', eq(chim, prod(Gam[6:], 32)) and eq(chip, 1j * prod(Gam[:6], 32)))
check('chi_+ anticommutes with Gamma_a (a<=5), commutes (a>=6); chi_- the reverse; gamma_F anticommutes with all', all(acomm(chip, Gam[a]) and comm(chim, Gam[a]) for a in range(6)) and all(comm(chip, Gam[a]) and acomm(chim, Gam[a]) for a in range(6, 10)) and all(acomm(gF, x) for x in Gam))
Cp = solve_antiunitary(Gam, [1] * 10)                       # J_+
Cm = LJ(gF, Cp)                                             # J_- = gamma_F J_+
check('J_+ exists (commutes with all Gamma_a), J_+^2 = +1; J_- = gamma_F J_+ anticommutes with all Gamma_a, J_-^2 = -1', Jsq(Cp) == 1 and Jsq(Cm) == -1 and all(Jsign(Cm, x) == -1 for x in Gam))
check('J_+ and J_- anticommute with chi_+ and gamma_F and commute with chi_-  (KO-dim 6 and 2 with grading gamma_F)', all((Jsign(C, chip), Jsign(C, gF), Jsign(C, chim)) == (-1, -1, 1) for C in (Cp, Cm)))
biv = [(a, b, Gam[a] @ Gam[b]) for a in range(10) for b in range(a + 1, 10)]
compact = [x for x in biv if sgV[x[0]] == sgV[x[1]]]; noncompact = [x for x in biv if sgV[x[0]] != sgV[x[1]]]
check('45 bivectors: 21 compact (same block, anti-Hermitian), 24 non-compact (mixed, Hermitian)', len(compact) == 21 and len(noncompact) == 24 and all(aherm(x[2]) for x in compact) and all(herm(x[2]) for x in noncompact))
check('J_+ and J_- commute with all 45 bivectors', all(Jsign(Cp, x[2]) == 1 and Jsign(Cm, x[2]) == 1 for x in biv))
betas = {'1': I32, 'gF': gF, 'chi+': chip, 'chi-': chim}
print('   Krein adjoint of the generators, beta Gamma^dagger beta = s Gamma:  (S4 Prop. 4.4(a))')
for nm, b in betas.items():
    sp = [1 if eq(b @ Gam[a].conj().T @ b, Gam[a]) else -1 for a in range(10)]
    pres = sum(1 for x in biv if eq(b @ x[2].conj().T @ b, -x[2]))
    pc = sum(1 for x in compact if eq(b @ x[2].conj().T @ b, -x[2]))
    print(f'      beta_F = {nm:5s}: V_+ generators s = {sp[0]:+d} (all equal: {len(set(sp[:6])) == 1}), V_- generators s = {sp[6]:+d} (all equal: {len(set(sp[6:])) == 1}); form preserved by {pres} of 45 bivectors ({pc} of the 21 compact)')

# S4 normal form (Lemma 3.4): U : W (+) W -> S
w, v = np.linalg.eigh(chip + 0.1 * chim)                     # joint eigenvectors
def joint(ep, em): return v[:, [i for i in range(32) if abs(w[i] - (ep + 0.1 * em)) < 1e-6]]
F = np.hstack([joint(1, 1), joint(1, -1)])                   # chi_+ = +1, first eight chi_- = +1, last eight chi_- = -1
Unf = np.hstack([F, Cp @ F.conj()])                          # (f_i, J_+ f_i)
check('normal form: U unitary, chi_+ = diag(1,-1), chi_- = diag(c,c), J_+ (x,y) = (ybar,xbar)', eq(Unf.conj().T @ Unf, I32) and eq(Unf.conj().T @ chip @ Unf, np.diag([1] * 16 + [-1] * 16)) and eq(Unf.conj().T @ chim @ Unf, np.diag(([1] * 8 + [-1] * 8) * 2)) and eq(Unf.conj().T @ Cp @ Unf.conj(), np.kron(sx, np.eye(16))))
def blocks(D):
    N = Unf.conj().T @ D @ Unf
    return N[:16, :16], N[:16, 16:]                          # a (Dirac-type, particle->particle), b (Majorana-type, antiparticle->particle)

# menus
JF = {'J+': Cp, 'J-': Cm}
def in_menu(D, jn, bn): return acomm(D, gF) and Jsign(JF[jn], D) == 1 and eq(betas[bn] @ D.conj().T @ betas[bn], D)
def menus_of(D): return [f'({jn},{bn})' for jn in JF for bn in betas if in_menu(D, jn, bn)]
def typ(D): return 'Dirac-type' if comm(D, chip) else ('Majorana-type' if acomm(D, chip) else 'mixed')
def hty(D): return 'Hermitian' if herm(D) else ('anti-Hermitian' if aherm(D) else 'neither')
def in_ME(D): return herm(D) and acomm(D, gF) and Jsign(Cp, D) == 1

print(); print('=' * 110); print('B. THE BASE AND THE PRODUCT RULE (S4 Section 5)'); print('=' * 110)
Z2 = np.zeros((2, 2), complex)
gam = [np.block([[s0, Z2], [Z2, -s0]])] + [np.block([[Z2, s], [-s, Z2]]) for s in (sx, sy, sz)]
eta = np.array([1.0, -1, -1, -1]); I4 = np.eye(4, dtype=complex)
chiM = -1j * prod(gam, 4); betaM = -gam[0]
CM = solve_antiunitary([1j * x for x in gam], [1] * 4)       # J_M
check('gamma^mu: Cl(1,3), gamma^0 Hermitian, gamma^i anti-Hermitian', all(eq(gam[m] @ gam[n] + gam[n] @ gam[m], 2 * (eta[m] if m == n else 0) * I4) for m in range(4) for n in range(4)) and herm(gam[0]) and all(aherm(x) for x in gam[1:]))
check('J_M^2 = +1, J_M anticommutes with gamma^mu, chi_M and beta_M; beta_M anticommutes with chi_M  (signs (1,-1,-1,1): (m,n) = (4,6))', Jsq(CM) == 1 and all(Jsign(CM, x) == -1 for x in gam + [chiM, betaM]) and acomm(betaM, chiM))
I128 = np.eye(128, dtype=complex)
chi = kron(chiM, gF)
def composed(jn, bn):
    Cfin = JF[jn] @ gF.conj()                                # J_F gamma_F = C_F conj(gamma_F) K
    return kron(CM, Cfin), kron(betaM, betas[bn] @ gF)       # J (as unitary), beta
def Dcomp(p, DF): return kron(sum(p[m] * gam[m] for m in range(4)), I32) + kron(chiM, DF)     # p_mu lower: pslash (x) 1 + chi_M (x) D_F
Pp = 0.5 * (I128 + chi); wv, vv = np.linalg.eigh(Pp); Bp = vv[:, wv > 0.5]                    # isometry onto H_+ (dim 64)
def shells(DF):
    """rest-frame mass shells of S4 Lemma 5.4: E = -spec(T), T = gamma^0 chi_M (x) D_F restricted to H_+."""
    T = Bp.conj().T @ kron(gam[0] @ chiM, DF) @ Bp
    return -np.linalg.eigvals(T)
def shell_verdict(DF):
    E = shells(DF)
    if np.allclose(E, 0): return 'zero'
    if np.allclose(E.imag, 0, atol=1e-8): return 'REAL'
    if np.allclose(E.real, 0, atol=1e-8): return 'IMAGINARY (tachyonic)'
    return 'complex'
ok = True
for jn in JF:
    for bn in betas:
        CJ, be = composed(jn, bn)
        epsF = Jsq(JF[jn]); sF = Jsign(JF[jn], betas[bn])
        ok &= (Jsq(CJ) == -epsF) and Jsign(CJ, chi) == 1 and Jsign(CJ, be) == sF and acomm(be, chi)
check('S4 Lemma 5.3(a) for the eight data: J^2 = -eps_F, J chi = chi J, J beta = s_F beta J, beta chi = -chi beta', ok)
CJ_S4, be_S4 = composed('J-', 'gF')
check('(J_-,gamma_F): composed J = -J_M (x) J_+ exactly, beta = beta_M (x) 1, J^2 = +1  (S4 Thm 7.1(a))', eq(CJ_S4, -kron(CM, Cp)) and eq(be_S4, kron(betaM, I32)) and Jsq(CJ_S4) == 1)

print(); print('=' * 110); print('C. THE WORLDLINE REALISATION AND ITS UNGRADED FORM'); print('=' * 110)
# the worldline algebra: 14 mutually anticommuting generators; ungraded form A: g^mu = gamma^mu (x) 1, g_A = chi_M (x) Gamma_A
gA = [kron(x, I32) for x in gam] + [kron(chiM, x) for x in Gam]
sg14 = np.concatenate([eta, sgV])
check('form A: g^mu = gamma^mu (x) 1, g_A = chi_M (x) Gamma_A satisfy Cl(7,7): {g_a,g_b} = 2 diag(eta, G); Hermitian iff square +1', all(eq(gA[a] @ gA[b] + gA[b] @ gA[a], 2 * (sg14[a] if a == b else 0) * I128) for a in range(14) for b in range(14)) and all((herm(gA[a]) if sg14[a] > 0 else aherm(gA[a])) for a in range(14)))
# the referee's realisation (ref3_mass.py): Jordan-Wigner on seven qubits
JW7 = jw(7)
gR = [JW7[a] if sg14[a] > 0 else 1j * JW7[a] for a in range(14)]
T = intertwiner(gA, gR)                                      # T gR = gA T
check('unitary intertwiner T between the referee\'s Jordan-Wigner realisation and form A exists (T g_ref = g_A T)', True)
# ungraded form B: g^mu = gamma^mu (x) gamma_F, g_A = 1 (x) Gamma_A ; related to A by Utw = P_+(chi_M) (x) 1 + P_-(chi_M) (x) gamma_F
gB = [kron(x, gF) for x in gam] + [kron(I4, x) for x in Gam]
Utw = kron(0.5 * (I4 + chiM), I32) + kron(0.5 * (I4 - chiM), gF)
check('form B: g^mu = gamma^mu (x) gamma_F, g_A = 1 (x) Gamma_A is unitarily equivalent to form A by U = P_+ (x) 1 + P_- (x) gamma_F', eq(Utw @ Utw.conj().T, I128) and all(eq(Utw @ gA[a] @ Utw.conj().T, gB[a]) for a in range(14)))
# supercharge and S4's composed operator
k = rng.normal(size=4); phi = rng.normal(size=10)
def DFlin(c, ph): return c * sum(ph[a] * sgV[a] * Gam[a] for a in range(10))      # c Gamma(phi^A), phi^A = G^{AB} phi_B, as in ref3_mass.py
def Qwl(kk, c, ph, gens):                                                          # Q = theta.k + c psi_A phi^A, theta = g/sqrt2, psi = g/sqrt2
    return (sum(kk[m] * gens[m] for m in range(4)) + c * sum(ph[a] * sgV[a] * gens[4 + a] for a in range(10))) / np.sqrt(2)
check('sqrt(2) Q(k) = pslash (x) 1 + chi_M (x) D_F with D_F = c Gamma(phi): the worldline supercharge IS S4\'s composed operator (form A), for c = 1 and c = i', all(eq(np.sqrt(2) * Qwl(k, c, phi, gA), Dcomp(k, DFlin(c, phi))) for c in (1, 1j)))
check('the same through the intertwiner from the referee\'s matrices: T Q_ref T^-1 = Q_A', all(eq(T @ Qwl(k, c, phi, gR) @ T.conj().T, Qwl(k, c, phi, gA)) for c in (1, 1j)))
# the referee's inner product: B = g[0] ("Dirac form on the base, positive on the internal index")
B_ref = T @ gR[0] @ T.conj().T
print('   the referee\'s form B_ref = theta^0 direction generator g[0] (eta = +---), transported to form A:')
for bn in betas:
    _, be = composed('J+', bn)
    z = prop(B_ref, be)
    print(f'      B_ref = z * (beta_M (x) beta_F gamma_F) for beta_F = {bn:5s}: {"z = %+.0f" % z.real if z is not None else "no"}')
check('B_ref = gamma^0 (x) 1 = -(beta_M (x) 1): S4\'s composed Krein form for beta_F = gamma_F (the finite factor beta_F gamma_F = 1 is the positive internal form)', eq(B_ref, kron(gam[0], I32)))
check('in form B the same form reads gamma^0 gamma_F-twisted: U B_ref U^-1 = gamma^0 (x) gamma_F (so "positive internal form" is not "finite factor 1" in every ungrading)', eq(Utw @ B_ref @ Utw.conj().T, kron(gam[0], gF)))
print('   worldline reading of S4\'s four Krein forms, finite factor X = beta_F gamma_F of beta = beta_M (x) X (form A):')
Xn = {'1': 'gamma_F = psi-parity (-1)^F_psi', 'gF': '1 = positive internal form', 'chi+': 'chi_- = P_- (product of the four negative psi)', 'chi-': 'chi_+ (product of the six positive psi, times i)'}
for bn in betas:
    _, be = composed('J+', bn)
    sa = [1 if eq(be @ gA[4 + a].conj().T @ be, gA[4 + a]) else -1 for a in range(10)]
    print(f'      beta_F = {bn:5s}: X = {Xn[bn]:48s}; psi_A = chi_M (x) Gamma_A Krein-self-adjoint: V_+ {"yes" if sa[0] > 0 else "no (anti)"} / V_- {"yes" if sa[6] > 0 else "no (anti)"}')
A7 = prod([gA[a] for a in range(14) if sg14[a] > 0], 128)
_, be_own = composed('J+', 'chi-')
check('the form for which all 14 odd coordinates theta^mu, psi_A are self-adjoint (product of the 7 positive generators) is beta_M (x) chi_+ up to a phase: S4\'s beta_F = chi_-, the fibre\'s own Krein form', prop(A7, be_own) is not None and all(eq(be_own @ x.conj().T @ be_own, x) for x in gA))
# eta = (-,+,+,+)
gAm = [1j * kron(x, I32) for x in gam] + [kron(chiM, x) for x in Gam]
sg14m = np.concatenate([-eta, sgV])
gRm = [JW7[a] if sg14m[a] > 0 else 1j * JW7[a] for a in range(14)]
Tm = intertwiner(gAm, gRm)
check('eta = (-,+,+,+): base generators i gamma^mu (x) 1; then Q_(-)(k; c) = i * Q_(+)(k; -i c), i.e. the convention change is c -> -i c', all(eq(Qwl(k, c, phi, gAm), 1j * Qwl(k, -1j * c, phi, gA)) for c in (1, 1j)))
B_refm = Tm @ (1j * gRm[0]) @ Tm.conj().T
check('eta = (-,+,+,+): the referee\'s form B = i g[0] is -gamma^0 (x) 1 = beta_M (x) 1 again', eq(B_refm, kron(betaM, I32)))

print(); print('=' * 110); print('D. THE FOUR CASES, BOTH CONVENTIONS: REFEREE\'S TESTS RERUN, AND S4\'S VERDICT'); print('=' * 110)
def referee_tests(gens, eta_sign, c, ph):
    """ref3_mass.py part A logic, verbatim in content, in the referee's own realisation."""
    th = [x / np.sqrt(2) for x in gens[:4]]
    def chir(gs):
        M = prod(gs, 128); return M / np.sqrt((M @ M)[0, 0])
    cT, cV, cA = chir(gens[:4]), chir(gens[4:]), chir(gens)
    B = gens[0] if eta_sign > 0 else 1j * gens[0]
    sB = 1 if eq((B @ th[0]).conj().T, B @ th[0]) else -1
    Js = []
    for which in ('imag', 'real'):
        U = I128.copy()
        for x in gens:
            isreal = np.allclose(x.imag, 0)
            if (which == 'imag' and not isreal) or (which == 'real' and isreal): U = U @ x
        for pn, pre in (('1', I128), ('chiT', cT), ('chiV', cV)):
            W = pre @ U
            if eq(W @ cA.conj(), cA @ W): Js.append((f'{pn}*U_{which}', W))
    kk = rng.normal(size=4)
    Q = lambda q: Qwl(q, c, ph, gens)
    sa = eq((B @ Q(kk)).conj().T, sB * B @ Q(kk))
    Gphi = float(sum(sgV[a] * ph[a] ** 2 for a in range(10)))
    m2 = -eta_sign * (c * c).real * Gphi
    assert eq(Q(kk) @ Q(kk), 0.5 * (eta_sign * float(sum(eta[m] * kk[m] ** 2 for m in range(4))) + (c * c).real * Gphi) * I128)
    okJ = [(nm, Jsq(W), eps) for nm, W in Js for eps in (1, -1) if eq(W @ Q(kk).conj(), eps * Q(-kk) @ W)]
    return sa, m2 > 0, any(x[1] == 1 for x in okJ), any(x[1] == -1 for x in okJ), Js
def block_phi(blk):
    ph = np.zeros(10); idx = range(0, 6) if blk == '+' else range(6, 10); ph[list(idx)] = rng.normal(size=len(idx)); return ph
expected_ref = {(+1, '+', 1): (False, False, False, True), (+1, '+', 1j): (True, True, True, False), (+1, '-', 1): (True, True, False, True), (+1, '-', 1j): (False, False, True, False),
                (-1, '+', 1): (True, True, True, False), (-1, '+', 1j): (False, False, False, True), (-1, '-', 1): (False, False, True, False), (-1, '-', 1j): (True, True, False, True)}
allok = True
for eta_sign, gens, lab in ((+1, gR, 'eta = (+,-,-,-)'), (-1, gRm, 'eta = (-,+,+,+)')):
    print(f'   {lab}')
    for blk in ('+', '-'):
        ph = block_phi(blk)
        for c in (1, 1j):
            sa, real, Jp1, Jm1, _ = referee_tests(gens, eta_sign, c, ph)
            cS4 = c if eta_sign > 0 else -1j * c                 # S4-convention phase: D_F = cS4 Gamma(phi)
            DF = DFlin(cS4, ph)
            men = menus_of(DF); sv = shell_verdict(DF)
            adm_gF = [m for m in men if m.endswith(',gF)')]
            # S4 prediction for the referee's three tests
            pred_sa = any(in_menu(DF, jn, 'gF') for jn in JF) or eq(gF @ DF.conj().T @ gF, DF)
            pred_real = (sv == 'REAL')
            # composed J of S4 (uniform class): J_F-real for J_- gives J^2=+1, for J_+ gives J^2=-1
            pred_Jp = Jsign(Cm, DF) == 1; pred_Jm = Jsign(Cp, DF) == 1
            agree = (sa == pred_sa) and (real == pred_real) and (Jp1 == pred_Jp) and (Jm1 == pred_Jm) and ((sa, real, Jp1, Jm1) == expected_ref[(eta_sign, blk, c)])
            allok &= agree
            cs = {1: '1', 1j: 'i', -1j: '-i', -1: '-1'}[complex(cS4) if complex(cS4) in (1j, -1j) else int(cS4.real)] if True else ''
            print(f'      phi in V_{blk}, c = {"1" if c == 1 else "i"}:  referee: self-adjoint {str(sa):5s}, {"real mass" if real else "TACHYON  "}, J^2=+1 {"yes" if Jp1 else "no "}, J^2=-1 {"yes" if Jm1 else "no "}'
                  f' | S4: D_F = {cs:>2s} Gamma(phi), {hty(DF):14s}, {typ(DF):13s}, shells {sv:21s}, admissible in {", ".join(men) if men else "none"} | agree: {agree}')
check('all eight referee lines reproduce ref3_mass_output.txt and agree with S4\'s verdict under the dictionary', allok)
print('   Reading: "self-adjoint for (Dirac) x (positive)" = Krein-self-adjoint for beta_F = gamma_F = anti-Hermitian D_F (S4 Thm 6.1(i));')
print('            "J^2 = +1" within the referee\'s part-A candidates = J_-real D_F (composed -J_M (x) J_+); "J^2 = -1" = J_+-real D_F (composed -J_M (x) J_-).')

print(); print('=' * 110); print('E. WHICH OPERATORS OF S4 ARE THE WORLDLINE MASS TERMS'); print('=' * 110)
php = block_phi('+'); phm = block_phi('-')
Gp = sum(php[a] * Gam[a] for a in range(6)); Gm = sum(phm[a] * Gam[a] for a in range(6, 10))       # Gamma(v_+), Gamma(v_-)
Gpp = float(sum(php ** 2)); Gmm = float(sum(phm ** 2))                                              # |G(v,v)|
ops = {'Gamma(v+)': Gp, 'i Gamma(v+)': 1j * Gp, 'Gamma(v-)': Gm, 'i Gamma(v-)': 1j * Gm, 'chi_+ Gamma(v+)': chip @ Gp, 'chi_+ Gamma(v-)': chip @ Gm,
       'i chi_- Gamma(v-)': 1j * chim @ Gm, 'i gamma_F Gamma(v+)': 1j * gF @ Gp, 'i Gamma(v+) + Gamma(v-)': 1j * Gp + Gm}
for nm, D in ops.items():
    a_, b_ = blocks(D)
    print(f'      {nm:24s}: {hty(D):14s}, {typ(D):13s}, shells {shell_verdict(D):21s}, in M_E: {str(in_ME(D)):5s}, menus: {", ".join(menus_of(D)) or "none"}')
check('i Gamma(v+) (sextet, self-adjoint real-mass phase) is in M(J_-,gamma_F), Majorana-type, and equals gamma_F D_E with D_E = i gamma_F Gamma(v+) in M_E', in_menu(1j * Gp, 'J-', 'gF') and typ(1j * Gp) == 'Majorana-type' and in_ME(gF @ (1j * Gp)))
check('Gamma(v-) (bidoublet, self-adjoint real-mass phase) is NOT in M(J_-,gamma_F); it IS in M(J_+,gamma_F) (composed J^2 = -1); Dirac-type', (not in_menu(Gm, 'J-', 'gF')) and in_menu(Gm, 'J+', 'gF') and typ(Gm) == 'Dirac-type')
check('Gamma(v+) (wrong phase) is Clifford multiplication, admissible for the fibre\'s own Krein form (J_+,chi_-), Hermitian, Majorana-type, shells imaginary: S4 Thm 6.1(ii)', in_menu(Gp, 'J+', 'chi-') and herm(Gp) and typ(Gp) == 'Majorana-type' and shell_verdict(Gp).startswith('IMAG'))
check('Gamma(v-) is also admissible for (J_+,chi_-), anti-Hermitian Dirac-type, real shells (S4 Thm 6.1(ii), Dirac-type part)', in_menu(Gm, 'J+', 'chi-') and shell_verdict(Gm) == 'REAL')
check('i Gamma(v-) (wrong phase) is Hermitian Dirac-type, admissible for (J_-,1) and (J_-,chi_+), not for (J_+,chi_-): its tachyon is S4 Thm 6.1(i), not (ii)', in_menu(1j * Gm, 'J-', '1') and in_menu(1j * Gm, 'J-', 'chi+') and not in_menu(1j * Gm, 'J+', 'chi-') and shell_verdict(1j * Gm).startswith('IMAG'))
y = phm[6:]
Ddir = 1j * sum(y[b] * kron(np.eye(8), g4[b]) for b in range(4))
check('S4 Prop 4.4(b): D_dir = i sum y_b (1 (x) gamma_{6+b}) is in M_E and chi_- D_dir = -i Gamma(y) gamma_F', in_ME(Ddir) and eq(chim @ Ddir, -1j * Gm @ gF))
check('D_dir = i chi_+ Gamma(y) and gamma_F D_dir = i chi_- Gamma(y), as matrices', eq(Ddir, 1j * chip @ Gm) and eq(gF @ Ddir, 1j * chim @ Gm))
# normal-form content
a_s, b_s = blocks(gF @ (1j * Gp))
print(f'      sextet D_E = i gamma_F Gamma(v+) in the normal form: |a| = {np.linalg.norm(a_s):.3f}, b symmetric: {eq(b_s, b_s.T)}, c-even: {eq(b_s[:8, 8:], 0) and eq(b_s[8:, :8], 0)}, |b_L| = {np.linalg.norm(b_s[:8, :8]):.3f}, |b_R| = {np.linalg.norm(b_s[8:, 8:]):.3f}')
check('the sextet direction has b_L != 0 and b_R != 0: it lies in the full Euclidean menu M_E but NOT in the Chamseddine-Connes subspace D_E(phi,H) (which has M = diag(0,H))', np.linalg.norm(b_s[:8, :8]) > 1e-6 and np.linalg.norm(b_s[8:, 8:]) > 1e-6 and np.linalg.norm(a_s) < 1e-9)
a_d, b_d = blocks(Ddir)
print(f'      D_dir in the normal form: |b| = {np.linalg.norm(b_d):.3f}, a c-odd: {eq(a_d[:8, :8], 0) and eq(a_d[8:, 8:], 0)}, a Hermitian: {herm(a_d)}')

print(); print('=' * 110); print('F. BOTH BLOCKS AT ONCE: THE REAL STRUCTURE'); print('=' * 110)
DFwl = 1j * Gp + Gm                                           # self-adjoint real-mass terms from both blocks (eta = +---): c = i on V_+, c = 1 on V_-
check('D_F = i Gamma(v+) + Gamma(v-) is odd, anti-Hermitian (gamma_F-Krein-self-adjoint), D_F^2 = -(|v+|^2 + |v-|^2): real shells', acomm(DFwl, gF) and aherm(DFwl) and eq(DFwl @ DFwl, -(Gpp + Gmm) * I32) and shell_verdict(DFwl) == 'REAL')
check('it is in NONE of S4\'s eight menus (J_F in {J_+,J_-} Clifford-compatible)', menus_of(DFwl) == [])
h = [1j * Gam[a] for a in range(6)] + [Gam[a] for a in range(6, 10)]       # the ten anti-Hermitian generators: they generate Cl(0,10)
check('h_a = i Gamma_a (a<=5), Gamma_a (a>=6): ten anticommuting anti-Hermitian generators, h_a^2 = -1 (the compact form Cl(0,10))', all(eq(h[a] @ h[b] + h[b] @ h[a], -2 * (a == b) * I32) for a in range(10) for b in range(10)))
# composed J = J_M (x) C_fin ; reality of chi_M (x) D_F  <=>  C_fin D_F C_fin^-1 = -D_F  (J_M anticommutes with chi_M)
Cc = solve_antiunitary(h, [-1] * 10)
Jc = LJ(chim, Cp)                                             # chi_- J_+
print(f'      antiunitary C_fin with C_fin h_a C_fin^-1 = -h_a for all a: exists, unique up to phase (Schur); equals z * chi_- J_+ with z = {prop(Cc, Jc)}')
check('C_fin = chi_- J_+ = P_- J_+ (up to phase);  (chi_- J_+)^2 = +1', prop(Cc, Jc) is not None and Jsq(Jc) == 1)
check('chi_- J_+ = chi_+ J_- ', eq(Jc, LJ(chip, Cm)))
check('chi_- J_+ commutes with the 21 compact bivectors and ANTIcommutes with each of the 24 non-compact ones', all(Jsign(Jc, x[2]) == 1 for x in compact) and all(Jsign(Jc, x[2]) == -1 for x in noncompact))
check('chi_- J_+ commutes with Gamma_a (a<=5) and anticommutes with Gamma_a (a>=6): it commutes with the Hermitian generators Gamma_a, i Gamma_b of Cl(10,0)', all(Jsign(Jc, Gam[a]) == 1 for a in range(6)) and all(Jsign(Jc, Gam[a]) == -1 for a in range(6, 10)))
check('chi_- J_+ anticommutes with chi_+ and gamma_F, commutes with chi_-: same KO signs as J_+ (eps, eps\'\') = (+1,-1), KO-dimension six', (Jsign(Jc, chip), Jsign(Jc, gF), Jsign(Jc, chim)) == (-1, -1, 1))
check('chi_- J_+ is NOT a phase multiple of J_+ or of J_-', prop(Jc, Cp) is None and prop(Jc, Cm) is None)
print('      the four antiunitaries (grading) x J_+ up to sign: J_+, J_- = gamma_F J_+, chi_- J_+, chi_+ J_+:')
for nm, C in (('J_+', Cp), ('J_- = gamma_F J_+', Cm), ('chi_- J_+', Jc), ('chi_+ J_+', LJ(chip, Cp))):
    print(f'         {nm:18s}: square {Jsq(C):+d}; sign on Gamma_a: V_+ {Jsign(C, Gam[0]):+d}, V_- {Jsign(C, Gam[6]):+d}; commutes with {sum(1 for x in compact if Jsign(C, x[2]) == 1)}/21 compact, {sum(1 for x in noncompact if Jsign(C, x[2]) == 1)}/24 non-compact bivectors; signs on (chi_+, chi_-, gamma_F) = {(Jsign(C, chip), Jsign(C, chim), Jsign(C, gF))}')
# composed worldline real structure, and the referee's P_- J
CJ_wl = kron(CM, Jc)                                          # J_M (x) chi_- J_+
check('composed worldline real structure J_wl = J_M (x) chi_- J_+: J^2 = +1, commutes with total parity chi, J beta = -beta J for beta = beta_M (x) 1, and J Q(k) J^-1 = Q(-k) for all k, v+, v-', Jsq(CJ_wl) == 1 and Jsign(CJ_wl, chi) == 1 and Jsign(CJ_wl, kron(betaM, I32)) == -1 and eq(Jconj(CJ_wl, Dcomp(k, DFwl)), Dcomp(-k, DFwl)))
check('J_wl is not a phase multiple of S4\'s composed -J_M (x) J_+ (data (J_-,.)) nor of -J_M (x) J_- (data (J_+,.)): it is none of the eight', prop(CJ_wl, kron(CM, Cp)) is None and prop(CJ_wl, kron(CM, Cm)) is None)
print('      signs of J_wl on the 14 worldline generators (form A): theta^mu', [Jsign(CJ_wl, x) for x in gA[:4]], ' psi_A (V_+)', [Jsign(CJ_wl, x) for x in gA[4:10]], ' psi_A (V_-)', [Jsign(CJ_wl, x) for x in gA[10:]])
# the referee's J's of part B, transported
def ref_partB(gens, eta_sign, Tx):
    _, _, _, _, Js = referee_tests(gens, eta_sign, 1, block_phi('+'))
    PV = prod(gens[10:14], 128); cA = prod(gens, 128); cA = cA / np.sqrt((cA @ cA)[0, 0])
    ph = rng.normal(size=10); kk = rng.normal(size=4)
    cp, cm = ((1j, 1) if eta_sign > 0 else (1, 1j))
    def Qsa(q): return (sum(q[m] * gens[m] for m in range(4)) + cp * sum(ph[a] * gens[4 + a] for a in range(6)) + cm * sum(-ph[a] * gens[4 + a] for a in range(6, 10))) / np.sqrt(2)
    out = []
    for nm, W in Js:
        for tag, W2 in ((nm, W), ('P_- * ' + nm, PV @ W)):
            if not eq(W2 @ cA.conj(), cA @ W2): continue
            for eps in (1, -1):
                if eq(W2 @ Qsa(kk).conj(), eps * Qsa(-kk) @ W2): out.append((tag, Tx @ W2 @ Tx.T, eps))       # transported: J = T W K T^-1 = (T W T^T) K
    return out
for eta_sign, gens, Tx, lab in ((+1, gR, T, 'eta = (+,-,-,-)'), (-1, gRm, Tm, 'eta = (-,+,+,+)')):
    found = ref_partB(gens, eta_sign, Tx)
    print(f'      {lab}: the referee\'s part-B real structures, transported to form A and compared with J_M (x) chi_- J_+ times a grading:')
    okall = len(found) > 0
    for tag, C, eps in found:
        idn = [gn for gn, Gg in (('1', I128), ('chi (total parity)', chi), ('chi_M (x) 1', kron(chiM, I32)), ('1 (x) gamma_F', kron(I4, gF))) if prop(C, Gg @ CJ_wl) is not None]
        fin_ok = all(Jsign(C, kron(I4, x[2])) == 1 for x in compact) and all(Jsign(C, kron(I4, x[2])) == -1 for x in noncompact)
        okall &= (len(idn) == 1) and fin_ok and Jsq(C) == 1
        print(f'         J = {tag:22s} (eps = {eps:+d}): J^2 = {Jsq(C):+d}; = phase * ({idn[0] if idn else "?"}) * (J_M (x) chi_- J_+); 21 compact commute / 24 non-compact anticommute: {fin_ok}')
    check(f'{lab}: every real structure the referee found is (a grading that is +-1 or +-chi on each parity sector) x J_M (x) chi_- J_+', okall)
# unitary equivalence with S4's working datum
Wp = 0.5 * (I32 + chim) - 1j * 0.5 * (I32 - chim)            # W' = 1 on chi_- = +1 (left-handed), -i on chi_- = -1 (right-handed) = e^{-i pi/4} exp(i pi chi_-/4)
check('W\' = P(chi_-=+1) - i P(chi_-=-1) is unitary and W\' J_+ W\'^-1 = chi_- J_+ exactly', eq(Wp @ Wp.conj().T, I32) and eq(Wp @ Cp @ Wp.T, Jc))
check('W\' commutes with chi_+, chi_-, gamma_F and with the 21 compact bivectors (hence with the even Clifford algebras of the two blocks, i.e. the Pati-Salam algebra); it commutes with none of the 24 non-compact bivectors', all(comm(Wp, x) for x in (chip, chim, gF)) and all(comm(Wp, x[2]) for x in compact) and not any(comm(Wp, x[2]) for x in noncompact))
DFp = Wp.conj().T @ DFwl @ Wp                                 # the worldline mass term in S4's frame
check('W\'^-1 (i Gamma(v+) + Gamma(v-)) W\' = i Gamma(v+) - i chi_- Gamma(v-), which IS in M(J_-,gamma_F) and in no other of the eight menus', eq(DFp, 1j * Gp - 1j * chim @ Gm) and in_menu(DFp, 'J-', 'gF') and menus_of(DFp) == ['(J-,gF)'])
DEp = gF @ DFp
check('it equals gamma_F D_E with D_E = i gamma_F Gamma(v+) - i chi_+ Gamma(v-) in M_E (Hermitian, odd, J_+-real); the second term is exactly S4\'s Chamseddine-Connes Dirac block D_dir(y = -v-)', in_ME(DEp) and eq(DEp, 1j * gF @ Gp - Ddir))
ev = np.linalg.eigvalsh(DEp)
check('D_E^2 = |v+|^2 + |v-|^2 (the two parts anticommute): one mass for all 32 states, m = sqrt(|G(v+,v+)| + |G(v-,v-)|)', eq(DEp @ DEp, (Gpp + Gmm) * I32) and np.allclose(np.abs(ev), np.sqrt(Gpp + Gmm)))
W128 = kron(I4, Wp)
check('(1 (x) W\') maps S4\'s composed datum of (J_-,gamma_F) to the worldline datum: beta_M (x) 1 fixed, chi fixed, -J_M (x) J_+ -> -J_M (x) chi_- J_+, pslash + chi_M (x) gamma_F D_E -> sqrt2 Q', eq(W128 @ be_S4 @ W128.conj().T, be_S4) and comm(W128, chi) and eq(W128 @ CJ_S4 @ W128.T, -CJ_wl) and eq(W128 @ Dcomp(k, DFp) @ W128.conj().T, Dcomp(k, DFwl)))
check('by contrast S4\'s Prop 4.4(c) representative chi_+ Gamma(v-) of the bidoublet COMMUTES with i Gamma(v+) (masses |v+| +- |v-|), so it is a different operator of the same menu from the worldline one', comm(chip @ Gm, 1j * Gp) and np.allclose(sorted(set(np.round(np.abs(np.linalg.eigvals(1j * Gp + chip @ Gm)), 6))), sorted({round(abs(np.sqrt(Gpp) - np.sqrt(Gmm)), 6), round(np.sqrt(Gpp) + np.sqrt(Gmm), 6)})))
# the compact Spin(10) that preserves S4's J_+ and the menu
t = [Wp.conj().T @ x @ Wp for x in h]                         # t_a = i Gamma_a (a<=5), i chi_- Gamma_a (a>=6) up to sign
check('t_a = W\'^-1 h_a W\' = i Gamma_a (a<=5), -i chi_- Gamma_a (a>=6): all ten lie in M(J_-,gamma_F)', all(eq(t[a], 1j * Gam[a]) for a in range(6)) and all(eq(t[a], -1j * chim @ Gam[a]) for a in range(6, 10)) and all(in_menu(x, 'J-', 'gF') for x in t))
tt = [(a, b, t[a] @ t[b]) for a in range(10) for b in range(a + 1, 10)]
n_same = sum(1 for (a, b, X) in tt if sgV[a] == sgV[b] and (eq(X, Gam[a] @ Gam[b]) or eq(X, -Gam[a] @ Gam[b])))
n_mix = sum(1 for (a, b, X) in tt if sgV[a] != sgV[b] and (eq(X, chim @ Gam[a] @ Gam[b]) or eq(X, -chim @ Gam[a] @ Gam[b])))
check('the 45 products t_a t_b are anti-Hermitian, commute with J_+ and J_-; 21 are the compact bivectors (up to sign), 24 are chi_- x (non-compact bivector): a compact so(10) preserving S4\'s working datum', all(aherm(X) and Jsign(Cp, X) == 1 and Jsign(Cm, X) == 1 for (_, _, X) in tt) and n_same == 21 and n_mix == 24)
# closure of the menu under this so(10): [t_a t_b, D] stays in the menu, checked on the vectors
check('M(J_-,gamma_F) contains the so(10)-orbit of the vectors: [t_a t_b, t_c] in span(t), and i gamma_F t_a in the menu (complex structure D -> i gamma_F D)', all(in_menu(X @ t[c] - t[c] @ X, 'J-', 'gF') for (_, _, X) in tt[:10] for c in range(10)) and all(in_menu(1j * gF @ x, 'J-', 'gF') for x in t))

print(); print('=' * 110); print('G. THE TABLE OF EIGHT, TRANSLATED TO THE WORLDLINE (mass terms LINEAR in psi_A: D_F = c Gamma(v))'); print('=' * 110)
print('   For each S4 datum: worldline inner product = (Dirac form) (x) X with X = beta_F gamma_F; reality condition J = J_M (x) J_F gamma_F.')
print('   Per block: the phase c in {1,i} for which chi_M (x) c Gamma(v) is Krein-self-adjoint (always exactly one); its mass shell; whether it is J-real.')
print('   "both" = self-adjoint AND real mass AND J-real in BOTH blocks AND J^2 = +1.')
print(f'   {"datum":12s} {"X":7s} {"J composed":16s} {"J^2":4s} | {"V_+ (sextet)":44s} | {"V_- (bidoublet)":44s} | both')
rows = {}
for jn in ('J+', 'J-'):
    for bn in ('1', 'gF', 'chi+', 'chi-'):
        CJ, be = composed(jn, bn)
        cells = []; good = []
        for G_ in (Gp, Gm):
            cs = [c for c in (1, 1j) if eq(betas[bn] @ (c * G_).conj().T @ betas[bn], c * G_)]
            assert len(cs) == 1
            c = cs[0]; D = c * G_
            sv = shell_verdict(D); jr = Jsign(JF[jn], D) == 1
            # cross-check on the 128: Krein-self-adjoint and J-real for the composed datum
            O = kron(chiM, D)
            assert eq(be @ O.conj().T @ be, O) and ((Jsign(CJ, O) == 1) == jr)
            cells.append(f'c = {"1" if c == 1 else "i"}: {"real mass" if sv == "REAL" else "TACHYON  "}, J-real {"yes" if jr else "no "} ({typ(D)[:3]}.)')
            good.append(sv == 'REAL' and jr)
        Xl = {'1': 'gF', 'gF': '1', 'chi+': 'chi-', 'chi-': 'chi+'}[bn]
        Jl = '-J_M (x) J_+' if jn == 'J-' else '-J_M (x) J_-'
        both = all(good) and Jsq(CJ) == 1
        rows[(jn, bn)] = (good, Jsq(CJ), both)
        print(f'   ({jn},{bn:4s})   {Xl:7s} {Jl:16s} {Jsq(CJ):+d}   | {cells[0]:44s} | {cells[1]:44s} | {"YES" if both else "no"}')
check('none of S4\'s eight data passes the worldline test with mass terms linear in psi from both blocks', not any(r[2] for r in rows.values()))
check('(J_-,gamma_F): sextet passes (J^2=+1), bidoublet self-adjoint with real mass but not J-real; (J_+,gamma_F): the reverse with J^2 = -1', rows[('J-', 'gF')][0] == [True, False] and rows[('J+', 'gF')][0] == [False, True] and rows[('J+', 'gF')][1] == -1)
print()
print('   The same test with the reality condition left free: for each inner product X, does ANY antiunitary J_M (x) C_fin exist that is compatible with the')
print('   self-adjoint terms of both blocks, and are those terms real-mass?  (C_fin unique up to phase when it exists.)')
for bn in ('1', 'gF', 'chi+', 'chi-'):
    cs = [[c for c in (1, 1j) if eq(betas[bn] @ (c * G_).conj().T @ betas[bn], c * G_)][0] for G_ in (Gam[0], Gam[6])]
    gens_sa = [cs[0] * Gam[a] for a in range(6)] + [cs[1] * Gam[a] for a in range(6, 10)]
    C = solve_antiunitary(gens_sa, [-1] * 10)
    realm = [(c * c).real * s < 0 for c, s in zip(cs, (1, -1))]            # D_F^2 = c^2 G < 0  <=> real mass
    idn = [nm for nm, Cx in (('J_+', Cp), ('J_-', Cm), ('chi_- J_+', Jc), ('chi_+ J_+', LJ(chip, Cp))) if C is not None and prop(C, Cx) is not None]
    Xl = {'1': 'gF', 'gF': '1', 'chi+': 'chi-', 'chi-': 'chi+'}[bn]
    print(f'      beta_F = {bn:5s} (X = {Xl:5s}): self-adjoint phases (V_+, V_-) = ({"1" if cs[0] == 1 else "i"}, {"1" if cs[1] == 1 else "i"}); real mass (V_+, V_-) = ({realm[0]}, {realm[1]}); C_fin = {idn[0] if idn else "none"}, composed J^2 = {Jsq(kron(CM, C)):+d}'
          f'  => {"PASS" if all(realm) and Jsq(kron(CM, C)) == 1 else "fail"}')
print('   The 16 pairs (inner product X) x (finite factor C_fin of J = J_M (x) C_fin in {J_+, J_-, chi_- J_+, chi_+ J_+}):')
npass = 0
for bn in ('1', 'gF', 'chi+', 'chi-'):
    line = []
    for nm, Cx in (('J_+', Cp), ('J_-', Cm), ('chi_- J_+', Jc), ('chi_+ J_+', LJ(chip, Cp))):
        CJ = kron(CM, Cx); be = kron(betaM, betas[bn] @ gF); good = []
        for G_ in (Gp, Gm):
            c = [c for c in (1, 1j) if eq(betas[bn] @ (c * G_).conj().T @ betas[bn], c * G_)][0]
            O = kron(chiM, c * G_)
            good.append(shell_verdict(c * G_) == 'REAL' and Jsign(CJ, O) == 1)
        ok_ = all(good) and Jsq(CJ) == 1; npass += ok_
        line.append(f'{nm}: {"PASS" if ok_ else "fail"} (V_+ {"ok" if good[0] else "x"}, V_- {"ok" if good[1] else "x"}, J^2 {Jsq(CJ):+d})')
    print(f'      beta_F = {bn:5s}: ' + ' | '.join(line))
check('exactly one of the 16 passes: beta_F = gamma_F (positive internal form) with C_fin = chi_- J_+ (the compact real structure)', npass == 1)

print(); print('=' * 110); print('H. THE COMPOSED WORLDLINE DATUM AS A KREIN DATUM; COMPARISON WITH UNITARITY (S8 Prop. prop:unitary)'); print('=' * 110)
be = kron(betaM, I32)
eps_ = Jsq(CJ_wl); epspp = Jsign(CJ_wl, chi); kap = eps_ * Jsign(CJ_wl, be); kpp = epspp * (1 if comm(be, chi) else -1)
print(f'      signs (eps, eps\'\', kappa, kappa\'\') of (C^4 (x) S, chi, beta_M (x) 1, J_M (x) chi_- J_+) = {(eps_, epspp, kap, kpp)};  S4 Thm 7.1(a) for (J_-,gamma_F): (1, 1, -1, -1)')
check('same signs as S4\'s selected composition: (m,n) = (2,0); kappa = -1 (Grassmann action nonvanishing by S4 Lemma 5.8); kinetic metric beta (gamma^0 (x) 1) = -1', (eps_, epspp, kap, kpp) == (1, 1, -1, -1) and eq(be @ kron(gam[0], I32), -I128))
E = shells(DFwl)
check('rest-frame shells of the worldline operator on H_+: all real, E^2 = |v+|^2 + |v-|^2', np.allclose(E.imag, 0, atol=1e-8) and np.allclose(E.real ** 2, Gpp + Gmm))
setA = {(a, b) for (a, b, X) in biv if aherm(X)}                           # unitary for the positive form (S8 prop:unitary(ii))
setB = {(a, b) for (a, b, X) in biv if Jsign(Jc, X) == 1}                  # commute with the compact real structure
setC = {(a, b) for (a, b, X) in biv if comm(Wp, X)}
check('the bivectors anti-Hermitian for the positive form (S8 prop:unitary(ii)), those commuting with chi_- J_+, and those commuting with W\' are the same 21', setA == setB == setC and len(setA) == 21)
# chi_- J_+ is determined by (Gamma_a, positive form): it is the antiunitary commuting with the Hermitian generators / anticommuting with the anti-Hermitian ones
C2 = solve_antiunitary(Gam, [1 if herm(x) else -1 for x in Gam])
check('chi_- J_+ is fixed (up to phase) by the Clifford generators and the positive form alone: it is the antiunitary commuting with the Hermitian Gamma_a and anticommuting with the anti-Hermitian ones', prop(C2, Jc) is not None)
check('the other candidate, anticommuting with the Hermitian and commuting with the anti-Hermitian generators, is chi_+ J_+ with square -1 (and composed J^2 = -1)', prop(solve_antiunitary(Gam, [-1 if herm(x) else 1 for x in Gam]), LJ(chip, Cp)) is not None and Jsq(LJ(chip, Cp)) == -1)

print(); print('=' * 110)
print(f'TOTAL FAILED CHECKS: {NFAIL[0]}')
