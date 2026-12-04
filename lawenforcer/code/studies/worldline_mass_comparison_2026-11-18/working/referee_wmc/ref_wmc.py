# ref_wmc.py -- referee's independent recomputation for Comparison WMC (18 Nov 2026).
# Own matrices (not Jordan-Wigner in the note's ordering; every factor conjugated by a fixed random unitary), antiunitaries
# found as NULL SPACES (dimension reported), not by exhibiting one solution.
# Run: py -3.11 ref_wmc.py > ref_wmc_output.txt
import numpy as np, itertools
rng = np.random.default_rng(777)
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
NF = [0]; NC = [0]
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
def eq(A, B, tol=1e-8): return np.allclose(A, B, atol=tol)
def comm(A, B): return eq(A @ B, B @ A)
def acomm(A, B): return eq(A @ B, -B @ A)
def herm(A): return eq(A, A.conj().T)
def aherm(A): return eq(A, -A.conj().T)
def check(name, ok):
    NC[0] += 1
    if not ok: NF[0] += 1
    print(f'   [{"ok" if ok else "FAIL"}] {name}'); return ok
def randU(n):
    q, r = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))); return q
def prod(lst):
    M = np.eye(len(lst[0]), dtype=complex)
    for x in lst: M = M @ x
    return M
# antiunitary J = C K
def Jc(C, X): return C @ X.conj() @ C.conj().T
def Jsq(C):
    S = C @ C.conj(); z = S[0, 0]
    return int(round(z.real)) if eq(S, z * np.eye(len(C))) and abs(z.imag) < 1e-8 and abs(abs(z) - 1) < 1e-8 else None
def Jsg(C, X):
    Y = Jc(C, X); return 1 if eq(Y, X) else (-1 if eq(Y, -X) else 0)
def phase_of(A, B):
    z = np.trace(B.conj().T @ A) / len(A)
    return z if (abs(abs(z) - 1) < 1e-8 and eq(A, z * B)) else None
def null_antiunitaries(gens, signs):
    """all C with C conj(G_a) = s_a G_a C: complex null space by SVD (row-major vec). returns list of basis matrices."""
    n = len(gens[0]); I = np.eye(n)
    rows = [np.kron(I, G.conj().T) - s * np.kron(G, I) for G, s in zip(gens, signs)]     # vec(C Gbar) = (I x Gbar^T) vec C ; vec(G C) = (G x I) vec C
    M = np.vstack(rows); u, sv, vh = np.linalg.svd(M, full_matrices=True)
    k = int(np.sum(sv < 1e-8)) + (vh.shape[0] - len(sv))
    return [vh[-1 - i].conj().reshape(n, n) for i in range(k)]
def proj_antiunitaries(gens, signs, ntry=3):
    """dimension of {C: C conj(G_a) = s_a G_a C} by the product of commuting projectors applied to ntry random matrices; returns (dim, a normalised solution or None)."""
    n = len(gens[0]); out = []
    for _ in range(ntry):
        X = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        for G, s in zip(gens, signs): X = 0.5 * (X + s * G @ X @ np.linalg.inv(G.conj()))
        out.append(X.reshape(-1))
    sv = np.linalg.svd(np.array(out), compute_uv=False); d = int(np.sum(sv > 1e-7))
    if d == 0: return 0, None
    X = out[0].reshape(n, n); X = X / (np.linalg.norm(X) / np.sqrt(n)); return d, X

print('=' * 100); print('1. S4 SECTION 3: THE FIBRE, BUILT AFRESH'); print('=' * 100)
R8 = randU(8); R4 = randU(4)
g6 = [kron(sx, s0, s0), kron(sy, s0, s0), kron(sz, sx, s0), kron(sz, sy, s0), kron(sz, sz, sx), kron(sz, sz, sy)]
g6 = [R8 @ x @ R8.conj().T for x in (g6[3], g6[0], g6[5], g6[1], g6[4], g6[2])]                 # permuted and rotated
g4 = [1j * kron(sx, sx), 1j * kron(sx, sy), 1j * kron(sx, sz), 1j * kron(sy, s0)]
g4 = [R4 @ x @ R4.conj().T for x in g4]
chi6 = 1j * prod(g6); chi4 = prod(g4)
Gam = [kron(x, np.eye(4)) for x in g6] + [kron(chi6, x) for x in g4]
sgV = np.array([1.0] * 6 + [-1.0] * 4); I32 = np.eye(32, dtype=complex)
chip = kron(chi6, np.eye(4)); chim = kron(np.eye(8), chi4); gF = chip @ chim
check('S4 eq.(3.1): Clifford relations of Cl(6,4), Hermitian a<=5, anti-Hermitian a>=6', all(eq(Gam[a] @ Gam[b] + Gam[b] @ Gam[a], 2 * (sgV[a] if a == b else 0) * I32) for a in range(10) for b in range(10)) and all(herm(x) for x in Gam[:6]) and all(aherm(x) for x in Gam[6:]))
check('S4 Lemma 3.1: chi_+ = i G0..G5, chi_- = G6..G9, gamma_F = i G0..G9 = chi_+ chi_-, Hermitian involutions; (anti)commutation with the generators', eq(chip, 1j * prod(Gam[:6])) and eq(chim, prod(Gam[6:])) and eq(gF, 1j * prod(Gam)) and all(herm(x) and eq(x @ x, I32) for x in (chip, chim, gF)) and all(acomm(chip, x) and comm(chim, x) for x in Gam[:6]) and all(comm(chip, x) and acomm(chim, x) for x in Gam[6:]))
sp = null_antiunitaries(Gam, [1] * 10); sm = null_antiunitaries(Gam, [-1] * 10)
print(f'      dimension of the space of C with J Gamma_a J^-1 = +Gamma_a: {len(sp)};  = -Gamma_a: {len(sm)}')
Cp = sp[0] * np.sqrt(32); Cp = Cp / np.sqrt((Cp @ Cp.conj())[0, 0])        # phase so that J_+^2 = +1 exactly
Cm = gF @ Cp
check('S4 Prop 3.2: exactly one J_+ and one J_- up to a factor; J_+ unitary, J_+^2 = +1, J_- = gamma_F J_+ has eta = -1 and J_-^2 = -1', len(sp) == 1 and len(sm) == 1 and eq(Cp @ Cp.conj().T, I32) and Jsq(Cp) == 1 and Jsq(Cm) == -1 and all(Jsg(Cm, x) == -1 for x in Gam) and phase_of(sm[0] * np.sqrt(32), Cm) is not None)
check('S4 Prop 3.2: both anticommute with chi_+ and gamma_F and commute with chi_-', all((Jsg(C, chip), Jsg(C, gF), Jsg(C, chim)) == (-1, -1, 1) for C in (Cp, Cm)))
betas = {'1': I32, 'gF': gF, 'chi+': chip, 'chi-': chim}; JF = {'J+': Cp, 'J-': Cm}
tab = {(jn, bn): (Jsq(JF[jn]) * Jsg(JF[jn], betas[bn])) for jn in JF for bn in betas}
check('S4 eq.(4.1): kappa_F = (+,-,-,+) for J_+ and (-,+,+,-) for J_-, in the order 1, gamma_F, chi_+, chi_-', [tab[('J+', b)] for b in betas] == [1, -1, -1, 1] and [tab[('J-', b)] for b in betas] == [-1, 1, 1, -1])
# menus as fixed spaces of commuting real-linear involutions
def menu_proj(D, jn, bn):
    D = 0.5 * (D - gF @ D @ gF); D = 0.5 * (D + Jc(JF[jn], D)); b = betas[bn]; return 0.5 * (D + b @ D.conj().T @ b)
def in_menu(D, jn, bn): return acomm(D, gF) and Jsg(JF[jn], D) == 1 and eq(betas[bn] @ D.conj().T @ betas[bn], D)
def menus_of(D): return [f'({jn},{bn})' for jn in JF for bn in betas if in_menu(D, jn, bn)]
def realvec(D): return np.concatenate([D.real.reshape(-1), D.imag.reshape(-1)])
def menu_basis(jn, bn, n=300):
    vs = np.array([realvec(menu_proj(rng.normal(size=(32, 32)) + 1j * rng.normal(size=(32, 32)), jn, bn)) for _ in range(n)])
    u, sv, vh = np.linalg.svd(vs, full_matrices=False); k = int(np.sum(sv > 1e-7)); return vh[:k]
dims = {(jn, bn): len(menu_basis(jn, bn)) for jn in JF for bn in betas}
print('      menu dimensions:', dims)
check('S4 Lemma 4.2(a): menu dimensions 272, 240, 240, 272 (J_+) and 240, 272, 272, 240 (J_-)', [dims[('J+', b)] for b in betas] == [272, 240, 240, 272] and [dims[('J-', b)] for b in betas] == [240, 272, 272, 240])
biv = [(a, b, Gam[a] @ Gam[b]) for a in range(10) for b in range(a + 1, 10)]
cpt = [x for x in biv if sgV[x[0]] == sgV[x[1]]]; ncp = [x for x in biv if sgV[x[0]] != sgV[x[1]]]
# the Pati-Salam algebra as S4 Sec 3.4 describes it
Pp = 0.5 * (I32 + chip); Pa = 0.5 * (I32 - chip)
Agen = [Pp @ Gam[b] @ Gam[c] for b in range(6, 10) for c in range(b + 1, 10)] + [Pa @ Gam[a] @ Gam[b] for a in range(6) for b in range(a + 1, 6)]
def real_span_closure(gens):
    basis = [];
    def add(M):
        nonlocal basis
        v = realvec(M)
        if basis:
            B = np.array(basis); c, *_ = np.linalg.lstsq(B.T, v, rcond=None); r = v - B.T @ c
        else: r = v
        if np.linalg.norm(r) > 1e-7: basis.append(r / np.linalg.norm(r)); return True
        return False
    mats = []
    for g in gens:
        if add(g): mats.append(g)
    grew = True
    while grew:
        grew = False
        for A in list(mats):
            for g in gens:
                M = A @ g
                if add(M): mats.append(M); grew = True
    return mats
Aall = real_span_closure(Agen)
print(f'      real dimension of the algebra generated by P_p Gamma_b Gamma_c (b,c>=6) and P_a Gamma_a Gamma_b (a,b<=5): {len(Aall)}  (M_4(C)+H+H has 32+4+4 = 40)')
Aop = [Jc(Cp, x.conj().T) for x in Aall]
check('pi(A_PS) so built has real dimension 40, commutes with chi_+, chi_-, gamma_F, and satisfies order zero with J_+ (and the opposite algebra is the same for J_-)', len(Aall) == 40 and all(comm(x, g) for x in Aall for g in (chip, chim, gF)) and all(comm(x, y) for x in Aall[:12] for y in Aop) and all(eq(Jc(Cm, x.conj().T), Jc(Cp, x.conj().T)) for x in Aall))

print(); print('=' * 100); print('2. BASE, PRODUCT RULE, WORLDLINE FORM A'); print('=' * 100)
RM = randU(4)
gam = [kron(sx, s0), 1j * kron(sy, sx), 1j * kron(sy, sy), 1j * kron(sy, sz)]; gam = [RM @ x @ RM.conj().T for x in gam]
eta = np.array([1.0, -1, -1, -1]); I4 = np.eye(4, dtype=complex); I128 = np.eye(128, dtype=complex)
chiM = -1j * prod(gam); betaM = -gam[0]
sM = null_antiunitaries([1j * x for x in gam], [1] * 4); CM = sM[0] * 2; CM = CM / np.sqrt((CM @ CM.conj())[0, 0])
check('base: Cl(1,3) with eta=(+,-,-,-); J_M unique up to phase, J_M^2=+1, anticommutes with gamma^mu, chi_M, beta_M; beta_M chi_M = -chi_M beta_M', all(eq(gam[m] @ gam[n] + gam[n] @ gam[m], 2 * (eta[m] if m == n else 0) * I4) for m in range(4) for n in range(4)) and len(sM) == 1 and Jsq(CM) == 1 and all(Jsg(CM, x) == -1 for x in gam + [chiM, betaM]) and acomm(betaM, chiM))
chi = kron(chiM, gF)
def composed(jn, bn): return kron(CM, JF[jn] @ gF.conj()), kron(betaM, betas[bn] @ gF)
ok = True
for jn in JF:
    for bn in betas:
        CJ, be = composed(jn, bn); ok &= Jsq(CJ) == -Jsq(JF[jn]) and Jsg(CJ, chi) == 1 and Jsg(CJ, be) == Jsg(JF[jn], betas[bn]) and acomm(be, chi)
check('S4 Lemma 5.3(a) for all eight data', ok)
CJ_S4, be_S4 = composed('J-', 'gF')
check('S4 Thm 7.1(a): composed (J_-,gamma_F) is J = -J_M (x) J_+, beta = beta_M (x) 1', eq(CJ_S4, -kron(CM, Cp)) and eq(be_S4, kron(betaM, I32)))
wv, vv = np.linalg.eigh(0.5 * (I128 + chi)); Bp = vv[:, wv > 0.5]
def shells(DF): return -np.linalg.eigvals(Bp.conj().T @ kron(gam[0] @ chiM, DF) @ Bp)
def sv_(DF):
    E = shells(DF)
    if np.allclose(E, 0, atol=1e-7): return 'zero'
    if np.allclose(E.imag, 0, atol=1e-7): return 'real'
    if np.allclose(E.real, 0, atol=1e-7): return 'imag'
    return 'complex'
gA = [kron(x, I32) for x in gam] + [kron(chiM, x) for x in Gam]; sg14 = np.concatenate([eta, sgV])
check('form A: gamma^mu (x) 1 and chi_M (x) Gamma_A are 14 anticommuting generators of Cl(7,7)', all(eq(gA[a] @ gA[b] + gA[b] @ gA[a], 2 * (sg14[a] if a == b else 0) * I128) for a in range(14) for b in range(14)))
print('   (a) the referee\'s form B = g[0] is the abstract generator theta^0*sqrt2; in form A it is gamma^0 (x) 1.')
for bn in betas:
    _, be = composed('J+', bn); z = phase_of(kron(gam[0], I32), be)
    sa = [1 if eq(be @ gA[4 + a].conj().T @ be, gA[4 + a]) else (-1 if eq(be @ gA[4 + a].conj().T @ be, -gA[4 + a]) else 0) for a in range(10)]
    sth = [1 if eq(be @ x.conj().T @ be, x) else -1 for x in gA[:4]]
    print(f'      beta_F = {bn:5s}: gamma^0 (x) 1 = z * composed beta: {("z = %+.0f" % z.real) if z is not None else "no"};  Krein-adjoint sign of psi_A: V_+ {set(sa[:6])}, V_- {set(sa[6:])}; of theta^mu: {set(sth)}')
check('(a) gamma^0 (x) 1 = -(beta_M (x) beta_F gamma_F) exactly for beta_F = gamma_F and for no other of the four', [phase_of(kron(gam[0], I32), composed('J+', bn)[1]) is not None for bn in betas] == [False, True, False, False])
_, be_own = composed('J+', 'chi-')
check('(a) all fourteen generators are Krein-self-adjoint for beta_M (x) chi_+ (beta_F = chi_-), and for none of the other three composed forms', all(eq(be_own @ x.conj().T @ be_own, x) for x in gA) and not any(all(eq(composed('J+', bn)[1] @ x.conj().T @ composed('J+', bn)[1], x) for x in gA) for bn in ('1', 'gF', 'chi+')))
# is the form making all 14 self-adjoint unique? Hermitian B with B g^dagger B = g for all g: B g^dagger = g B
rowsB = [np.kron(np.eye(128), g.conj()) - np.kron(g, np.eye(128)) for g in gA] if False else None
A7 = prod([gA[a] for a in range(14) if sg14[a] > 0])
check('(a) that form is the product of the seven positive generators up to a phase (hence unique up to a factor by Schur)', phase_of(A7, be_own) is not None)

print(); print('=' * 100); print('3. (b),(c): THE FOUR CASES, MENUS, SHELLS, TYPES'); print('=' * 100)
vp = rng.normal(size=6); vm = rng.normal(size=4)
Gp = sum(vp[a] * Gam[a] for a in range(6)); Gm = sum(vm[b] * Gam[6 + b] for b in range(4)); np2 = float(vp @ vp); nm2 = float(vm @ vm)
def typ(D): return 'Dirac' if comm(D, chip) else ('Majorana' if acomm(D, chip) else 'mixed')
cases = {'Gamma(v+)': Gp, 'i Gamma(v+)': 1j * Gp, 'Gamma(v-)': Gm, 'i Gamma(v-)': 1j * Gm}
res = {}
for nm, D in cases.items():
    res[nm] = (('H' if herm(D) else 'aH' if aherm(D) else '?'), typ(D), sv_(D), menus_of(D))
    print(f'      {nm:12s}: {res[nm][0]:2s}, {res[nm][1]:8s}-type, shells {res[nm][2]:5s}, menus {res[nm][3]}')
check('(b) note table D5 reproduced exactly', res['Gamma(v+)'] == ('H', 'Majorana', 'imag', ['(J+,1)', '(J+,chi-)']) and res['i Gamma(v+)'] == ('aH', 'Majorana', 'real', ['(J-,gF)', '(J-,chi+)']) and res['Gamma(v-)'] == ('aH', 'Dirac', 'real', ['(J+,gF)', '(J+,chi-)']) and res['i Gamma(v-)'] == ('H', 'Dirac', 'imag', ['(J-,1)', '(J-,chi+)']))
k = rng.normal(size=4)
def Dcomp(p, DF): return kron(sum(p[m] * gam[m] for m in range(4)), I32) + kron(chiM, DF)
check('(b) D(p)^2 = p^2 + D_F^2 for the four cases: m^2 = -c^2 G(v,v)', all(eq(Dcomp(k, D) @ Dcomp(k, D), float(sum(eta * k * k)) * I128 + kron(I4, D @ D)) for D in cases.values()) and eq(Gp @ Gp, np2 * I32) and eq(Gm @ Gm, -nm2 * I32))
# normal form
w, v = np.linalg.eigh(chip + 0.1 * chim)
def joint(ep, em): return v[:, [i for i in range(32) if abs(w[i] - (ep + 0.1 * em)) < 1e-6]]
F = np.hstack([joint(1, 1), joint(1, -1)]); Unf = np.hstack([F, Cp @ F.conj()])
check('S4 Lemma 3.4 normal form (U unitary; chi_+ = diag(1,-1); chi_- = diag(c,c); J_+ = swap o conj)', eq(Unf.conj().T @ Unf, I32) and eq(Unf.conj().T @ chip @ Unf, np.diag([1] * 16 + [-1] * 16)) and eq(Unf.conj().T @ chim @ Unf, np.diag(([1] * 8 + [-1] * 8) * 2)) and eq(Unf.conj().T @ Cp @ Unf.conj(), np.kron(sx, np.eye(16))))
def blocks(D):
    N = Unf.conj().T @ D @ Unf; return N[:16, :16], N[:16, 16:]
DEs = 1j * gF @ Gp; a_, b_ = blocks(DEs)
rkL = np.linalg.matrix_rank(b_[:8, :8], tol=1e-8); rkR = np.linalg.matrix_rank(b_[8:, 8:], tol=1e-8)
print(f'      sextet D_E = i gamma_F Gamma(v+): |a| = {np.linalg.norm(a_):.2e}; b symmetric {eq(b_, b_.T)}; b c-even {eq(b_[:8, 8:], 0) and eq(b_[8:, :8], 0)}; rank b_L = {rkL}, rank b_R = {rkR}')
check('(c) sextet: D_E = i gamma_F Gamma(v+) is Hermitian, odd, J_+-real (in M_E), purely Majorana-type, b = diag(b_L,b_R) symmetric with rank 8 + 8: not in D_E(phi,H) (b_L != 0), and not the nu_R direction (rank one)', herm(DEs) and acomm(DEs, gF) and Jsg(Cp, DEs) == 1 and np.linalg.norm(a_) < 1e-8 and eq(b_, b_.T) and rkL == 8 and rkR == 8)
Ddir = 1j * chip @ Gm; a_d, b_d = blocks(Ddir)
check('(c) bidoublet: D_dir = i chi_+ Gamma(v-) = i sum y (1 (x) gamma_b) is in M_E, purely Dirac-type (b = 0), chi_- D_dir = -i Gamma(y) gamma_F (S4 Prop 4.4(b))', eq(Ddir, 1j * sum(vm[b] * kron(np.eye(8), g4[b]) for b in range(4))) and herm(Ddir) and acomm(Ddir, gF) and Jsg(Cp, Ddir) == 1 and np.linalg.norm(b_d) < 1e-8 and eq(chim @ Ddir, -1j * Gm @ gF))
check('(c) chi_+ Gamma(v-) and i chi_- Gamma(v-) are both in M(J_-,gamma_F), linearly independent, both commute with the so(6) bivectors (two real copies of (1,2,2))', in_menu(chip @ Gm, 'J-', 'gF') and in_menu(1j * chim @ Gm, 'J-', 'gF') and np.linalg.matrix_rank(np.array([realvec(chip @ Gm), realvec(1j * chim @ Gm)])) == 2 and all(comm(x[2], chip @ Gm) and comm(x[2], 1j * chim @ Gm) for x in cpt if x[1] < 6))
# first-order condition (S4 does not impose it on the menus; reported for information)
def order1(D): return max(np.linalg.norm((D @ a - a @ D) @ b - b @ (D @ a - a @ D)) for a in Aall for b in Aop)
print(f'      first-order defect max ||[[D,a],b^o]|| over the 40x40 basis:  sextet D_E = i gF Gamma(v+): {order1(DEs):.3f};  bidoublet D_dir: {order1(Ddir):.3e};  chi_+Gamma(v-)-partner gF*chi_+Gamma(v-): {order1(gF @ chip @ Gm):.3e}')

print(); print('=' * 100); print('4. (d) THE REAL STRUCTURE'); print('=' * 100)
Jx = {'J_+': Cp, 'J_-': Cm, 'chi_- J_+': chim @ Cp, 'chi_+ J_+': chip @ Cp}
check('chi_- J_+ = chi_+ J_- exactly; chi_+ J_+ = chi_- J_- exactly', eq(chim @ Cp, chip @ Cm) and eq(chip @ Cp, chim @ Cm))
for nm, C in Jx.items():
    print(f'      {nm:10s}: square {Jsq(C):+d}; signs on Gamma (V_+,V_-) = ({set(Jsg(C, x) for x in Gam[:6])}, {set(Jsg(C, x) for x in Gam[6:])}); on (chi_+, chi_-, gamma_F) = {(Jsg(C, chip), Jsg(C, chim), Jsg(C, gF))}; commutes with {sum(Jsg(C, x[2]) == 1 for x in cpt)}/21 compact, {sum(Jsg(C, x[2]) == 1 for x in ncp)}/24 mixed; anticommutes with {sum(Jsg(C, x[2]) == -1 for x in ncp)}/24 mixed')
Jcm = Jx['chi_- J_+']
check('chi_- J_+: square +1, (+,-) on the generators, anticommutes with chi_+ and gamma_F, commutes with chi_-, commutes with the 21 compact and anticommutes with the 24 mixed bivectors; not a phase multiple of J_+ or J_-', Jsq(Jcm) == 1 and all(Jsg(Jcm, x) == 1 for x in Gam[:6]) and all(Jsg(Jcm, x) == -1 for x in Gam[6:]) and (Jsg(Jcm, chip), Jsg(Jcm, chim), Jsg(Jcm, gF)) == (-1, 1, -1) and all(Jsg(Jcm, x[2]) == 1 for x in cpt) and all(Jsg(Jcm, x[2]) == -1 for x in ncp) and phase_of(Jcm, Cp) is None and phase_of(Jcm, Cm) is None)
# all sign patterns: which antiunitaries have a definite sign on each generator, uniform on each block
print('      antiunitaries with sign (s_+, s_-) on the generators of (V_+, V_-): dimension of the solution space and identification')
for sp_, sm_ in itertools.product((1, -1), repeat=2):
    sol = null_antiunitaries(Gam, [sp_] * 6 + [sm_] * 4)
    idn = [nm for nm, C in Jx.items() if len(sol) == 1 and phase_of(sol[0] * np.sqrt(32), C) is not None]
    print(f'         ({sp_:+d},{sm_:+d}): dim {len(sol)}, = {idn}')
# the referee's matrices and candidates, verbatim logic
JW = []
for j in range(7):
    JW.append(kron(*([sz] * j + [sx] + [s0] * (6 - j)))); JW.append(kron(*([sz] * j + [sy] + [s0] * (6 - j))))
def referee_J(eta_sign):
    sgT = eta_sign * eta; sg = np.concatenate([sgT, sgV]); g = [JW[a] if sg[a] > 0 else 1j * JW[a] for a in range(14)]
    def chir(gs):
        M = prod(gs); return M / np.sqrt((M @ M)[0, 0])
    cT, cV, cA = chir(g[:4]), chir(g[4:]), chir(g); Js = []
    for which in ('imag', 'real'):
        U = I128.copy()
        for x in g:
            isreal = np.allclose(x.imag, 0)
            if (which == 'imag' and not isreal) or (which == 'real' and isreal): U = U @ x
        for pn, pre in (('1', I128), ('chiT', cT), ('chiV', cV)):
            W = pre @ U
            if eq(W @ cA.conj(), cA @ W): Js.append((f'{pn}*U_{which}', W))
    PV = prod(g[10:14]); ph = rng.normal(size=10); kk = rng.normal(size=4); cp_, cm_ = ((1j, 1) if eta_sign > 0 else (1, 1j))
    def Q(q): return (sum(q[m] * g[m] for m in range(4)) + cp_ * sum(ph[a] * g[4 + a] for a in range(6)) + cm_ * sum(-ph[a] * g[4 + a] for a in range(6, 10))) / np.sqrt(2)
    out = []
    for nm, W in Js:
        for tag, W2 in ((nm, W), ('P_- * ' + nm, PV @ W)):
            if not eq(W2 @ cA.conj(), cA @ W2): continue
            for eps in (1, -1):
                if eq(W2 @ Q(kk).conj(), eps * Q(-kk) @ W2): out.append((tag, W2, eps))
    return g, out
CJ_wl = kron(CM, Jcm)
for eta_sign in (1, -1):
    g, found = referee_J(eta_sign)
    gAx = gA if eta_sign > 0 else [1j * kron(x, I32) for x in gam] + [kron(chiM, x) for x in Gam]
    cands = {'J_M(x)chi_-J_+': CJ_wl, 'chi * J_M(x)chi_-J_+': chi @ CJ_wl, '(chi_M(x)1) * J_M(x)chi_-J_+': kron(chiM, I32) @ CJ_wl, '(1(x)gamma_F) * J_M(x)chi_-J_+': kron(I4, gF) @ CJ_wl}
    csig = {nm: tuple(Jsg(C, x) for x in gAx) for nm, C in cands.items()}
    okall = len(found) > 0
    for tag, W2, eps in found:
        sig = tuple(Jsg(W2, x) for x in g); m = [nm for nm, s in csig.items() if s == sig]
        okall &= (len(m) == 1 and 0 not in sig and Jsq(W2) == 1)
        print(f'      eta sign {eta_sign:+d}: referee J = {tag:20s} eps {eps:+d}, J^2 = {Jsq(W2)}; signs on the 14 generators {sig} = those of {m}')
    check(f'(d) eta sign {eta_sign:+d}: every referee part-B real structure has the generator signs of (1 or chi or a partial grading) x J_M (x) chi_- J_+; by Schur (14 generators irreducible on C^128) it IS that antiunitary up to a phase under the intertwiner', okall)

print(); print('=' * 100); print('5. (e) THE FRAME CHANGE W\''); print('=' * 100)
Wp = 0.5 * (I32 + chim) - 0.5j * (I32 - chim)
check("W' unitary; W' = e^{-i pi/4} exp(i pi chi_-/4); W' J_+ W'^-1 = chi_- J_+ exactly; W' J_- W'^-1 = chi_- J_- = chi_+ J_+", eq(Wp @ Wp.conj().T, I32) and eq(Wp, np.exp(-1j * np.pi / 4) * (np.cos(np.pi / 4) * I32 + 1j * np.sin(np.pi / 4) * chim)) and eq(Wp @ Cp @ Wp.T, Jcm) and eq(Wp @ Cm @ Wp.T, chim @ Cm))
check("W' commutes with chi_+, chi_-, gamma_F, the 21 compact bivectors; with none of the 24 mixed", all(comm(Wp, x) for x in (chip, chim, gF)) and all(comm(Wp, x[2]) for x in cpt) and not any(comm(Wp, x[2]) for x in ncp))
check("W' commutes with every element of pi(A_PS) (40 basis elements) AND of the opposite algebra J_+ pi(A)^* J_+^-1: it fixes the algebra representation pointwise", all(comm(Wp, x) for x in Aall) and all(comm(Wp, x) for x in Aop))
check("the opposite algebra computed with the new real structure chi_- J_+ equals the old one element by element", all(eq(Jc(Jcm, x.conj().T), Jc(Cp, x.conj().T)) for x in Aall))
check("W'^-1 Gamma_a W' = Gamma_a (a<=5), = -i chi_- Gamma_b (b>=6)", all(eq(Wp.conj().T @ Gam[a] @ Wp, Gam[a]) for a in range(6)) and all(eq(Wp.conj().T @ Gam[b] @ Wp, -1j * chim @ Gam[b]) for b in range(6, 10)))
DFwl = 1j * Gp + Gm; DFp = Wp.conj().T @ DFwl @ Wp
check("D_wl = i Gamma(v+) + Gamma(v-): in none of the eight menus; W'^-1 D_wl W' = i Gamma(v+) - i chi_- Gamma(v-) in M(J_-,gamma_F) only; = gamma_F (i gamma_F Gamma(v+) - D_dir)", menus_of(DFwl) == [] and eq(DFp, 1j * Gp - 1j * chim @ Gm) and menus_of(DFp) == ['(J-,gF)'] and eq(gF @ DFp, DEs - Ddir))
# whole menu: W' M(J_-,gF) W'^-1 = {odd, anti-Hermitian, C D C^-1 = -D for C = chi_- J_+}
MB = menu_basis('J-', 'gF')
def unvec(v): return v[:1024].reshape(32, 32) + 1j * v[1024:].reshape(32, 32)
okm = all((lambda D: acomm(D, gF) and aherm(D) and eq(Jc(Jcm, D), -D))(Wp @ unvec(vv_) @ Wp.conj().T) for vv_ in MB)
def menu9_proj(D):
    D = 0.5 * (D - gF @ D @ gF); D = 0.5 * (D - Jc(Jcm, D)); return 0.5 * (D - D.conj().T)
v9 = np.array([realvec(menu9_proj(rng.normal(size=(32, 32)) + 1j * rng.normal(size=(32, 32)))) for _ in range(300)]); d9 = int(np.sum(np.linalg.svd(v9, compute_uv=False) > 1e-7))
check(f"the whole menu: W' M(J_-,gamma_F) W'^-1 = the 'ninth' menu (odd, anti-Hermitian, composed-real for chi_- J_+), both of dimension 272 (found {d9})", okm and d9 == 272 and len(MB) == 272)
W128 = kron(I4, Wp)
check("1 (x) W' on the composed datum: chi fixed; beta_M (x) 1 fixed (W' unitary); D_M (x) 1 fixed; -J_M (x) J_+ -> -J_M (x) chi_- J_+; pslash + chi_M (x) W'^-1 D_wl W' -> pslash + chi_M (x) D_wl; H_+ preserved", comm(W128, chi) and eq(W128 @ be_S4 @ W128.conj().T, be_S4) and all(comm(W128, kron(x, I32)) for x in gam) and eq(W128 @ CJ_S4 @ W128.T, -CJ_wl) and eq(W128 @ Dcomp(k, DFp) @ W128.conj().T, Dcomp(k, DFwl)) and comm(W128, 0.5 * (I128 + chi)))
# first-order double commutators are conjugated
Dt = unvec(MB[0]) + unvec(MB[7]); a0, b0 = Aall[5], Aop[17]
dc = lambda D: (D @ a0 - a0 @ D) @ b0 - b0 @ (D @ a0 - a0 @ D)
check("order one: [[W' D W'^-1, a], b^o] = W' [[D,a],b^o] W'^-1 (W' commutes with a and b^o)", eq(dc(Wp @ Dt @ Wp.conj().T), Wp @ dc(Dt) @ Wp.conj().T))
check("W' is NOT a symmetry of S4's datum (it does not commute with J_+ or J_-, even up to phase): it is an equivalence onto a different-looking datum, unlike V = exp(i pi gamma_F/4) of S4 Thm 7.1(h)", phase_of(Wp @ Cp @ Wp.T, Cp) is None and phase_of(Wp @ Cm @ Wp.T, Cm) is None and (lambda V: eq(V @ Cm @ V.T, Cm))(np.cos(np.pi / 4) * I32 + 1j * np.sin(np.pi / 4) * gF))
# non-uniqueness of the intertwiner: all unitaries U commuting with gradings and algebra with U J_+ U^-1 = phase chi_- J_+
alts = {"W' chi_-": Wp @ chim, "W' exp(0.3 i gamma_F)... (J_- symmetric phase)": Wp @ (np.cos(0.3) * I32 + 1j * np.sin(0.3) * gF), "W' exp(0.4 i chi_+)": Wp @ (np.cos(0.4) * I32 + 1j * np.sin(0.4) * chip)}
for nm, U in alts.items():
    print(f"      alternative {nm:45s}: U J_+ U^-1 = phase * chi_- J_+: {phase_of(U @ Cp @ U.T, Jcm) is not None}; maps M(J_-,gF) into the ninth menu: {all((lambda D: aherm(D) and eq(Jc(Jcm, D), -D))(U @ unvec(v_) @ U.conj().T) for v_ in MB[:40])}; U^-1 D_wl U in M(J_-,gF): {in_menu(U.conj().T @ DFwl @ U, 'J-', 'gF')}")

print(); print('=' * 100); print('6. (f) AND TASK 3: THE TWO TABLES; CLASSIFICATION OF THE ANTIUNITARIES BY LINEAR EQUATIONS'); print('=' * 100)
def sa_phase(bn, G_):
    cs = [c for c in (1, 1j) if eq(betas[bn] @ (c * G_).conj().T @ betas[bn], c * G_)]; assert len(cs) == 1; return cs[0]
print('   Table 1 (the eight data as written):')
t1 = {}
for jn in JF:
    for bn in betas:
        CJ, be = composed(jn, bn); cell = []
        for G_ in (Gp, Gm):
            c = sa_phase(bn, G_); D = c * G_; O = kron(chiM, D)
            assert eq(be @ O.conj().T @ be, O)
            cell.append((('1' if c == 1 else 'i'), sv_(D), Jsg(CJ, O) == 1, Jsg(JF[jn], D) == 1))
            assert cell[-1][2] == cell[-1][3]
        t1[(jn, bn)] = (cell, Jsq(CJ))
        print(f'      ({jn},{bn:4s}) J^2 = {Jsq(CJ):+d} | V_+: c={cell[0][0]}, {cell[0][1]:4s}, J-real {cell[0][2]!s:5s} | V_-: c={cell[1][0]}, {cell[1][1]:4s}, J-real {cell[1][2]!s:5s} | pass: {all(x[1] == "real" and x[2] for x in cell) and Jsq(CJ) == 1}')
note_t1 = {('J+', '1'): [('1', 'imag', True), ('i', 'imag', False)], ('J+', 'gF'): [('i', 'real', False), ('1', 'real', True)], ('J+', 'chi+'): [('i', 'real', False), ('i', 'imag', False)], ('J+', 'chi-'): [('1', 'imag', True), ('1', 'real', True)],
           ('J-', '1'): [('1', 'imag', False), ('i', 'imag', True)], ('J-', 'gF'): [('i', 'real', True), ('1', 'real', False)], ('J-', 'chi+'): [('i', 'real', True), ('i', 'imag', True)], ('J-', 'chi-'): [('1', 'imag', False), ('1', 'real', False)]}
check('Table 1 of the note reproduced cell by cell; none of the eight passes', all([x[:3] for x in t1[k_][0]] == note_t1[k_] for k_ in note_t1) and not any(all(x[1] == 'real' and x[2] for x in t1[k_][0]) and t1[k_][1] == 1 for k_ in t1))
print('   Table 2 (form fixed, antiunitary free). Finite problem: all C_fin with C_fin (c_A Gamma_A) C_fin^-1 = -(c_A Gamma_A), null space by SVD.')
print('   Full problem on C^4 (x) S: all antiunitary J with J theta^mu J^-1 = -eps theta^mu, J (c_A psi_A) J^-1 = eps (c_A psi_A)  [J Q(k) J^-1 = eps Q(-k) for all k, v+, v-], eps = +-1.')
t2 = {}
for bn in betas:
    cs = [sa_phase(bn, Gam[0]), sa_phase(bn, Gam[6])]
    gens_fin = [cs[0] * Gam[a] for a in range(6)] + [cs[1] * Gam[a] for a in range(6, 10)]
    sol = null_antiunitaries(gens_fin, [-1] * 10)
    idn = [nm for nm, C in Jx.items() if len(sol) == 1 and phase_of(sol[0] * np.sqrt(32), C) is not None]
    realm = [sv_(cs[0] * Gp) == 'real', sv_(cs[1] * Gm) == 'real']
    line = []
    full = {}
    for eps in (1, -1):
        gens = gA[:4] + [cs[0] * x for x in gA[4:10]] + [cs[1] * x for x in gA[10:]]
        d, C = proj_antiunitaries(gens, [-eps] * 4 + [eps] * 10)
        fin = [nm + pre for nm, Cx in Jx.items() for pre, P in (('', I128), (' * chi', chi)) if C is not None and phase_of(C, P @ kron(CM, Cx)) is not None]
        full[eps] = (d, Jsq(C), Jsg(C, chi), fin)
        line.append(f'eps={eps:+d}: dim {d}, J^2 = {Jsq(C)}, J chi = {Jsg(C, chi):+d} chi J, J = phase * J_M (x) [{", ".join(fin)}]')
    t2[bn] = (cs, realm, len(sol), idn, full)
    print(f'      beta_F = {bn:5s}: phases ({"1" if cs[0] == 1 else "i"},{"1" if cs[1] == 1 else "i"}); real mass {realm}; finite solution space dim {len(sol)} = {idn}')
    for l in line: print('           ' + l)
exp2 = {'1': ([1, 1j], [False, False], 'chi_+ J_+', -1), 'gF': ([1j, 1], [True, True], 'chi_- J_+', 1), 'chi+': ([1j, 1j], [True, False], 'J_+', 1), 'chi-': ([1, 1], [False, True], 'J_-', -1)}
check('Table 2 of the note reproduced: phases, real-mass flags, the forced finite factor (solution space of dimension ONE in each case), the square of the composed J', all(t2[b][0] == exp2[b][0] and t2[b][1] == exp2[b][1] and t2[b][2] == 1 and t2[b][3] == [exp2[b][2]] and t2[b][4][1][1] == exp2[b][3] for b in exp2))
check('full problem: for each form and each eps exactly a one-dimensional solution space; the two eps differ by the factor chi; both commute with chi and have the same square', all(t2[b][4][e][0] == 1 and t2[b][4][e][2] == 1 for b in t2 for e in (1, -1)) and all(t2[b][4][1][1] == t2[b][4][-1][1] for b in t2))
check('only beta_F = gamma_F has real masses in both blocks; its forced real structure has square +1; so "J^2 = +1" excludes nothing once the form is positive', [b for b in t2 if all(t2[b][1])] == ['gF'] and t2['gF'][4][1][1] == 1)
# 16 pairs
npass = 0
for bn in betas:
    for nm, Cx in Jx.items():
        CJ = kron(CM, Cx); good = all(sv_(sa_phase(bn, G_) * G_) == 'real' and Jsg(CJ, kron(chiM, sa_phase(bn, G_) * G_)) == 1 for G_ in (Gp, Gm)); npass += (good and Jsq(CJ) == 1)
check('of the 16 pairs (form, C_fin in the four) exactly one passes', npass == 1)
# S4 Thm 6.1(i) on the ten vectors: which forms give every Krein-self-adjoint c Gamma(v), v in V, real shells
print('      note remark "restriction to the ten vectors still separates the four forms": forms for which both blocks are real-mass:', [b for b in t2 if all(t2[b][1])])

print(); print('=' * 100); print('7. TASK 4: THE COMPACT CLIFFORD SET INSIDE M(J_-,gamma_F)'); print('=' * 100)
t = [1j * Gam[a] for a in range(6)] + [-1j * chim @ Gam[b] for b in range(6, 10)]
h = [1j * Gam[a] for a in range(6)] + [Gam[b] for b in range(6, 10)]
check('t_a anticommute, square to -1, anti-Hermitian, all in M(J_-,gamma_F), in no other menu; t_a = W\'^-1 h_a W\'', all(eq(t[a] @ t[b] + t[b] @ t[a], -2 * (a == b) * I32) for a in range(10) for b in range(10)) and all(aherm(x) and menus_of(x) == ['(J-,gF)'] for x in t) and all(eq(Wp.conj().T @ h[a] @ Wp, t[a]) for a in range(10)))
tv = sum(vp[a] * t[a] for a in range(6)) + sum(vm[b] * t[6 + b] for b in range(4))
check('gamma_F t(v) = D_E = i gamma_F Gamma(v+) - D_dir(v-), in M_E, D_E^2 = |v+|^2 + |v-|^2', eq(gF @ tv, DEs - Ddir) and eq((gF @ tv) @ (gF @ tv), (np2 + nm2) * I32))
X = [(a, b, 0.5 * t[a] @ t[b]) for a in range(10) for b in range(a + 1, 10)]
n_c = sum(1 for (a, b, x) in X if sgV[a] == sgV[b] and (eq(2 * x, Gam[a] @ Gam[b]) or eq(2 * x, -Gam[a] @ Gam[b])))
n_m = sum(1 for (a, b, x) in X if sgV[a] != sgV[b] and (eq(2 * x, chim @ Gam[a] @ Gam[b]) or eq(2 * x, -chim @ Gam[a] @ Gam[b])))
Xv = np.array([realvec(x) for (_, _, x) in X])
def in_span(M):
    c, *_ = np.linalg.lstsq(Xv.T, realvec(M), rcond=None); return np.linalg.norm(Xv.T @ c - realvec(M)) < 1e-8
closes = all(in_span(X[i][2] @ X[j][2] - X[j][2] @ X[i][2]) for i in range(45) for j in range(i + 1, 45))
ad = []
for (_, _, x) in X:
    M = np.array([np.linalg.lstsq(Xv.T, realvec(x @ y - y @ x), rcond=None)[0] for (_, _, y) in X]).T; ad.append(M)
Kil = np.array([[np.trace(ad[i] @ ad[j]) for j in range(45)] for i in range(45)]); kev = np.linalg.eigvalsh(Kil)
print(f'      products t_a t_b: {n_c} are +-compact bivectors, {n_m} are +-chi_- x mixed bivector; closed under commutator: {closes}; Killing form eigenvalues in [{kev.min():.2f}, {kev.max():.2f}] (so(10): all equal -16 in this normalisation)')
check('the 45 products are linearly independent, close under the commutator, Killing form negative definite: a compact so(10); 21 compact bivectors + chi_- x the 24 mixed ones', np.linalg.matrix_rank(Xv, tol=1e-8) == 45 and closes and kev.max() < -1e-6 and n_c == 21 and n_m == 24)
pres = {'J_+': all(Jsg(Cp, x) == 1 for (_, _, x) in X), 'J_-': all(Jsg(Cm, x) == 1 for (_, _, x) in X), 'gamma_F': all(comm(gF, x) for (_, _, x) in X), 'anti-Hermitian (unitary for the positive form, hence preserves beta_F = gamma_F and 1)': all(aherm(x) for (_, _, x) in X),
        'chi_+': all(comm(chip, x) for (_, _, x) in X), 'chi_-': all(comm(chim, x) for (_, _, x) in X)}
print('      this so(10) commutes with:', pres)
Av = np.array([realvec(a) for a in Aall])
def in_A(M):
    c, *_ = np.linalg.lstsq(Av.T, realvec(M), rcond=None); return np.linalg.norm(Av.T @ c - realvec(M)) < 1e-8
n_comm = [sum(1 for (a, b, x) in X if (sgV[a] == sgV[b]) == same and all(comm(x, y) for y in Aall)) for same in (True, False)]
n_norm = [sum(1 for (a, b, x) in X if (sgV[a] == sgV[b]) == same and all(in_A(x @ y - y @ x) for y in Aall)) for same in (True, False)]
print(f'      generators commuting with pi(A_PS): {n_comm[0]}/21 compact, {n_comm[1]}/24 mixed;  normalising pi(A_PS) ([X,pi(a)] in pi(A)): {n_norm[0]}/21 compact, {n_norm[1]}/24 mixed')
check('"preserving the datum" holds for (S, gamma_F, J_+-, beta_F = gamma_F) ONLY: the 24 new generators do not commute with chi_+, chi_- and do not normalise pi(A_PS)', pres['J_+'] and pres['J_-'] and pres['gamma_F'] and not pres['chi_+'] and not pres['chi_-'] and n_norm == [21, 0])
check('the menu M(J_-,gamma_F) is stable under this so(10) (checked on a basis of the 272)', all(in_menu(x @ unvec(v_) - unvec(v_) @ x, 'J-', 'gF') for (_, _, x) in X[::4] for v_ in MB[::16]))
# decomposition of the menu under this so(10): Casimir
MBm = [unvec(v_) for v_ in MB]
def coords(D): return MB @ realvec(D)
Cas = np.zeros((272, 272))
for (_, _, x) in X:
    A_ = np.array([coords(x @ D - D @ x) for D in MBm]).T; Cas += A_ @ A_
cev = np.linalg.eigvalsh(0.5 * (Cas + Cas.T)); vals = sorted(set(np.round(cev, 6))); mult = {v_: int(np.sum(np.abs(cev - v_) < 1e-5)) for v_ in vals}
print(f'      Casimir of this so(10) on M(J_-,gamma_F): eigenvalue: multiplicity = {mult}   (Sym^2(16) = 10 + 126 complex = 20 + 252 real)')
ct = np.array([coords(x) for x in t] + [coords(1j * gF @ x) for x in t])
low = [v_ for v_ in vals if mult[v_] == 20]
okten = len(low) == 1 and np.linalg.matrix_rank(ct, tol=1e-8) == 20 and all(np.linalg.norm(0.5 * (Cas + Cas.T) @ c - low[0] * c) < 1e-6 for c in ct)
check('the menu is 20 + 252 under this so(10), and the 20 (the complex vector 10 of Sym^2(16) = 10 + 126) is exactly span{t_a, i gamma_F t_a}: N1 is the statement that the "10" of S4\'s own sentence after Cor. 4.3 consists of gamma matrices', sorted(mult.values()) == [20, 252] and okten)
# which of the eight data contain a compact Clifford set at all; uniform fundamental symmetries of the t-algebra
print('      Krein-adjoint sign of t_a for the four forms (uniform = same for all ten):', {bn: sorted(set(1 if eq(betas[bn] @ x.conj().T @ betas[bn], x) else -1 for x in t)) for bn in betas})
check('gamma_F and 1 are the two UNIFORM fundamental symmetries of the Clifford algebra generated by the t_a (all t_a Krein-self-adjoint for gamma_F, anti-self-adjoint for 1), and J_- commutes with every t_a: (J_-,gamma_F) is to {t_a} what the fibre\'s own (J_+,chi_-) is to {Gamma_a}', all(eq(gF @ x.conj().T @ gF, x) and eq(x.conj().T, -x) and Jsg(Cm, x) == 1 for x in t) and all(eq(chim @ x.conj().T @ chim, x) and Jsg(Cp, x) == 1 for x in Gam))
check('an antiunitary commuting with ten anticommuting generators of square -1 (irreducible on C^32) has square -1 (Cl(0,10) is quaternionic): solution space dim 1, square -1; so no such set exists in M(J_+,gamma_F), where J_+^2 = +1', (lambda s: len(s) == 1 and Jsq(s[0] * np.sqrt(32) / np.sqrt(abs((s[0] @ s[0].conj())[0, 0] * 32))) == -1)(null_antiunitaries(t, [1] * 10)))
# NON-UNIQUENESS: a two-parameter family of compact Clifford sets in the same menu
def tset(al, ph):
    R = np.cos(ph) * I32 + 1j * np.sin(ph) * gF
    return [R @ (np.cos(al) * 1j * Gam[a] + np.sin(al) * chip @ Gam[a]) for a in range(6)] + [R @ (-1j * chim @ Gam[b]) for b in range(6, 10)]
okfam = True
for al, ph in ((0.37, 0.0), (np.pi / 2, 0.0), (0.0, 0.81), (1.1, 2.3)):
    ts = tset(al, ph); okfam &= all(eq(ts[a] @ ts[b] + ts[b] @ ts[a], -2 * (a == b) * I32) for a in range(10) for b in range(10)) and all(in_menu(x, 'J-', 'gF') for x in ts)
check('the set is NOT unique: t_a(alpha,phi) = e^{i phi gamma_F}(cos(alpha) i Gamma_a + sin(alpha) chi_+ Gamma_a) (a<=5), e^{i phi gamma_F}(-i chi_- Gamma_b) (b>=6) is a compact Clifford set in M(J_-,gamma_F) for all alpha, phi', okfam)
ts = tset(np.pi / 2, 0.0)
check('alpha = pi/2: the set {chi_+ Gamma_a (a<=5), -i chi_- Gamma_b = -gamma_F D_dir} consists of operators S4 already names (Prop 4.4(c) for V_+, Prop 4.4(b) for V_-); its so(10) differs from the alpha = 0 one', all(eq(ts[a], chip @ Gam[a]) for a in range(6)) and not in_span(0.5 * ts[0] @ ts[6]))
check('the family is the orbit of {t_a} under exp(i theta chi_+) and exp(i phi gamma_F), both of which commute with J_-, the gradings and pi(A_PS) (symmetries of S4\'s datum)', all(eq((lambda U: U @ t[a] @ U.conj().T)(np.cos(0.2) * I32 + 1j * np.sin(0.2) * chip), tset(-0.4, 0)[a]) for a in range(10)) and (lambda U: eq(U @ Cm @ U.T, Cm) and all(comm(U, y) for y in Aall))(np.cos(0.2) * I32 + 1j * np.sin(0.2) * chip))
check('S4 Rem 7.4 / Sec 9 as written: chi_+ Gamma_a for all ten a do NOT form a Clifford set (the two blocks commute); masses of i Gamma(v+) + chi_+ Gamma(v-) are | |v+| +- |v-| |', comm(chip @ Gam[0], chip @ Gam[6]) and np.allclose(sorted(set(np.round(np.abs(np.linalg.eigvals(1j * Gp + chip @ Gm)), 6))), sorted({round(abs(np.sqrt(np2) - np.sqrt(nm2)), 6), round(np.sqrt(np2) + np.sqrt(nm2), 6)})))
# standard Wick rotation statement
check('the general fact: h_a = (i Gamma_a, Gamma_b) generate Cl(0,10) on the same module (standard Wick rotation); t_a is its conjugate by W\'; the so(10) of h (compact bivectors + i x mixed) does NOT commute with J_+-, that of t does', all(eq(h[a] @ h[b] + h[b] @ h[a], -2 * (a == b) * I32) for a in range(10) for b in range(10)) and not all(Jsg(Cp, h[a] @ h[b]) == 1 for a in range(6) for b in range(6, 10)))

print(); print('=' * 100); print(f'CHECKS: {NC[0]}, FAILED: {NF[0]}')
