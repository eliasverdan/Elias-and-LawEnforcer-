"""K_ops.py -- auditor K, 30 Oct 2026. Independent construction (no record module imported).

Builds Cl(6,4) on C^32 from my own Jordan-Wigner gammas, conjugated by random unitaries in each factor (so no
basis coincides with fst_check2), finds J_+ by solving C conj(G_a) = G_a C, and checks:
  K1  reading A's Lorentzian product (J_+, chi_-), D_F = D_L = chi_- D_E: signs, shells, the stated cause.
  K2  the repaired product (J_-, gamma_F), D_F = chi_+ D_L: signs, shells; the eight-datum classification P1-P4;
      Barrett equivalence; an extension to non-Clifford real structures chi_+ J_+, chi_- J_+.
  K3  what the spectral action sees: D_F^2, D_F^dag D_F, traces, fluctuations (J_+ vs J_-), Tr f.
  K5  fermionic normalisation: Euclidean CCM Pfaffian count; Lorentzian MW vs unrestricted bilinear; kinetic
      coefficient; masses entering the Yukawa relations; bosonic traces (C, Higgs kinetic) -> y_t, y_M.
Every check prints PASS/FAIL; controls are deliberately wrong inputs that must FAIL (printed as 'CONTROL ... rejects').
"""
import numpy as np, itertools, math, sys
np.set_printoptions(precision=5, suppress=True, linewidth=160)
rng = np.random.default_rng(301030)
NFAIL = [0]

def rep(ok, msg):
    print(('[PASS] ' if ok else '[FAIL] ') + msg, flush=True)
    if not ok:
        NFAIL[0] += 1
    return ok

def ctrl(rejects, msg):
    print(('[CONTROL OK: rejects] ' if rejects else '[CONTROL BROKEN: accepted] ') + msg, flush=True)
    if not rejects:
        NFAIL[0] += 1

def mx(a):
    return float(np.max(np.abs(a))) if np.size(a) else 0.0

s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0]); I2 = np.eye(2)
def kr(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out
def jw(k):
    """2k Hermitian anticommuting gammas on C^(2^k): my ordering s2 first, then s1."""
    gs = []
    for j in range(k):
        pre = [s3] * j; post = [I2] * (k - j - 1)
        gs.append(kr(*(pre + [s2] + post))); gs.append(kr(*(pre + [s1] + post)))
    return gs
def runitary(n):
    z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    q, r = np.linalg.qr(z)
    return q * (np.diag(r) / np.abs(np.diag(r)))

U8, U4, UM = runitary(8), runitary(4), runitary(4)
g6 = [U8 @ g @ U8.conj().T for g in jw(3)]                      # Cl(6,0): Hermitian, square +1
g4 = [1j * (U4 @ g @ U4.conj().T) for g in jw(2)]               # Cl(0,4): anti-Hermitian, square -1
def chir(G):
    P = np.eye(G[0].shape[0], dtype=complex)
    for g in G:
        P = P @ g
    if mx(P @ P - np.eye(len(P))) < 1e-10:
        c = P
    else:
        c = 1j * P
    assert mx(c @ c - np.eye(len(c))) < 1e-10 and mx(c - c.conj().T) < 1e-10
    return c
chi6, chi4 = chir(g6), chir(g4)
I8, I4, I32 = np.eye(8), np.eye(4), np.eye(32)
Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, g) for g in g4]
eta10 = [1] * 6 + [-1] * 4
ok = all(mx(Gam[a] @ Gam[b] + Gam[b] @ Gam[a] - (2 * eta10[a] * I32 if a == b else 0)) < 1e-10 for a in range(10) for b in range(10))
rep(ok, 'Cl(6,4) relations on C^32 (my basis, random U8 x U4)')
chip = np.kron(chi6, I4); chim = np.kron(I8, chi4); gF = chip @ chim
rep(mx(gF @ gF - I32) < 1e-12 and all(mx(gF @ G + G @ gF) < 1e-12 for G in Gam), 'gamma_F = chi_+ chi_- squares to 1 and anticommutes with all ten generators')

def solve_C(gens, sign):
    """C with C conj(G) = sign G C for all G (vec: column-major)."""
    n = gens[0].shape[0]; I = np.eye(n)
    rows = [np.kron(np.conj(G).T, I) - sign * np.kron(I, G) for G in gens]
    A = np.vstack(rows)
    u, s, vt = np.linalg.svd(A)
    null = vt[np.abs(s) < 1e-9 * s[0]] if np.sum(np.abs(s) < 1e-9 * s[0]) else vt[-1:]
    assert null.shape[0] == 1, null.shape
    C = null[0].conj().reshape(n, n, order='F')
    C = C / np.sqrt(np.trace(C @ C.conj().T).real / n)
    return C
Cp = solve_C(Gam, +1)
rep(mx(Cp @ Cp.conj().T - I32) < 1e-9, 'J_+ matrix unitary')
Jsq = Cp @ np.conj(Cp)
rep(mx(Jsq - I32) < 1e-9, 'J_+^2 = +1')
def Jc(C, X):
    return C @ np.conj(X) @ np.linalg.inv(C)
rep(mx(Jc(Cp, gF) + gF) < 1e-9 and mx(Jc(Cp, chip) + chip) < 1e-9 and mx(Jc(Cp, chim) - chim) < 1e-9,
    'J_+ anticommutes with gamma_F and chi_+, commutes with chi_-  (KO-dim 6 finite)')
Cm = gF @ Cp                                                     # J_- = gamma_F J_+
rep(mx(Cm @ np.conj(Cm) + I32) < 1e-9, 'J_- = gamma_F J_+ squares to -1')

# ---------------- particles, colour, weak; the Euclidean D_E ----------------
def eigbasis(H, val):
    w, V = np.linalg.eigh((H + H.conj().T) / 2)
    return [V[:, i] for i in range(len(w)) if abs(w[i] - val) < 1e-8]
e4 = eigbasis(chi6, +1)                       # colour 4 inside C^8 (particles: chi_+ = +1)
eL = eigbasis(chi4, +1); eR = eigbasis(chi4, -1)
assert len(e4) == 4 and len(eL) == 2 and len(eR) == 2
psiL = lambda I, s: np.kron(e4[I], eL[s]); psiR = lambda I, t: np.kron(e4[I], eR[t])
def Jv(C, v):
    return C @ np.conj(v)
def herm_Jreal(Y, C=Cp):
    Z = Y + Y.conj().T
    return Z + Jc(C, Z)                        # J maps particle block to antiparticle block: no overlap
def dirac_E(mu, md):
    Y = np.zeros((32, 32), complex)
    for I in range(4):
        Y += mu * np.outer(psiL(I, 0), psiR(I, 0).conj()) + md * np.outer(psiL(I, 1), psiR(I, 1).conj())
    return herm_Jreal(Y)
nuR = psiR(3, 0)
Dmaj = np.outer(Jv(Cp, nuR), nuR.conj()) + np.outer(nuR, Jv(Cp, nuR).conj())
def DE_of(mu, md, f):
    return dirac_E(mu, md) + f * Dmaj
mD = 0.25; mdn = 0.0925; fC = 0.7                 # the record's central point in its units (m_D = y/4)
DE = DE_of(mD, mdn, fC)
rep(mx(DE - DE.conj().T) < 1e-12 and mx(DE @ gF + gF @ DE) < 1e-12 and mx(Jc(Cp, DE) - DE) < 1e-12,
    'D_E Hermitian, odd, J_+-real')
Dd = dirac_E(mD, mdn); Dm = fC * Dmaj
rep(mx(Dd @ chim + chim @ Dd) < 1e-12 and mx(Dm @ chim - chim @ Dm) < 1e-12,
    'K1 cause, part 1: Dirac blocks anticommute with chi_-, the nu_R Majorana block commutes with chi_-')
rep(mx(Dd @ chip - chip @ Dd) < 1e-12 and mx(Dm @ chip + chip @ Dm) < 1e-12,
    'Dirac colour-even (commutes with chi_+), Majorana colour-odd (anticommutes with chi_+)')
DL = chim @ DE
rep(mx(chim @ DL.conj().T @ chim - DL) < 1e-12 and mx(Jc(Cp, DL) - DL) < 1e-12 and mx(DL @ gF + gF @ DL) < 1e-12,
    'D_L = chi_- D_E is chi_- Krein-self-adjoint, J_+-real, odd (reading A menu)')
rep(mx((chim @ Dd) + (chim @ Dd).conj().T) < 1e-12 and mx((chim @ Dm) - (chim @ Dm).conj().T) < 1e-12,
    'in D_L the Dirac part is anti-Hermitian and the Majorana part Hermitian')

# ---------------- spacetime ----------------
hM = [UM @ g @ UM.conj().T for g in jw(2)]
gam = [hM[0]] + [1j * hM[i] for i in (1, 2, 3)]                  # gamma^0 Hermitian, gamma^i anti-Hermitian
etaM = np.diag([1.0, -1, -1, -1])
rep(all(mx(gam[a] @ gam[b] + gam[b] @ gam[a] - 2 * etaM[a, b] * np.eye(4)) < 1e-12 for a in range(4) for b in range(4)), 'Cl(1,3)')
chiM = -1j * gam[0] @ gam[1] @ gam[2] @ gam[3]
rep(mx(chiM @ chiM - np.eye(4)) < 1e-12 and mx(chiM - chiM.conj().T) < 1e-12, 'chi_M Hermitian involution')
betaM = -gam[0]
CM = solve_C(gam, -1)                                            # J_M gamma J_M^-1 = -gamma
rep(mx(CM @ np.conj(CM) - np.eye(4)) < 1e-9 and mx(Jc(CM, chiM) + chiM) < 1e-9, 'J_M^2 = +1, J_M anticommutes with chi_M')

def product(CF, betaF, DF):
    chi = np.kron(chiM, gF)
    Ctot = np.kron(CM, CF @ np.conj(gF))
    beta = np.kron(betaM, betaF @ gF)
    w, V = np.linalg.eigh(chi)
    Bp = V[:, w > 0.5]
    return dict(chi=chi, C=Ctot, beta=beta, Bp=Bp, DF=DF, CF=CF, betaF=betaF)
def signs(P):
    C, chi, beta = P['C'], P['chi'], P['beta']
    J2 = C @ np.conj(C)
    eps = 1 if mx(J2 - np.eye(128)) < 1e-9 else (-1 if mx(J2 + np.eye(128)) < 1e-9 else 0)
    jc = Jc(C, chi); epp = 1 if mx(jc - chi) < 1e-9 else (-1 if mx(jc + chi) < 1e-9 else 0)
    jb = Jc(C, beta); ek = 1 if mx(jb - beta) < 1e-9 else (-1 if mx(jb + beta) < 1e-9 else 0)
    bc = beta @ chi; ekk = 1 if mx(bc - chi @ beta) < 1e-9 else (-1 if mx(bc + chi @ beta) < 1e-9 else 0)
    return (eps, epp, ek * eps, ekk * epp)     # (eps, eps'', kappa, kappa'')
def shells(P):
    T = P['Bp'].conj().T @ np.kron(gam[0] @ chiM, P['DF']) @ P['Bp']
    E = -np.linalg.eigvals(T)
    return E
def classify(E, scale):
    re_ = [e for e in E if abs(e.imag) < 1e-8 * scale]
    im_ = [e for e in E if abs(e.real) < 1e-8 * scale and abs(e.imag) >= 1e-8 * scale]
    cx = [e for e in E if abs(e.real) >= 1e-8 * scale and abs(e.imag) >= 1e-8 * scale]
    return len(re_), len(im_), len(cx)
def multiset_eq(a, b, tol):
    a = np.sort_complex(np.asarray(a, complex)); b = np.sort_complex(np.asarray(b, complex))
    return len(a) == len(b) and mx(a - b) < tol

# the finite algebra A_F = Cl^0(V+) + Cl^0(V-), CC assignment (M4(C) on the chi_+ = -1 sector, H+H on chi_+ = +1)
def even_products(gs):
    out = []
    for r in range(0, len(gs) + 1, 2):
        for S in itertools.combinations(range(len(gs)), r):
            M = np.eye(gs[0].shape[0], dtype=complex)
            for a in S:
                M = M @ gs[a]
            out.append(M)
    return out
E6, E4 = even_products(g6), even_products(g4)
P4p, P4m = (I32 + chip) / 2, (I32 - chip) / 2
def pi(m, q):
    return P4m @ np.kron(m, I4) + P4p @ np.kron(I8, q)
def rand_alg():
    m = sum(rng.normal() * e for e in E6); q = sum(rng.normal() * e for e in E4)
    return pi(m, q)

print('\n==================== K1: reading A literal product (J_+, chi_-), D_F = D_L ====================')
PA = product(Cp, chim, DL)
sA = signs(PA); print('total signs (eps, eps\'\', kappa, kappa\'\') =', sA)
rep(sA == (-1, 1, -1, -1), 'K1 total signs (-1,1,-1,-1) as RA thm:physical(a) for (J_+,chi_-)')
EA = shells(PA)
nr, ni, nc = classify(EA, 1.0)
print('shells real/imag/complex =', (nr, ni, nc))
rep((nr, ni, nc) == (56, 8, 0), 'K1 central point: 56 real / 8 imaginary / 0 complex (record: 56/8/0)')
evE2 = np.linalg.eigvalsh(DE @ DE)
E2 = EA ** 2
nuE2 = sorted([z for z in E2 if abs(z.imag) > 1e-12 or z.real < -1e-12], key=lambda z: z.real)
print('non-physical E^2 (should be the nu sector):', np.round(np.array(nuE2), 6))
pred = [-((fC + s * math.sqrt(fC ** 2 - 4 * mD ** 2)) / 2) ** 2 for s in (+1, -1)]
rep(all(min(abs(z - p) for z in nuE2) < 1e-9 for p in pred), 'K1 nu shells E^2 = -((M_R +- sqrt(M_R^2-4m_D^2))/2)^2 = %s' % np.round(pred, 6))
# the healthy shells match D_E^2 outside the nu sector: remove nu eigenvalues
seesaw = [((math.sqrt(fC ** 2 + 4 * mD ** 2) + s * fC) / 2) ** 2 for s in (+1, -1)]
rest_E = sorted([z.real for z in E2 if abs(z.imag) < 1e-12 and z.real >= -1e-12])
rest_D = sorted(list(evE2) * 2)
for sv in seesaw:
    for _ in range(4):
        i = int(np.argmin([abs(x - sv) for x in rest_D])); rest_D.pop(i)
rep(len(rest_E) == len(rest_D) and mx(np.array(rest_E) - np.array(rest_D)) < 1e-10,
    'K1 quark and charged-lepton shells are real with E^2 = spec(D_E^2) (spinor multiplicity 2)')
# hierarchy points
for f_ in (0.05, 0.5, 2.0, 20.0):
    DEh = DE_of(mD, mdn, f_); P = product(Cp, chim, chim @ DEh)
    E = shells(P); c = classify(E, max(1.0, f_))
    disc = f_ ** 2 - 4 * mD ** 2
    print('   f = %5.2f: real/imag/complex = %s  (M_R^2 - 4 m_D^2 = %+.4f)' % (f_, c, disc))
    if abs(disc) > 1e-9:
        rep(c[0] == 56 and c[1] + c[2] == 8, 'K1 f=%.2f: every nu shell non-real, others real' % f_)
    else:
        rep(c[0] == 56 or c[0] == 56 - 0, 'K1 f=%.2f (exceptional point; defective root, counts recorded only)' % f_)
# the stated cause, positive and negative controls
P_iM = product(Cp, chim, chim @ (Dd + 1j * Dm))      # make the Majorana block chi_- -anticommuting? (i D_maj stays commuting)
E = shells(P_iM); print('   variant chi_M x chi_-(D_dir + i D_maj): real/imag/complex =', classify(E, 1.0))
# operator identity behind the shells: D(p)^2 = p^2 + D_F^2 with cross terms cancelled
p = np.array([0.7, 0.2, -0.3, 0.5]); pslash = sum(etaM[m, m] * p[m] * gam[m] for m in range(4))
Dp = np.kron(pslash, I32) + np.kron(chiM, DL)
pp = p[0] ** 2 - p[1] ** 2 - p[2] ** 2 - p[3] ** 2
rep(mx(Dp @ Dp - (pp * np.eye(128) + np.kron(np.eye(4), DL @ DL))) < 1e-12, 'D(p)^2 = p^2 + 1 x D_L^2 (literal product)')
lam = np.linalg.eigvals(DL @ DL)
rep(multiset_eq(np.repeat(-lam, 2), E2, 1e-8), 'K1 {E^2} = -spec(D_L^2) (x2) at the central point')
ctrl(not multiset_eq(np.repeat(lam, 2), E2, 1e-8), '"E^2 = +spec(D_L^2)" (wrong sign) is rejected by the same multiset test')
ctrl(not multiset_eq(np.repeat(evE2, 2), E2, 1e-8), '"literal product healthy: {E^2} = spec(D_E^2)" rejected')
# Dirac-only known answer
P0 = product(Cp, chim, chim @ Dd); E0 = shells(P0)
rep(classify(E0, 1)[0] == 64 and multiset_eq(np.repeat(np.linalg.eigvalsh(Dd @ Dd), 2), E0 ** 2, 1e-10),
    'K1 known answer: Dirac only gives 64 real shells equal to spec(D_E^2)')

# RA thm:shells(iii): with the adopted (J, beta) no Lorentz-invariant mass term 1 x Y1 + chi_M x Y2 gives a
# Majorana-type (chi_+-odd) direction a real shell. Derive the allowed spaces myself from the total conditions.
Cp_ = Cp @ np.conj(gF)                                  # matrix of J_F gamma_F
def proj_space(krein, jsign):
    gens = []
    U_g0 = np.linalg.eigh(gF)[1]; pos = np.where(np.linalg.eigh(gF)[0] > 0)[0]; neg = np.where(np.linalg.eigh(gF)[0] < 0)[0]
    for i in pos:
        for j in neg:
            for (r, c) in ((i, j), (j, i)):
                E_ = np.zeros((32, 32), complex); E_[r, c] = 1
                for Y in (U_g0 @ E_ @ U_g0.conj().T, 1j * U_g0 @ E_ @ U_g0.conj().T):
                    Z = (Y + krein * chip @ Y.conj().T @ chip) / 2
                    Z = (Z + jsign * Jc(Cp_, Z)) / 2
                    gens.append(np.concatenate([Z.real.ravel(), Z.imag.ravel()]))
    u, s, vt = np.linalg.svd(np.array(gens), full_matrices=False)
    k = int(np.sum(s > 1e-9 * s[0]))
    return [v[:1024].reshape(32, 32) + 1j * v[1024:].reshape(32, 32) for v in vt[:k]]
PA0 = product(Cp, chim, None)
for lab, krein, js, op in (('1 x Y1', +1, +1, lambda Y: np.kron(np.eye(4), Y)), ('chi_M x Y2', -1, -1, lambda Y: np.kron(chiM, Y))):
    S = proj_space(krein, js)
    # check total conditions on a sample
    X0 = op(S[0]); B = PA0['beta']; Ct = PA0['C']
    okc = mx(B @ X0.conj().T @ B - X0) < 1e-10 and mx(Jc(Ct, X0) - X0) < 1e-10 and mx(X0 @ PA0['chi'] + PA0['chi'] @ X0) < 1e-10
    maj = [Y for Y in S if mx(Y @ chip + chip @ Y) < 1e-10] ; dirc = [Y for Y in S if mx(Y @ chip - chip @ Y) < 1e-10]
    # split generically: project each basis element
    majp = [(Y - chip @ Y @ chip) / 2 for Y in S]; dirp = [(Y + chip @ Y @ chip) / 2 for Y in S]
    def Tof(Y):
        return PA0['Bp'].conj().T @ np.kron(gam[0], I32) @ op(Y) @ PA0['Bp']
    antiM = max(mx(Tof(Y) + Tof(Y).conj().T) for Y in majp)
    hermD = max(mx(Tof(Y) - Tof(Y).conj().T) for Y in dirp)
    rM = np.linalg.matrix_rank(np.array([np.concatenate([Y.real.ravel(), Y.imag.ravel()]) for Y in majp]), tol=1e-9)
    rD = np.linalg.matrix_rank(np.array([np.concatenate([Y.real.ravel(), Y.imag.ravel()]) for Y in dirp]), tol=1e-9)
    print('  adopted datum, channel %s: dim %d (Majorana-type %d, Dirac-type %d); total conditions hold: %s' % (lab, len(S), rM, rD, okc))
    rep(okc and antiM < 1e-10 and hermD < 1e-10, 'RA thm:shells(iii), channel %s: T anti-Hermitian on every Majorana-type element, Hermitian on every Dirac-type one' % lab)

print('\n==================== K2: repaired product (J_-, gamma_F), D_F = chi_+ D_L ====================')
DFr = chip @ DL
rep(mx(DFr - gF @ DE) < 1e-12, 'D_F = chi_+ D_L = gamma_F D_E exactly (s = +1 with gamma_F := chi_+ chi_-)')
rep(mx(DFr + DFr.conj().T) < 1e-12 and mx(gF @ DFr.conj().T @ gF - DFr) < 1e-12 and mx(Jc(Cm, DFr) - DFr) < 1e-12 and mx(DFr @ gF + gF @ DFr) < 1e-12,
    'D_F anti-Hermitian, gamma_F-Krein-s.a., J_- -real, odd')
PR = product(Cm, gF, DFr)
sR = signs(PR); print('total signs =', sR)
rep(sR == (1, 1, -1, -1), 'K2 total signs (+1,+1,-1,-1): J^2 = 1, J chi = chi J (Majorana-Weyl), kappa = -1')
rep(mx(PR['C'] - np.kron(CM, -Cp)) < 1e-12, 'total J = -J_M x J_+ (RA thm:repair)')
ER = shells(PR)
rep(classify(ER, 1)[0] == 64, 'K2 all 64 shells real at the central point')
rep(multiset_eq(np.repeat(evE2, 2), ER ** 2, 1e-10), 'K2 {E^2} = spec(D_E^2) (x2): Euclidean masses and seesaw')
for f_ in (0.05, 0.5, 2.0, 20.0):
    DEh = DE_of(mD, mdn, f_); P = product(Cm, gF, gF @ DEh); E = shells(P)
    rep(classify(E, max(1, f_))[0] == 64 and multiset_eq(np.repeat(np.linalg.eigvalsh(DEh @ DEh), 2), E ** 2, 1e-8 * max(1, f_ ** 2)),
        'K2 f=%.2f: 64 real, {E^2} = spec(D_E^2)' % f_)
# Weyl identity
chi = PR['chi']; Pp = (np.eye(128) + chi) / 2
X = DFr
rep(mx(np.kron(chiM, X) @ Pp + np.kron(np.eye(4), gF @ X) @ Pp) < 1e-12, 'eq:weyl-form (chi_M x X)P_+ = -(1 x gamma_F X)P_+ for odd X')
# Barrett
V = (I32 + 1j * gF) / math.sqrt(2)
rep(mx(V @ (1j * DE) @ V.conj().T + DFr) < 1e-12, 'V(i D_E)V^dag = -chi_+ D_L (RA thm:repair(g))')
# kinetic metric
def kin_inertia(P, part_only=True):
    Bp = P['Bp']
    N_ = Bp.conj().T @ P['beta'] @ np.kron(gam[0], I32) @ Bp
    if part_only:
        Q = Bp.conj().T @ np.kron(np.eye(4), (I32 + chip) / 2) @ Bp
        w, U = np.linalg.eigh(Q); Bq = U[:, w > 0.5]
        N_ = Bq.conj().T @ N_ @ Bq
    w = np.linalg.eigvalsh((N_ + N_.conj().T) / 2)
    return int(np.sum(w > 1e-9)), int(np.sum(w < -1e-9))
print('kinetic inertia repaired: particles', kin_inertia(PR), ' all H+', kin_inertia(PR, False))
print('kinetic inertia adopted : particles', kin_inertia(PA), ' all H+', kin_inertia(PA, False))
rep(kin_inertia(PR) in ((0, 32), (32, 0)) and kin_inertia(PR, False) in ((0, 64), (64, 0)), 'K2 repaired kinetic metric definite on all of H_+')
rep(kin_inertia(PA, False) == (32, 32), 'adopted datum: (32,32) on H_+ (antiparticles opposite sign)')

# ---------------- K2 classification of candidate data ----------------
U_g = np.linalg.eigh(gF)[1]; wg = np.linalg.eigvalsh(gF)
ip = np.where(np.linalg.eigh(gF)[0] > 0)[0]; im_ = np.where(np.linalg.eigh(gF)[0] < 0)[0]
odd_basis = []
for i in ip:
    for j in im_:
        for (r, c) in ((i, j), (j, i)):
            E_ = np.zeros((32, 32), complex); E_[r, c] = 1
            odd_basis.append(U_g @ E_ @ U_g.conj().T)
def vec(M):
    return np.concatenate([M.real.ravel(), M.imag.ravel()])
def unvec(v):
    return v[:1024].reshape(32, 32) + 1j * v[1024:].reshape(32, 32)
def menu(CF, betaF):
    gens = []
    for E_ in odd_basis:
        for Y in (E_, 1j * E_):
            Z = (Y + betaF @ Y.conj().T @ betaF) / 2
            Z = (Z + Jc(CF, Z)) / 2
            gens.append(vec(Z))
    A = np.array(gens)
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > 1e-9 * s[0]))
    return vt[:k]
def in_span(W, M):
    v = vec(M); c = W @ v
    return float(np.linalg.norm(W.T @ c - v) / max(np.linalg.norm(v), 1e-300))
def herm_dim(W):
    # dimension of Hermitian part of the menu (menu closed under dagger): rank of the projection D -> (D + D^dag)/2
    H = np.array([vec((unvec(w) + unvec(w).conj().T) / 2) for w in W])
    s = np.linalg.svd(H, compute_uv=False)
    return int(np.sum(s > 1e-9 * max(1.0, s[0])))
def bilinear(P, X):
    return P['Bp'].T @ P['C'].conj().T @ P['beta'] @ X @ P['Bp']
JS = {'J+': Cp, 'J-': Cm, 'chi+J+': chip @ Cp, 'chi-J+': chim @ Cp}
BS = {'1': I32, 'gF': gF, 'chi+': chip, 'chi-': chim}
Gset = [(nm, X) for nm, X in (('1', I32), ('chi+', chip), ('chi-', chim), ('gF', gF))]
results = {}
for jn, CF in JS.items():
    for bn, bF in BS.items():
        W = menu(CF, bF)
        dim = W.shape[0]
        hd = herm_dim(W)
        P = product(CF, bF, None)
        sg = signs(P)
        # P1: Hermitian part zero (then every element has real shells); verify on 5 random elements
        P1 = (hd == 0)
        rnd = [unvec(rng.normal(size=dim) @ W) for _ in range(5)]
        if P1:
            P1 = all(classify(shells(dict(P, DF=D_)), max(1, mx(D_)))[0] == 64 for D_ in rnd)
        # P2: some X Dmaj or i X Dmaj in the menu, with a surviving antisymmetric Grassmann mass term
        P2 = False
        for (xn, Xg) in Gset:
            for ph in (1, 1j):
                M_ = ph * Xg @ Dmaj
                if in_span(W, M_) < 1e-9:
                    K0 = bilinear(P, np.kron(chiM, M_))
                    if np.linalg.norm((K0 - K0.T) / 2) > 1e-8:
                        P2 = True
        # P3: particle kinetic metric definite
        ki = kin_inertia(dict(P, DF=None))
        P3 = ki in ((0, 32), (32, 0))
        # P4: M0 antisymmetric for random menu element, M1 symmetric, kinetic rank 64, Dirac-type part survives
        D_ = rnd[0]
        M0 = bilinear(P, np.kron(chiM, D_)); M1 = bilinear(P, np.kron(gam[0], I32))
        anti = mx(M0 + M0.T) < 1e-9 * max(1, mx(M0)); sym1 = mx(M1 - M1.T) < 1e-12
        rk = np.linalg.matrix_rank((M1 + M1.T) / 2, tol=1e-9)
        Dd_part = (D_ + chip @ D_ @ chip) / 2       # chi_+-even (Dirac-type) part
        M0d = bilinear(P, np.kron(chiM, Dd_part))
        P4 = anti and sym1 and rk == 64 and np.linalg.norm((M0d - M0d.T) / 2) > 1e-8
        results[(jn, bn)] = (dim, hd, sg, P1, P2, P3, ki, P4)
        print('  %-7s %-5s menu %3d herm %3d signs %s  P1 %-5s P2 %-5s P3 %-5s %s P4 %-5s' % (jn, bn, dim, hd, sg, P1, P2, P3, ki, P4))
eight = [(j, b) for j in ('J+', 'J-') for b in BS]
passing = [k for k in eight if all(results[k][i] for i in (3, 4, 5, 7))]
rep(passing == [('J-', 'gF')], 'K2 among the eight listed data exactly (J_-, gamma_F) has P1-P4: %s' % passing)
rep(results[('J+', 'chi-')][:2] == (272, 144) and results[('J-', 'gF')][:2] == (272, 0), 'menu dims / Hermitian parts: adopted (272,144), repaired (272,0)')
ext = [k for k in results if k not in eight and all(results[k][i] for i in (3, 4, 5, 7))]
print('  extension (non-Clifford real structures chi_+J_+, chi_-J_+): data with P1-P4:', ext)
ctrl(not all(results[('J+', 'chi-')][i] for i in (3, 4, 5, 7)), 'the adopted datum (J_+, chi_-) is rejected by P1-P4 (P1 fails)')
# is the extra passer (chi_+ J_+, gamma_F) a new datum or the repaired one in disguise? W = exp(i pi chi_-/4)
W = (I32 + 1j * chim) / math.sqrt(2)
WJW = W @ Cm @ np.conj(W).T          # matrix of W J_- W^dag (antilinear: W C conj(W^dag) = W C W^T)
WJW = W @ Cm @ W.T
ph = np.trace(np.linalg.inv(chip @ Cp) @ WJW) / 32
rep(abs(abs(ph) - 1) < 1e-10 and mx(WJW - ph * chip @ Cp) < 1e-10, 'W J_- W^dag = (phase %.3f%+.3fi) chi_+ J_+ with W = exp(i pi chi_-/4)' % (ph.real, ph.imag))
alg_t = [rand_alg() for _ in range(3)]
rep(all(mx(W @ a - a @ W) < 1e-12 for a in alg_t) and mx(W @ gF - gF @ W) < 1e-12 and mx(W @ chip - chip @ W) < 1e-12,
    'W commutes with pi(A_F), gamma_F, chi_+ (so it is a unitary equivalence of finite data with beta_F = gamma_F)')
Wm = menu(chip @ Cp, gF)
rep(max(in_span(Wm, W @ unvec(w) @ W.conj().T) for w in menu(Cm, gF)[:40]) < 1e-9, 'W Menu(J_-, gamma_F) W^dag inside Menu(chi_+J_+, gamma_F): the extra passer is equivalent')
GW = W @ Gam[7] @ W.conj().T
rep(min(mx(GW - Gam[7]), mx(GW + Gam[7])) > 0.5, 'but W is not a Clifford automorphism (W Gamma_7 W^dag != +-Gamma_7): chi_+J_+ is not Clifford-compatible')

print('\n==================== K3: what the spectral action sees ====================')
A_ = (DE - chim @ DE @ chim) / 2; B_ = (DE + chim @ DE @ chim) / 2      # Dirac (chi_- odd) / Majorana (chi_- even)
rep(mx(A_ - Dd) < 1e-12 and mx(B_ - Dm) < 1e-12, 'decomposition D_E = A (Dirac) + B (Majorana) by chi_- parity')
DL2 = DL @ DL; DF2 = DFr @ DFr; DE2 = DE @ DE
rep(mx(DL2 - (-A_ @ A_ + B_ @ B_ + B_ @ A_ - A_ @ B_)) < 1e-12, 'pre-repair literal square D_L^2 = -A^2 + B^2 + [B,A]')
rep(mx(DF2 + DE2) < 1e-12, 'repaired literal square D_F^2 = -D_E^2 (all sectors reflected, not only Majorana)')
rep(mx(DL.conj().T @ DL - DE2) < 1e-12 and mx(DFr.conj().T @ DFr - DE2) < 1e-12, 'D^dag D = D_E^2 both before and after the repair')
rep(mx(gF @ DFr - DE) < 1e-12 and mx(chim @ DL - DE) < 1e-12, 'Hermitian partner through the fundamental symmetry: gamma_F D_F = chi_- D_L = D_E')
t2 = lambda X: np.trace(X @ X).real; t4 = lambda X: np.trace(np.linalg.matrix_power(X, 4)).real
cross4 = lambda X, a, b: t4(X) - t4(a) - t4(b)
print('  Tr X^2:  D_E %.6f  D_L %.6f  D_F(rep) %.6f   [Tr A^2 = %.6f, Tr B^2 = %.6f]' % (t2(DE), t2(DL), t2(DFr), t2(A_), t2(B_)))
print('  Tr X^4:  D_E %.6f  D_L %.6f  D_F(rep) %.6f' % (t4(DE), t4(DL), t4(DFr)))
cE = cross4(DE, A_, B_); cL = cross4(DL, chim @ A_, chim @ B_); cF = cross4(DFr, chip @ chim @ A_, chip @ chim @ B_)
print('  Dirac-Majorana cross part of Tr X^4:  D_E %+.6f  D_L %+.6f  D_F(rep) %+.6f' % (cE, cL, cF))
rep(abs(cE + cL) < 1e-10 and abs(cE - cF) < 1e-10, 'a4 cross term: literal D_L flips it, repaired D_F keeps the Euclidean sign')
rep(abs(t2(DL) - (-t2(A_) + t2(B_))) < 1e-10 and abs(t2(DFr) + t2(DE)) < 1e-10,
    'a2 trace: Tr D_L^2 = -Tr A^2 + Tr B^2 ; Tr D_F^2 = -Tr D_E^2 (the repaired literal a2 is reflected)')
ctrl(abs(t2(DFr) - t2(DE)) > 1e-3, '"Tr D_F^2 = Tr D_E^2 for the repaired operator" rejected')
# Tr f with f = exp(-x), and an a2/a4 potential
fexp = lambda X: np.sum(np.exp(-np.linalg.eigvals(X))).real
rep(abs(fexp(DFr.conj().T @ DFr) - fexp(DE2)) < 1e-12 and abs(fexp(DL.conj().T @ DL) - fexp(DE2)) < 1e-12, 'Tr exp(-D^dag D) equal for D_E, D_L, D_F')
ctrl(abs(fexp(DF2) - fexp(DE2)) > 1e-3, 'literal Tr exp(-D_F^2) differs from Tr exp(-D_E^2)')
# fluctuations: J_- for D_F, J_+ for D_L and D_E
alg = [rand_alg() for _ in range(6)]
rep(all(mx(a @ chip - chip @ a) + mx(a @ chim - chim @ a) < 1e-12 for a in alg), 'pi(A_F) commutes with chi_+, chi_- (even)')
rep(all(mx(Jc(Cm, a) - Jc(Cp, a)) < 1e-12 for a in alg), 'J_- a J_-^-1 = J_+ a J_+^-1 for a in pi(A_F)')
oz = max(mx(a @ Jc(Cp, b) - Jc(Cp, b) @ a) for a in alg for b in alg)
rep(oz < 1e-10, 'order zero holds for J_+ (and hence J_-): %.1e' % oz)
pairs = [(alg[i], alg[(i + 1) % 6]) for i in range(6)]
def fluct(D, C):
    A1 = sum(a @ (D @ b - b @ D) for a, b in pairs)
    A1t = Jc(C, A1)
    A2 = sum(Jc(C, a) @ (A1 @ Jc(C, b) - Jc(C, b) @ A1) for a, b in pairs)
    return D + A1 + A1t + A2, A2
DLf, A2L = fluct(DL, Cp); DFf, A2F = fluct(DFr, Cm); DEf, A2E = fluct(DE, Cp)
print('  second-order term sizes |A2|: D_L %.3f, D_F %.3f, D_E %.3f (nonzero: Majorana breaks order one)' % (np.linalg.norm(A2L), np.linalg.norm(A2F), np.linalg.norm(A2E)))
rep(mx(DFf - chip @ DLf) < 1e-10 and mx(DEf - chim @ DLf) < 1e-10 and mx(gF @ DFf - DEf) < 1e-10,
    'fluctuated operators: D_F^A = chi_+ D_L^A, D_E^A = chi_- D_L^A, gamma_F D_F^A = D_E^A (first + second order)')
nrm = mx(DEf.conj().T @ DEf)
rep(mx(DFf.conj().T @ DFf - DEf.conj().T @ DEf) < 1e-12 * nrm, 'fluctuated D^dag D identical, relative 1e-12 of |D^dag D| = %.2e (repair invisible to Tr f(D^dag D))' % nrm)
rep(mx(DFf @ DFf + DEf @ DEf) < 1e-12 * nrm, 'fluctuated literal square D_F^A^2 = -(D_E^A)^2')
DFf_wrong, _ = fluct(DFr, Cp)        # control: fluctuate the repaired operator with the wrong real structure J_+
ctrl(mx(gF @ DFf_wrong - DEf) > 1e-6, 'fluctuating chi_+ D_L with J_+ (wrong J) does not reproduce D_E^A')

print('\n==================== K5: fermionic normalisation ====================')
# (a) Euclidean CCM: H = C^4 (x) C^32, Hermitian gammas, gamma5, J_E with total KO-dim 2
gE = [UM @ g @ UM.conj().T for g in jw(2)]
g5 = chir(gE)
# Euclidean spacetime real structure: KO 4: J^2 = -1, J g5 = g5 J, J gamma^mu J^-1 = -gamma^mu (so J (i gamma^mu) = (i gamma^mu) J)
CE = solve_C(gE, -1)
print('  J_ME^2 = %+d, J g5 J^-1 = %+d g5' % (round((CE @ np.conj(CE))[0, 0].real), round((Jc(CE, g5) @ g5)[0, 0].real)))
Ctot = np.kron(CE, Cp)
chiE = np.kron(g5, gF)
w, V = np.linalg.eigh(chiE); Bplus = V[:, w > 0.5]; Bminus = V[:, w < -0.5]
J2E = Ctot @ np.conj(Ctot); epsE = 1 if mx(J2E - np.eye(128)) < 1e-9 else -1
eppE = 1 if mx(Jc(Ctot, chiE) - chiE) < 1e-9 else -1
print('  Euclidean total: J^2 = %+d, J chi = %+d chi J  -> KO-dim %s' % (epsE, eppE, {(1, 1): 0, (-1, -1): 2, (-1, 1): 4, (1, -1): 6}[(epsE, eppE)]))
def DEuc(pv, D):
    return np.kron(sum(pv[m] * gE[m] for m in range(4)), I32) + np.kron(g5, D)
lamE = np.linalg.eigvalsh(DE); lpos = np.sort(lamE[lamE > 1e-12])
rat = []; ratD = []
for pv in ([0.3, 0.1, -0.2, 0.4], [1.1, 0.0, 0.5, -0.3], [0.05, 0.02, 0.0, 0.01], [2.0, 1.0, 1.0, 1.0]):
    pv = np.array(pv); p2 = float(pv @ pv)
    # mode pairing p with -p: K = B+^T C^dag D(-p) B+
    K = Bplus.T @ Ctot.conj().T @ DEuc(-pv, DE) @ Bplus
    dK = abs(np.linalg.det(K))
    phys = np.prod(p2 + lpos ** 2) ** 2           # Pf over the pair {p, -p} predicted = (prod over lambda>0)^2
    full = abs(np.linalg.det(DEuc(pv, DE)))         # naive Dirac determinant on H (one mode)
    rat.append(dK / phys); ratD.append(full / np.prod(p2 + lpos ** 2) ** 4)
    asym = mx(K + K.T)
print('  |det K(p)| / prod_{lam>0}(p^2+lam^2)^2 over four momenta:', np.array(rat))
rep(np.std(rat) / np.mean(rat) < 1e-8, 'K5 Euclidean CCM: the J-bilinear on H^+ pairs p with -p; Pf over {p,-p} = prod_{lam>0}(p^2+lam^2)^2,'
    ' i.e. one copy per mode of each physical fermion (no doubling)')
print('  naive Dirac det on H / prod^4:', np.array(ratD))
rep(np.std(ratD) / np.mean(ratD) < 1e-8, 'naive det over H is the 4th power per mode (the doubled count the Pfaffian removes)')
rat_wrong = [r * np.prod(np.array(pv) @ np.array(pv) + lpos ** 2) for r, pv in zip(rat, ([0.3, 0.1, -0.2, 0.4], [1.1, 0.0, 0.5, -0.3], [0.05, 0.02, 0.0, 0.01], [2.0, 1.0, 1.0, 1.0]))]
ctrl(np.std(rat_wrong) / np.mean(rat_wrong) > 1e-3, '"Pf over {p,-p} = prod^3" (a doubled count) rejected')
# (b) Lorentzian repaired: MW basis, A(E) = A0 + E A1; unrestricted holomorphic K vs MW
P = PR; Cr = P['C']; Bp = P['Bp']
# real basis of H_MW = {J Psi = Psi} inside H_+
cands = []
for k in range(64):
    v = Bp[:, k]
    for ph in (1, 1j):
        u = ph * v
        cands.append(vec_ := (u + Cr @ np.conj(u)) / 2)
Mc = np.array([np.concatenate([c.real, c.imag]) for c in cands])
u_, s_, vt_ = np.linalg.svd(Mc, full_matrices=False)
kMW = int(np.sum(s_ > 1e-9 * s_[0]))
eMW = (vt_[:kMW, :128] + 1j * vt_[:kMW, 128:]).T          # columns: orthonormal real basis (as real 256-vectors)
eMW = eMW / np.linalg.norm(eMW, axis=0)
rep(kMW == 64 and mx(Cr @ np.conj(eMW) - eMW) < 1e-10, 'K5 H_MW real dimension 64, J e_i = e_i')
A0 = eMW.conj().T @ P['beta'] @ np.kron(chiM, DFr) @ eMW
A1 = eMW.conj().T @ P['beta'] @ np.kron(gam[0], I32) @ eMW
K0 = eMW.T @ Cr.conj().T @ P['beta'] @ np.kron(chiM, DFr) @ eMW
rep(mx(A0 - K0) < 1e-10, 'on H_MW the sesquilinear form e_i^dag beta D e_j equals the J-bilinear e_i^T C^dag beta D e_j')
w1 = np.linalg.eigvalsh((A1 + A1.conj().T) / 2)
print('  kinetic matrix A1 on an orthonormal MW basis: eigenvalues in [%.6f, %.6f]' % (w1.min(), w1.max()))
rep(mx(A1 + np.eye(64)) < 1e-10, 'K5 kinetic coefficient: A1 = -1 exactly (uniform; sign = the common action sign)')
# degree check of the Pfaffian: det A(E) prop prod_{lam>0}(E^2 - lam^2)^2
dets = []
for E_ in (0.13, 0.37, 0.91, 1.7):
    AE = A0 + E_ * A1
    dets.append(abs(np.linalg.det(AE)) / abs(np.prod(E_ ** 2 - lpos ** 2)) ** 2)
print('  |det A_MW(E)| / prod_{lam>0}|E^2-lam^2|^2:', np.array(dets))
rep(np.std(dets) / np.mean(dets) < 1e-8, 'K5 MW Pfaffian has the physical degree: Pf(A(E)) ~ prod_{lam>0}(E^2-lam^2) (16 Weyl fermions, no doubling)')
# unrestricted holomorphic bilinear on H_+ in the (particle, antiparticle) basis
KU = lambda E_: Bp.T @ Cr.conj().T @ P['beta'] @ (E_ * np.kron(gam[0], I32) + np.kron(chiM, DFr)) @ Bp
detsU = [abs(np.linalg.det(KU(E_))) / abs(np.prod(E_ ** 2 - lpos ** 2)) ** 2 for E_ in (0.13, 0.37, 0.91, 1.7)]
print('  |det K_unrestricted(E)| / prod|E^2-lam^2|^2:', np.array(detsU))
rep(np.std(detsU) / np.mean(detsU) < 1e-8, 'K5 the unrestricted holomorphic Weyl bilinear has the SAME Pfaffian degree: it is the MW form in another'
    ' complex basis of H_+ = H_MW (x) C (det ratio constant)')
ctrl(np.std([d * abs(np.prod(E_ ** 2 - lpos ** 2)) for d, E_ in zip(detsU, (0.13, 0.37, 0.91, 1.7))]) > 1e-6, 'a doubled degree (prod^3) rejected for K_unrestricted')
# (c) masses entering Yukawa relations = eig D_E: already K2. (d) bosonic traces:
# gauge index C = -Tr_32(T T) for an su(2)_L generator acting as pi(X) + J pi(X) J^-1, per family
qL = [0.5 * (g4[0] @ g4[1] + s * g4[2] @ g4[3]) for s in (+1, -1)]
chi4L = (I4 + chi4) / 2
tL = [q for q in qL if np.linalg.norm(chi4L @ q @ chi4L) > 1e-6][0]
tL = tL / math.sqrt(-np.trace(chi4L @ tL @ tL @ chi4L).real / 0.5)      # normalise: -tr_2L(T^2) = 1/2 (T = i sigma/2)
X = pi(np.zeros((8, 8)), tL)
Xtot = X + Jc(Cp, X)
Cidx = -np.trace(Xtot @ Xtot).real
print('  -Tr_32(T^2) per family for an su(2)_L generator (particles + antiparticles): %.6f' % Cidx)
rep(abs(Cidx - 4.0) < 1e-9, 'gauge index per family 4 (8 doublets x 1/2), C = 12 for three families -> g^2 = 6 pi^2/(f0 C) = pi^2/(2 f0)')
ctrl(abs(-np.trace(X @ X).real - 4.0) > 1e-6, 'counting particles only (no J-doubling) gives 2 per family, rejected')
# Higgs: D_E Dirac part with Yukawas k_f; Tr_32 Phi^2 = 4 sum_Dirac |k H|^2
kt, kn = 1.0, 0.8
Hv = 0.37
Ydir = np.zeros((32, 32), complex)
for I in range(3):
    Ydir += kt * Hv * np.outer(psiL(I, 0), psiR(I, 0).conj())
Ydir += kn * Hv * np.outer(psiL(3, 0), psiR(3, 0).conj())
Phi = herm_Jreal(Ydir)
a_ = 3 * kt ** 2 + kn ** 2
rep(abs(np.trace(Phi @ Phi).real - 4 * a_ * Hv ** 2) < 1e-12, 'Tr_32 Phi^2 = 4 a |H|^2 with a = sum over Dirac pairs (colour counted) of |k|^2')
# canonical normalisation from (f0/(8 pi^2)) Tr(dPhi)^2 = (f0 a/(2 pi^2)) |dH|^2 = |dH_c|^2 ; masses = eig D_E = k |H|
f0 = 1.234; g2 = math.pi ** 2 / (2 * f0)
Hc_over_H = math.sqrt(f0 * a_ / (2 * math.pi ** 2))
yt = kt / Hc_over_H                          # m_t = k_t |H| = y_t |H_c|
rep(abs(3 * yt ** 2 + (kn / Hc_over_H) ** 2 - 4 * g2) < 1e-12, 'Dirac relation sum_Dirac y^2 = 4 g^2 (CCM), with masses = eig D_E')
n_ = (kn / kt) ** 2
rep(abs(yt - 2 * math.sqrt(g2) / math.sqrt(3 + n_)) < 1e-12, 'engine boundary y_t = 2 g / sqrt(3+n) (pt_engine.boundary_at_Lambda) reproduced')
ctrl(abs(yt - math.sqrt(2) * math.sqrt(g2) / math.sqrt(3 + n_)) > 1e-6, 'a Weyl-counted trace (sum over 16 Weyl states, factor 2) would give y_t = sqrt2 g/sqrt(3+n): differs')
# Majorana: Tr_32 = 2 |H_R|^2 per unit family matrix; kinetic (f0/(8 pi^2)) 2 |dH|^2 = |dH_c|^2 (complex) -> kappa_c^2
kap2 = 4 * math.pi ** 2 / f0
rep(abs(np.trace(Dmaj @ Dmaj).real - 2.0) < 1e-12 and abs(kap2 - 8 * g2) < 1e-12, 'Majorana: Tr_32 = 2|H|^2, canonical complex H_c: kappa_c^2 = 4 pi^2/f0 = 8 g^2 = y_M^2 (m_R = eig D_E = kappa_c |H_c|)')
print('\nTOTAL FAILS (checks + broken controls):', NFAIL[0])
