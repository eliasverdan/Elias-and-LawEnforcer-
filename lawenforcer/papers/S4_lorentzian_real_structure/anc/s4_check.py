"""s4_check.py -- independent numerical check of every statement of the paper S4,
"A Lorentzian real structure for the Pati--Salam spectral triple".

Self-contained: NumPy only, no other file of the research record is imported.
The paper's proofs are analytic; this script checks them in an explicit
representation, with its own construction of the gamma matrices.

Usage:  python s4_check.py > s4_check_output.txt
"""
import sys
import numpy as np

np.set_printoptions(precision=6, suppress=True, linewidth=140)
rng = np.random.default_rng(20261113)
TOL = 1e-10
FAILS = []


def say(*a):
    print(*a, flush=True)


def check(name, ok, detail=''):
    say('%s  %s  %s' % ('PASS' if ok else 'FAIL', name, detail))
    if not ok:
        FAILS.append(name)


# ---------------------------------------------------------------- Clifford data
s0 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)


def kron(*ms):
    r = np.eye(1, dtype=complex)
    for m in ms:
        r = np.kron(r, m)
    return r


def herm_gammas(k):
    """2k Hermitian anticommuting matrices squaring to 1 on C^(2^k)."""
    out = []
    for j in range(k):
        pre = [s3] * j
        post = [s0] * (k - j - 1)
        out.append(kron(*(pre + [s1] + post)))
        out.append(kron(*(pre + [s2] + post)))
    return out


def nrm(x):
    return float(np.max(np.abs(x))) if np.size(x) else 0.0


def null_space_c(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M, full_matrices=False)
    rank = int(np.sum(s > tol * max(1.0, s[0] if len(s) else 1.0)))
    return vh[rank:].conj().T


def antilinear_intertwiners(gens, eta):
    """All C with C conj(G) = eta G C for every generator G (J = C K)."""
    n = gens[0].shape[0]
    I = np.eye(n)
    rows = []
    for G in gens:
        # vec(C conj(G)) - eta vec(G C), column-major vec
        rows.append(np.kron(np.conj(G).T, I) - eta * np.kron(I, G))
    N = null_space_c(np.vstack(rows))
    return [N[:, i].reshape((n, n), order='F') for i in range(N.shape[1])]


def make_unitary(C):
    s = np.linalg.svd(C, compute_uv=False)
    return C / s[0]


# the fibre: Cl(6,4) on S = C^8 (x) C^4 as a graded tensor product
g6 = herm_gammas(3)                      # gamma_0..gamma_5, Hermitian, square +1
chi6 = 1j * np.linalg.multi_dot(g6)
g4 = [1j * h for h in herm_gammas(2)]    # gamma_6..gamma_9, anti-Hermitian, square -1
chi4 = np.linalg.multi_dot(g4)
Gam = [np.kron(g, np.eye(4)) for g in g6] + [np.kron(chi6, g) for g in g4]
n = 32
I32 = np.eye(n)
chip = np.kron(chi6, np.eye(4))
chim = np.kron(np.eye(8), chi4)
gF = chip @ chim

say('=== 1. Fibre Clifford module ===')
cl_res = 0.0
for a in range(10):
    for b in range(10):
        target = 2 * (1 if a == b and a <= 5 else (-1 if a == b else 0)) * I32
        cl_res = max(cl_res, nrm(Gam[a] @ Gam[b] + Gam[b] @ Gam[a] - target))
check('Cl(6,4) relations', cl_res < TOL, 'residual %.1e' % cl_res)
herm_res = max(nrm(Gam[a].conj().T - (Gam[a] if a <= 5 else -Gam[a])) for a in range(10))
check('Gamma_a Hermitian (a<=5) / anti-Hermitian (a>=6)', herm_res < TOL, '%.1e' % herm_res)
for nm, X in (('chi+', chip), ('chi-', chim), ('gammaF', gF)):
    check('%s Hermitian involution' % nm, nrm(X @ X - I32) < TOL and nrm(X - X.conj().T) < TOL)
omega = 1j * np.linalg.multi_dot(Gam)
s_sign = np.real(np.trace(gF @ omega)) / n
check('gammaF = s * i Gamma_0...Gamma_9', nrm(gF - s_sign * omega) < TOL, 's = %+d' % round(s_sign))
sig = []
for a in range(10):
    sig.append((int(round(np.real(np.trace(chip @ Gam[a] @ chip @ np.linalg.inv(Gam[a]))) / n)),
                int(round(np.real(np.trace(chim @ Gam[a] @ chim @ np.linalg.inv(Gam[a]))) / n))))
check('chi+ anticommutes with V+ generators, commutes with V- ones; chi- the reverse',
      all(sig[a] == ((-1, 1) if a <= 5 else (1, -1)) for a in range(10)), str(sig))
check('gammaF anticommutes with every generator',
      max(nrm(gF @ G + G @ gF) for G in Gam) < TOL)
check('every generator chi- -Krein-self-adjoint (fibre\'s own Krein form)',
      max(nrm(chim @ G.conj().T @ chim - G) for G in Gam) < TOL)

say('\n=== 2. Real structures ===')
Cp_list = antilinear_intertwiners(Gam, +1)
Cm_list = antilinear_intertwiners(Gam, -1)
check('eta=+1 intertwiners: one complex dimension', len(Cp_list) == 1, 'dim %d' % len(Cp_list))
check('eta=-1 intertwiners: one complex dimension', len(Cm_list) == 1, 'dim %d' % len(Cm_list))
Cp = make_unitary(Cp_list[0])
check('C+ unitary', nrm(Cp @ Cp.conj().T - I32) < TOL)
epsP = np.real(np.trace(Cp @ Cp.conj())) / n
Cm = gF @ Cp                                   # J- = gammaF J+
epsM = np.real(np.trace(Cm @ Cm.conj())) / n
check('J+^2 = +1', abs(epsP - 1) < TOL, '%.3f' % epsP)
check('J-^2 = -1', abs(epsM + 1) < TOL, '%.3f' % epsM)
check('J- = gammaF J+ satisfies J- Gamma = -Gamma J-',
      max(nrm(Cm @ np.conj(G) + G @ Cm) for G in Gam) < TOL)
check('J-: span of eta=-1 intertwiners', abs(abs(np.vdot(Cm_list[0].ravel(), Cm.ravel()))
      / (np.linalg.norm(Cm_list[0]) * np.linalg.norm(Cm)) - 1) < 1e-9)


def comm_sign(C, X):
    """J X J^-1 = sign X for J = C K; returns sign or 0."""
    Y = C @ np.conj(X) @ np.linalg.inv(C)
    if nrm(Y - X) < 1e-9:
        return 1
    if nrm(Y + X) < 1e-9:
        return -1
    return 0


for nm, C in (('J+', Cp), ('J-', Cm)):
    say('  %s: commutation signs with chi+, chi-, gammaF = %+d %+d %+d'
        % (nm, comm_sign(C, chip), comm_sign(C, chim), comm_sign(C, gF)))
check('J+- anticommute with chi+, commute with chi-, anticommute with gammaF',
      all(comm_sign(C, chip) == -1 and comm_sign(C, chim) == 1 and comm_sign(C, gF) == -1
          for C in (Cp, Cm)))

say('\n=== 3. KO survey for Cl(p,q), p+q=10 (p Hermitian generators) ===')
H10 = herm_gammas(5)
KO = {(1, 1): 0, (-1, -1): 2, (-1, 1): 4, (1, -1): 6}
ko_table = {}
for p in range(11):
    q = 10 - p
    gens = H10[:p] + [1j * h for h in H10[p:]]
    Pi = np.linalg.multi_dot(gens)
    w = Pi if nrm(Pi @ Pi - np.eye(32)) < TOL else 1j * Pi
    row = []
    for eta in (+1, -1):
        Cs = antilinear_intertwiners(gens, eta)
        C = make_unitary(Cs[0])
        eps = int(round(np.real(np.trace(C @ C.conj())) / 32))
        epp = comm_sign(C, w)
        row.append((eta, eps, epp, KO[(eps, epp)]))
    ko_table[(p, q)] = row
    say('  Cl(%d,%d): ' % (p, q) + '; '.join('eta=%+d: J^2=%+d, Jw=%+d wJ, KO %d' % r for r in row))
check('Cl(6,4): KO 6 (eta=+1) and KO 2 (eta=-1)',
      [r[3] for r in ko_table[(6, 4)]] == [6, 2])
check('Cl(7,3): KO 4 for both signs', [r[3] for r in ko_table[(7, 3)]] == [4, 4])
check('KO 6 occurs exactly for p-q = 2 or 6 mod 8 among p+q=10',
      sorted(k for k, v in ko_table.items() if 6 in [r[3] for r in v]) ==
      sorted((p, 10 - p) for p in range(11) if (2 * p - 10) % 8 in (2, 6)))

say('\n=== 4. The model: particle/antiparticle splitting ===')


def joint(*pairs):
    P = I32.copy()
    for X, s in pairs:
        P = P @ (I32 + s * X) / 2
    return P


dims = {(a, b): int(round(np.real(np.trace(joint((chip, a), (chim, b)))))) for a in (1, -1) for b in (1, -1)}
check('joint eigenspaces of (chi+, chi-) all of dimension 8', all(v == 8 for v in dims.values()), str(dims))

say('\n=== 5. Menus of the eight finite data ===')
# basis of odd operators (anticommuting with gammaF), as real coordinates
w_, U = np.linalg.eigh(gF)
Pp = U[:, w_ > 0]
Pm = U[:, w_ < 0]
odd_basis = []
for A, B in ((Pp, Pm), (Pm, Pp)):
    for i in range(16):
        for j in range(16):
            E = np.outer(A[:, i], B[:, j].conj())
            odd_basis.append(E)
            odd_basis.append(1j * E)
odd_basis = np.array(odd_basis)               # 1024 real directions


def realvec(X):
    return np.concatenate([X.real.ravel(), X.imag.ravel()])


def menu(C_F, beta, extra=()):
    """Real basis of {D odd : beta D^dag beta = D, C conj(D) = D C, and the extra linear conditions}."""
    rows = []
    for E in odd_basis:
        conds = [beta @ E.conj().T @ beta - E, C_F @ np.conj(E) - E @ C_F]
        for f in extra:
            conds.append(f(E))
        rows.append(np.concatenate([realvec(c) for c in conds]))
    M = np.array(rows).T                       # (conditions) x 1024
    u, s, vh = np.linalg.svd(M, full_matrices=False)
    rank = int(np.sum(s > 1e-9))
    coeff = vh[rank:]                          # null vectors in the 1024 real coordinates
    return np.einsum('kr,rij->kij', coeff, odd_basis)


_QCACHE = {}


def span_res(basis, X):
    """Relative distance of X from the real span of basis (orthonormal basis cached)."""
    key = id(basis)
    if key not in _QCACHE or _QCACHE[key][0] is not basis:
        A = np.array([realvec(b) for b in basis]).T
        Q, _ = np.linalg.qr(A)
        _QCACHE[key] = (basis, Q)
    Q = _QCACHE[key][1]
    y = realvec(X)
    return float(np.linalg.norm(y - Q @ (Q.T @ y)) / max(np.linalg.norm(y), 1e-300))


data = [('J+', Cp, epsP), ('J-', Cm, epsM)]
betas = [('1', I32), ('gammaF', gF), ('chi+', chip), ('chi-', chim)]
herm_cond = lambda E: E.conj().T - E
codd_cond = lambda E: chip @ E @ chip + E
MENU = {}
HERM = {}
CODD = {}
info = {}
for jn, C, eps in data:
    for bn, beta in betas:
        Mn = menu(C, beta)
        Mh = menu(C, beta, (herm_cond,))
        Mo = menu(C, beta, (codd_cond,))
        closed = max(span_res(Mn, D.conj().T) for D in Mn[:40])
        sF = comm_sign(C, beta)
        kF = int(round(eps)) * sF
        MENU[(jn, bn)] = Mn
        HERM[(jn, bn)] = Mh
        CODD[(jn, bn)] = Mo
        info[(jn, bn)] = dict(dim=len(Mn), herm=len(Mh), codd=len(Mo), kF=kF, sF=sF, eps=int(round(eps)))
        say('  (%s,%-6s): menu %3d, Hermitian part %3d, colour-odd part %3d, bare sign s_F %+d, kappa_F %+d, '
            'closed under dagger (residual %.1e)' % (jn, bn, len(Mn), len(Mh), len(Mo), sF, kF, closed))
expect = {('J+', '1'): (272, 272, 144), ('J+', 'gammaF'): (240, 0, 112), ('J+', 'chi+'): (240, 128, 112),
          ('J+', 'chi-'): (272, 144, 144), ('J-', '1'): (240, 240, 112), ('J-', 'gammaF'): (272, 0, 144),
          ('J-', 'chi+'): (272, 128, 144), ('J-', 'chi-'): (240, 112, 112)}
check('menu, Hermitian-part and colour-odd dimensions as Lemma 4.2 (and the record)',
      all((info[k]['dim'], info[k]['herm'], info[k]['codd']) == v for k, v in expect.items()))
check('menu dimension 272 iff kappa_F = +1, 240 iff -1',
      all((info[k]['dim'] == 272) == (info[k]['kF'] == 1) for k in info))
check('(J+,chi-): Hermitian part = colour-odd part (as subspaces)',
      max(span_res(CODD[('J+', 'chi-')], D) for D in HERM[('J+', 'chi-')]) < 1e-9)
check('Clifford multiplication Gamma(v) lies in the (J+,chi-) menu',
      max(span_res(MENU[('J+', 'chi-')], G) for G in Gam) < 1e-9)
check('Gamma(v) not in the (J-,gammaF) menu; chi+ Gamma(v) is',
      min(span_res(MENU[('J-', 'gammaF')], G) for G in Gam) > 0.5 and
      max(span_res(MENU[('J-', 'gammaF')], chip @ G) for G in Gam) < 1e-9)

# Euclidean menu and the bijections
ME = menu(Cp, I32, (herm_cond,))              # Hermitian, J+-real, odd
check('Euclidean menu = (J+,1) menu, dim 272', len(ME) == 272 and len(MENU[('J+', '1')]) == 272)
check('gammaF * (Euclidean menu) = (J-,gammaF) menu',
      max(span_res(MENU[('J-', 'gammaF')], gF @ D) for D in ME[::7]) < 1e-9)
check('chi- * (Euclidean menu) = (J+,chi-) menu',
      max(span_res(MENU[('J+', 'chi-')], chim @ D) for D in ME[::7]) < 1e-9)
check('i * (Euclidean menu) = (J-,gammaF) menu',
      max(span_res(MENU[('J-', 'gammaF')], 1j * D) for D in ME[::7]) < 1e-9)

say('\n=== 6. Lorentzian base and the product ===')
gm = [np.kron(s1, s0)] + [1j * np.kron(s2, s) for s in (s1, s2, s3)]
chiM = -1j * gm[0] @ gm[1] @ gm[2] @ gm[3]
I4 = np.eye(4)
check('Cl(1,3) relations, gamma^0 Hermitian, gamma^i anti-Hermitian',
      max(nrm(gm[a] @ gm[b] + gm[b] @ gm[a] - 2 * np.diag([1, -1, -1, -1])[a, b] * I4)
          for a in range(4) for b in range(4)) < TOL)
check('chi_M Hermitian involution anticommuting with gamma^mu',
      nrm(chiM @ chiM - I4) < TOL and nrm(chiM - chiM.conj().T) < TOL and
      max(nrm(chiM @ g + g @ chiM) for g in gm) < TOL)
CMs = antilinear_intertwiners([1j * g for g in gm], +1)
CM = make_unitary(CMs[0])
check('J_M: one class commuting with i gamma^mu', len(CMs) == 1)
betaM = -gm[0]
epsMb = int(round(np.real(np.trace(CM @ CM.conj())) / 4))


def signs(C, chi, beta):
    eps = int(round(np.real(np.trace(C @ C.conj())) / C.shape[0]))
    epp = comm_sign(C, chi)
    jb = comm_sign(C, beta)
    bc = 1 if nrm(beta @ chi - chi @ beta) < 1e-9 else (-1 if nrm(beta @ chi + chi @ beta) < 1e-9 else 0)
    kap = eps * jb
    kpp = epp * bc
    return (eps, epp, kap, kpp), (KO[(kap, kpp)], KO[(eps, epp)])


sgM, mnM = signs(CM, chiM, betaM)
check('base signs (1,-1,-1,1), (m,n) = (4,6)', sgM == (1, -1, -1, 1) and mnM == (4, 6), '%s %s' % (sgM, mnM))

chi_tot = np.kron(chiM, gF)
wv, Uv = np.linalg.eigh(chi_tot)
Bp = Uv[:, wv > 0]                             # isometry onto H+ (64)
g0 = np.kron(gm[0], I32)


def product(C_F, beta_F):
    C = np.kron(CM, C_F @ np.conj(gF))
    beta = np.kron(betaM, beta_F @ gF)
    return C, beta


def shells(DF):
    T = Bp.conj().T @ np.kron(gm[0] @ chiM, DF) @ Bp
    return -np.linalg.eigvals(T), T


# particle space inside H+: chi+ = +1
wpp, Upp = np.linalg.eigh(Bp.conj().T @ np.kron(I4, chip) @ Bp)
Bpart = Bp @ Upp[:, wpp > 0]


def inertia(H):
    e = np.linalg.eigvalsh((H + H.conj().T) / 2)
    return (int(np.sum(e > 1e-9)), int(np.sum(e < -1e-9)))


# nu_R and nu_L lines
def first_vec(P):
    w, V = np.linalg.eigh(P)
    return V[:, -1]


lR = first_vec(joint((chip, 1), (chim, -1)))
lL = first_vec(joint((chip, 1), (chim, 1)))
J = lambda C, v: C @ np.conj(v)
Dmaj = np.outer(J(Cp, lR), lR.conj()) + np.outer(lR, J(Cp, lR).conj())
check('D_maj Hermitian, odd, J+-real (Euclidean nu_R Majorana line)',
      span_res(ME, Dmaj) < 1e-9)

tot_expect = {('J+', '1'): (2, 4), ('J+', 'gammaF'): (6, 4), ('J+', 'chi+'): (6, 4), ('J+', 'chi-'): (2, 4),
              ('J-', '1'): (6, 0), ('J-', 'gammaF'): (2, 0), ('J-', 'chi+'): (2, 0), ('J-', 'chi-'): (6, 0)}
say('  datum      finite(m,n) total signs     total(m,n) P1 P2 P3 P4   particle/H+ inertia   kin.rank')
props = {}
for jn, C_F, eps in data:
    for bn, beta_F in betas:
        sgF, mnF = signs(C_F, gF, beta_F)
        C, beta = product(C_F, beta_F)
        sgT, mnT = signs(C, chi_tot, beta)
        Mn = MENU[(jn, bn)]
        # P1: real shells for every menu element
        Mh = HERM[(jn, bn)]
        if len(Mh) == 0:
            worst = 0.0
            for _ in range(20):
                D = np.einsum('k,kij->ij', rng.standard_normal(len(Mn)), Mn)
                E, T = shells(D)
                worst = max(worst, nrm(E.imag) / max(nrm(E), 1e-300))
            P1 = worst < 1e-9
        else:
            D = np.einsum('k,kij->ij', rng.standard_normal(len(Mh)), Mh)
            E, T = shells(D)
            P1 = False
            check('  (%s,%s): Hermitian menu element has anti-Hermitian T and purely imaginary shells'
                  % (jn, bn), nrm(T + T.conj().T) < 1e-9 and nrm(E.real) < 1e-9 * nrm(E) and nrm(E) > 1e-6)
        # P2: some X * Dmaj in the menu, with surviving (antisymmetric) Grassmann term
        P2 = False
        for X in (I32, chip, chim, gF):
            for ph in (1, 1j):
                Y = ph * X @ Dmaj
                if span_res(Mn, Y) < 1e-9:
                    M0 = Bp.T @ C.conj().T @ beta @ np.kron(chiM, Y) @ Bp
                    if nrm(M0 - M0.T) > 1e-8:
                        P2 = True
        # P3
        Kp = Bpart.conj().T @ beta @ g0 @ Bpart
        Kall = Bp.conj().T @ beta @ g0 @ Bp
        inP, inA = inertia(Kp), inertia(Kall)
        P3 = 0 in inP
        # P4: Grassmann J-bilinear keeps kinetic and Dirac terms
        D = np.einsum('k,kij->ij', rng.standard_normal(len(Mn)), Mn)
        M0 = Bp.T @ C.conj().T @ beta @ np.kron(chiM, D) @ Bp
        M1 = Bp.T @ C.conj().T @ beta @ g0 @ Bp
        antisym0 = nrm(M0 + M0.T) < 1e-9
        sym1 = nrm(M1 - M1.T) < 1e-9
        P4 = antisym0 and sym1 and np.linalg.matrix_rank(M1) == 64
        if not P4:
            sym0 = nrm(M0 - M0.T) < 1e-9
            asym1 = nrm(M1 + M1.T) < 1e-9
            check('  (%s,%s): kappa_tot=+1 type: mass matrix symmetric, kinetic antisymmetric' % (jn, bn),
                  sym0 and asym1)
        props[(jn, bn)] = (P1, P2, P3, P4)
        say('  (%s,%-6s) %s  %s  %s   %d  %d  %d  %d   %s / %s   %d'
            % (jn, bn, mnF, sgT, mnT, P1, P2, P3, P4, inP, inA, np.linalg.matrix_rank(M1)))
        check('  total signs = (-eps_F, +1, -kappa_F, -1)',
              sgT == (-sgF[0], 1, -sgF[2], -1) and mnT == tot_expect[(jn, bn)])
check('P1 iff beta_F = gammaF', all(props[k][0] == (k[1] == 'gammaF') for k in props))
check('P3 iff beta_F in {gammaF, chi-}', all(props[k][2] == (k[1] in ('gammaF', 'chi-')) for k in props))
check('P2 iff P4 iff kappa_F = +1', all(props[k][1] == props[k][3] == (info[k]['kF'] == 1) for k in props))
check('only (J-,gammaF) has P1-P4', [k for k in props if all(props[k])] == [('J-', 'gammaF')])

say('\n=== 7. The composition (J-, gammaF) ===')
C, beta = product(Cm, gF)
check('J = -J_M (x) J+  (J- gammaF = -J+)', nrm(C - np.kron(CM, -Cp)) < TOL)
check('beta = beta_M (x) 1', nrm(beta - np.kron(betaM, I32)) < TOL)
J2 = C @ np.conj(C)
check('J^2 = +1, J chi = chi J', nrm(J2 - np.eye(128)) < TOL and comm_sign(C, chi_tot) == 1)
worst_id = worst_sh = 0.0
for _ in range(10):
    DE = np.einsum('k,kij->ij', rng.standard_normal(len(ME)), ME)
    DF = gF @ DE
    worst_id = max(worst_id, nrm(np.kron(chiM, DF) @ Bp + np.kron(I4, DE) @ Bp))
    E, T = shells(DF)
    e2 = np.sort(np.real(E ** 2))
    ref = np.sort(np.repeat(np.linalg.eigvalsh(DE @ DE), 2))
    worst_sh = max(worst_sh, nrm(E.imag), nrm(e2 - ref) / nrm(ref))
    check_DF2 = nrm(DF @ DF + DE @ DE)
check('on H+: chi_M (x) gammaF D_E = -(1 (x) D_E)', worst_id < 1e-9, '%.1e' % worst_id)
check('shells real, {E^2} = spec(D_E^2) (each twice: two spin states)', worst_sh < 1e-9, '%.1e' % worst_sh)
check('D_F^2 = -D_E^2', check_DF2 < 1e-9)
check('kinetic metric beta(gamma^0 (x) 1) = -1', nrm(beta @ g0 + np.eye(128)) < TOL)
# Majorana-Weyl real form
c = Bp.conj().T @ C @ np.conj(Bp)               # J on H+ coordinates: x -> c conj(x)
R = np.block([[c.real - np.eye(64), c.imag], [c.imag, -c.real - np.eye(64)]])  # c conj(x) - x = 0, x = a + ib
Nr = null_space_c(R)
check('Majorana-Weyl space has real dimension 64', Nr.shape[1] == 64, 'dim %d' % Nr.shape[1])
X = Nr[:64, :] + 1j * Nr[64:, :]
Emw = Bp @ X
G =np.real(Emw.conj().T @ Emw)
L = np.linalg.cholesky(G)
Emw = Emw @ np.linalg.inv(L).T                 # real-orthonormal basis of J-real vectors
check('MW basis J-real and orthonormal', nrm(C @ np.conj(Emw) - Emw) < 1e-9 and
      nrm(Emw.conj().T @ Emw - np.eye(64)) < 1e-9)
DE = np.einsum('k,kij->ij', rng.standard_normal(len(ME)), ME)
A0 = Emw.conj().T @ beta @ np.kron(chiM, gF @ DE) @ Emw
A1 = Emw.conj().T @ beta @ g0 @ Emw
check('MW mass form imaginary antisymmetric', nrm(A0.real) < 1e-9 and nrm(A0 + A0.T) < 1e-9)
check('MW kinetic form = -identity (real symmetric, rank 64)', nrm(A1 + np.eye(64)) < 1e-9)
A0m = Emw.conj().T @ beta @ np.kron(chiM, gF @ Dmaj) @ Emw
check('MW Majorana term nonzero', nrm(A0m) > 1e-3, '%.3f' % nrm(A0m))
V = (I32 + 1j * gF) / np.sqrt(2)
check('V (i D_E) V^dag = -gammaF D_E', nrm(V @ (1j * DE) @ V.conj().T + gF @ DE) < 1e-9)
check('V commutes with J- (C conj(V) = V C)', nrm(Cm @ np.conj(V) - V @ Cm) < 1e-9)
b = np.zeros((32, 32), complex)
for s_ in (1, -1):
    for t_ in (1, -1):
        P = joint((chip, s_), (chim, t_))
        Z = rng.standard_normal((32, 32)) + 1j * rng.standard_normal((32, 32))
        b += P @ Z @ P
check('J- b* J-^-1 = J+ b* J+^-1 for b commuting with chi+-',
      nrm(Cm @ np.conj(b.conj().T) @ np.linalg.inv(Cm) - Cp @ np.conj(b.conj().T) @ np.linalg.inv(Cp)) < 1e-9)

say('\n=== 8. Neutrino block: closed forms ===')
m = 0.25
for Mr in (0.05, 0.5, 0.7, 2.0, 20.0):
    DE = m * (np.outer(lL, lR.conj()) + np.outer(lR, lL.conj())
              + np.outer(J(Cp, lL), J(Cp, lR).conj()) + np.outer(J(Cp, lR), J(Cp, lL).conj())) + Mr * Dmaj
    ok_in = span_res(ME, DE) < 1e-9
    DL = chim @ DE
    E, _ = shells(DL)                         # (J+,chi-), D_F = D_L
    e2 = E ** 2
    e2 = e2[np.abs(e2) > 1e-12]
    disc = np.sqrt(complex(Mr ** 2 - 4 * m ** 2))
    lit = [-((Mr + disc) / 2) ** 2, -((Mr - disc) / 2) ** 2]
    E2, _ = shells(chip @ DL)                 # (J-,gammaF), D_F = chi+ D_L = gammaF D_E
    f2 = np.real(E2 ** 2)
    f2 = f2[np.abs(f2) > 1e-12]
    rep = [((np.sqrt(Mr ** 2 + 4 * m ** 2) + Mr) / 2) ** 2, ((np.sqrt(Mr ** 2 + 4 * m ** 2) - Mr) / 2) ** 2]
    # at M_R = 2 m_D the eigenvalue of D_F^2 is defective (Jordan block): error ~ sqrt(machine eps)
    dl = max(min(abs(x - y) for y in lit) for x in e2) / max(abs(lit[0]), 1e-12)
    dr = max(min(abs(x - y) for y in rep) for x in f2) / rep[0]
    say('  M_R = %5.2f: literal E^2 = %s ; composition E^2 = %s'
        % (Mr, np.round(np.array(lit), 6), np.round(np.array(rep), 6)))
    check('  closed forms at M_R=%.2f (D_E in Euclidean menu: %s)' % (Mr, ok_in),
          ok_in and dl < (1e-6 if abs(Mr - 2 * m) < 1e-12 else 1e-8) and dr < 1e-8 and nrm(E2.imag) < 1e-9 and np.all(np.abs(np.real(e2)) > 0)
          and all(abs(x.imag) > 1e-12 or x.real < 0 for x in e2), 'dev %.1e, %.1e' % (dl, dr))

say('\n=== 9. No-go for mass terms with the fibre\'s own Krein form (J+, chi-) ===')
# total J, beta for (J+,chi-); allowed 1 (x) Y1 and chi_M (x) Y2
C, beta = product(Cp, chim)
# Y1: odd, chi+ -Krein-self-adjoint, J+-antireal ; Y2: odd, chi+ -Krein-anti-self-adjoint, J+-real
def space(cond):
    rows = []
    for E in odd_basis:
        rows.append(np.concatenate([realvec(c_) for c_ in cond(E)]))
    M = np.array(rows).T
    u, s, vh = np.linalg.svd(M, full_matrices=False)
    rank = int(np.sum(s > 1e-9))
    return np.einsum('kr,rij->kij', vh[rank:], odd_basis)


S1 = space(lambda E: [chip @ E.conj().T @ chip - E, Cp @ np.conj(E) + E @ Cp])
S2 = space(lambda E: [chip @ E.conj().T @ chip + E, Cp @ np.conj(E) - E @ Cp])
ok_tot = True
y1 = np.einsum('k,kij->ij', rng.standard_normal(len(S1)), S1)
y2 = np.einsum('k,kij->ij', rng.standard_normal(len(S2)), S2)
for Y, chan in ((y1, np.kron(I4, I32)), (y2, np.kron(chiM, I32))):
    O = chan @ np.kron(I4, Y)
    ok_tot &= nrm(beta @ O.conj().T @ beta - O) < 1e-9 and nrm(C @ np.conj(O) - O @ C) < 1e-9 and \
        nrm(O @ chi_tot + chi_tot @ O) < 1e-9
check('allowed channels: dims %d, %d; total operators odd, Krein-self-adjoint, J-commuting' % (len(S1), len(S2)),
      ok_tot and len(S1) == 272 and len(S2) == 272)
y1o = (y1 - chip @ y1 @ chip) / 2
y2o = (y2 - chip @ y2 @ chip) / 2
O = np.kron(I4, y1o) + np.kron(chiM, y2o)
T = Bp.conj().T @ g0 @ O @ Bp
Ev = np.linalg.eigvals(T)
check('colour-odd mass term: T anti-Hermitian, nonzero, imaginary shells',
      nrm(T + T.conj().T) < 1e-9 and nrm(T) > 1e-6 and nrm(Ev.real) < 1e-9)
check('on H+ the two channels reparametrise: (chi_M (x) Y2) = (1 (x) Y2 gammaF) on H+',
      nrm(np.kron(chiM, y2) @ Bp - np.kron(I4, y2 @ gF) @ Bp) < 1e-9 and span_res(S1, y2 @ gF) < 1e-9)

say('\nSUMMARY: %s' % ('ALL PASS' if not FAILS else 'FAILURES: ' + ', '.join(FAILS)))
say('python %s numpy %s' % (sys.version.split()[0], np.__version__))
