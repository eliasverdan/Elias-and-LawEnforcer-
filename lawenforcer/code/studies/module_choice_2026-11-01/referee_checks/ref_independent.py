"""ref_independent.py -- referee's independent recomputation for Test MC (REFEREE_BRIEF item 3).

Nothing is imported or copied from working/. The carriers are built directly from the block formulas of
[Finite] = spectral_algebra_paper/y14_cartan_spin_finite_algebra.tex:
  K_F     : eq:finite-representation (l.1569-1573) and eq:finite-J-gamma (l.1574-1588), lifted to
            A_PS = M_4(C) + H_L + H_R in the CC way (c_4 -> m, q -> q_L, lambda_R -> q_R);
  Cartan  : eq:pi-blocks (l.970-978), eq:pio-blocks (l.981-987), eq:JGamma-abstract (l.719-725);
  A_SM    : eq:embedding (l.1350-1361), iota(lam, q, m3) = (diag(m3, lam), q, diag(lam, conj lam)).
Gradings: K_F gamma_F = diag(1,-1,-1,1) on (PL,PR,AL,AR); Cartan Gamma = diag(1,-1,-1,1) on (W+,W-,Wb+,Wb-)
([Finite]); Cartan with RS's gamma_F = +1 on W, -1 on Wbar; and, as a fourth, K_F with the colour grading
diag(1,1,-1,-1) (= chi_+ of the record: +1 on the 4-coloured particle sectors).
Method (different from the test's): the kinematic space is parametrised as D = B + B^dagger with B: H^+ -> H^-
arbitrary, cut by J D J^-1 = D (real null space); the first-order space is the null space of the REAL GRAM MATRIX of
D -> [[D, pi(a_i)], pi^o(b_j)] accumulated over ALL pairs (a_i, b_j) of a real basis, then verified pair by pair.
Run:  python ref_independent.py > ref_independent_output.txt
"""
import itertools
import sys
import time

import numpy as np

np.set_printoptions(linewidth=160)
rng = np.random.default_rng(424242)
N = 32
I2, I3, I4, I8 = (np.eye(k, dtype=complex) for k in (2, 3, 4, 8))
Z2, Z3, Z4 = (np.zeros((k, k), complex) for k in (2, 3, 4))
EYE = np.eye(N, dtype=complex)
T0 = time.time()


def say(*a):
    print(*a, flush=True)


def quat(a, b):
    return np.array([[a, b], [-np.conj(b), np.conj(a)]], dtype=complex)


def Emat(n, i, j):
    M = np.zeros((n, n), complex)
    M[i, j] = 1.0
    return M


def bdiag(*Bs):
    n = sum(B.shape[0] for B in Bs)
    M = np.zeros((n, n), complex)
    o = 0
    for B in Bs:
        k = B.shape[0]
        M[o:o + k, o:o + k] = B
        o += k
    return M


def mx(A):
    return float(np.max(np.abs(A))) if np.size(A) else 0.0


QB = [quat(1, 0), quat(1j, 0), quat(0, 1), quat(0, 1j)]
APS = ([(Emat(4, i, j), Z2, Z2) for i in range(4) for j in range(4)]
       + [(1j * Emat(4, i, j), Z2, Z2) for i in range(4) for j in range(4)]
       + [(Z4, q, Z2) for q in QB] + [(Z4, Z2, q) for q in QB])


def iota(lam, q, m3):
    m = np.zeros((4, 4), complex)
    m[:3, :3] = m3
    m[3, 3] = lam
    return (m, q, np.diag([lam, np.conj(lam)]))


ASM = ([iota(1, Z2, Z3), iota(1j, Z2, Z3)] + [iota(0, q, Z3) for q in QB]
       + [iota(0, Z2, Emat(3, i, j)) for i in range(3) for j in range(3)]
       + [iota(0, Z2, 1j * Emat(3, i, j)) for i in range(3) for j in range(3)])
assert len(APS) == 40 and len(ASM) == 24

# block swap 1<->3, 2<->4 (8x8 identity blocks): the U_J of eq:finite-J-gamma and the swap of eq:JGamma-abstract
U = np.zeros((N, N))
for k in range(4):
    kk = (k + 2) % 4
    U[8 * kk:8 * kk + 8, 8 * k:8 * k + 8] = np.eye(8)


def Jop(X):
    return U @ np.conj(X) @ U.T


def Jv(v):
    return U @ np.conj(v)


def opp(X):
    return Jop(X.conj().T)


def pi_KF(a):            # PL, PR, AL, AR = C^2 (weak) (x) C^4 (colour)
    m, qL, qR = a
    return bdiag(np.kron(qL, I4), np.kron(qR, I4), np.kron(I2, m), np.kron(I2, m))


def pi_CA(a):            # W+, W-, Wb+, Wb- = C^4 (colour) (x) C^2 (weak)
    m, qL, qR = a
    return bdiag(np.kron(m, I2), np.kron(np.conj(m), I2), np.kron(I4, np.conj(qL)), np.kron(I4, np.conj(qR)))


def pio_CA_formula(b):   # eq:pio-blocks
    m, qL, qR = b
    return bdiag(np.kron(I4, qL.conj().T), np.kron(I4, qR.conj().T), np.kron(m.T, I2), np.kron(m.conj().T, I2))


def sgn(*s):
    return np.diag(np.concatenate([np.full(8, x) for x in s])).astype(complex)


CARRIERS = {
    'K_F (CC module, gamma_F)':         (pi_KF, sgn(1, -1, -1, 1)),
    'Cartan carrier (Gamma = chi_+)':   (pi_CA, sgn(1, -1, -1, 1)),
    'Cartan bimodule, RS gamma_F':      (pi_CA, sgn(1, 1, -1, -1)),
    'CC bimodule, colour grading':      (pi_KF, sgn(1, 1, -1, -1)),
}

# ------------------------------------------------------------------ basic checks
say('=== basic checks ===')
say('J^2 = 1:', mx(U @ np.conj(U) - EYE) < 1e-14)
for name, (pi, g) in CARRIERS.items():
    P = [pi(a) for a in APS]
    O = [opp(p) for p in P]
    oz = max(mx(p @ o - o @ p) for p in P for o in O)
    jodd = mx(Jop(g) + g)
    gcomm = max(mx(g @ p - p @ g) for p in P)
    hom = max(mx(pi((a[0] @ b[0], a[1] @ b[1], a[2] @ b[2])) - pi(a) @ pi(b)) for a in APS[::3] for b in APS[::5])
    star = max(mx(pi((a[0].conj().T, a[1].conj().T, a[2].conj().T)) - pi(a).conj().T) for a in APS)
    say(f'  {name:34s} order zero on A_PS {oz:.1e}; J gamma J^-1 + gamma {jodd:.1e}; [gamma, pi(A_PS)] {gcomm:.1e}; '
        f'pi multiplicative {hom:.1e}, *-preserving {star:.1e}')
say('  eq:pio-blocks reproduced by J pi(b)^* J^-1 on the Cartan carrier:',
    max(mx(opp(pi_CA(b)) - pio_CA_formula(b)) for b in APS) < 1e-14)


def piF_formula(lam, q, c):      # eq:finite-representation verbatim
    lamR = np.diag([lam, np.conj(lam)])
    c4 = np.zeros((4, 4), complex)
    c4[:3, :3] = c
    c4[3, 3] = lam
    return bdiag(np.kron(q, I4), np.kron(lamR, I4), np.kron(I2, c4), np.kron(I2, c4))


ok = True
for _ in range(10):
    lam = complex(rng.normal() + 1j * rng.normal())
    q = quat(complex(rng.normal() + 1j * rng.normal()), complex(rng.normal() + 1j * rng.normal()))
    c = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    ok = ok and mx(pi_KF(iota(lam, q, c)) - piF_formula(lam, q, c)) < 1e-14
say('  pi_KF o iota = [Finite] eq:finite-representation exactly:', ok)


# ------------------------------------------------------------------ linear algebra
def vR(X):
    return np.concatenate([X.real.ravel(), X.imag.ravel()])


def mR(v):
    h = v.size // 2
    return (v[:h] + 1j * v[h:]).reshape(N, N)


def null_real(M, tol=1e-10):
    """null space (columns) of a real matrix M (rows x cols), with the singular-value gap."""
    u, s, vt = np.linalg.svd(M, full_matrices=(M.shape[0] < M.shape[1]))
    sfull = np.zeros(M.shape[1])
    sfull[:s.size] = s
    r = int(np.sum(sfull > tol * max(1.0, sfull[0])))
    gap = (sfull[r - 1] / sfull[r]) if (0 < r < sfull.size and sfull[r] > 0) else np.inf
    return vt[r:].T, gap


def real_rank(mats, tol=1e-9):
    if len(mats) == 0:
        return 0, np.inf
    A = np.array([vR(m) for m in mats])
    s = np.linalg.svd(A, compute_uv=False)
    if s[0] < 1e-12:
        return 0, np.inf
    r = int(np.sum(s > tol * s[0]))
    gap = s[r - 1] / s[r] if r < s.size and s[r] > 0 else np.inf
    return r, gap


def kinematic_basis(g):
    """D = B + B^dagger, B: H^+ -> H^- (g diagonal), then J D J^-1 = D."""
    d = np.real(np.diag(g))
    Pp, Mm = np.where(d > 0)[0], np.where(d < 0)[0]
    gens = []
    for i in Mm:
        for j in Pp:
            for ph in (1.0, 1j):
                B = np.zeros((N, N), complex)
                B[i, j] = ph
                gens.append(B + B.conj().T)
    cons = np.array([vR(Jop(D) - D) for D in gens]).T          # (2N^2, 2*|M||P|)
    Nc, gap = null_real(cons)
    basis = np.einsum('km,kij->mij', Nc, np.array(gens))
    # orthonormalise (real Frobenius inner product)
    Q, _ = np.linalg.qr(np.array([vR(D) for D in basis]).T)
    basis = np.array([mR(Q[:, k]) for k in range(Q.shape[1])])
    chk = max(max(mx(D - D.conj().T), mx(D @ g + g @ D), mx(Jop(D) - D)) for D in basis)
    return basis, gap, chk


def first_order(Dbasis, pis, opps, tol=1e-9):
    K = len(Dbasis)
    G = np.zeros((K, K))
    for a in pis:
        C = Dbasis @ a - a @ Dbasis
        Ms = np.concatenate([(C @ bo - bo @ C).reshape(K, -1) for bo in opps], axis=1)
        G += (Ms.conj() @ Ms.T).real
    w, V = np.linalg.eigh((G + G.T) / 2)
    r0 = int(np.sum(w < tol * w[-1]))
    gap = (w[r0] / max(w[r0 - 1], 1e-300)) if r0 > 0 else np.inf
    F = np.einsum('km,kij->mij', V[:, :r0], Dbasis) if r0 else np.zeros((0, N, N), complex)
    return F, gap, (w[r0 - 1] if r0 else 0.0), (w[r0] if r0 < K else np.inf)


def verify_first_order(F, pis, opps):
    worst = 0.0
    for D in F:
        for a in pis:
            Ca = D @ a - a @ D
            for bo in opps:
                worst = max(worst, mx(Ca @ bo - bo @ Ca))
    return worst


def join(P1, P2):
    return P1 + P2 - P1 @ P2


# ------------------------------------------------------------------ equalizer at the nu_R line (A_SM by eq:embedding)
say('\n=== equalizer at the nu_R line versus iota(A_SM) ===')
NU = {'K_F': 8 + 0 * 4 + 3,          # PR = C^2 (x) C^4: weak index 0 (lambda), colour index 3
      'Cartan': 8 + 3 * 2 + 0}       # W- = C^4 (x) C^2: colour index 3, weak index 0 ([Finite] l.1272-1273)
for tag, pi in (('K_F', pi_KF), ('Cartan', pi_CA)):
    z = np.zeros(N, complex)
    z[NU[tag]] = 1.0
    Dz = np.outer(Jv(z), z.conj()) + np.outer(z, Jv(z).conj())
    P = [pi(a) for a in APS]
    cols = np.array([vR(Dz @ p - p @ Dz) for p in P]).T
    Nc, gap = null_real(cols)
    Ez = [sum(c * p for c, p in zip(col, P)) for col in Nc.T]
    O = [opp(p) for p in P]
    cols2 = np.array([np.concatenate([vR((Dz @ p - p @ Dz) @ o - o @ (Dz @ p - p @ Dz)) for o in O]) for p in P]).T
    Nc2, gap2 = null_real(cols2)
    r_union, _ = real_rank(Ez + [pi(x) for x in ASM])
    say(f'  {tag:6s}: dim {{a : [D_z, pi(a)] = 0}} = {len(Ez)} (gap {gap:.1e}); dim first-order equalizer = '
        f'{Nc2.shape[1]} (gap {gap2:.1e}); dim span(E_z + pi(iota(A_SM))) = {r_union} -> E_z = iota(A_SM): '
        f'{len(Ez) == 24 and r_union == 24}')

# ------------------------------------------------------------------ first order for A_SM on each carrier
say('\n=== first-order spaces for A_SM = iota(C + H + M_3(C)) ===')
e3 = iota(0, Z2, I3)
eH = iota(0, I2, Z3)
eC = iota(1, Z2, Z3)
RESULTS = {}
for name, (pi, g) in CARRIERS.items():
    kin, kgap, kchk = kinematic_basis(g)
    pis = [pi(x) for x in ASM]
    opps = [opp(p) for p in pis]
    F, fgap, wlast, wfirst = first_order(kin, pis, opps)
    res = verify_first_order(F, pis, opps)
    # F_PS for comparison
    pisP = [pi(x) for x in APS]
    oppsP = [opp(p) for p in pisP]
    FP, pgap, _, _ = first_order(kin, pisP, oppsP)
    Pq = join(pi(e3), opp(pi(e3)))
    Pd = join(pi(eH), opp(pi(eH)))
    Pl, Ps = EYE - Pq, EYE - Pd
    Yq, gq = real_rank([Pq @ Ps @ D @ Pd @ Pq for D in F])
    Yq_rev, _ = real_rank([Pd @ Pq @ D @ Pq @ Ps for D in F])
    Yl, _ = real_rank([Pl @ Ps @ D @ Pd @ Pl for D in F])
    LQ1, _ = real_rank([Pl @ Ps @ D @ Pd @ Pq for D in F])
    LQ2, _ = real_rank([Pq @ Ps @ D @ Pd @ Pl for D in F])
    MAJ, _ = real_rank([Ps @ D @ Ps for D in F])
    LL, _ = real_rank([Pd @ D @ Pd for D in F])
    qdoub_any, _ = real_rank([(EYE - Pd @ Pq) @ D @ Pd @ Pq for D in F])    # anything out of the quark doublet
    kers = []
    for _ in range(5):
        Dg = np.einsum('k,kij->ij', rng.normal(size=len(F)), F) if len(F) else np.zeros((N, N))
        sv = np.linalg.svd(Dg, compute_uv=False)
        kers.append(int(np.sum(sv < 1e-9 * max(sv[0], 1e-300))))
    RESULTS[name] = dict(kin=len(kin), F_SM=len(F), F_PS=len(FP), Yq=Yq, Yl=Yl, LQ=LQ1 + LQ2, MAJ=MAJ, LL=LL,
                         ker=min(kers), F=F, g=g, pi=pi)
    say(f'  {name:34s} kinematic dim {len(kin)} (J-constraint gap {kgap:.1e}, max defect {kchk:.1e}); '
        f'dim_R F_SM = {len(F)} (Gram eigen-gap {fgap:.1e}: last zero {wlast:.1e}, first nonzero {wfirst:.1e}; '
        f'pairwise residual {res:.1e}); dim_R F_PS = {len(FP)} (gap {pgap:.1e})')
    say(f'      Y_q (doublet->singlet) = {Yq} (gap {gq:.1e}), reverse {Yq_rev}; Y_l = {Yl}; LQ = {LQ1 + LQ2}; '
        f'MAJ = {MAJ}; LL = {LL}; any block out of the quark doublet = {qdoub_any}; generic kernel = {min(kers)}')

say('\n  Comparison with REPORT sec. 3 table (F_SM, F_PS, Yq, Yl, LQ, MAJ, LL, generic kernel):')
expect = {'K_F (CC module, gamma_F)': (32, 8, 8, 8, 0, 16, 0, 0),
          'Cartan carrier (Gamma = chi_+)': (16, 0, 0, 0, 0, 16, 0, 24),
          'Cartan bimodule, RS gamma_F': (32, 0, 0, 4, 12, 16, 0, 16),
          'CC bimodule, colour grading': (32, 0, 0, 4, 12, 16, 0, 18)}
for name, r in RESULTS.items():
    got = (r['F_SM'], r['F_PS'], r['Yq'], r['Yl'], r['LQ'], r['MAJ'], r['LL'], r['ker'])
    say(f'    {name:34s} referee {got}  report {expect[name]}  agree: {got == expect[name]}')

# ------------------------------------------------------------------ S1: complex first order on all of M_32(C)
say('\n=== S1 re-check: complex first-order space on all of M_32(C) (no grading, Hermiticity or J) ===')


def complex_first_order_all(pi, npairs=8):
    pis = [pi(x) for x in ASM]
    opps = [opp(p) for p in pis]
    rows = []
    for _ in range(npairs):
        a = sum(c * p for c, p in zip(rng.normal(size=24), pis))
        bo = sum(c * o for c, o in zip(rng.normal(size=24), opps))
        # vec_row(X D Y) = (X kron Y^T) vec_row(D)
        L = (np.kron(EYE, (a @ bo).T) - np.kron(a, bo.T) - np.kron(bo, a.T) + np.kron(bo @ a, EYE))
        rows.append(L)
    M = np.vstack(rows)
    u, s, vh = np.linalg.svd(M, full_matrices=False)
    r = int(np.sum(s > 1e-10 * s[0]))
    gap = s[r - 1] / s[r] if r < s.size else np.inf
    Nul = vh[r:].conj().T                       # columns: vec_row of D
    Ds = [Nul[:, k].reshape(N, N) for k in range(Nul.shape[1])]
    res = verify_first_order(Ds, pis, opps)
    return Ds, gap, res


for tag, pi in (('Cartan bimodule', pi_CA), ('CC bimodule (K_F)', pi_KF)):
    Ds, gap, res = complex_first_order_all(pi)
    Pq = join(pi(e3), opp(pi(e3)))
    Pd = join(pi(eH), opp(pi(eH)))
    A1 = np.array([((EYE - Pd) @ Pq @ D @ Pd @ Pq).ravel() for D in Ds])
    A2 = np.array([(Pd @ Pq @ D @ (EYE - Pd) @ Pq).ravel() for D in Ds])
    r1 = int(np.sum(np.linalg.svd(A1, compute_uv=False) > 1e-9)) if len(Ds) else 0
    r2 = int(np.sum(np.linalg.svd(A2, compute_uv=False) > 1e-9)) if len(Ds) else 0
    say(f'  {tag:18s}: complex dim = {len(Ds)} (8 random pairs; gap {gap:.1e}; residual on all 576 basis pairs '
        f'{res:.1e}); complex rank of quark block doublet->singlet {r1}, singlet->doublet {r2}')
say('  (hand count by the endpoint rule: 178 on the Cartan bimodule, 210 on the CC bimodule; quark block 0 and 8)')

say(f'\nrun time {time.time() - T0:.0f} s')
