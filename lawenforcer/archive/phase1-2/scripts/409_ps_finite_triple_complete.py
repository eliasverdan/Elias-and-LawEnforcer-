#!/usr/bin/env python3
"""Script 409 -- PHASE 1: the complete finite spectral triple for the
dynamical spectral-action programme (DYNAMICAL_SPECTRAL_ACTION_WORKPLAN.md).

Constructs the selected real even finite triple

    (A_PS, K_F otimes C^N, pi_F, J_F, gamma_F, D_F),

with A_PS = M_4(C) + H_L + H_R acting on the standard KO-six module K_F of
Paper I (y14_cartan_spin_finite_algebra.tex), verifies all kinematic
axioms, and CLASSIFIES the admissible finite Dirac operators:

  (1) kinematic space (self-adjoint, odd, J-real): blocks (Y, B, M) with
      B, M symmetric -- 272 real at one generation;
  (2) first-order space for the full A_PS: exactly the unified Dirac
      (bidoublet-seed) family T~ x 1_4; the Majorana block and the
      particle-antiparticle block are forbidden ("the PS phase is
      Majorana-sterile" -- the K_F-side dual of Paper I's Cartan-carrier
      Yukawa sterility);
  (3) first-order space for A_SM subset A_PS: species Dirac blocks
      (T_q x 1_3 + T_l) plus the sixteen-real Majorana family (mu, beta,
      leptoquark w; the e^c-e^c entry forbidden), concording with Paper
      I's prop:first-order-class on the other dressing;
  (4) the N-family version via the tensor/transpose-decomposition lemma,
      verified block-by-block at N = 2;
  (5) the product with 4d spacetime: KO 4 + 6 = 10 = 2 mod 8 signs and
      antisymmetry of the Majorana bilinear (well-posed fermionic action),
      on an explicit +-p momentum doublet;
  (6) the interface with the committed fixed-vacuum Y14 compression
      (Hom-line normalization, 2+1 M_R texture admissibility);
  (7) gauge content: unimodularity kills exactly the central u(1) of
      u(4); su(4)+su(2)_L+su(2)_R survives; the three spectral-action
      gauge normalizations are EQUAL (g4 = gL = gR at Lambda).

Conventions follow Paper I: sector order (PL, PR, AL, AR), each sector
C^2 x C^4 (weak index s in {up, down}; colour index I in (r,g,b,lepton)).
No SVD/gesdd (SC302 lesson): ranks/nullspaces via eigh of normal matrices.
numpy only.
"""
import sys

import numpy as np

TOL = 1e-10
checks = []


def check(name, cond):
    checks.append((name, bool(cond)))
    print(("PASS" if cond else "FAIL"), name)


def dagger(M):
    return M.conj().T


def null_of_normal(H, tol=1e-8):
    w, V = np.linalg.eigh(H)
    scale = max(1.0, float(w.max())) if w.size else 1.0
    return V[:, w < tol * scale]


# ----------------------------------------------------------------------
# A. Module and algebra action (one generation, 32-dim)
# ----------------------------------------------------------------------
I2, I4, I8 = (np.eye(k, dtype=complex) for k in (2, 4, 8))


def q_of(a, b):
    return np.array([[a, b], [-np.conj(b), np.conj(a)]], dtype=complex)


def E(i, j, n=4):
    M = np.zeros((n, n), dtype=complex)
    M[i, j] = 1.0
    return M


def sector_embed(blocks, bs):
    Z = np.zeros((bs, bs), dtype=complex)
    return np.vstack([np.hstack([b if b is not None else Z for b in row])
                      for row in blocks])


def pi_PS(m, qL, qR, N=1):
    IN = np.eye(N, dtype=complex)
    blocks = [np.kron(np.kron(qL, I4), IN), np.kron(np.kron(qR, I4), IN),
              np.kron(np.kron(I2, m), IN), np.kron(np.kron(I2, m), IN)]
    d = 8 * N
    P = np.zeros((4 * d, 4 * d), dtype=complex)
    for k, b in enumerate(blocks):
        P[k * d:(k + 1) * d, k * d:(k + 1) * d] = b
    return P


def gamma_F(N=1):
    d = 8 * N
    return np.diag(np.concatenate(
        [np.ones(d), -np.ones(d), -np.ones(d), np.ones(d)])).astype(complex)


def UJ(N=1):
    d = 8 * N
    O = np.eye(d, dtype=complex)
    return sector_embed([[None, None, O, None],
                         [None, None, None, O],
                         [O, None, None, None],
                         [None, O, None, None]], d)


def J_apply(U, M):
    """J M J^{-1} with J = U K, U real symmetric, U^2 = 1."""
    return U @ M.conj() @ U


def aps_basis():
    basis = []
    z2, z4 = np.zeros((2, 2), complex), np.zeros((4, 4), complex)
    for i in range(4):
        for j in range(4):
            basis.append((E(i, j), z2, z2))
            basis.append((1j * E(i, j), z2, z2))
    for qb in (q_of(1, 0), q_of(1j, 0), q_of(0, 1), q_of(0, 1j)):
        basis.append((z4, qb, z2))
    for qb in (q_of(1, 0), q_of(1j, 0), q_of(0, 1), q_of(0, 1j)):
        basis.append((z4, z2, qb))
    return basis


def aps_star(t):
    return tuple(dagger(x) for x in t)


def aps_random(rng):
    m = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    qL = q_of(rng.normal() + 1j * rng.normal(), rng.normal() + 1j * rng.normal())
    qR = q_of(rng.normal() + 1j * rng.normal(), rng.normal() + 1j * rng.normal())
    return (m, qL, qR)


rng = np.random.default_rng(20260802)

ok_star = ok_mult = True
for _ in range(6):
    a, b = aps_random(rng), aps_random(rng)
    Pa, Pb = pi_PS(*a), pi_PS(*b)
    ok_star &= np.allclose(pi_PS(*aps_star(a)), dagger(Pa), atol=TOL)
    ab = tuple(x @ y for x, y in zip(a, b))
    ok_mult &= np.allclose(pi_PS(*ab), Pa @ Pb, atol=TOL)
check("A1 pi_PS is a real *-representation (star + multiplicativity)", ok_star and ok_mult)

qs = [q_of(rng.normal() + 1j * rng.normal(), rng.normal() + 1j * rng.normal())
      for _ in range(4)]
ok = all(np.allclose(q1 @ q2, q_of((q1 @ q2)[0, 0], (q1 @ q2)[0, 1]), atol=TOL)
         for q1 in qs for q2 in qs)
check("A2 H_L, H_R closed in the q(a,b) complex form", ok)

GAM, UJ1 = gamma_F(), UJ()
check("A3 J_F^2 = 1", np.allclose(UJ1 @ UJ1.conj(), np.eye(32), atol=TOL))
check("A4 J_F gamma_F = - gamma_F J_F",
      np.allclose(UJ1 @ GAM.conj() + GAM @ UJ1, np.zeros((32, 32)), atol=TOL))
ok = True
for _ in range(4):
    P = pi_PS(*aps_random(rng))
    ok &= np.allclose(GAM @ P - P @ GAM, np.zeros((32, 32)), atol=TOL)
check("A5 [gamma_F, pi(a)] = 0", ok)

basis40 = aps_basis()
piB = [pi_PS(*t) for t in basis40]
piBo = [J_apply(UJ1, dagger(P)) for P in piB]
ok = True
for Pa in piB:
    for Pbo in piBo:
        if np.abs(Pa @ Pbo - Pbo @ Pa).max() > TOL:
            ok = False
            break
    if not ok:
        break
check("A6 order zero on the full 40-element real basis of A_PS", ok)

# ----------------------------------------------------------------------
# B. Finite Dirac operator with committed seeds
# ----------------------------------------------------------------------
e_up = np.array([1.0, 0.0], dtype=complex)
e_l = np.array([0.0, 0.0, 0.0, 1.0], dtype=complex)


def Y_species(yu, yd, ynu, ye):
    return (np.kron(E(0, 0, 2), np.diag([yu, yu, yu, ynu])) +
            np.kron(E(1, 1, 2), np.diag([yd, yd, yd, ye])))


def M_seed(mR):
    return mR * np.kron(np.outer(e_up, e_up), np.outer(e_l, e_l))


def kin_D(Y, B, M):
    """Kinematic D from blocks: Y = D_{PL<-PR}, B = D_{PL<-AL} (sym),
    M = D_{PR<-AR} (sym); the rest fixed by adjoints and J-reality."""
    bs = Y.shape[0]
    return sector_embed([[None, dagger(Y), B, None],
                         [Y, None, None, M],
                         [dagger(B), None, None, Y.T],
                         [None, dagger(M), Y.conj(), None]], bs)


yu, yd, ynu, ye, mR = 0.94, 0.024, 0.94, 0.010, 0.61
Y1 = Y_species(yu, yd, ynu, ye)
D1 = kin_D(Y1, np.zeros((8, 8), complex), M_seed(mR))

check("B1 D_F self-adjoint", np.allclose(D1, dagger(D1), atol=TOL))
check("B2 D_F odd", np.allclose(D1 @ GAM + GAM @ D1, np.zeros((32, 32)), atol=TOL))
check("B3 D_F J-real", np.allclose(J_apply(UJ1, D1), D1, atol=TOL))


def sm_embed(lam, q, c):
    m = np.zeros((4, 4), dtype=complex)
    m[:3, :3] = c
    m[3, 3] = lam
    return (m, q, np.diag([lam, np.conj(lam)]))


def sm_random(rng):
    lam = rng.normal() + 1j * rng.normal()
    q = q_of(rng.normal() + 1j * rng.normal(), rng.normal() + 1j * rng.normal())
    c = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    return sm_embed(lam, q, c)


def defect(D, Pa, Pbo):
    C = D @ Pa - Pa @ D
    return C @ Pbo - Pbo @ C


ok = True
for _ in range(8):
    a, b = sm_random(rng), sm_random(rng)
    Pbo = J_apply(UJ1, dagger(pi_PS(*b)))
    if np.abs(defect(D1, pi_PS(*a), Pbo)).max() > 1e-9:
        ok = False
check("B4 first order for A_SM holds with the Majorana seed on", ok)

aN = (np.diag([0.5, 0.5, 0.5, 0.3 + 0.1j]).astype(complex), q_of(0.2, 0.1),
      np.diag([-0.8 + 0.4j, -0.8 - 0.4j]).astype(complex))
PaN = pi_PS(*aN)
PbNo = J_apply(UJ1, dagger(PaN))
d_on = float(np.abs(defect(D1, PaN, PbNo)).max())
d_off = float(np.abs(defect(kin_D(Y1, np.zeros((8, 8), complex), M_seed(0.0)),
                            PaN, PbNo)).max())
check("B5 equalizer regression: A_N defect %.3e with m_R != 0, %.1e with m_R = 0"
      % (d_on, d_off), d_on > 1e-3 and d_off < 1e-12)

tilY = np.kron(np.array([[0.7, 0], [0, 0.21]], dtype=complex), I4)
worst_dirac = worst_maj = 0.0
D_dirac = kin_D(tilY, np.zeros((8, 8), complex), np.zeros((8, 8), complex))
D_major = kin_D(np.zeros((8, 8), complex), np.zeros((8, 8), complex), M_seed(1.0))
for _ in range(8):
    Pa = pi_PS(*aps_random(rng))
    Pbo = J_apply(UJ1, dagger(pi_PS(*aps_random(rng))))
    worst_dirac = max(worst_dirac, float(np.abs(defect(D_dirac, Pa, Pbo)).max()))
    worst_maj = max(worst_maj, float(np.abs(defect(D_major, Pa, Pbo)).max()))
check("B6 PS first order: unified Dirac seed passes (%.1e); Majorana seed fails (%.2f)"
      % (worst_dirac, worst_maj), worst_dirac < 1e-9 and worst_maj > 1e-3)

# ----------------------------------------------------------------------
# C. Complete first-order classification (one generation)
# ----------------------------------------------------------------------
def sym_basis(n):
    out = []
    for i in range(n):
        for j in range(i, n):
            S = np.zeros((n, n), dtype=complex)
            if i == j:
                S[i, i] = 1.0
            else:
                S[i, j] = S[j, i] = 1.0
            out.append(S)
            out.append(1j * S)
    return out


def full_basis(n):
    out = []
    for i in range(n):
        for j in range(n):
            S = np.zeros((n, n), dtype=complex)
            S[i, j] = 1.0
            out.append(S)
            out.append(1j * S)
    return out


Z8 = np.zeros((8, 8), dtype=complex)
kin_params = ([(Yb, Z8, Z8) for Yb in full_basis(8)]
              + [(Z8, Bb, Z8) for Bb in sym_basis(8)]
              + [(Z8, Z8, Mb) for Mb in sym_basis(8)])
NPAR = len(kin_params)
check("C1 kinematic space dimension = 128 + 72 + 72 = 272", NPAR == 272)

Dbatch = np.stack([kin_D(*t) for t in kin_params])

ok_kin = True
for idx in rng.choice(NPAR, size=10, replace=False):
    Dk = Dbatch[idx]
    ok_kin &= np.allclose(Dk, dagger(Dk), atol=TOL)
    ok_kin &= np.allclose(Dk @ GAM + GAM @ Dk, np.zeros((32, 32)), atol=TOL)
    ok_kin &= np.allclose(J_apply(UJ1, Dk), Dk, atol=TOL)
check("C2 kinematic basis is self-adjoint, odd, J-real (spot checks)", ok_kin)


def gens_ps():
    z2, z4 = np.zeros((2, 2), complex), np.zeros((4, 4), complex)
    g = [(mg, z2, z2) for mg in
         (E(0, 1), E(1, 0), E(1, 2), E(2, 1), E(2, 3), E(3, 2), 1j * E(0, 0))]
    g += [(z4, qg, z2) for qg in (q_of(1j, 0), q_of(0, 1))]
    g += [(z4, z2, qg) for qg in (q_of(1j, 0), q_of(0, 1))]
    return g


def gens_sm():
    z2 = np.zeros((2, 2), complex)
    z3 = np.zeros((3, 3), complex)
    g = [(0.0, z2, cg) for cg in
         (E(0, 1, 3), E(1, 0, 3), E(1, 2, 3), E(2, 1, 3), 1j * E(0, 0, 3))]
    g += [(0.0, qg, z3) for qg in (q_of(1j, 0), q_of(0, 1))]
    g += [(1.0, z2, z3), (1j, z2, z3)]
    return g


def iterative_nullspace(Dbatch, Pas, Pbos, tol=1e-8):
    """Common kernel of D -> [[D, Pa], Pbo] over all (Pa, Pbo) pairs.
    Iteratively restricts the parameter space; returns coefficient basis."""
    npar = Dbatch.shape[0]
    Vcur = np.eye(npar)
    cur = Dbatch.copy()
    for Pa in Pas:
        if Vcur.shape[1] == 0:
            break
        C = cur @ Pa - Pa @ cur
        for Pbo in Pbos:
            if Vcur.shape[1] == 0:
                break
            Dc = C @ Pbo - Pbo @ C
            X = np.concatenate([Dc.real.reshape(len(Dc), -1),
                                Dc.imag.reshape(len(Dc), -1)], axis=1)
            H = X @ X.T
            K = null_of_normal(H, tol)
            if K.shape[1] < Vcur.shape[1]:
                Vcur = Vcur @ K
                cur = np.tensordot(K.T, cur, axes=(1, 0))
                C = cur @ Pa - Pa @ cur
    # final verification pass over ALL pairs on the reduced basis
    worst = 0.0
    if Vcur.shape[1] > 0:
        for Pa in Pas:
            C = cur @ Pa - Pa @ cur
            for Pbo in Pbos:
                Dc = C @ Pbo - Pbo @ C
                worst = max(worst, float(np.abs(Dc).max()) if Dc.size else 0.0)
    return Vcur, worst


def pi_list(gen_list, embed, N):
    UJN = UJ(N)
    Pas = [pi_PS(*embed(t), N=N) for t in gen_list]
    Pbos = [J_apply(UJN, dagger(P)) for P in Pas]
    return Pas, Pbos


Pas_ps, Pbos_ps = pi_list(gens_ps(), lambda t: t, 1)
V_PS, worst_ps = iterative_nullspace(Dbatch, Pas_ps, Pbos_ps)
dim_PS = V_PS.shape[1]
check("C3 PS first-order space has real dimension 8 (residual %.1e)" % worst_ps,
      dim_PS == 8 and worst_ps < 1e-8)

ok_support = ok_tensor = True
for k in range(dim_PS):
    coef = V_PS[:, k]
    Ynull = sum(c * t[0] for c, t in zip(coef, kin_params))
    Bnull = sum(c * t[1] for c, t in zip(coef, kin_params))
    Mnull = sum(c * t[2] for c, t in zip(coef, kin_params))
    ok_support &= (np.abs(Bnull).max() < 1e-8 and np.abs(Mnull).max() < 1e-8)
    Yr = Ynull.reshape(2, 4, 2, 4)
    T = np.einsum('sItI->st', Yr) / 4.0
    ok_tensor &= np.allclose(Yr, np.einsum('st,IJ->sItJ', T, np.eye(4)), atol=1e-8)
check("C4 PS solutions: B = M = 0 and Y = T~ x 1_4 (PS phase is Majorana-sterile)",
      ok_support and ok_tensor)

ok = True
for k in range(dim_PS):
    Dk = np.tensordot(V_PS[:, k], Dbatch, axes=(0, 0))
    for _ in range(6):
        a1, a2, b1, b2 = (aps_random(rng) for _ in range(4))
        a = tuple(x @ y for x, y in zip(a1, a2))
        b = tuple(x @ y for x, y in zip(b1, b2))
        Pbo = J_apply(UJ1, dagger(pi_PS(*b)))
        if np.abs(defect(Dk, pi_PS(*a), Pbo)).max() > 1e-7:
            ok = False
check("C5 PS solutions pass first order on random full-algebra products", ok)

Pas_sm, Pbos_sm = pi_list(gens_sm(), lambda t: sm_embed(*t), 1)
V_SM, worst_sm = iterative_nullspace(Dbatch, Pas_sm, Pbos_sm)
dim_SM = V_SM.shape[1]
check("C6 A_SM first-order space on K_F has real dimension 32 "
      "(16 Dirac + 16 Majorana; residual %.1e)" % worst_sm,
      dim_SM == 32 and worst_sm < 1e-8)

Ymask = np.zeros((8, 8))
Mmask = np.zeros((8, 8))
Bmax = 0.0
for k in range(dim_SM):
    coef = V_SM[:, k]
    Ynull = sum(c * t[0] for c, t in zip(coef, kin_params))
    Bnull = sum(c * t[1] for c, t in zip(coef, kin_params))
    Mnull = sum(c * t[2] for c, t in zip(coef, kin_params))
    Bmax = max(Bmax, float(np.abs(Bnull).max()))
    Ymask += (np.abs(Ynull) > 1e-8)
    Mmask += (np.abs(Mnull) > 1e-8)
check("C7 A_SM solutions have no particle-antiparticle block (max %.1e)" % Bmax,
      Bmax < 1e-8)

Ymask_r = (Ymask > 0).reshape(2, 4, 2, 4)
ok_diag = not any(Ymask_r[:, I, :, Jc].any() for I in range(4) for Jc in range(4) if I != Jc)
qmasks = [Ymask_r[:, I, :, I] for I in range(3)]
ok_quark = all((m == qmasks[0]).all() for m in qmasks)
check("C8 A_SM Dirac solutions colour-diagonal with equal quark blocks "
      "(T_q x 1_3 + T_l)", ok_diag and ok_quark)

Mmask_r = (Mmask > 0).reshape(2, 4, 2, 4)
ok_M = (bool(Mmask_r[0, 3, 0, 3])
        and bool(Mmask_r[0, 3, 1, 3] and Mmask_r[1, 3, 0, 3])
        and not bool(Mmask_r[1, 3, 1, 3])
        and not Mmask_r[:, :3, :, :3].any()
        and bool(Mmask_r[:, 3, :, :3].any() or Mmask_r[:, :3, :, 3].any()))
check("C9 A_SM Majorana family: mu, beta present; e^c-e^c and colour-colour "
      "forbidden; leptoquark moduli present", ok_M)

Y_DT = dagger(D1[0:8, 8:16])
B_DT = D1[0:8, 16:24]
M_DT = D1[8:16, 24:32]
check("C10 committed D_F reassembles from its (Y, B, M) blocks (%.1e)"
      % np.abs(kin_D(Y_DT, B_DT, M_DT) - D1).max(),
      np.abs(kin_D(Y_DT, B_DT, M_DT) - D1).max() < 1e-12)


def kin_coords(Y, B, M):
    v = np.zeros(NPAR)
    idx = 0
    for i in range(8):
        for j in range(8):
            v[idx], v[idx + 1] = Y[i, j].real, Y[i, j].imag
            idx += 2
    for block in (B, M):
        for i in range(8):
            for j in range(i, 8):
                v[idx], v[idx + 1] = block[i, j].real, block[i, j].imag
                idx += 2
    return v


vDT = kin_coords(Y_DT, B_DT, M_DT)
proj = V_SM @ (V_SM.T @ vDT)
check("C11 committed D_F lies in the classified A_SM space (residual %.1e)"
      % np.linalg.norm(vDT - proj),
      np.linalg.norm(vDT - proj) < 1e-8 * max(1.0, np.linalg.norm(vDT)))

# ----------------------------------------------------------------------
# D. Families: unconstrained per-block spaces and the N = 2 verification
# ----------------------------------------------------------------------
# Lemma (LaTeX note): pi_N = pi_1 x 1_N acts on the 8-dim factor only, so
# per block the N-family solution space is
#   Y:  V_Y x M_N(C);
#   B/M: (V x M_N) cap Sym(C^8 x C^N)
#      = (V cap Sym_8) x Sym_N  (+)  (V cap Lambda_8) x Lambda_N,
# the last equality provided V is transpose-invariant (checked below).
def per_block_nullspace(block, Pas, Pbos, N):
    d = 8 * N
    Zd = np.zeros((d, d), dtype=complex)
    if block == "Y":
        params = [(Bb, Zd, Zd) for Bb in full_basis(d)]
    elif block == "B":
        params = [(Zd, Bb, Zd) for Bb in sym_basis(d)]
    elif block == "M":
        params = [(Zd, Zd, Bb) for Bb in sym_basis(d)]
    elif block == "Bfull":
        params = [(Zd, Bb, Zd) for Bb in full_basis(d)]
    else:
        params = [(Zd, Zd, Bb) for Bb in full_basis(d)]
    Db = np.stack([kin_D(*t) for t in params])
    V, worst = iterative_nullspace(Db, Pas, Pbos)
    return V, params, worst


# one-generation unconstrained V_B, V_M (for the family formula)
V_Bf, par_Bf, _ = per_block_nullspace("Bfull", Pas_sm, Pbos_sm, 1)
V_Mf, par_Mf, _ = per_block_nullspace("Mfull", Pas_sm, Pbos_sm, 1)


def sym_antisym_dims(V, params, which):
    """Real dims of V cap Sym_8 and V cap Lambda_8, and transpose-invariance."""
    if V.shape[1] == 0:
        return 0, 0, True
    mats = []
    for k in range(V.shape[1]):
        blockmat = sum(c * t[1 if which == "B" else 2]
                       for c, t in zip(V[:, k], params))
        mats.append(blockmat)
    mats = np.stack(mats)
    matsT = np.transpose(mats, (0, 2, 1))
    # transpose invariance: each transposed basis element stays in the span
    X = np.concatenate([mats.real.reshape(len(mats), -1),
                        mats.imag.reshape(len(mats), -1)], axis=1)
    G = X @ X.T
    Ginv = np.linalg.pinv(G)
    XT = np.concatenate([matsT.real.reshape(len(mats), -1),
                         matsT.imag.reshape(len(mats), -1)], axis=1)
    resid = XT - (XT @ X.T) @ Ginv @ X
    t_inv = float(np.abs(resid).max()) < 1e-8
    Symm = 0.5 * (mats + matsT)
    Anti = 0.5 * (mats - matsT)

    def spandim(A):
        Xa = np.concatenate([A.real.reshape(len(A), -1),
                             A.imag.reshape(len(A), -1)], axis=1)
        w = np.linalg.eigvalsh(Xa @ Xa.T)
        return int((w > 1e-8 * max(1.0, w.max())).sum())

    return spandim(Symm), spandim(Anti), t_inv


dS_B, dA_B, tinv_B = sym_antisym_dims(V_Bf, par_Bf, "B")
dS_M, dA_M, tinv_M = sym_antisym_dims(V_Mf, par_Mf, "M")
print("    [info] one-gen unconstrained per-block spaces (A_SM): "
      "dim V_B = %d (sym %d, anti %d, T-inv %s); dim V_M = %d (sym %d, anti %d, T-inv %s)"
      % (V_Bf.shape[1], dS_B, dA_B, tinv_B, V_Mf.shape[1], dS_M, dA_M, tinv_M))
check("D1 per-block spaces are transpose-invariant (family split lemma applies)",
      tinv_B and tinv_M)

# per-block N = 2 computations, PS and SM
Pas_ps2, Pbos_ps2 = pi_list(gens_ps(), lambda t: t, 2)
Pas_sm2, Pbos_sm2 = pi_list(gens_sm(), lambda t: sm_embed(*t), 2)

VY_ps2, _, wy2 = per_block_nullspace("Y", Pas_ps2, Pbos_ps2, 2)
VB_ps2, _, wb2 = per_block_nullspace("B", Pas_ps2, Pbos_ps2, 2)
VM_ps2, _, wm2 = per_block_nullspace("M", Pas_ps2, Pbos_ps2, 2)
check("D2 N=2 PS per-block dims (Y,B,M) = (%d,%d,%d) = (32,0,0): unified Dirac x M_2"
      % (VY_ps2.shape[1], VB_ps2.shape[1], VM_ps2.shape[1]),
      (VY_ps2.shape[1], VB_ps2.shape[1], VM_ps2.shape[1]) == (32, 0, 0))

VY_sm2, _, _ = per_block_nullspace("Y", Pas_sm2, Pbos_sm2, 2)
VB_sm2, _, _ = per_block_nullspace("B", Pas_sm2, Pbos_sm2, 2)
VM_sm2, _, _ = per_block_nullspace("M", Pas_sm2, Pbos_sm2, 2)
N2 = 2
predY = 16 * N2 * N2
predB = dS_B * (N2 * (N2 + 1) // 2) + dA_B * (N2 * (N2 - 1) // 2)
predM = dS_M * (N2 * (N2 + 1) // 2) + dA_M * (N2 * (N2 - 1) // 2)
check("D3 N=2 SM per-block dims (Y,B,M) = (%d,%d,%d) match the family formula (%d,%d,%d)"
      % (VY_sm2.shape[1], VB_sm2.shape[1], VM_sm2.shape[1], predY, predB, predM),
      (VY_sm2.shape[1], VB_sm2.shape[1], VM_sm2.shape[1]) == (predY, predB, predM))

# committed three-family operator
Yu3 = np.diag([7.3e-6, 3.60e-3, 0.936]).astype(complex)
Yd3 = np.diag([1.60e-5, 3.20e-4, 1.60e-2]).astype(complex)
Ye3 = np.diag([2.94e-6, 6.07e-4, 1.02e-2]).astype(complex)
Ynu3 = Yu3.copy()
MR3 = 0.7 * np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]], dtype=complex)

Pq = np.diag([1., 1., 1., 0.]).astype(complex)
Pl = np.diag([0., 0., 0., 1.]).astype(complex)
Yfam = (np.kron(np.kron(E(0, 0, 2), Pq), Yu3) + np.kron(np.kron(E(0, 0, 2), Pl), Ynu3)
        + np.kron(np.kron(E(1, 1, 2), Pq), Yd3) + np.kron(np.kron(E(1, 1, 2), Pl), Ye3))
Mfam = np.kron(np.kron(np.outer(e_up, e_up), np.outer(e_l, e_l)), MR3)
Z24 = np.zeros((24, 24), dtype=complex)
D3g = kin_D(Yfam, Z24, Mfam)
GAM3, UJ3 = gamma_F(3), UJ(3)
ok = (np.allclose(D3g, dagger(D3g), atol=TOL)
      and np.allclose(D3g @ GAM3 + GAM3 @ D3g, np.zeros((96, 96)), atol=TOL)
      and np.allclose(J_apply(UJ3, D3g), D3g, atol=TOL))
check("D4 three-family committed D_F (anchor Yukawas + 2+1 M_R texture) is kinematic", ok)
check("D5 committed M_R texture is symmetric", np.allclose(MR3, MR3.T, atol=TOL))

ok = True
for _ in range(6):
    a, b = sm_random(rng), sm_random(rng)
    Pbo = J_apply(UJ3, dagger(pi_PS(*b, N=3)))
    if np.abs(defect(D3g, pi_PS(*a, N=3), Pbo)).max() > 1e-9:
        ok = False
check("D6 three-family committed D_F passes A_SM first order", ok)

# ----------------------------------------------------------------------
# E. Product with spacetime: KO 4 + 6 = 10 = 2 mod 8
# ----------------------------------------------------------------------
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
g4d = [np.kron(s1, np.eye(2)), np.kron(s2, np.eye(2)),
       np.kron(s3, s1), np.kron(s3, s2)]
ok = all(np.allclose(g4d[i] @ g4d[j] + g4d[j] @ g4d[i],
                     2 * np.eye(4) * (i == j), atol=TOL)
         for i in range(4) for j in range(4))
check("E1 4d Euclidean gamma algebra (hermitian, {g,g} = 2 delta)", ok)
gam5 = g4d[0] @ g4d[1] @ g4d[2] @ g4d[3]
check("E2 gamma_5 hermitian, squares to 1",
      np.allclose(gam5, dagger(gam5), atol=TOL)
      and np.allclose(gam5 @ gam5, np.eye(4), atol=TOL))

UC = g4d[0] @ g4d[2]   # anticommutes with the real gammas 1,3; commutes with 2,4
okC = all(np.allclose(UC @ g.conj() @ np.linalg.inv(UC), -g, atol=TOL) for g in g4d)
check("E3 4d charge conjugation: J_M gamma J_M^-1 = -gamma, J_M^2 = -1 (KO 4)",
      okC and np.allclose(UC @ UC.conj(), -np.eye(4), atol=TOL))
check("E4 J_M gamma_5 = + gamma_5 J_M (KO-4 epsilon'')",
      np.allclose(UC @ gam5.conj(), gam5 @ UC, atol=TOL))
ok = all(np.allclose(UC @ (-1j * g).conj() @ np.linalg.inv(UC), -1j * g, atol=TOL)
         for g in g4d)
check("E5 derivative coefficients -i gamma^mu are J_M-real (J_M D_M = D_M J_M)", ok)

Jprod_U = np.kron(UC, UJ1)
Gprod = np.kron(gam5, GAM)
check("E6 product J^2 = -1 and J Gamma = -Gamma J (KO 2 mod 8 signs)",
      np.allclose(Jprod_U @ Jprod_U.conj(), -np.eye(128), atol=TOL)
      and np.allclose(Jprod_U @ Gprod.conj() + Gprod @ Jprod_U,
                      np.zeros((128, 128)), atol=TOL))

# explicit +-p momentum doublet: H = C^2_pair x C^128
pvec = np.array([0.3, -1.1, 0.7, 0.2])


def D_of_p(p):
    return np.kron(sum(pi * g for pi, g in zip(p, g4d)), np.eye(32)) \
        + np.kron(gam5, D1)


Dpair = np.zeros((256, 256), dtype=complex)
Dpair[:128, :128] = D_of_p(pvec)
Dpair[128:, 128:] = D_of_p(-pvec)
SW = np.kron(np.array([[0, 1], [1, 0]], dtype=complex), np.eye(128))
Jpair_U = SW @ np.kron(np.eye(2), Jprod_U)
check("E7 momentum-doublet product Dirac is self-adjoint and odd",
      np.allclose(Dpair, dagger(Dpair), atol=TOL)
      and np.allclose(Dpair @ np.kron(np.eye(2), Gprod)
                      + np.kron(np.eye(2), Gprod) @ Dpair,
                      np.zeros((256, 256)), atol=TOL))
check("E8 product J commutes with the product Dirac on the +-p doublet",
      np.allclose(Jpair_U @ Dpair.conj() @ np.linalg.inv(Jpair_U), Dpair, atol=TOL))


def bilin(psi, phi):
    return np.vdot(Jpair_U @ psi.conj(), Dpair @ phi)


ok = True
for _ in range(6):
    ps = rng.normal(size=256) + 1j * rng.normal(size=256)
    ph = rng.normal(size=256) + 1j * rng.normal(size=256)
    if abs(bilin(ps, ph) + bilin(ph, ps)) > 1e-9 * (1 + abs(bilin(ps, ph))):
        ok = False
check("E9 KO-2 Majorana bilinear <J psi, D phi> is antisymmetric "
      "(Grassmann action well-posed)", ok)

# ----------------------------------------------------------------------
# F. Committed Y14 compression interface
# ----------------------------------------------------------------------
c_0l = np.array([[0, 1, 1], [1, 0, 0], [1, 0, 0]], dtype=float)
t_0l = np.sqrt(39.0 / 334.0) * c_0l
check("F1 committed Hom-line normalization tr(T_0L^dag T_0L) = 78/167",
      abs(np.trace(t_0l.T @ t_0l) - 78.0 / 167.0) < 1e-14)
check("F2 committed charged family tensor is symmetric (admissible texture)",
      np.allclose(c_0l, c_0l.T))
Mbridge = np.kron(np.kron(np.outer(e_up, e_up), np.outer(e_l, e_l)),
                  t_0l.astype(complex))
D_bridge = kin_D(np.zeros((24, 24), complex), Z24, Mbridge)
ok = True
for _ in range(4):
    a, b = sm_random(rng), sm_random(rng)
    Pbo = J_apply(UJ3, dagger(pi_PS(*b, N=3)))
    if np.abs(defect(D_bridge, pi_PS(*a, N=3), Pbo)).max() > 1e-9:
        ok = False
check("F3 committed Hom-line bridge (T_0L on nu^c-nu^c) lies in the classified "
      "A_SM Majorana family", ok)

# ----------------------------------------------------------------------
# G. Gauge content and normalization equalities
# ----------------------------------------------------------------------
z2, z4 = np.zeros((2, 2), complex), np.zeros((4, 4), complex)
tr_c = abs(np.trace(pi_PS(1j * np.eye(4, dtype=complex), z2, z2, N=3)))
check("G1 central u(1) of u(4) has |tr pi(X)| = %.0f != 0 (killed by unimodularity)"
      % tr_c, tr_c > 10)

su4_gens = []
for i in range(4):
    for j in range(i + 1, 4):
        su4_gens.append(E(i, j) - E(j, i))
        su4_gens.append(1j * (E(i, j) + E(j, i)))
for i in range(3):
    su4_gens.append(1j * (E(i, i) - E(i + 1, i + 1)))
ok = all(abs(np.trace(pi_PS(X4, z2, z2, N=3))) < 1e-9 for X4 in su4_gens)
su2_gens = [q_of(1j, 0), q_of(0, 1), q_of(0, 1j)]
okL = all(abs(np.trace(pi_PS(z4, qg, z2, N=3))) < 1e-9 for qg in su2_gens)
okR = all(abs(np.trace(pi_PS(z4, z2, qg, N=3))) < 1e-9 for qg in su2_gens)
check("G2 su(4), su(2)_L, su(2)_R all unimodularity-traceless (survive)",
      ok and okL and okR)

UJ3m = UJ(3)


def gauge_norm(kind):
    if kind == "c":
        X = pi_PS((E(0, 0) - E(1, 1)).astype(complex) / np.sqrt(2), z2, z2, N=3)
    elif kind == "L":
        X = pi_PS(z4, s3 / np.sqrt(2), z2, N=3)
    else:
        X = pi_PS(z4, z2, s3 / np.sqrt(2), N=3)
    Xo = J_apply(UJ3m, X)
    B = X + Xo
    return float(np.trace(B @ B).real)


n4, nL, nR = gauge_norm("c"), gauge_norm("L"), gauge_norm("R")
check("G3 spectral gauge normalizations equal: (n4, nL, nR) = (%.0f, %.0f, %.0f) "
      "-> g4 = gL = gR at Lambda" % (n4, nL, nR),
      abs(n4 - nL) < 1e-9 and abs(nL - nR) < 1e-9 and n4 > 0)

npass = sum(1 for _, okc in checks if okc)
print("\n" + "=" * 72)
print("Script 409: %d/%d checks passed." % (npass, len(checks)))
print("first-order dims: PS = %d (unified Dirac T~ x 1_4 only, Majorana-sterile); "
      "SM = %d (Dirac 16 + Majorana 16)" % (dim_PS, dim_SM))
sys.exit(0 if npass == len(checks) else 1)
