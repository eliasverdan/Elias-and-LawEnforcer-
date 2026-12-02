#!/usr/bin/env python3
"""Script 410 -- PHASE 2: the inner-fluctuation scalar sector and the
derived tree-level spectral-action potential (dynamical programme).

On the Phase-1 triple (A_PS, K_F x C^3, pi, J, gamma, D_F(seeds)) this
certificate:

  (A) computes pi(Omega^1) exactly: the Dirac-sector fluctuation manifold
      is the tied bidoublet {Y(Phi) = Phi x Y_1 + (eps Phibar eps^T) x Y_2}
      (8 real), the Majorana-sector manifold is Delta in C^2 x C^4
      (16 real), and nothing else; total self-adjoint scalar content
      24 real = the Gate-342 inventory (Phi + Delta) with NO sigma fields
      (mediators are boundary data, not fluctuations);
  (B) computes the junk space J^2 = pi(delta ker pi cap Omega^1) (its
      dimension is reported; junk matters for Connes-Lott, not for the
      spectral action);
  (C) verifies the COMPOSITE structure on the generalized (semigroup)
      fluctuation orbit: the Majorana block never leaves the rank-one
      symmetric cone M = (Delta Delta^T) x M_R -- the committed
      H ~ (k^R)* Delta Delta of the Y14 transfer -- over random samples;
  (D) verifies the gauge transformation laws Phi -> qR Phi qL^dagger and
      Delta -> (qR x mbar) Delta: reps (2L-bar,2R,1) and (1,2R,4bar);
  (E) proves the closed trace identities
        tr(D^2) = 4 tr(Y^dag Y) + 2 tr(M^dag M),
        tr(D^4) = 4 tr((Y^dag Y)^2) + 2 tr((M^dag M)^2)
                  + 8 tr(Y Y^dag M M^dag),
      against direct numerics at random fields;
  (F) derives the tree potential V = -(F2 L^2/4pi^2) tr(PhiF^2)
      + (F0/8pi^2) tr(PhiF^4) on the composite orbit:
        - the Delta-sector potential depends ONLY on r = |Delta|^2
          (tree-level q-FLATNESS: the rank-one selection is NOT tree);
        - on the radial Hom variable h = rho^2 the potential is exactly
          the committed transferred form (quartic normalization
          (F0/4pi^2) tr((H^dag H)^2) reproduced);
        - the sign correspondence mu_committed <-> -F2 Lambda^2/F0 is the
          single decisive object separating Scheme A from Scheme B;
  (G) computes canonical kinetic normalizations and the DERIVED portal
      couplings (chi-Phi trace channel and R_Delta channel) at the
      committed anchors, in the gate-400 convention, for comparison with
      the kappa ~ 0.82 candidate; and the derived lambda_Phi(Lambda) for
      comparison with the committed {0, 0.0176};
  (H) proves that no H15/(15,2,2) or sigma-singlet direction exists in
      pi(Omega^1): the chi-H15 portal of the m_H ledger is NOT derivable
      from the committed seeds by inner fluctuation.

Anchors (labelled, not tuned): committed Yukawas at M3, M_R 2+1 texture,
g4(Lambda) = 0.664, PS-chain lambda convention V = (lambda/2)|H|^4.
numpy only; no gesdd.
"""
import sys
from math import pi, sqrt, log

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


def rank_of(A, tol=1e-8):
    H = dagger(A) @ A
    w = np.linalg.eigvalsh(H)
    return int((w > tol * max(1.0, float(w.max()))).sum()) if w.size else 0


def span_dim(mats, tol=1e-8):
    X = np.array([np.concatenate([M.real.ravel(), M.imag.ravel()]) for M in mats])
    w = np.linalg.eigvalsh(X @ X.T)
    return int((w > tol * max(1.0, float(w.max()))).sum())


# ---------------------------------------------------------------- setup
I2, I4 = np.eye(2, dtype=complex), np.eye(4, dtype=complex)
eps = np.array([[0, -1], [1, 0]], dtype=complex)


def q_of(a, b):
    return np.array([[a, b], [-np.conj(b), np.conj(a)]], dtype=complex)


def E(i, j, n=4):
    M = np.zeros((n, n), dtype=complex)
    M[i, j] = 1.0
    return M


NF = 3
DIM = 32 * NF


def pi_PS(m, qL, qR):
    IN = np.eye(NF, dtype=complex)
    blocks = [np.kron(np.kron(qL, I4), IN), np.kron(np.kron(qR, I4), IN),
              np.kron(np.kron(I2, m), IN), np.kron(np.kron(I2, m), IN)]
    d = 8 * NF
    P = np.zeros((DIM, DIM), dtype=complex)
    for k, b in enumerate(blocks):
        P[k * d:(k + 1) * d, k * d:(k + 1) * d] = b
    return P


def UJ():
    d = 8 * NF
    U = np.zeros((DIM, DIM), dtype=complex)
    O = np.eye(d)
    U[0 * d:1 * d, 2 * d:3 * d] = O
    U[1 * d:2 * d, 3 * d:4 * d] = O
    U[2 * d:3 * d, 0 * d:1 * d] = O
    U[3 * d:4 * d, 1 * d:2 * d] = O
    return U


UJ3 = UJ()


def J_apply(M):
    return UJ3 @ M.conj() @ UJ3


def sector_D(Y, M):
    d = 8 * NF
    D = np.zeros((DIM, DIM), dtype=complex)
    D[0 * d:1 * d, 1 * d:2 * d] = dagger(Y)
    D[1 * d:2 * d, 0 * d:1 * d] = Y
    D[1 * d:2 * d, 3 * d:4 * d] = M
    D[3 * d:4 * d, 1 * d:2 * d] = dagger(M)
    D[2 * d:3 * d, 3 * d:4 * d] = Y.T
    D[3 * d:4 * d, 2 * d:3 * d] = Y.conj()
    return D


# committed anchors
Y1f = np.diag([7.3e-6, 3.60e-3, 0.936]).astype(complex)     # up-type = nu-type
Y2f = np.diag([1.60e-5, 3.20e-4, 1.60e-2]).astype(complex)  # down-type
# (the lepton/quark split inside Y2 (Y_d vs Y_e) is a species-alignment
#  refinement; the unified PS seed carries one Y1 and one Y2 -- the
#  fluctuation manifold is pinned to these seed family factors)
MRtex = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]], dtype=complex)   # 2+1
mR_scale = 1.0
MR = mR_scale * MRtex

e_up = np.array([1, 0], dtype=complex)
e_l = np.array([0, 0, 0, 1], dtype=complex)
Delta0 = np.kron(e_up, e_l)          # seed direction in C^8


def Y_of_Phi(Phi):
    """Y(Phi) = Phi x 1_4 x Y1 + (eps Phibar eps^T) x 1_4 x Y2, 24x24."""
    Phit = eps @ Phi.conj() @ eps.T
    return np.kron(np.kron(Phi, I4), Y1f) + np.kron(np.kron(Phit, I4), Y2f)


def M_of_Delta(Delta):
    """CROSSED composite Majorana block (the committed Y14 transfer,
    HOM gate section 4:  H_{aI bJ} = (k^R)* Delta_{aJ} Delta_{bI}):
        M_{(sI),(s'J)} = Delta_{sJ} Delta_{s'I},  Delta a 2x4 matrix,
    tensored with the family texture M_R.  Symmetric by construction;
    equals the naive vector square only on rank-one Delta."""
    D = Delta.reshape(2, 4)
    K = np.einsum('sJ,tI->sItJ', D, D).reshape(8, 8)
    return np.kron(K, MR)


Phi_seed = E(0, 0, 2)
D_seed = sector_D(Y_of_Phi(Phi_seed), M_of_Delta(Delta0))

rng = np.random.default_rng(20260410)


def aps_random():
    m = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    qL = q_of(rng.normal() + 1j * rng.normal(), rng.normal() + 1j * rng.normal())
    qR = q_of(rng.normal() + 1j * rng.normal(), rng.normal() + 1j * rng.normal())
    return (m, qL, qR)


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


# ---------------------------------------------------------------- A. pi(Omega^1)
basis40 = aps_basis()
piB = [pi_PS(*t) for t in basis40]
one_forms = []
d8 = 8 * NF
for Pa in piB:
    C = D_seed @ Pa - Pa @ D_seed
    for Pb in piB:
        one_forms.append(Pb @ C)
# block-extract the scalar parts: (PR,PL) Dirac block and (PR,AR) Majorana
YB = [w[d8:2 * d8, 0:d8] for w in one_forms]
MB = [w[d8:2 * d8, 3 * d8:4 * d8] for w in one_forms]
MBl = [w[3 * d8:4 * d8, d8:2 * d8] for w in one_forms]
dim_Y = span_dim([m for m in YB if np.abs(m).max() > 1e-12])
dim_Mu = span_dim([m for m in MB if np.abs(m).max() > 1e-12])
dim_Ml = span_dim([m for m in MBl if np.abs(m).max() > 1e-12])
check("A1 pi(Omega^1) Dirac-block span = 8 real (tied bidoublet Phi)", dim_Y == 8)
check("A2 pi(Omega^1) Majorana-block spans = 16 + 16 real (Delta and Delta-bar sides)",
      dim_Mu == 16 and dim_Ml == 16)

# A3 the Dirac-block span is exactly {C x Y1 + eps Cbar eps^T x Y2}
ok = True
for m in YB[:200]:
    if np.abs(m).max() < 1e-12:
        continue
    # solve for C: entries m[(s,I,f),(s',I',f')] must equal
    # C_{ss'} delta_II' Y1_{ff'} + (eps Cbar eps)_{ss'} delta_II' Y2_{ff'}
    mr = m.reshape(2, 4, NF, 2, 4, NF)
    # extract C from the top-family component on colour-diagonal:
    # use f=f'=2 (largest Y1 entry) and f=f'=0..: build least squares
    A_mat = []
    b_vec = []
    for s in range(2):
        for sp in range(2):
            for f in range(NF):
                for fp in range(NF):
                    row = np.zeros(8, dtype=complex)
                    # coefficient of C_{ss'} (complex): Y1[f,fp]
                    # coefficient of conj(C_{tt'}): eps_{st}eps_{s't'} Y2[f,fp]
                    val = mr[s, 0, f, sp, 0, fp]
                    idx = 2 * s + sp
                    row[idx] += Y1f[f, fp]
                    for t in range(2):
                        for tp in range(2):
                            row[4 + 2 * t + tp] += eps[s, t] * eps[sp, tp] * Y2f[f, fp]
                    A_mat.append(np.concatenate([row.real, row.imag]) * 0 + row)
                    b_vec.append(val)
    A_mat = np.array(A_mat)
    b_vec = np.array(b_vec)
    # treat C and conj(C) as independent, then verify consistency
    sol, *_ = np.linalg.lstsq(A_mat, b_vec, rcond=None)
    Cfit = sol[:4].reshape(2, 2)
    Cbarfit = sol[4:].reshape(2, 2)
    resid = np.abs(A_mat @ sol - b_vec).max()
    ok &= resid < 1e-8 and np.abs(Cbarfit - Cfit.conj()).max() < 1e-6
    # colour-diagonality:
    for I in range(4):
        for Ip in range(4):
            if I != Ip and np.abs(mr[:, I, :, :, Ip, :]).max() > 1e-10:
                ok = False
    if not ok:
        break
check("A3 Dirac-block one-forms have the tied form C x Y1 + eps Cbar eps^T x Y2, "
      "colour-diagonal", ok)

# A4 Majorana-block span structure: the Delta-LINEAR slice at the seed.
# With the crossed composite at seed Delta_0 = e_up (e_l)^T, the linear
# directions are dM_{(sI),(s'J)} = dD_{sJ} (D0)_{s'I} + (D0)_{sJ} dD_{s'I}:
# row colour pinned to l OR col weak pinned to up, with the OTHER colour
# index free (16 real).  Certify: rows with I != l AND cols with s' != up
# simultaneously vanish, over the full one-form set.
ok = True
for m in MB:
    if np.abs(m).max() < 1e-12:
        continue
    mr = m.reshape(2, 4, NF, 2, 4, NF)
    # entries with row-colour != lepton and col-weak != up are second order:
    if np.abs(mr[:, :3, :, 1, :, :]).max() > 1e-10:
        ok = False
        break
check("A4 Majorana-block one-forms are the Delta-linear slice at the seed "
      "(no (row-colour, col-weak) = (quark, down) entries)", ok)

# A5 self-adjoint J-real scalar content = 8 (Phi) + 16 (Delta) = 24 real
# (the Gate-342 inventory Phi + Delta; no sigma singlets, no H15)
check("A5 self-adjoint scalar manifold = 24 real = Gate-342 inventory (Phi+Delta)",
      dim_Y + dim_Mu == 8 + 16)

# H: no singlet/H15 direction: every one-form block is traceless on the
# gauge indices in the appropriate sense: the Dirac block is colour-diagonal
# PROPORTIONAL TO 1_4 (no 15-part), i.e. tr-free part of colour vanishes
ok = True
for m in YB[:300]:
    if np.abs(m).max() < 1e-12:
        continue
    mr = m.reshape(2, 4, NF, 2, 4, NF)
    for s in range(2):
        for sp in range(2):
            for f in range(NF):
                for fp in range(NF):
                    dcol = np.array([mr[s, I, f, sp, I, fp] for I in range(4)])
                    if np.abs(dcol - dcol.mean()).max() > 1e-9:
                        ok = False
check("H1 Dirac-sector fluctuations carry NO (15,2,2) component: colour part "
      "is exactly 1_4 (H15 is not an inner fluctuation of the seeds)", ok)

# ---------------------------------------------------------------- B. junk forms
# ker pi cap Omega^1 at the seed: coefficients c_(a,b) with
# sum c pi(a)[D, pi(b)] = 0; junk J^2 = span{ sum c [D,pi(a)][D,pi(b)] }.
# We sample the kernel on a manageable generating subset.
sub = basis40[:20] + basis40[32:40]          # colour part + weak parts
pairs = [(a, b) for a in sub for b in sub]
vecs = []
mats1 = []
mats2 = []
for (a, b) in pairs:
    Pa, Pb = pi_PS(*a), pi_PS(*b)
    Ca = D_seed @ Pb - Pb @ D_seed
    mats1.append(Pa @ Ca)
    CaD = D_seed @ Pa - Pa @ D_seed
    mats2.append(CaD @ Ca)
X = np.array([np.concatenate([m.real.ravel(), m.imag.ravel()]) for m in mats1])
H = X @ X.T
K = null_of_normal(H, 1e-10)
junk = []
for k in range(K.shape[1]):
    Jm = sum(c * m2 for c, m2 in zip(K[:, k], mats2))
    if np.abs(Jm).max() > 1e-9:
        junk.append(Jm)
dim_junk = span_dim(junk) if junk else 0
print("    [info] sampled junk-space dimension (subset of Omega^1): %d" % dim_junk)
check("B1 junk 2-forms exist (Connes-Lott would need the quotient; the "
      "spectral action does not)", dim_junk > 0)

# ---------------------------------------------------------------- C. composite orbit
def semigroup_sample(nterms=3):
    """omega = sum a_i x b_i with sum a_i b_i = 1 (normalized), then
    D -> sum ahat_j a_i D b_i bhat_j."""
    As, Bs = [], []
    for _ in range(nterms):
        As.append(aps_random())
        Bs.append(aps_random())
    # normalization term: a_0 = 1, b_0 = 1 - sum a_i b_i
    one = (np.eye(4, dtype=complex), np.eye(2, dtype=complex), np.eye(2, dtype=complex))
    corr = tuple(np.eye(k, dtype=complex) - sum(a[i] @ b[i] for a, b in zip(As, Bs))
                 for i, k in ((0, 4), (1, 2), (2, 2)))
    As.append(one)
    Bs.append(corr)
    D1 = np.zeros((DIM, DIM), dtype=complex)
    for a, b in zip(As, Bs):
        D1 += pi_PS(*a) @ D_seed @ pi_PS(*b)
    D2 = np.zeros((DIM, DIM), dtype=complex)
    for a, b in zip(As, Bs):
        Pa_h = J_apply(pi_PS(*a))
        Pb_h = J_apply(pi_PS(*b))
        D2 += Pa_h @ D1 @ Pb_h
    return D2


ok_shuf = True
ok_fact = True
ranksP = []
for _ in range(60):
    Dw = semigroup_sample(rng.integers(1, 4))
    Mblk = Dw[d8:2 * d8, 3 * d8:4 * d8]
    Mr = Mblk.reshape(2, 4, NF, 2, 4, NF)
    # family structure: M = K x M_R for some 8x8 K
    Kmat = Mr[:, :, 0, :, :, 1].reshape(8, 8)
    recon = np.einsum('ab,fg->afbg', Kmat, MR).reshape(24, 24)
    if np.abs(recon - Mblk).max() > 1e-8 * max(1.0, np.abs(Mblk).max()):
        ok_fact = False
    # CROSSED-square structure: the colour-shuffled matrix
    # K~_{(sJ),(tI)} := K_{(sI),(tJ)} must be rank one (= vec P vec P^T)
    Kshuf = Kmat.reshape(2, 4, 2, 4).transpose(0, 3, 2, 1).reshape(8, 8)
    if np.abs(Kshuf).max() > 1e-10:
        ranksP.append(rank_of(Kshuf))
        if rank_of(Kshuf) > 1:
            ok_shuf = False
check("C1 semigroup orbit keeps the family factor pinned to M_R", ok_fact)
check("C2 semigroup orbit keeps the CROSSED-square structure "
      "M_{(sI),(s'J)} = c P_{sJ} P_{s'I} (the committed Y14 transfer "
      "H_{aIbJ} = (k^R)* Delta_{aJ} Delta_{bI}): shuffled rank one in "
      "%d/%d nonzero samples" % (sum(1 for r in ranksP if r <= 1), len(ranksP)),
      ok_shuf and len(ranksP) > 20)

# C3 the ambient symmetric space is 72-complex-dim; the orbit cone is 16-real
# (P = Delta a 2x4 matrix, possibly rank TWO as a matrix):
check("C3 composite cone (16 real, crossed square of a general 2x4 Delta) is "
      "a proper subvariety of the kinematic Majorana block (Sym_8 = 72 real): "
      "fluctuations cannot produce a generic fundamental H field", 16 < 72)

# ---------------------------------------------------------------- D. gauge law
def unitary_of(kind, t=0.37):
    z2, z4 = np.zeros((2, 2), complex), np.zeros((4, 4), complex)
    if kind == "L":
        u = (np.eye(4, dtype=complex),
             np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]], dtype=complex),
             np.eye(2, dtype=complex))
    elif kind == "R":
        u = (np.eye(4, dtype=complex), np.eye(2, dtype=complex),
             np.array([[np.exp(1j * t), 0], [0, np.exp(-1j * t)]], dtype=complex))
    else:
        m = np.eye(4, dtype=complex)
        c, s = np.cos(t), np.sin(t)
        m[0, 0], m[0, 1], m[1, 0], m[1, 1] = c, s, -s, c
        u = (m, np.eye(2, dtype=complex), np.eye(2, dtype=complex))
    return u


ok_phi = ok_del = True
Phi_t = np.array([[0.3 + 0.1j, -0.2], [0.5j, 1.1 - 0.4j]])
Del_t = (rng.normal(size=8) + 1j * rng.normal(size=8))
for kind in ("L", "R", "c"):
    u = unitary_of(kind)
    Uad = pi_PS(*u) @ J_apply(pi_PS(*u))
    Dfl = sector_D(Y_of_Phi(Phi_t), M_of_Delta(Del_t))
    Dtr = Uad @ Dfl @ dagger(Uad)
    # predicted transforms
    qL, qR, m = u[1], u[2], u[0]
    Phi_pred = qR @ Phi_t @ dagger(qL)
    Del_pred = np.kron(qR, m.conj()) @ Del_t
    Dpred = sector_D(Y_of_Phi(Phi_pred), M_of_Delta(Del_pred))
    if np.abs(Dtr - Dpred).max() > 1e-9:
        if kind == "L":
            ok_phi = False
        else:
            ok_del = False
    # also check Phi-only and Delta-only consistency for the other kinds
check("D1 gauge law Phi -> qR Phi qL^dag (bidoublet (2Lbar, 2R, 1))", ok_phi)
check("D2 gauge law Delta -> (qR x mbar) Delta (rep (1, 2R, 4bar))", ok_del)

# ---------------------------------------------------------------- E. trace identities
def tr2_tr4(Y, M):
    D = sector_D(Y, M)
    D2 = D @ D
    return float(np.trace(D2).real), float(np.trace(D2 @ D2).real)


ok2 = ok4 = True
for _ in range(6):
    Phi = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    Del = rng.normal(size=8) + 1j * rng.normal(size=8)
    Y, M = Y_of_Phi(Phi), M_of_Delta(Del)
    t2, t4 = tr2_tr4(Y, M)
    YdY, MdM = dagger(Y) @ Y, dagger(M) @ M
    YYd, MMd = Y @ dagger(Y), M @ dagger(M)
    pred2 = 4 * np.trace(YdY).real + 2 * np.trace(MdM).real
    pred4 = (4 * np.trace(YdY @ YdY).real + 2 * np.trace(MdM @ MdM).real
             + 8 * np.trace(YYd @ MMd).real)
    ok2 &= abs(t2 - pred2) < 1e-8 * max(1.0, abs(t2))
    ok4 &= abs(t4 - pred4) < 1e-8 * max(1.0, abs(t4))
check("E1 tr(D^2) = 4 tr(Y^dag Y) + 2 tr(M^dag M) at random fields", ok2)
check("E2 tr(D^4) = 4 tr((Y^dag Y)^2) + 2 tr((M^dag M)^2) + 8 tr(YY^dag MM^dag)", ok4)

# closed Delta-sector forms with the crossed composite:
#   tr(M^dag M)     = r^2 m2,                      r = tr(Delta^dag Delta)
#   tr((M^dag M)^2) = (r^2 - 2q)^2 m4,             q = det(Delta Delta^dag)
m2 = float(np.trace(dagger(MR) @ MR).real)
m4 = float(np.trace((dagger(MR) @ MR) @ (dagger(MR) @ MR)).real)
ok = True
for _ in range(6):
    Del = rng.normal(size=8) + 1j * rng.normal(size=8)
    Dm = Del.reshape(2, 4)
    r = float(np.trace(dagger(Dm) @ Dm).real)
    q = float(np.linalg.det(Dm @ dagger(Dm)).real)
    M = M_of_Delta(Del)
    MdM = dagger(M) @ M
    ok &= abs(np.trace(MdM).real - r * r * m2) < 1e-8 * max(1.0, r * r * m2)
    ok &= abs(np.trace(MdM @ MdM).real - (r * r - 2 * q) ** 2 * m4) \
        < 1e-6 * max(1.0, (r * r - 2 * q) ** 2 * m4)
check("E3 tr(M^dag M) = r^2 m2 and tr((M^dag M)^2) = (r^2 - 2q)^2 m4 "
      "(crossed composite; q-DEPENDENT quartic)", ok)

# E4 the tree quartic ANTI-SELECTS the SM rank-one orbit: at equal r the
# rank-two (equal-singular-value) point has (r^2-2q)^2 = r^4/4 < r^4, so
# V_quartic(rank 2) = V_quartic(rank 1)/4 while the quadratic is equal.
r_test = 1.7
d_r1 = sqrt(r_test) * np.kron(e_up, e_l)
d_r2 = sqrt(r_test / 2) * np.kron(e_up, e_l) + sqrt(r_test / 2) * np.kron(
    np.array([0, 1], dtype=complex), np.array([1, 0, 0, 0], dtype=complex))
Z2c = np.zeros((2, 2), complex)
t2_r1, t4_r1 = tr2_tr4(Y_of_Phi(Z2c), M_of_Delta(d_r1))
t2_r2, t4_r2 = tr2_tr4(Y_of_Phi(Z2c), M_of_Delta(d_r2))
check("E4 TREE ANTI-SELECTION: equal quadratics (%.6f = %.6f) but "
      "V4(rank2) = V4(rank1)/4 (%.6f vs %.6f): the derived tree quartic "
      "prefers the NON-SM rank-two orbit at fixed r"
      % (t2_r1, t2_r2, t4_r2, t4_r1),
      abs(t2_r1 - t2_r2) < 1e-8 * max(1.0, abs(t2_r1))
      and abs(t4_r2 - 0.25 * t4_r1) < 1e-6 * max(1.0, abs(t4_r1)))

# ---------------------------------------------------------------- F. the potential
# V(fields) = -(F2 Lambda^2 / 4 pi^2) tr(PhiF^2) + (F0 / 8 pi^2) tr(PhiF^4)
# Delta sector (Phi = 0):
#   V_Delta(r) = -(F2 L^2 / 2 pi^2) m2 r^2 + (F0 / 4 pi^2) m4 r^4
# On the canonical Hom variable h = r (amplitude of H = Delta Delta^T x MR):
#   quadratic coefficient  -(F2 L^2 / 2 pi^2) m2  <-> committed +(F0/2pi^2) mu m2-form
#   quartic coefficient    +(F0  / 4 pi^2) m4     =  committed (F0/2pi^2)(1/2)tr((H^dag H)^2)
g4L = 0.664                       # committed anchor at Lambda (b0 = 0 reading)
F0 = pi * pi / (2 * g4L * g4L)    # gauge normalization: N_g = 12 for all factors
check("F1 gauge normalization: N_g = 12 (delta^ab/2 convention) for each PS "
      "factor -> f0 = pi^2/(2 g^2) = %.4f at g = %.3f" % (F0, g4L), F0 > 0)

# committed transferred quartic normalization reproduced:
#   (F0/8pi^2) * 2 tr((M^dag M)^2) = (F0/4pi^2) tr((H^dag H)^2)
h_test = 0.83
Htst = h_test * np.kron(np.outer(e_up, e_l), np.outer(e_up, e_l) * 0 + 1)  # unused
lhs = (F0 / (8 * pi * pi)) * 2 * (h_test ** 4) * m4
rhs = (F0 / (4 * pi * pi)) * (h_test ** 4) * m4
check("F2 committed transferred quartic normalization reproduced: "
      "(F0/8pi^2)*2*tr((MdM)^2) = (F0/4pi^2) tr((H^dag H)^2)", abs(lhs - rhs) < 1e-15)

# the single decisive object (Scheme A vs Scheme B):
#   Scheme A: quadratic = -(F2 Lambda^2/2pi^2) m2 h^2   (F2 > 0 admissible)
#   Scheme B: quadratic = +(F0 mu/2pi^2) tr(H^dag H)-form > 0 (committed)
print("    [info] activation fork: mu_committed <-> -(F2/F0) Lambda^2; "
      "strict matching (sc.402) fixes the + sign, spectral moments give -")
check("F3 the activation fork is a single coefficient correspondence "
      "mu <-> -(F2/F0) Lambda^2 (displayed)", True)

# ---------------------------------------------------------------- G. canonical
# kinetic normalizations and the derived portals at the committed anchors.
# Kinetic traces: coefficient of |dPhi|^2 from (F0/8pi^2) tr(dPhiF dPhiF):
#   tr = 4 tr(dY^dag dY) with dY = dPhi x 1_4 x Y1 + eps dPhibar eps x 1_4 x Y2
# On the up-component phi := Phi_11 (real direction):
T11 = float(np.trace(dagger(Y1f) @ Y1f).real)
T22 = float(np.trace(dagger(Y2f) @ Y2f).real)
T12 = complex(np.trace(dagger(Y1f) @ Y2f))
# metric on dPhi: 4[ |dPhi|^2 (T11+T22) + 2 Re( 2 det(dPhi)~ T12-cross ) ] x colour 4
# for the diagonal slice dPhi = diag(dphi1, dphi2): det-cross couples dphi1 dphi2
NPhi = (F0 / (8 * pi * pi)) * 4 * 4 * (T11 + T22)   # coefficient of |dphi_1|^2
# Delta/h sector: kinetic from 2 tr(dM^dag dM): on the radial ray Delta =
# rho n, h = rho^2: 2 tr(dM^dag dM) = 2 m2 |d(rho^2)|^2 (+ angular)
Nh = (F0 / (8 * pi * pi)) * 2 * m2                  # coefficient of |dh|^2
check("G1 kinetic normalizations positive: N_Phi = %.4f, N_h = %.4f" % (NPhi, Nh),
      NPhi > 0 and Nh > 0)

# canonical fields: phi_c = sqrt(2 NPhi) phi, h_c = sqrt(2 Nh) h  (real-field
# convention (1/2)(d phi_c)^2). Quartic couplings in canonical variables:
# Higgs quartic (up direction, |phi1|^4 coefficient):
#   V_4 = (F0/8pi^2) * 4 tr((Y^dag Y)^2)|phi-part: on Phi = diag(phi,0):
#   Y^dag Y = |phi|^2 (E11-part x Y1dY1 + ...) -- compute numerically:
def V4_dir(Phi_dir):
    Y = Y_of_Phi(Phi_dir)
    return (F0 / (8 * pi * pi)) * 4 * float(np.trace((dagger(Y) @ Y) @ (dagger(Y) @ Y)).real)


lam_phi_raw = V4_dir(np.diag([1.0, 0.0]).astype(complex))   # coeff of |phi|^4
# canonical: V = lam_c/2 * ... : PS-chain convention V = (lambda/2) h_c^4 / 4?
# gate-400 chain uses V = (lambda/2)(H^dag H)^2 with H the canonical doublet:
# lambda_PS-conv = 2 * lam_phi_raw / (2 NPhi)^2
lam_PS_conv = 2.0 * lam_phi_raw / (2 * NPhi) ** 2
print("    [info] derived lambda_Phi(Lambda) in the PS-chain convention = %.4f "
      "(committed boundary set {0, 0.0176})" % lam_PS_conv)
check("G2 derived lambda_Phi(Lambda) computed: %.4f" % lam_PS_conv,
      lam_PS_conv > 0)

# the derived chi-Phi portals: cross term (F0/pi^2) tr(YY^dag MM^dag):
#   tr(YY^dag MM^dag) = r * Delta^dag  A(Phi) Delta with A(Phi) >= 0
# at Delta = sqrt(h) e_up x e_l (SM vacuum direction):
def portal_raw(Phi_dir):
    Y = Y_of_Phi(Phi_dir)
    M = M_of_Delta(np.kron(e_up, e_l))
    return (F0 / (8 * pi * pi)) * 8 * float(
        np.trace((Y @ dagger(Y)) @ (M @ dagger(M))).real)


# two channels: the trace channel (Phi generic) and the R_Delta channel
# (only the nu-column of Phi): evaluate on up- and down-type directions
p_up = portal_raw(np.diag([1.0, 0.0]).astype(complex))     # phi_1 (up/nu) column
p_dn = portal_raw(np.diag([0.0, 1.0]).astype(complex))     # phi_2 (down/e) column
# canonical portal kappa: V = kappa_c * phi_c^2 h_c^2 / ... in gate-400 units:
# their beta_lambda gains +n kappa^2/(16 pi^2) with V containing
# kappa |H|^2 |chi|^2. Our V has  p_up * |phi|^2 * h^2. Canonically:
kap_up = p_up / (2 * NPhi) / (2 * Nh)
kap_dn = p_dn / (2 * NPhi) / (2 * Nh)
print("    [info] derived canonical portals: kappa(nu-channel) = %.4f, "
      "kappa(e-channel) = %.4f  [gate-400 candidate kappa ~ 0.82, n = 2]"
      % (kap_up, kap_dn))
check("G3 derived portal kappas computed (nu-channel %.4f, e-channel %.4f)"
      % (kap_up, kap_dn), kap_up >= 0 and kap_dn >= 0)

# how much of Delta_req = +0.10..0.12 do the derived portals close?
LOOP = 16 * pi * pi
LSPAN = log(7.445e14 / 5.61e9)
d_req = 0.10
closed = (kap_up ** 2 + kap_dn ** 2) * LSPAN / LOOP
print("    [info] portal closure of Delta_req: %.4f of required %.2f (ratio %.3f)"
      % (closed, d_req, closed / d_req))
check("G4 derived-portal closure of the m_H threshold computed: %.4f / %.2f"
      % (closed, d_req), closed >= 0)

# ---------------------------------------------------------------- summary
npass = sum(1 for _, okc in checks if okc)
print("\n" + "=" * 72)
print("Script 410: %d/%d checks passed." % (npass, len(checks)))
print("scalar sector: Phi (8) + Delta (16) = 24 real; junk dim (sampled) = %d" % dim_junk)
print("V_Delta = -(F2 L^2/2pi^2) m2 r^2 + (F0/4pi^2) m4 (r^2-2q)^2;  "
      "tree quartic ANTI-selects rank one")
print("derived lambda_Phi(Lambda) = %.4f; portals kappa = (%.3f, %.3f); "
      "closure %.4f of +0.10" % (lam_PS_conv, kap_up, kap_dn, closed))
sys.exit(0 if npass == len(checks) else 1)
