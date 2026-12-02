# ref_fact2.py - Referee of Scoping EMJ. Fact 2: every D5-class J fixes n = J g^ (oriented spatial axis) and
# sigma = J ell^ (unit traceless spatial shear); stabiliser in SO(3)_u; the SO(2)_n-invariant points; A5 consistency.
import numpy as np
from ref_common import *

rng = np.random.default_rng(15112026)
np.set_printoptions(precision=4, suppress=True, linewidth=140)
GH = np.eye(10)[:, 9]          # g^ = f10
LH = np.eye(10)[:, 5]          # ell^ = f6
ROTf = [to_f(rho(X)) for X in ROT]
chk("SO(3)_u preserves V+ and V- (block-diagonal in f-coords)",
    max(np.linalg.norm(R[:6, 6:]) + np.linalg.norm(R[6:, :6]) for R in ROTf) < 1e-12)
chk("SO(3)_u fixes g^ and ell^", max(np.linalg.norm(R @ GH) + np.linalg.norm(R @ LH) for R in ROTf) < 1e-12)


def n_of(J):
    v = J @ GH
    return v, v[6:9]


def sig_of(J):
    v = J @ LH
    return v, sum(c * M[1:, 1:] for c, M in zip(v[:5], SHEAR_MATS))


def D_of(O):
    Lam = np.eye(4); Lam[1:, 1:] = O
    Mx = np.array([m2x(Lam @ S @ Lam.T) for S in SB]).T
    return FI @ Mx @ F


reps = {"(C6,C4)=(-,+)": JREF, "(+,+)": -JREF, "(-,-)": REFL4 @ JREF @ REFL4, "(+,-)": -REFL4 @ JREF @ REFL4}
print("=" * 100)
print("2a-b. n(J) = J g^ is a unit shift, sigma(J) = J ell^ a unit traceless spatial tensor; both SO(3)_u-covariant")
print("=" * 100)
dev_n = dev_s = norm_n = norm_s = cov = 0.0
for name, J0 in reps.items():
    for _ in range(250):
        K = rand_K(rng); J = K @ J0 @ K.T
        vn, n = n_of(J); vs, s = sig_of(J)
        dev_n = max(dev_n, np.linalg.norm(vn[[0, 1, 2, 3, 4, 5, 9]]))
        dev_s = max(dev_s, np.linalg.norm(vs[5:]), abs(np.trace(s)))
        norm_n = max(norm_n, abs(vn @ EPS @ vn + 1)); norm_s = max(norm_s, abs(vs @ EPS @ vs - 1))
        A = rng.normal(size=(3, 3)); O, _ = np.linalg.qr(A); O = O * np.sign(np.linalg.det(O))
        D = D_of(O); Jr = D @ J @ np.linalg.inv(D)
        _, n2 = n_of(Jr); _, s2 = sig_of(Jr)
        cov = max(cov, np.linalg.norm(n2 - O @ n), np.linalg.norm(s2 - O @ s @ O.T))
chk("J g^ has no V+ or conformal component (pure shift)", dev_n < 1e-12, f"max dev {dev_n:.1e}")
chk("J ell^ has no V- or ell component and is traceless spatial", dev_s < 1e-12, f"max dev {dev_s:.1e}")
chk("G(Jg^,Jg^) = -1 and G(Jell^,Jell^) = +1 (unit)", max(norm_n, norm_s) < 1e-12)
chk("covariance n -> O n, sigma -> O sigma O^T under random rotations", cov < 1e-12, f"max dev {cov:.1e}")

print("\n" + "=" * 100)
print("2c. J4 <-> n is a bijection in each orientation class (quaternion form: J4 = L_n or R_n)")
print("=" * 100)
# V- = span(f7,f8,f9,f10) with -G positive: f10 <-> 1, f7,f8,f9 <-> i, j, k.
def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return np.array([a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2,
                     a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2])


def as_q(v4):     # f-coords (f7,f8,f9,f10) -> quaternion (1,i,j,k)
    return np.array([v4[3], v4[0], v4[1], v4[2]])


def from_q(q):
    return np.array([q[1], q[2], q[3], q[0]])


def LR_mats(n):
    q = np.array([0.0, *n])
    L = np.array([from_q(qmul(q, as_q(e))) for e in np.eye(4)]).T
    R = np.array([from_q(qmul(as_q(e), q)) for e in np.eye(4)]).T
    return L, R


okb = True; cls_map = {}
for name, J0 in reps.items():
    hits = set()
    for _ in range(100):
        K = rand_K(rng); J = K @ J0 @ K.T
        _, n = n_of(J); L, R = LR_mats(n); J4 = J[6:, 6:]
        dL, dR = np.linalg.norm(J4 - L), np.linalg.norm(J4 - R)
        hits.add("L_n" if dL < 1e-10 else ("R_n" if dR < 1e-10 else "neither"))
    cls_map[name] = hits
    okb &= len(hits) == 1 and "neither" not in hits
print("  J4 = (left / right quaternion multiplication by n) per class:", cls_map)
chk("J4 is L_n for one C4 value and R_n for the other: J4 <-> n bijective per class", okb)

print("\n" + "=" * 100)
print("2d. Stabiliser of J in so(3)_u")
print("=" * 100)


def stab_dim(J, gens):
    M = np.array([(G @ J - J @ G).ravel() for G in gens]).T
    return len(gens) - rank(M)


dims = [stab_dim(rand_K(rng) @ JREF @ rand_K(rng).T, ROTf) for _ in range(1)]
dims = []
for _ in range(200):
    K = rand_K(rng); dims.append(stab_dim(K @ JREF @ K.T, ROTf))
print(f"  dim stab_so(3)(J) over 200 random D5-class J: {sorted(set(dims))};  JREF itself: {stab_dim(JREF, ROTf)}")

print("\n" + "=" * 100)
print("2e. All R-commuting orthogonal J commuting with SO(2)_z (rotations about the z axis)")
print("=" * 100)
Rz = ROTf[2]
# isotypic blocks of SO(2)_z on V+ and V-: eigen-decomposition of Rz^2
cands = []
w, Vv = np.linalg.eigh(-(Rz @ Rz))
blocks = {}
for val in sorted(set(np.round(w, 6))):
    cols = Vv[:, np.abs(w - val) < 1e-6]
    for side, sl in (("+", slice(0, 6)), ("-", slice(6, 10))):
        sub = cols[:, np.linalg.norm(cols[sl, :], axis=0) > 0.5]
        if sub.shape[1]:
            # orthonormalise inside the side
            q, _ = np.linalg.qr(sub)
            blocks[(side, val)] = q
print("  isotypic blocks (side, charge^2): dims", {k: v.shape[1] for k, v in blocks.items()})
import itertools
blist = list(blocks.items())
choices = []
for (key, Q) in blist:
    if Q.shape[1] != 2:
        raise SystemExit("unexpected block dimension")
    a, b = Q[:, 0], Q[:, 1]
    Jb = np.outer(b, a) - np.outer(a, b)   # a -> b, b -> -a
    choices.append([Jb, -Jb])
found = []
for signs in itertools.product([0, 1], repeat=len(choices)):
    J = sum(choices[k][signs[k]] for k in range(len(choices)))
    # J is orthogonal for the definite blocks; check everything
    if not (np.linalg.norm(J @ J + np.eye(10)) < 1e-10 and is_orth(J) and np.linalg.norm(J @ EPS - EPS @ J) < 1e-10
            and np.linalg.norm(J @ Rz - Rz @ J) < 1e-10):
        continue
    s = pure_spinor(plus_i_space(J))[:, 0]
    _, n = n_of(J); _, sg = sig_of(J)
    found.append((classes(s), tuple(np.round(n, 6)), np.round(sg[2, 2] / np.sqrt(sg[0, 0] ** 2 + sg[2, 2] ** 2 + 1e-30), 3),
                  stab_dim(J, ROTf)))
print(f"  number of SO(2)_z-invariant R-commuting orthogonal J: {len(found)}")
from collections import Counter
print("  per class:", dict(Counter(f[0] for f in found)))
print("  per (class, n):", dict(Counter((f[0][1:], f[1]) for f in found)))
print("  stabiliser dims in so(3)_u:", sorted(set(f[3] for f in found)))
sig_ok = True
for f in found:
    pass
print("  [A] blocks: V+ = 0 (ell, sigma_z) + 1 + 2 (charges), V- = 0 (g, z-shift) + 1; each 2-dim block has 2 invariant")
print("      complex structures, so 2^5 = 32 in all, 8 per class; with n oriented (J g^ = +z) 4 per class.")

print("\n" + "=" * 100)
print("2f. A5 consistency: SO(3)_u on C^4 (V+ part) and on C^2 (V- part) of each PS block")
print("=" * 100)
Splus = [spin(np.block([[R[:6, :6], np.zeros((6, 4))], [np.zeros((4, 6)), np.zeros((4, 4))]])) for R in ROTf]
Sminus = [spin(np.block([[np.zeros((6, 6)), np.zeros((6, 4))], [np.zeros((4, 6)), R[6:, 6:]]])) for R in ROTf]
for chi in (1, -1):
    for c4 in (1, -1):
        P = np.linalg.eigh(CHI)[1][:, np.abs(np.linalg.eigh(CHI)[0] - chi) < 1e-6]
        c4m = P.conj().T @ C4 @ P; wv, Vc = np.linalg.eigh((c4m + c4m.conj().T) / 2)
        PB = P @ Vc[:, np.abs(wv - c4) < 1e-6]
        cp = -sum(PB.conj().T @ S @ S @ PB for S in Splus); cm = -sum(PB.conj().T @ S @ S @ PB for S in Sminus)
        ct = -sum(PB.conj().T @ (Sp + Sm) @ (Sp + Sm) @ PB for Sp, Sm in zip(Splus, Sminus))
        jj = lambda C: sorted(set(np.round((-1 + np.sqrt(1 + 4 * np.real(np.linalg.eigvals(C)))) / 2, 4)))
        print(f"  CHI={chi:+d}, C4={c4:+d}: spin on C^4 factor {jj(cp)}, on C^2 factor {jj(cm)}, total {jj(ct)}")

print("\n" + "=" * 100)
print("2g. SO(2)_z weights of the colour line for the SO(2)_z-invariant J's (V+ part of the spin lift)")
print("=" * 100)
Sz_plus = Splus[2]
ws = Counter()
for signs in itertools.product([0, 1], repeat=len(choices)):
    J = sum(choices[k][signs[k]] for k in range(len(choices)))
    if not (np.linalg.norm(J @ J + np.eye(10)) < 1e-10 and np.linalg.norm(J @ Rz - Rz @ J) < 1e-10):
        continue
    s = pure_spinor(plus_i_space(J))[:, 0]; s = s / np.linalg.norm(s)
    m6 = np.vdot(s, Sz_plus @ s) / 1j
    _, n = n_of(J)
    ws[(classes(s)[1:], round(float(np.real(m6)), 3), round(float(n[2]), 1))] += 1
print("  (class (C6,C4), m6 of the colour line, n_z):", dict(ws))
