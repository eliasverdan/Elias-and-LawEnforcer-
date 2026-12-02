"""Referee check rc3: the F-term table (K4) by explicit tensor contractions, then K5 (tie test), K6 (best case), the
admitted Delta-bar gap, the (45,1,3) claim, and a k4 = 7 counterfactual.

Method (independent of hg_checks.py's Casimir eigenspaces):
  * colour 10 x 10bar:  Phi_1 = Tr(S S'^dag),  Phi_15 = traceless part of S S'^dag;  P = Phi^+ Phi (Schur: kernel is the
    complement), P_84 = 1 - P_1 - P_15;
  * colour 10 x 10:     Phi_20' = the 2x2-minor map (S,S') -> antisymmetrised S_ik S'_jl in Lambda^2 4 (x) Lambda^2 4;
    P_45 = (1 - swap)/2;  P_35 = (1 + swap)/2 - P_20'; cross-checked against the total-symmetrisation map Sym^4;
  * SU(2)_R 3 x 3bar:   Phi_0 = t'^dag t, Phi_1 = (t'^dag J_k t)_k; P_2 = 1 - P_0 - P_1;
  * SU(2)_R 3 x 3:      Phi_0 = t^T B t' with B the invariant bilinear form (computed as a null space); P_1 = (1 - swap)/2;
    P_2 = (1 + swap)/2 - P_0.
"""
import numpy as np
from itertools import permutations
from scipy.optimize import minimize
from scipy.linalg import null_space
from rc_common import CONF, B10, ten_to_mat, J3, VD, random_unit, stabiliser_dim, GEN, Y30, config, A_r1, A_r4, t_hw, rep10

rng = np.random.default_rng(20261029)
np.set_printoptions(precision=4, suppress=True)
SM = [np.eye(10)[:, k] for k in range(10)]
S10 = [ten_to_mat(c) for c in SM]          # basis matrices of the 10


def pinv_proj(Phi):
    """orthogonal projector onto the row space of Phi (= complement of ker Phi)."""
    return np.linalg.pinv(Phi) @ Phi


# ---------------------------------------------------------------- colour projectors on 10 x 10bar (index k*10 + l)
Phi1 = np.zeros((1, 100), complex)
Phi15 = np.zeros((16, 100), complex)
for k in range(10):
    for l in range(10):
        C = S10[k] @ S10[l].conj().T
        Phi1[0, k * 10 + l] = np.trace(C)
        Phi15[:, k * 10 + l] = (C - np.trace(C) / 4 * np.eye(4)).reshape(16)
P1c = pinv_proj(Phi1)
P15c = pinv_proj(Phi15)
P84c = np.eye(100) - P1c - P15c
for P, d in ((P1c, 1), (P15c, 15), (P84c, 84)):
    assert np.allclose(P @ P, P) and np.allclose(P, P.conj().T) and round(np.trace(P).real) == d

# ---------------------------------------------------------------- colour projectors on 10 x 10 (index k*10 + l)
SWAP10 = np.zeros((100, 100))
for k in range(10):
    for l in range(10):
        SWAP10[k * 10 + l, l * 10 + k] = 1
pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
Phi20 = np.zeros((36, 100), complex)
for k in range(10):
    for l in range(10):
        S, Sp = S10[k], S10[l]
        Q = np.zeros((6, 6), complex)
        for a, (i, j) in enumerate(pairs):
            for b, (kk, ll) in enumerate(pairs):
                Q[a, b] = S[i, kk] * Sp[j, ll] - S[j, kk] * Sp[i, ll] - S[i, ll] * Sp[j, kk] + S[j, ll] * Sp[i, kk]
        Phi20[:, k * 10 + l] = Q.reshape(36)
Psym = (np.eye(100) + SWAP10) / 2
P20c = pinv_proj(Phi20 @ Psym) @ Psym       # 20' lives in Sym^2(10); restrict to it
P45c = (np.eye(100) - SWAP10) / 2
P35c = Psym - P20c
# cross-check 35 with the total symmetrisation map 10 x 10 -> Sym^4(C^4) (as a 4^4 tensor)
Phi35 = np.zeros((256, 100), complex)
perms = list(permutations(range(4)))
for k in range(10):
    for l in range(10):
        T = np.einsum('ij,kl->ijkl', S10[k], S10[l])
        Ts = sum(np.transpose(T, p) for p in perms) / 24
        Phi35[:, k * 10 + l] = Ts.reshape(256)
P35alt = pinv_proj(Phi35)
assert np.allclose(P35alt, P35c), "35 projector mismatch"
for P, d in ((P20c, 20), (P45c, 45), (P35c, 35)):
    assert np.allclose(P @ P, P) and round(np.trace(P).real) == d

# ---------------------------------------------------------------- SU(2)_R projectors
# 3 x 3bar (index m*3 + n), second factor conjugate
Phi0b = np.zeros((1, 9), complex)
Phi1b = np.zeros((3, 9), complex)
for m in range(3):
    for n in range(3):
        t = np.eye(3)[:, m].astype(complex)
        tp = np.eye(3)[:, n].astype(complex)   # the conj-factor basis vector; product = t (x) conj(tp)
        Phi0b[0, m * 3 + n] = np.vdot(tp, t)
        Phi1b[:, m * 3 + n] = [np.vdot(tp, Jk @ t) for Jk in J3]
P0b = pinv_proj(Phi0b); P1b = pinv_proj(Phi1b); P2b = np.eye(9) - P0b - P1b
# 3 x 3: invariant bilinear form B with J^T B + B J = 0
Mb = np.vstack([np.kron(Jk.T, np.eye(3)) + np.kron(np.eye(3), Jk.T) for Jk in J3])  # acts on vec(B) (row-major)
Bv = null_space(Mb)
assert Bv.shape[1] == 1
Bform = Bv[:, 0].reshape(3, 3)
SWAP3 = np.zeros((9, 9))
for m in range(3):
    for n in range(3):
        SWAP3[m * 3 + n, n * 3 + m] = 1
Phi0s = Bform.reshape(1, 9)    # t^T B t' = sum B_mn t_m t'_n
P0s = pinv_proj(Phi0s); P1s = (np.eye(9) - SWAP3) / 2; P2s = (np.eye(9) + SWAP3) / 2 - P0s
for P, d in ((P0b, 1), (P1b, 3), (P2b, 5), (P0s, 1), (P1s, 3), (P2s, 5)):
    assert round(np.trace(P).real) == d and np.allclose(P @ P, P)

COL_DB = {"1": P1c, "15": P15c, "84": P84c}
COL_DD = {"20'": P20c, "35": P35c, "45": P45c}
SU2_DB = {0: P0b, 1: P1b, 2: P2b}
SU2_DD = {0: P0s, 1: P1s, 2: P2s}


def amp2(Pc, Ps, v, w, conj_second):
    """|(Pc x Ps)(v x w)|^2 with v, w in the 30-dim (10 x 3) space; w is conjugated if conj_second."""
    V = v.reshape(10, 3)
    W = (w.conj() if conj_second else w).reshape(10, 3)
    X = np.einsum('km,ln->klmn', V, W).reshape(100, 9)     # rows: colour pair, cols: SU(2) pair
    Y = Pc @ X @ Ps.T
    return float(np.sum(np.abs(Y) ** 2))


def f_dd(R, j, v, w=None):
    return amp2(COL_DD[R], SU2_DD[j], v, v if w is None else w, False)


def f_db(R, j, v, w=None):
    """Delta x Delta-bar with Delta-bar = conj(w) (w defaults to v: the D-flat branch)."""
    return amp2(COL_DB[R], SU2_DB[j], v, v if w is None else w, True)


# completeness sanity: sums over channels reproduce |v|^4
v = random_unit(rng)
assert abs(sum(f_db(R, j, v) for R in COL_DB for j in SU2_DB) - 1) < 1e-12
assert abs(sum(f_dd(R, j, v) for R in COL_DD for j in SU2_DD) - 1) < 1e-12

NOTE_TABLE = {  # the note's Sec. 3.3 table (D5, CB, KB, KB-real, rank-two), plus the run-3 log for the rest
    ("dd", "20'", 0): [0, 0, 0, 0.167, 0], ("dd", "20'", 2): [0, 0, 0.5, 0.333, 0.333],
    ("db", "1", 0): [0.033] * 5, ("db", "1", 1): [0.05, 0, 0.05, 0, 0.05], ("db", "1", 2): [0.017, 0.067, 0.017, 0.067, 0.017],
    ("db", "15", 0): [0.167, 0.167, 0, 0, 0.056], ("db", "15", 1): [0.25, 0, 0, 0, 0.083],
    ("db", "84", 0): [0.133, 0.133, 0.3, 0.3, 0.244],
    ("dd", "45", 1): [0] * 5, ("dd", "35", 0): [0, 0.3333, 0, 0.1667, 0], ("dd", "35", 2): [1, 0.6667, 0.5, 0.3333, 0.6667],
    ("db", "15", 2): [0.0833, 0.3333, 0, 0, 0.0278], ("db", "84", 1): [0.2, 0, 0.45, 0, 0.3667],
    ("db", "84", 2): [0.0667, 0.2667, 0.15, 0.6, 0.1222],
}
names = ["D5", "CB", "KB", "KBr", "R2"]
print("rc3  F-term values |P_R(...)|^2 at |Delta| = 1 by explicit contractions (Delta-bar = conj Delta for the DDbar rows)")
print("     channel           " + "".join(f"{n:>9s}" for n in names + ["CB0"]) + "   max |dev| from note/log")
worst = 0
for (kind, R, j), ref in NOTE_TABLE.items():
    vals = [(f_dd if kind == "dd" else f_db)(R, j, CONF[n]) for n in names + ["CB0"]]
    dev = max(abs(a - b) for a, b in zip(vals[:5], ref))
    worst = max(worst, dev)
    print(f"     {kind} ({R},1,{2*j+1})".ljust(23) + "".join(f"{x:9.4f}" for x in vals) + f"   {dev:.1e}")
print(f"     worst deviation from the note's 3-decimal table: {worst:.1e} (rounding only)")
assert worst < 6e-4

# ---------------------------------------------------------------- (45,1,3) and rank-one preference
print("\nrc3  does (45,1,3) favour the colour half of D5? Its amplitude on factorised Delta = A (x) t, 200 random A, t:")
mx = 0
for _ in range(200):
    A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); A = A + A.T
    t = rng.normal(size=3) + 1j * rng.normal(size=3)
    mx = max(mx, f_dd("45", 1, config(A, t)))
print(f"     max over factorised configurations = {mx:.1e}: it vanishes on EVERY factorised Delta (rank one or four,")
print("     isotropic or real t), so it cannot prefer rank-one colour. Channels that do prefer rank one (at isotropic t):")
for kind, R, j in (("dd", "20'", 2), ("db", "84", 0), ("db", "84", 1), ("db", "84", 2)):
    fn = f_dd if kind == "dd" else f_db
    print(f"       {kind} ({R},1,{2*j+1}): D5 {fn(R, j, CONF['D5']):.4f}  KB {fn(R, j, CONF['KB']):.4f}  "
          f"R2 {fn(R, j, CONF['R2']):.4f}")

# ---------------------------------------------------------------- K5: tie test, at (5;5,5) and with (15,1,5) added
ALLOWED_555 = [("dd", "20'", 0), ("db", "1", 0), ("db", "1", 1), ("db", "1", 2), ("db", "15", 0), ("db", "15", 1)]
ALLOWED_31313 = ALLOWED_555 + [("db", "15", 2)]


def fvec(v, chans, w=None):
    return np.array([(f_dd(R, j, v) if k == "dd" else f_db(R, j, v, w)) for k, R, j in chans])


print("\nrc3  K5 tie test: f(competitor) - f(D5) on the allowed channels")
for label, chans in (("(5;5,5)", ALLOWED_555), ("(3;13,13), adds (15,1,5)", ALLOWED_31313)):
    d5 = fvec(CONF["D5"], chans)
    for n in ("KB", "R2", "CB", "KBr"):
        diff = fvec(CONF[n], chans) - d5
        st = "ties or beats D5 everywhere" if np.all(diff <= 1e-12) else "mixed"
        print(f"     {label:26s} {n:4s} {st:28s} " + " ".join(f"{x:+.4f}" for x in diff))
    assert np.all(fvec(CONF["KB"], chans) - d5 <= 1e-12)

# ---------------------------------------------------------------- the admitted gap: Delta-bar free
# The SM-invariant subspace of (10,1,3) is one-dimensional, so an SM vacuum has Delta = a D5, Delta-bar = b conj(D5).
def colour_su3():
    gens = []
    for i in range(3):
        for j in range(i + 1, 3):
            m = np.zeros((4, 4), complex); m[i, j] = m[j, i] = 1; gens.append(m)
            m = np.zeros((4, 4), complex); m[i, j] = 1j; m[j, i] = -1j; gens.append(m)
    gens.append(np.diag([1, -1, 0, 0]).astype(complex)); gens.append(np.diag([1, 1, -2, 0]).astype(complex))
    return [np.kron(rep10(g), np.eye(3)) for g in gens]


SU3 = colour_su3()
null = null_space(np.vstack([np.hstack([g.real, -g.imag]) for g in SU3 + [Y30]] +
                            [np.hstack([g.imag, g.real]) for g in SU3 + [Y30]]))
print(f"\nrc3  dimension (real) of the SM-invariant subspace of (10,1,3): {null.shape[1]} (= 1 complex dimension)")
assert null.shape[1] == 2


def V_full(v, vb, w_db, w_dd, g4=1.0, gR=1.0, w_ddbar=None):
    """Tree potential with Delta = v and Delta-bar = conj(vb) in the conjugate rep (so vb is a 30-vector in the 10x3
    coordinates): D-terms + sum_R w_R |(Delta Delta-bar)_R|^2 + w_dd |(Delta Delta)_20'|^2 + w_ddbar |(Dbar Dbar)_20'|^2."""
    V = VD(v, g4, gR, vbar=vb.conj())
    for (R, j), w in w_db.items():
        if w:
            V += w * f_db(R, j, v, vb)
    if w_dd:
        V += w_dd * f_dd("20'", 0, v)
    if w_ddbar:
        V += w_ddbar * f_dd("20'", 0, vb)
    return V


print("\nrc3  term-by-term comparison, SM point (a D5, b conj D5) against KB point (a KB, b conj KB), same |a|, |b|:")
viol = 0
for trial in range(300):
    a2 = rng.uniform(0, 1); b2 = 1 - a2
    w_db = {(R, j): rng.uniform(0, 3) * (rng.uniform() < 0.7) for R, j in (("1", 0), ("1", 1), ("1", 2), ("15", 0),
                                                                          ("15", 1), ("15", 2))}
    w_dd = rng.uniform(0, 3); w_ddbar = rng.uniform(0, 3)
    g4, gR = rng.uniform(0.2, 2), rng.uniform(0.2, 2)
    vs = V_full(np.sqrt(a2) * CONF["D5"], np.sqrt(b2) * CONF["D5"], w_db, w_dd, g4, gR, w_ddbar)
    vk = V_full(np.sqrt(a2) * CONF["KB"], np.sqrt(b2) * CONF["KB"], w_db, w_dd, g4, gR, w_ddbar)
    viol += vk > vs + 1e-12
print(f"     300 random (|a|^2, weights incl. (15,1,5) and both 20' couplings, g4, gR): V(KB) > V(SM) in {viol} cases")
print("     -> for ANY non-negative weights the SM vacuum is never strictly below KB: the full minimisation over")
print("        independent Delta-bar (the note's admitted gap) can only lower the competitors further. Gap is not needed.")
assert viol == 0

