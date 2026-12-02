"""RR1: independent re-derivation of the Majorana-block commutant results (E1-3 linear-arena theorem, E1-2 colour
insufficiency, E2-3 C_F alone, E3 real-sextet/Michel contrast) with the R4 conventions of rr_common.py."""
from rr_common import *
rng = np.random.default_rng(7)
f = np.eye(2); e = np.eye(4)

print("== 0. sanity: J-compatibility, self-adjointness, known numbers ==")
H0 = sq(vec(f[0], e[3]))                         # nu_R nu_R
Dt = D(H0 + 0.3*sq(vec(f[1], e[0])), rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)))
print("  |DJ - JD| = %.1e   |D - D^dag| = %.1e" % (np.linalg.norm(Dt @ S - S @ Dt.conj()), np.linalg.norm(Dt - dag(Dt))))
print("  commutant(nu_R nu_R) in A_PS =", commutant_dim(D(H0)), " (expect 24)")
for t in (0.3, np.pi/4):
    z = np.cos(t)*vec(f[0], e[3]) + np.sin(t)*vec(f[1], e[0])
    print("  line, Schmidt angle %.3f: commutant = %d (expect 13)" % (t, commutant_dim(D(sq(z)))))
def cone(X):  # X colour x weak (4x2); H[(a,I),(b,J)] = X[J,a] X[I,b]
    H = np.zeros((8, 8), complex)
    for a, I, b, J in product(range(2), range(4), range(2), range(4)):
        H[idx(a, I), idx(b, J)] = X[J, a]*X[I, b]
    return H
Xg = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2))
Xm = np.zeros((4, 2), complex); Xm[3, 0] = 1; Xm[0, 1] = 1        # orthonormal columns = max spread
Xr = np.outer(rng.normal(size=4) + 1j*rng.normal(size=4), rng.normal(size=2) + 1j*rng.normal(size=2))
for nm, X in (("cone rank-one X", Xr), ("cone generic", Xg), ("cone max spread", Xm)):
    Hc = cone(X); print("  %-18s rank H = %d  commutant = %d" % (nm, np.linalg.matrix_rank(Hc, 1e-9), commutant_dim(D(Hc))))

print("\n== 1. linear arena: colour-support-one vacua H = c c^T (x) S  [E1-2, E1-3 w = 1 case] ==")
cvec = e[3]
for nm, Smat in (("S = f0 f0 (nu nu)", np.outer(f[0], f[0])), ("S = f1 f1 (e e)", np.outer(f[1], f[1])),
                 ("S = f0f1+f1f0 (nu e)", np.outer(f[0], f[1]) + np.outer(f[1], f[0])), ("S = 1_2", I2),
                 ("S = r r^T, r random", None), ("S generic sym", None)):
    if nm.startswith("S = r r"):
        r = rng.normal(size=2) + 1j*rng.normal(size=2); Smat = np.outer(r, r)
    if nm.startswith("S generic"):
        A = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)); Smat = A + A.T
    H = np.kron(Smat, np.outer(cvec, cvec))
    st = stabiliser(H).shape[1]
    print("  %-24s commutant = %2d   PS Lie stabiliser (su2_R+su4) = %2d" % (nm, commutant_dim(D(H)), st))

print("\n== 2. linear arena: bound <= 24, equality only on Segre squares  [E1-3] ==")
# (a) random PS conjugates of the Segre square stay 24; (b) random H by colour support; (c) exhaustive sparse scan (3 entries)
vals = []
for _ in range(20):
    U = np.kron(rand_SU2(rng), rand_unitary(4, rng)); z = U @ vec(f[0], e[3]); vals.append(commutant_dim(D(sq(z))))
print("  20 random Segre squares (PS conjugates, incl. phases):", sorted(set(vals)))
for w in (1, 2, 3, 4):
    out = []
    for _ in range(40):
        C = rng.normal(size=(4, w)) + 1j*rng.normal(size=(4, w))        # colour support W = range(C)
        G = rng.normal(size=(2*w, 2*w)) + 1j*rng.normal(size=(2*w, 2*w)); G = G + G.T
        B = np.kron(I2, C)                                              # (C^2 (x) W)
        H = B @ G @ B.T
        out.append(commutant_dim(D(H)))
    print("  colour support w = %d, 40 random symmetric H: commutant values %s" % (w, sorted(set(out))))
# exhaustive sparse: all H with support on <= 3 symmetric positions, entries 1 (and one variant with i)
pos = [(i, j) for i in range(8) for j in range(i, 8)]
from itertools import combinations
hist = {}; best = []
for k in (1, 2, 3):
    for comb in combinations(range(len(pos)), k):
        H = np.zeros((8, 8), complex)
        for n, p in enumerate(comb):
            i, j = pos[p]; val = 1.0 if n != 1 else 1j
            H[i, j] += val
            if i != j: H[j, i] += val
        d = commutant_dim(D(H)); hist[d] = hist.get(d, 0) + 1
        if d >= 24: best.append((comb, np.linalg.matrix_rank(H), np.linalg.norm(P6(H))))
print("  sparse scan (1-3 entries, %d matrices) histogram: %s" % (sum(hist.values()), dict(sorted(hist.items()))))
print("  all maximisers have rank 1 and P6 = 0:", all(b[1] == 1 and b[2] < 1e-12 for b in best), " count =", len(best))

print("\n== 3. pure (6,1,1) and (10,1,3) elements; Michel vs commutant  [E1-3 'why the commutant beats the Lie stabiliser'] ==")
eps = np.array([[0, 1], [-1, 0]], complex)
omega = np.zeros((4, 4), complex); omega[0, 1], omega[1, 0], omega[2, 3], omega[3, 2] = 1, -1, 1, -1   # rank-4 'real' sextet
null6 = np.zeros((4, 4), complex); null6[0, 1], null6[1, 0] = 1, -1                                    # decomposable (null) sextet
tests = {"real sextet eps (x) omega": np.kron(eps, omega), "null sextet eps (x) e0^e1": np.kron(eps, null6),
         "Segre square (10,1,3)": H0, "lepton (x) 1_2 (10,1,3)": np.kron(I2, np.outer(e[3], e[3]))}
for nm, H in tests.items():
    print("  %-28s rank %d  |P6H|/|H| = %.2f  Lie stab = %2d (+su2_L 3 = %2d)  commutant = %2d" % (
        nm, np.linalg.matrix_rank(H), np.linalg.norm(P6(H))/np.linalg.norm(H), stabiliser(H).shape[1],
        stabiliser(H).shape[1] + 3, commutant_dim(D(H))))

print("\n== 4. CCM C_F alone (no order one) on the general D: Majorana 72 + Dirac 128 real unknowns  [E2-3] ==")
unk = []   # list of (kind, D-basis operator)
for i, j in product(range(8), range(8)):
    for ph in (1, 1j):
        P = np.zeros((8, 8), complex); P[i, j] = ph; unk.append(("dirac", (i, j), D(Phi=P)))
for K, (i, j) in zip(SYMB, [(i, j) for i in range(8) for j in range(i, 8) for _ in (0, 1)]):
    unk.append(("maj", (i, j), D(H=K)))
rows = np.array([np.concatenate([rv(Dk @ c - c @ Dk) for c in BCF]) for (_, _, Dk) in unk]).T
u, s, vt = np.linalg.svd(rows, full_matrices=True)
r = int(np.sum(s > 1e-9*s[0])); N = vt[r:]
print("  solution space real dim =", N.shape[0], " (E: 42)")
maj_idx = [n for n, x in enumerate(unk) if x[0] == "maj"]; dir_idx = [n for n, x in enumerate(unk) if x[0] == "dirac"]
Pm = N[:, maj_idx]; Pd = N[:, dir_idx]
print("  Majorana part rank =", np.linalg.matrix_rank(Pm, 1e-8), "; Dirac part rank =", np.linalg.matrix_rank(Pd, 1e-8))
supp_m = sorted({unk[maj_idx[k]][1] for k in range(len(maj_idx)) if np.linalg.norm(Pm[:, k]) > 1e-8})
print("  Majorana support (carrier index pairs, nu_R = %d):" % NU, supp_m)
supp_d = sorted({unk[dir_idx[k]][1] for k in range(len(dir_idx)) if np.linalg.norm(Pd[:, k]) > 1e-8})
lab = lambda k: ("u" if k < 4 else "d")[0] + (str(k % 4) if k % 4 < 3 else "L") if False else ("up" if k < 4 else "dn") + ("q%d" % (k % 4) if k % 4 < 3 else "lep")
octet = [(i, j) for (i, j) in supp_d if (i % 4) != (j % 4)]
lq = [(i, j) for (i, j) in supp_d if ((i % 4) == 3) != ((j % 4) == 3)]
print("  Dirac support: %d complex entries; colour-off-diagonal %d; leptoquark %d; weak-flip %d" % (
    len(supp_d), len(octet), len(lq), sum(1 for (i, j) in supp_d if (i // 4) != (j // 4))))
