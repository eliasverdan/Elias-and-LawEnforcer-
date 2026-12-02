# Referee CFO, script 2: invariant Hermitian kinetic forms; positivity on plane-wave solutions; the degenerate stratum.
# CRITERION (necessary for an admissible, i.e. positive, theory with or without gauge symmetry): on the plane-wave
# solutions at a null covector xi*, the conserved charge form v^dag K(e^0) v must be semidefinite and not zero.
# Gauge directions are in its radical (shown by hand: u(xi)^dag K(xi - xi*) v = 0), so the test is gauge independent.
# EXPECTATIONS (before running):
#  X1 Hermitian conjugation of kinetic forms: ap<->cr, aq<->dr, bp<->cs, bq<->ds, bs and cp fixed (report sec. 3).
#  X2 gamma x 1: signature on the 16 solutions (8,8,0).  Single bs: K(e0) on b (4,2); single cp: (8,4) (report 4.5).
#  X3 Referee's own expectation: NO Hermitian member, degenerate or not, passes the criterion (I expect this from the
#     block structure: only b and c have diagonal blocks and both are indefinite; not proved). A pass would be a
#     counterexample to "nothing admissible from the metric alone".
#  X4 The pair {bq, ds} is a gauge system (generic kernel > fields absent), with parameter in Sigma_+ (hand argument).
import numpy as np, itertools
from ref_common import *

np.set_printoptions(precision=4, suppress=True, linewidth=170)
rng = np.random.default_rng(7)
E = np.load("edges.npy", allow_pickle=True).item()
E = {k: [np.array(m) for m in v] for k, v in E.items()}
EDG = ['ap', 'aq', 'bp', 'bq', 'bs', 'cp', 'cr', 'cs', 'dr', 'ds']

# pairing conj(W) x W' : B0 = Bw (x) H0
rows = [np.kron(g.conj().T, np.eye(2)) + np.kron(np.eye(2), h.T) for g, h in zip(SP, SM)]
Nb, _ = null(np.vstack(rows)); assert Nb.shape[1] == 1
Bw = Nb[:, 0].reshape(2, 2)
allg = [Qp.conj().T @ (0.5 * GAM[a] @ GAM[b]) @ Qp for a in range(10) for b in range(a + 1, 10)]
rows = [np.kron(g.conj().T, np.eye(16)) + np.kron(np.eye(16), g.T) for g in allg]
NS, _ = null(np.vstack(rows)); H0 = NS[:, 0].reshape(16, 16)
ph = H0[np.unravel_index(np.argmax(abs(H0)), H0.shape)]; H0 = H0 / ph * abs(ph); H0 = (H0 + H0.conj().T) / 2
B0 = np.kron(Bw, H0)
res = max(abs(g.conj().T @ B0 + B0 @ h).max() for g, h in zip(W, WT))
print("pairing B0 invariance residual:", res, " rank", np.linalg.matrix_rank(B0))
KE = {e: np.array([B0 @ E[e][mu] for mu in range(4)]) for e in EDG}
# Hermitian conjugation structure
A = np.array([KE[e].flatten() for e in EDG]).T
Cmat = np.zeros((10, 10), dtype=complex)
for i, e in enumerate(EDG):
    Kd = np.array([KE[e][mu].conj().T for mu in range(4)]).flatten()
    c, resid, rk, sv = np.linalg.lstsq(A, Kd, rcond=None)
    assert np.allclose(A @ c, Kd, atol=1e-8)
    Cmat[i] = c
print("X1 conjugation map (edge -> partner):", {e: [EDG[j] for j in range(10) if abs(Cmat[i, j]) > 1e-8] for i, e in enumerate(EDG)})
PAIR = {}
for i, e in enumerate(EDG):
    j = [j for j in range(10) if abs(Cmat[i, j]) > 1e-8]
    assert len(j) == 1
    PAIR[e] = (EDG[j[0]], Cmat[i, j[0]])
CLASSES = []
seen = set()
for e in EDG:
    if e in seen: continue
    f, c = PAIR[e]
    seen.add(e); seen.add(f)
    CLASSES.append((e, f, c))
print("   classes:", [(e, f) for e, f, c in CLASSES])


def herm(coefs):
    """coefs: dict class index -> complex (pairs) or real (self-conjugate). returns K[mu] Hermitian"""
    K = np.zeros((4, 32, 32), dtype=complex)
    for i, z in coefs.items():
        e, f, c = CLASSES[i]
        if e == f:
            K += np.real(z) * np.sqrt(c) * KE[e]   # (sqrt(c) K)^dag = conj(sqrt c) c K = sqrt(c) K  since |c|=1
        else:
            K += z * KE[e] + np.conj(z) * c * KE[f]
    assert max(abs(K[mu] - K[mu].conj().T).max() for mu in range(4)) < 1e-7
    return K


xi_gen = np.array([1.3, 0.2, -0.4, 0.3])
xi_null = np.array([-1.0, 0, 0, 1.0])
e0 = np.array([1.0, 0, 0, 0])


def sig(H, tol=1e-7):
    H = (H + H.conj().T) / 2
    ev = np.linalg.eigvalsh(H)
    sc = max(1e-30, np.abs(ev).max())
    return (int((ev > tol * sc).sum()), int((ev < -tol * sc).sum()), int((np.abs(ev) <= tol * sc).sum()))


def kern(M, tol=1e-7):
    u, s, vh = np.linalg.svd(M)
    r = int((s > tol * s[0]).sum()) if s[0] > 0 else 0
    return vh[r:].conj().T


def analyse(K):
    nrm = np.abs(K).max()
    K = K / nrm
    Kg = symbol(K, xi_gen); g = 32 - np.linalg.matrix_rank(Kg, 1e-7)
    Kn = symbol(K, xi_null); N = kern(Kn); n = N.shape[1]
    K0 = symbol(K, e0)
    s = sig(N.conj().T @ K0 @ N) if n > 0 else (0, 0, 0)
    if np.abs(N.conj().T @ K0 @ N).max() < 1e-7:
        s = (0, 0, n)
    return g, n, s


# named members
G1c = np.load("gamma1_coef.npy", allow_pickle=True).item()
G1 = [sum(G1c[e] * E[e][mu] for e in EDG) for mu in range(4)]
Kg1 = np.array([B0 @ G1[mu] for mu in range(4)])
print("X2 gamma x 1 with B0: Hermitian up to phase?", end=" ")
phs = None
for mu in range(4):
    Mx = Kg1[mu]
    idx = np.unravel_index(np.argmax(abs(Mx)), Mx.shape)
    ph = Mx[idx] / np.conj(Mx[idx[1], idx[0]])
    phs = np.sqrt(ph)
Kg1h = Kg1 / phs
print(max(abs(Kg1h[mu] - Kg1h[mu].conj().T).max() for mu in range(4)) < 1e-7, " (generic kernel, null kernel, signature on null kernel (+,-,0)):", analyse(Kg1h),
      " K(e0) signature:", sig(symbol(Kg1h, e0)))
cls_index = {(e, f): i for i, (e, f, c) in enumerate(CLASSES)}
print("   classes indexed:", cls_index)
for i, (e, f, c) in enumerate(CLASSES):
    z = 1.0 if e == f else np.exp(0.7j)
    K = herm({i: z})
    print("   class", (e, f), ": (g, n, sig on null kernel) =", analyse(K), " K(e0) signature:", sig(symbol(K, e0)))

print("X3 scan over the 63 supports of the six Hermitian classes, 40 random members each")
results = {}
passes = []
for r in range(1, 7):
    for supp in itertools.combinations(range(6), r):
        out = set()
        for trial in range(40):
            co = {}
            for i in supp:
                e, f, c = CLASSES[i]
                co[i] = rng.normal() if e == f else rng.normal() + 1j * rng.normal()
            res_ = analyse(herm(co))
            out.add(res_)
            g, n, s = res_
            if (s[0] > 0 and s[1] == 0) or (s[1] > 0 and s[0] == 0):
                passes.append((supp, co, res_))
        results[supp] = out
        names = [CLASSES[i][0] + ("/" + CLASSES[i][1] if CLASSES[i][0] != CLASSES[i][1] else "") for i in supp]
        print("   ", names, "->", sorted(out))
print("   supports with a semidefinite nonzero charge form on the plane-wave solutions:", len(passes))
for p in passes[:10]:
    print("      PASS:", [CLASSES[i][:2] for i in p[0]], p[2])

print("X3b codimension-one loci inside each support (rank drop of a rotation block of K(e0) as one class is rescaled)")
CA_, CB_, CJ_, J_, K_ = casimirs(W)
J3h = 1j * J_[2]
blocks = {}
evJ, VJ = np.linalg.eig(CJ_ + 0.37 * J3h)   # joint eigenvectors of Casimir and J3 (commuting, diagonalisable)
VJi = np.linalg.inv(VJ)
for j in (2.5, 1.5, 0.5):
    tgt = j * (j + 1) + 0.37 * j
    idx = [i for i in range(32) if abs(evJ[i] - tgt) < 1e-6]
    blocks[j] = VJ[:, idx]
    print("   spin", j, "multiplicity", len(idx))


def blockforms(K0):
    return {j: Q.conj().T @ K0 @ Q for j, Q in blocks.items()}


extra = set(); npass = 0; nloci = 0
for r in range(2, 7):
    for supp in itertools.combinations(range(6), r):
        for trial in range(12):
            co = {}
            for i in supp:
                e, f, c = CLASSES[i]
                co[i] = rng.normal() if e == f else rng.normal() + 1j * rng.normal()
            for i in supp:
                rest = {k: v for k, v in co.items() if k != i}
                M0 = blockforms(symbol(herm(rest), e0)); M1 = blockforms(symbol(herm({i: co[i]}), e0))
                for j in blocks:
                    m = M0[j].shape[0]
                    gen_rank = np.linalg.matrix_rank(M0[j] + 0.917 * M1[j], 1e-8)
                    if gen_rank == 0: continue
                    # compress to gen_rank x gen_rank with random Y, fit det polynomial in t
                    Y = rng.normal(size=(m, gen_rank)) + 1j * rng.normal(size=(m, gen_rank))
                    ts = np.linspace(-2, 2, gen_rank + 1) + 0.123
                    vals = [np.linalg.det(Y.conj().T @ (M0[j] + t * M1[j]) @ Y) for t in ts]
                    pol = np.polyfit(ts, vals, gen_rank)
                    roots = np.roots(pol)
                    for t in roots:
                        if abs(t.imag) > 1e-6 * max(1, abs(t)) or abs(t) < 1e-6 or abs(t) > 1e6: continue
                        t = t.real
                        if np.linalg.matrix_rank(M0[j] + t * M1[j], 1e-6) >= gen_rank: continue
                        co2 = dict(rest); co2[i] = t * co[i]
                        res_ = analyse(herm(co2))
                        nloci += 1
                        extra.add((tuple(supp), j) + res_)
                        g, n, s = res_
                        if (s[0] > 0 and s[1] == 0) or (s[1] > 0 and s[0] == 0):
                            npass += 1
                            print("      PASS on locus:", [CLASSES[k][:2] for k in supp], "block", j, res_)
print("   loci sampled:", nloci, " distinct outcomes:", len(extra), " passes:", npass)
summ = {}
for x in extra:
    summ.setdefault(x[2:], 0); summ[x[2:]] += 1
for k in sorted(summ):
    print("     outcome (g, n, sig):", k, " in", summ[k], "support/block cases")

print("X4 the gauge system {bq, ds}: explicit check with a gauge parameter in Sigma_+ (twistor operator into b)")
# gauge symbol pi: cov x Sigma_+ -> b
_, Vc, Vr, Gb = find(IRS, SRC['b'])
sols = intertwiners(SP, Gb)
print("   gauge symbols Sigma_+ -> b:", len(sols))
PI = [Vc @ sols[0][mu] for mu in range(4)]
for e in ['bp', 'bq', 'bs']:
    worst = 0
    for trial in range(3):
        x = rng.normal(size=4)
        worst = max(worst, np.abs(symbol(E[e], x) @ symbol(PI, x)).max() / (np.abs(symbol(E[e], x)).max() * np.abs(symbol(PI, x)).max()))
    print("   sigma_%s(xi) pi(xi) relative size: %.2e" % (e, worst))
for lab_t, name in [((0.0, 0.5), 'Sigma_-')]:
    pass
# all single-edge composites with all candidate gauge parameters lambda: report which edges are annihilated identically
print("   for every Lorentz irrep lambda with a gradient into a source irrep s: edges s->t with sigma_st(xi) pi_ls(xi) = 0 identically")
def irrep_gens(j, k):
    def su2(j):
        d = int(2 * j + 1); m = np.arange(j, -j - 1, -1)
        Jz = np.diag(m).astype(complex); Jp = np.zeros((d, d), dtype=complex)
        for i in range(1, d):
            Jp[i - 1, i] = np.sqrt(j * (j + 1) - m[i] * (m[i] + 1))
        Jx = (Jp + Jp.conj().T) / 2; Jy = (Jp - Jp.conj().T) / (2j)
        return [Jx, Jy, Jz]
    A_ = su2(j); B_ = su2(k); da = len(A_[0]); db = len(B_[0])
    Ah = [np.kron(a, np.eye(db)) for a in A_]; Bh = [np.kron(np.eye(da), b) for b in B_]
    # anti-Hermitian-type: A = -i Ah ; J = A + B ; K = -i (A - B)   [from A = (J + iK)/2, B = (J - iK)/2]
    Aa = [-1j * a for a in Ah]; Ba = [-1j * b for b in Bh]
    Jg = [Aa[i] + Ba[i] for i in range(3)]; Kg = [-1j * (Aa[i] - Ba[i]) for i in range(3)]
    # order PAIRS: L01,L02,L03,L12,L13,L23 = K1,K2,K3,J3,-J2,J1
    return [Kg[0], Kg[1], Kg[2], Jg[2], -Jg[1], Jg[0]]
ok = True
try:
    check_rep(irrep_gens(1.0, 0.5), "abstract")
except AssertionError:
    ok = False
print("   abstract irreps satisfy the Lorentz relations in this convention:", ok)
if ok:
    for sn, (j, k) in SRC.items():
        _, Vc, Vr, Gs = find(IRS, SRC[sn])
        for a in (-.5, .5):
            for b in (-.5, .5):
                lj, lk = j + a, k + b
                if lj < 0 or lk < 0: continue
                Gl = irrep_gens(lj, lk)
                sols = intertwiners(Gl, Gs)
                if len(sols) != 1: continue
                PIl = [Vc @ sols[0][mu] for mu in range(4)]
                killed = []
                for e in EDG:
                    if e[0] != sn: continue
                    worst = 0
                    for trial in range(3):
                        x = rng.normal(size=4)
                        worst = max(worst, np.abs(symbol(E[e], x) @ symbol(PIl, x)).max() / (np.abs(symbol(E[e], x)).max() * np.abs(symbol(PIl, x)).max()))
                    if worst < 1e-8: killed.append(e)
                print("      lambda =", (lj, lk), "-> s =", sn, ": edges annihilated:", killed)
