# Referee CFO, script 3: reduced (physical) solution space and its charge form for every Hermitian member, by the
# Wong sequences of the pencil (E, A) = (K(e^0), K(k)), k = e_z.  The plane-wave test of script 2 turned out too weak
# (weakly hyperbolic members have Jordan chains, so plane waves are not all solutions); recorded as a referee CHOICE.
#   V* = lim V_i, V_{i+1} = A^{-1}(E V_i)  (consistent data);  W* = lim W_i, W_{i+1} = E^{-1}(A W_i);
#   gauge (underdetermined) part = V* n W*;  physical space = V*/(V* n W*);  charge form = K(e^0) on V*.
# ADMISSIBLE (necessary): physical dimension > 0 and K(e^0) semidefinite on V*.
# EXPECTATIONS (before running):
#  Y0 validation on the massless Rarita-Schwinger Lagrangian (Dirac vector-spinor, 16 components): physical dim 4,
#     charge form definite.  If this fails the tool is wrong and nothing below counts.
#  Y1 gamma x 1: physical 32, (16,16).  single bs: physical 6, (2,4) or (4,2).  single cp: physical 12, (8,4)/(4,8).
#  Y2 referee's expectation, not proved: no member, on any stratum, is admissible.
import numpy as np, itertools
from scipy.optimize import least_squares
from ref_common import *

np.set_printoptions(precision=4, suppress=True, linewidth=170)
rng = np.random.default_rng(11)
TOL = 1e-8


def orth(M):
    if M.shape[1] == 0:
        return M
    u, s, vh = np.linalg.svd(M, full_matrices=False)
    r = int((s > TOL * max(s[0], 1e-300)).sum()) if s[0] > 1e-12 else 0
    return u[:, :r]


def kernel(M):
    u, s, vh = np.linalg.svd(M, full_matrices=True)
    r = int((s > TOL * max(s[0], 1e-300)).sum()) if (len(s) and s[0] > 1e-12) else 0
    return vh[r:].conj().T


def preimage(A, S):
    n = A.shape[0]
    P = np.eye(n) - S @ S.conj().T
    return kernel(P @ A)


def wong(Em, Am):
    n = Em.shape[0]
    Vs = np.eye(n, dtype=complex)
    for it in range(n + 2):
        Vn = preimage(Am, orth(Em @ Vs))
        # intersect with Vs (nested automatically in exact arithmetic); enforce
        if Vn.shape[1] == Vs.shape[1]:
            break
        Vs = Vn
    Ws = np.zeros((n, 0), dtype=complex)
    for it in range(n + 2):
        Wn = preimage(Em, orth(Am @ Ws))
        if Wn.shape[1] == Ws.shape[1]:
            break
        Ws = Wn
    dV, dW = Vs.shape[1], Ws.shape[1]
    dsum = orth(np.hstack([Vs, Ws])).shape[1]
    dVW = dV + dW - dsum
    return Vs, Ws, dV, dW, dVW


def sig(H, tol=1e-7):
    if H.shape[0] == 0:
        return (0, 0, 0)
    H = (H + H.conj().T) / 2
    ev = np.linalg.eigvalsh(H)
    return (int((ev > tol).sum()), int((ev < -tol).sum()), int((np.abs(ev) <= tol).sum()))


def analyse(K):
    K = K / np.abs(K).max()
    Em = K[0]; Am = K[3]
    Vs, Ws, dV, dW, dVW = wong(Em, Am)
    s = sig(Vs.conj().T @ Em @ Vs)
    return (dV - dVW, s, dVW)   # (physical dimension, signature (+,-,0) of charge form on V*, gauge dimension)


def admissible(res):
    phys, s, g = res
    return phys > 0 and (s[0] == 0 or s[1] == 0) and (s[0] + s[1] > 0)


# ---------- Y0 validation: Rarita-Schwinger -------------
print("Y0 validation on the massless Rarita-Schwinger Lagrangian")
g5 = gam_up[0] @ gam_up[1] @ gam_up[2] @ gam_up[3]
def g3(m, n, r):
    idx = [m, n, r]; out = np.zeros((4, 4), dtype=complex)
    for p in itertools.permutations(range(3)):
        sgn = np.linalg.det(np.eye(3)[list(p)])
        out += sgn * gam_up[idx[p[0]]] @ gam_up[idx[p[1]]] @ gam_up[idx[p[2]]]
    return out / 6
# beta with beta gamma^mu (anti)Hermitian uniformly: beta = gamma^0 up to phase
beta = gam_up[0]
KRS = np.zeros((4, 16, 16), dtype=complex)   # K[nu][(mu,alpha),(rho,beta)]
for nu in range(4):
    for mu in range(4):
        for rho in range(4):
            KRS[nu][4 * mu:4 * mu + 4, 4 * rho:4 * rho + 4] = beta @ g3(mu, nu, rho)
# fix a global phase to make it Hermitian
for phase in (1, 1j):
    if all(np.allclose(phase * KRS[nu], (phase * KRS[nu]).conj().T) for nu in range(4)):
        KRS = phase * KRS; print("   Hermitian with phase", phase); break
else:
    print("   WARNING: RS form not Hermitian with a global phase")
print("   RS (Dirac, 16 comps): (physical dim, signature on V*, gauge dim) =", analyse(KRS))
# a free Dirac field as a second control
KD = np.array([beta @ gam_up[nu] for nu in range(4)])
for phase in (1, 1j):
    if all(np.allclose(phase * KD[nu], (phase * KD[nu]).conj().T) for nu in range(4)):
        KD = phase * KD; break
print("   Dirac field control:", analyse(KD))

# ---------- the family -------------
E = np.load("edges.npy", allow_pickle=True).item()
E = {k: [np.array(m) for m in v] for k, v in E.items()}
EDG = ['ap', 'aq', 'bp', 'bq', 'bs', 'cp', 'cr', 'cs', 'dr', 'ds']
rows = [np.kron(g.conj().T, np.eye(2)) + np.kron(np.eye(2), h.T) for g, h in zip(SP, SM)]
Nb, _ = null(np.vstack(rows)); Bw = Nb[:, 0].reshape(2, 2)
allg = [Qp.conj().T @ (0.5 * GAM[a] @ GAM[b]) @ Qp for a in range(10) for b in range(a + 1, 10)]
rows = [np.kron(g.conj().T, np.eye(16)) + np.kron(np.eye(16), g.T) for g in allg]
NS, _ = null(np.vstack(rows)); H0 = NS[:, 0].reshape(16, 16)
ph = H0[np.unravel_index(np.argmax(abs(H0)), H0.shape)]; H0 = H0 / ph * abs(ph); H0 = (H0 + H0.conj().T) / 2
B0 = np.kron(Bw, H0)
KE = {e: np.array([B0 @ E[e][mu] for mu in range(4)]) for e in EDG}
for e in EDG:
    KE[e] = KE[e] / np.abs(KE[e]).max()
A_ = np.array([KE[e].flatten() for e in EDG]).T
CLASSES = []; seen = set()
for i, e in enumerate(EDG):
    Kd = np.array([KE[e][mu].conj().T for mu in range(4)]).flatten()
    c = np.linalg.lstsq(A_, Kd, rcond=None)[0]
    j = [j for j in range(10) if abs(c[j]) > 1e-8]; assert len(j) == 1
    f = EDG[j[0]]
    if e in seen: continue
    seen.add(e); seen.add(f); CLASSES.append((e, f, c[j[0]]))
NAMES = [e if e == f else e + "/" + f for e, f, c in CLASSES]
print("classes:", NAMES)
HB = []   # real basis of the 10-dim space of Hermitian kinetic forms: for pairs two elements, for self one
HBname = []
for e, f, c in CLASSES:
    if e == f:
        HB.append(np.sqrt(c) * KE[e]); HBname.append(e)
    else:
        HB.append(KE[e] + c * KE[f]); HBname.append(e + "_re")
        HB.append(1j * KE[e] - 1j * c * KE[f]); HBname.append(e + "_im")
for H in HB:
    assert max(abs(H[mu] - H[mu].conj().T).max() for mu in range(4)) < 1e-7
HB = np.array(HB)
print("Hermitian basis:", HBname)
CLS_OF = [0, 0, 1, 1, 2, 2, 3, 3, 4, 5]   # class index of each real basis element (order of CLASSES: ap/cr,aq/dr,bp/cs,bq/ds,bs,cp)
assert NAMES == ['ap/cr', 'aq/dr', 'bp/cs', 'bq/ds', 'bs', 'cp'], NAMES


def member(x):
    return np.tensordot(x, HB, axes=1)


print("Y1 named members")
G1c = np.load("gamma1_coef.npy", allow_pickle=True).item()
G1 = np.array([B0 @ sum(G1c[e] * E[e][mu] for e in EDG) for mu in range(4)])
idx = np.unravel_index(np.argmax(abs(G1[0])), G1[0].shape)
G1 = G1 / np.sqrt(G1[0][idx] / np.conj(G1[0][idx[1], idx[0]]))
print("   gamma x 1:", analyse(G1))
for i, nm in enumerate(HBname):
    x = np.zeros(10); x[i] = 1
    print("   single", nm, ":", analyse(member(x)))

print("Y2a generic members of each of the 63 supports (30 each)")
found = []
for r in range(1, 7):
    for supp in itertools.combinations(range(6), r):
        out = {}
        for trial in range(30):
            x = np.array([rng.normal() if CLS_OF[i] in supp else 0.0 for i in range(10)])
            res = analyse(member(x)); out[res] = out.get(res, 0) + 1
            if admissible(res): found.append((supp, x, res))
        print("   ", [NAMES[i] for i in supp], "->", sorted(out.items()))
print("   admissible members found:", len(found))
for f in found[:20]:
    print("      ADMISSIBLE:", [NAMES[i] for i in f[0]], f[2], np.round(f[1], 4))

print("Y2b deeper strata: least-squares search for members with degenerate rotation blocks of K(e^0)")
CA_, CB_, CJ_, J_, K_ = casimirs(W)
J3h = 1j * J_[2]
evJ, VJ = np.linalg.eig(CJ_ + 0.37 * J3h)
blocks = {}
for j in (2.5, 1.5, 0.5):
    cand = []
    for sgn in (1, -1):
        tgt = j * (j + 1) + 0.37 * sgn * j
        cand.append([i for i in range(32) if abs(evJ[i] - tgt) < 1e-6])
    idx = cand[0]
    blocks[j] = VJ[:, idx]
    print("   spin", j, "multiplicity", len(idx))
BLK = {j: np.array([Q.conj().T @ HB[i][0] @ Q for i in range(10)]) for j, Q in blocks.items()}   # K(e0) = K[0]
for j in BLK:
    BLK[j] = BLK[j] / np.abs(BLK[j]).max()


def minors3(M):
    out = []
    for r in itertools.combinations(range(4), 3):
        for c in itertools.combinations(range(4), 3):
            out.append(np.linalg.det(M[np.ix_(r, c)]))
    return out


def resid(x, target, mask):
    x = x * mask
    M12 = np.tensordot(x, BLK[0.5], axes=1); M32 = np.tensordot(x, BLK[1.5], axes=1); M52 = np.tensordot(x, BLK[2.5], axes=1)
    r = []
    if 'h' in target: r.append(np.linalg.det(M12))
    if 'H' in target: r += list(M12.flatten())
    if 't' in target: r.append(np.linalg.det(M32))
    if 'T' in target: r += minors3(M32)
    if 'f' in target: r.append(np.linalg.det(M52))
    r = np.array(r)
    return np.concatenate([r.real, r.imag, [np.linalg.norm(x) - 1.0]])


outcomes = {}
adm = []
nsol = 0
for target in ['h', 't', 'ht', 'T', 'hT', 'Ht', 'HT', 'f', 'fh', 'ft', 'fht', 'fT', 'fhT']:
    for r in range(1, 7):
        for supp in itertools.combinations(range(6), r):
            mask = np.array([1.0 if CLS_OF[i] in supp else 0.0 for i in range(10)])
            for trial in range(6):
                x0 = rng.normal(size=10) * mask
                x0 /= np.linalg.norm(x0)
                sol = least_squares(resid, x0, args=(target, mask), xtol=1e-14, ftol=1e-14, gtol=1e-14)
                if np.abs(sol.fun).max() > 1e-9: continue
                x = sol.x * mask
                # actual support after convergence
                asup = tuple(sorted({CLS_OF[i] for i in range(10) if abs(x[i]) > 1e-6}))
                x = np.where(np.abs(x) > 1e-6, x, 0.0)
                res = analyse(member(x)); nsol += 1
                key = (target, asup, res)
                outcomes[key] = outcomes.get(key, 0) + 1
                if admissible(res): adm.append((target, asup, res, x))
print("   solutions analysed:", nsol, "; distinct (target, support, outcome):", len(outcomes))
summ = {}
for (target, asup, res), n in outcomes.items():
    summ.setdefault(res, set()).add(tuple(NAMES[i] for i in asup))
for res in sorted(summ):
    print("   outcome (phys dim, sig on V*, gauge dim) =", res, " supports:", len(summ[res]), " e.g.", sorted(summ[res])[0])
print("   ADMISSIBLE on deeper strata:", len(adm))
seenA = set()
for a in adm:
    key = (a[1], a[2])
    if key in seenA: continue
    seenA.add(key)
    print("      ADMISSIBLE:", a[0], [NAMES[i] for i in a[1]], a[2], np.round(a[3], 4))
np.save("admissible.npy", np.array([a[3] for a in adm]) if adm else np.zeros((0, 10)))
