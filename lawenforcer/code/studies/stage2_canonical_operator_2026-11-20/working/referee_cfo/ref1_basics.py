# Referee CFO, script 1: C1 basics by independent code.
# EXPECTATIONS (written before running; from the report, to be tested):
#  R1 DeWitt signature (6,4); 16 = (3/2,1/2)+(1/2,3/2); S- same content; commutant dim 2
#  R2 invariant sesquilinear forms on 16: complex dim 2; all Hermitian ones (8,8)
#  R3 edges: exactly ap aq bp bq bs cp cr cs dr ds (10), multiplicity one
#  R4 gamma x 1: canonical weights tr(P_s tau_mu P_t sigma^mu) in ratio 15:5:9:3 on ap:aq:bp:bq and cr:dr:cs:ds; bs=cp=0
#  R5 null xi: kernel 16, helicities -5/2(2) -3/2(4) -1/2(4) 1/2(4) 3/2(2), translations rank 12, nilpotent order 5,
#     2 invariant states with helicities -3/2 and +1/2
#  R6 gamma x 1 + 0.3(bs+cp): Jordan blocks (kernel dims 8,14,16)
#  R7 antilinear zeroth-order maps source->target: 4 ; linear: 0 ; antilinear first-order symbols to Sigma_- x S+: 0
#  R8 total number of generalised gradients on the source = 14 (10 land in Sigma_- x S+)   [referee's own count]
import numpy as np
from ref_common import *

np.set_printoptions(precision=4, suppress=True, linewidth=160)
print("R1 DeWitt signature:", SIGNATURE)
print("   16 content:", sorted([(t[0], t[1].shape[1]) for t in irreps(S16)]))
print("   16' content:", sorted([(t[0], t[1].shape[1]) for t in irreps(S16m)]))
CA, CB, CJ, J, K = casimirs(S16)
evj = np.linalg.eigvals(CJ).real
print("   rotation content of 16 (spin: mult):", {s: int(round((np.abs(evj - s * (s + 1)) < 1e-6).sum() / (2 * s + 1))) for s in (0, 1, 2, 3)})
# commutant
rows = [np.kron(np.eye(16), g.T) - np.kron(g, np.eye(16)) for g in S16]
N, s = null(np.vstack(rows))
print("   commutant of Lorentz in End(16): dim", N.shape[1])
# centraliser in so(6,4): X (10x10, G-antisymmetric) commuting with SYM
rows = [np.kron(np.eye(10), g.T) - np.kron(g, np.eye(10)) for g in SYM]
N10, _ = null(np.vstack(rows))
print("   commutant of Lorentz in End(Sym^2): dim", N10.shape[1], "(so(6,4) part: G-antisymmetric ones)")
cnt = 0
for k in range(N10.shape[1]):
    pass
# G-antisymmetric part of the commutant: solve within span
Bas = [N10[:, k].reshape(10, 10) for k in range(N10.shape[1])]
Mx = np.array([(b.T @ GRAM + GRAM @ b).flatten() for b in Bas]).T
Nn, _ = null(Mx)
print("   ... of which in so(6,4):", Nn.shape[1])

print("R2 invariant sesquilinear forms on the 16")
rows = [np.kron(g.conj().T.T * 0 + np.eye(16), np.eye(16)) * 0 for g in S16]
# H with g^dag H + H g = 0 ; vec(H) row-major: (g^dag H) -> kron(g^dag, I), (H g) -> kron(I, g^T)
rows = [np.kron(g.conj().T, np.eye(16)) + np.kron(np.eye(16), g.T) for g in S16]
NH, _ = null(np.vstack(rows))
print("   complex dim:", NH.shape[1])
Hs = [NH[:, k].reshape(16, 16) for k in range(NH.shape[1])]
rng = np.random.default_rng(1)
sigs = set()
for _ in range(200):
    c = rng.normal(size=len(Hs)) + 1j * rng.normal(size=len(Hs))
    H = sum(ci * h for ci, h in zip(c, Hs))
    H = H + H.conj().T
    e = np.linalg.eigvalsh(H)
    sigs.add((int((e > 1e-9).sum()), int((e < -1e-9).sum())))
print("   signatures of 200 random Hermitian invariant forms:", sigs)
# Spin(6,4)-invariant Hermitian form: invariant under all so(6,4) generators
allg = []
for a in range(10):
    for b in range(a + 1, 10):
        g32 = 0.5 * GAM[a] @ GAM[b]
        allg.append(Qp.conj().T @ g32 @ Qp)
rows = [np.kron(g.conj().T, np.eye(16)) + np.kron(np.eye(16), g.T) for g in allg]
NS, _ = null(np.vstack(rows))
print("   so(6,4)-invariant sesquilinear forms on 16: dim", NS.shape[1])
if NS.shape[1] == 1:
    H = NS[:, 0].reshape(16, 16); ph = H[np.unravel_index(np.argmax(abs(H)), H.shape)]; H = H / ph * abs(ph)
    H = (H + H.conj().T) / 2
    e = np.linalg.eigvalsh(H); print("   its signature:", ((e > 1e-9).sum(), (e < -1e-9).sum()))

print("R3 edges")
print("   source irreps:", [(t[0], t[1].shape[1]) for t in IRS])
print("   target irreps:", [(t[0], t[1].shape[1]) for t in IRT])
E, count = build_edges()
print("   multiplicities:", count)
print("   total:", sum(count.values()))
np.save("edges.npy", {k: np.array(v) for k, v in E.items()}, allow_pickle=True)

print("R8 all generalised gradients T* x s -> any irrep (Clebsch-Gordan count)")
tot = 0
for sn, (j, k) in SRC.items():
    outs = [(j + a, k + b) for a in (-.5, .5) for b in (-.5, .5) if j + a >= 0 and k + b >= 0
            and abs(j - .5) <= j + a <= j + .5 and abs(k - .5) <= k + b <= k + .5]
    tot += len(outs)
    print("   ", sn, (j, k), "->", outs, " in target:", [o for o in outs if o in TGT.values()])
print("   total gradients:", tot)

print("R4 gamma x 1")
G1 = [np.kron(SBAR[mu], np.eye(16)) for mu in range(4)]   # index up
T1 = [np.kron(SIGM[mu], np.eye(16)) for mu in range(4)]
# equivariance check of G1
res = 0
for g in range(6):
    for mu in range(4):
        lhs = WT[g] @ G1[mu] - G1[mu] @ W[g]
        rhs = sum(COV[g][nu, mu] * G1[nu] for nu in range(4))
        res = max(res, abs(lhs - rhs).max())
print("   equivariance residual:", res)
xi = np.array([0.3, -1.1, 0.7, 0.4])
g2 = xi @ etainv @ xi
print("   tau(xi) sigma(xi) = c g(xi,xi): ", np.allclose(symbol(T1, xi) @ symbol(G1, xi), (symbol(T1, xi) @ symbol(G1, xi))[0, 0] * np.eye(32)),
      (symbol(T1, xi) @ symbol(G1, xi))[0, 0] / g2)
wts = {}
for sn, sl in SRC.items():
    Ps = proj(IRS, sl)
    for tn, tl in TGT.items():
        Pt = proj(IRT, tl)
        val = sum(etainv[mu, nu] * np.trace(Ps @ T1[mu] @ Pt @ G1[nu]) for mu in range(4) for nu in range(4))
        wts[sn + tn] = val
tot = sum(wts.values())
print("   canonical weights (normalised to sum 64):", {k: np.round(v / tot * 64, 6) for k, v in wts.items() if abs(v) > 1e-9})
print("   zero:", [k for k, v in wts.items() if abs(v) <= 1e-9])
# coefficients of gamma x 1 on the edge basis
coef = {}
for e, S in E.items():
    Ps = proj(IRS, SRC[e[0]]); Pt = proj(IRT, TGT[e[1]])
    comp = np.array([Pt @ G1[mu] @ Ps for mu in range(4)])
    Sa = np.array(S)
    c = np.vdot(Sa, comp) / np.vdot(Sa, Sa)
    assert np.allclose(comp, c * Sa, atol=1e-8)
    coef[e] = c
print("   gamma x 1 in the referee edge basis:", {k: np.round(v, 4) for k, v in coef.items()})
np.save("gamma1_coef.npy", coef, allow_pickle=True)

print("R5 null xi (covector (-1,0,0,1))")
xin = np.array([-1.0, 0, 0, 1.0])
# stabiliser
A = np.array([c @ xin for c in COV]).T
Nst, _ = null(A)
print("   stabiliser dim:", Nst.shape[1])
Kn, sv = null(symbol(G1, xin))
print("   dim ker:", Kn.shape[1])
Kp = np.linalg.pinv(Kn)
def onker(coefs):
    g = sum(c * Wg for c, Wg in zip(coefs, W))
    leak = np.abs(g @ Kn - Kn @ (Kp @ g @ Kn)).max()
    return Kp @ g @ Kn, leak
# J3 = L12 is PAIRS index 3
j3, leak = onker([0, 0, 0, 1, 0, 0])
hel = np.linalg.eigvals(1j * j3).real
# fix sign so that the pure Weyl Sigma_+ has helicity -1/2
kw, _ = null(symbol(SBAR, xin)); h0 = (np.linalg.pinv(kw) @ (1j * SP[3]) @ kw)[0, 0].real
sgn = -0.5 / h0
hel = np.round(sgn * hel, 6)
print("   helicities:", {h: int((np.abs(hel - h) < 1e-6).sum()) for h in sorted(set(hel))}, " leak", leak)
# translations: stabiliser elements other than J3: nilpotent in the vector rep
stab = [Nst[:, k] for k in range(3)]
# project out J3 direction
basis = []
for v in stab:
    v = v - v[3] * np.array([0, 0, 0, 1, 0, 0]) if abs(v[3]) > 0 else v
    basis.append(v)
M = np.array(basis); u, s, vh = np.linalg.svd(M); trans = [vh[0], vh[1]]
for t in trans:
    tv = sum(c * L for c, L in zip(t, V))
    print("   translation generator nilpotent on vector (T^3=0):", np.allclose(np.linalg.matrix_power(tv, 3), 0))
Ts = [onker(t)[0] for t in trans]
for T in Ts:
    print("   rank on kernel:", np.linalg.matrix_rank(T, 1e-8), " nilpotency: T^4 != 0:", np.abs(np.linalg.matrix_power(T, 4)).max() > 1e-8,
          " T^5 = 0:", np.abs(np.linalg.matrix_power(T, 5)).max() < 1e-8)
Ninv, _ = null(np.vstack(Ts))
hi = np.linalg.eigvals(np.linalg.pinv(Ninv) @ (1j * j3) @ Ninv).real * sgn
print("   translation-invariant states:", Ninv.shape[1], "helicities", np.round(sorted(hi), 4))

print("R6 Jordan structure of gamma x 1 + 0.3(bs+cp)")
def jordan(S):
    s0m = S[0]; M = np.linalg.solve(s0m, S[3])
    out = []
    for lam in (1, -1):
        out.append([32 - np.linalg.matrix_rank(np.linalg.matrix_power(M - lam * np.eye(32), n), 1e-7) for n in (1, 2, 3, 4)])
    return out
print("   gamma x 1:", jordan(G1))
# normalise edges relative to gamma x 1 size
nb = np.linalg.norm(np.array(E['bs'])); nc = np.linalg.norm(np.array(E['cp'])); n1 = np.linalg.norm(np.array(G1))
P = [G1[mu] + 0.3 * n1 / 6 * (E['bs'][mu] / nb + E['cp'][mu] / nc) for mu in range(4)]
print("   perturbed:", jordan(P))

print("R7 zeroth-order maps")
def hom(Gs, Gt, anti=False):
    ds = Gs[0].shape[0]; dt = Gt[0].shape[0]
    rows = []
    for g in range(6):
        gs = Gs[g].conj() if anti else Gs[g]
        rows.append(np.kron(np.eye(dt), gs.T) - np.kron(Gt[g], np.eye(ds)))
    N, _ = null(np.vstack(rows))
    return N.shape[1]
WTm = tens(SM, S16m); Wm = tens(SP, S16m)
print("   linear  W -> Sigma_- x S+ :", hom(W, WT), "  -> Sigma_- x S- :", hom(W, WTm))
print("   antilin W -> Sigma_- x S+ :", hom(W, WT, True), "  -> Sigma_- x S- :", hom(W, WTm, True))
print("   antilin W -> Sigma_+ x S+ :", hom(W, W, True), " (zeroth order)")
# antilinear first-order symbols to Sigma_- x S+: Hom(cov x conj(W), WT), via characters of irreps
conjW = [g.conj() for g in W]
irc = irreps(conjW)
n = 0
for lab, Vc, Vr, Gs in irc:
    for labt, Tc, Tr, Gt in IRT:
        n += len(intertwiners(Gs, Gt))
print("   antilinear first-order symbols W -> Sigma_- x S+ :", n)
irw = IRS
n = 0
for lab, Vc, Vr, Gs in irc:
    for labt, Tc, Tr, Gt in irw:
        n += len(intertwiners(Gs, Gt))
print("   antilinear first-order symbols W -> Sigma_+ x S+ :", n)
# symmetric / antisymmetric nature of the 4 invariant bilinear forms on W
for sn, sl in SRC.items():
    _, Vc, Vr, Gs = find(IRS, sl)
    d = Gs[0].shape[0]
    rows = [np.kron(g.T, np.eye(d)) + np.kron(np.eye(d), g.T) for g in Gs]
    Nb, _ = null(np.vstack(rows))
    Bf = Nb[:, 0].reshape(d, d)
    print("   bilinear form on", sn, ": dim", Nb.shape[1], " symmetric" if np.allclose(Bf, Bf.T, atol=1e-8) else " antisymmetric" if np.allclose(Bf, -Bf.T, atol=1e-8) else " mixed")
