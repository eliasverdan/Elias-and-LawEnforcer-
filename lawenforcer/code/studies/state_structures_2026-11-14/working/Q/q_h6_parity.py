# Agent QA, kill attempt on H6 (DeWitt "54 spurion" mass rule), 14 Nov 2026.
# Questions:
#  (1) reproduce G's first-order T = sum_{A,C} s_A M_AC^2 (s = +4 on the 6, -6 on the 4) on Sym^2(16) = 10 + 126;
#  (2) with BOTH Majorana blocks present (RR = Sym^2(8_R), LL = Sym^2(8_L)) and exact LR parity (degenerate
#      zeroth-order masses on RR + LL), what are the first-order eigenvalues of T on the Majorana space?
#      G used the compression to RR only (expectation value +16 on the RR sextet);
#  (3) channel-weighted Casimirs W = sum_a w_a rho(T_a)^2 with weights (w6, w4L, w4R, wp) on so(6), su(2)_L,
#      su(2)_R (= so(4) split) and the 24 non-compact (p) generators: the orientation margin (sextets minus decuplet)
#      and the (iv) margin ((15,2,2) minus (1,2,2)) as linear forms in the weights, for the symmetric (10+126) and
#      antisymmetric (120) embeddings of the Dirac block;
#  (4) the same for G's "pure PS form" 8 C6 - 12 C4 (p part dropped).
# Self-contained (Cl(10) by Jordan-Wigner, as in G's spin64_stab.py). numpy only.
import numpy as np
np.set_printoptions(precision=4, suppress=True)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1]).astype(complex)
I2 = np.eye(2)
def kron(*a):
    out = np.eye(1)
    for m in a: out = np.kron(out, m)
    return out
G = []
for k in range(5):
    G.append(kron(*([s3]*k), s1, *([I2]*(4-k)))); G.append(kron(*([s3]*k), s2, *([I2]*(4-k))))
G = np.array(G)                                   # Gamma_1..10; 0..5 the 6 (positive), 6..9 the 4 (negative)
chi = (-1j)**5 * np.linalg.multi_dot(list(G))
M = {(a, b): 0.25*(G[a]@G[b] - G[b]@G[a]) for a in range(10) for b in range(a+1, 10)}
w, V = np.linalg.eigh(chi); P16 = V[:, w > 0]
def r16(X): return P16.conj().T @ X @ P16
gen = {p: r16(M[p]) for p in M}
P6 = [p for p in M if p[1] < 6]; P4 = [p for p in M if p[0] >= 6]; Pp = [p for p in M if p[0] < 6 <= p[1]]
assert len(P6) == 15 and len(P4) == 6 and len(Pp) == 24
# su(2)_L / su(2)_R inside so(4) = span{M_ab, a,b in 6..9}: self-dual / anti-self-dual combinations
sd = [(6, 7, 8, 9), (6, 8, 9, 7), (6, 9, 7, 8)]
SUa = [gen[(i, j)] + gen[tuple(sorted((k, l)))] * (1 if k < l else -1) for (i, j, k, l) in sd]
SUb = [gen[(i, j)] - gen[tuple(sorted((k, l)))] * (1 if k < l else -1) for (i, j, k, l) in sd]
g4 = r16(G[6]@G[7]@G[8]@G[9]); g4 = (g4 + g4.conj().T)/2
wv, Uv = np.linalg.eigh(g4)
PL = Uv[:, wv > 0]; PR = Uv[:, wv < 0]               # 16 x 8 each (labels L/R are conventions; R = G's sector -1)
# which su(2) acts on which sector
def acts(gens, P): return max(np.linalg.norm(X @ P) for X in gens)
# su(2)_L acts only on the L sector (kills R); su(2)_R acts only on R (kills L)
if acts(SUa, PR) < 1e-9: SU_L, SU_R = SUa, SUb
else: SU_L, SU_R = SUb, SUa
assert acts(SU_R, PL) < 1e-9 and acts(SU_L, PR) < 1e-9
# --- spaces: Sym^2(16) and Lambda^2(16) as 16x16 matrices x, action X.x = X x + x X^T
def act(X, x): return X @ x + x @ X.T
def basis_sym(P):
    n = P.shape[1]; out = []
    for a in range(n):
        for b in range(a, n):
            E = np.outer(P[:, a], P[:, b]); E = E + E.T; out.append(E/np.linalg.norm(E))
    return out
def basis_mixed(PA, PB, sym=True):
    out = []
    for a in range(PA.shape[1]):
        for b in range(PB.shape[1]):
            E = np.outer(PA[:, a], PB[:, b]); E = E + E.T if sym else E - E.T; out.append(E/np.linalg.norm(E))
    return out
def orth(vecs):
    A = np.array([v.flatten() for v in vecs]).T
    q, r = np.linalg.qr(A); return q
def opmat(op, Q):                                   # matrix of op on the column span Q (assumed invariant)
    cols = []
    for i in range(Q.shape[1]):
        x = Q[:, i].reshape(16, 16); cols.append(Q.conj().T @ op(x).flatten())
    return np.array(cols).T
def leak(op, Q):
    err = 0
    for i in range(Q.shape[1]):
        x = Q[:, i].reshape(16, 16); y = op(x).flatten(); err = max(err, np.linalg.norm(y - Q @ (Q.conj().T @ y)))
    return err
def cas(gs):
    return lambda x: -sum(act(X, act(X, x)) for X in gs)
C6 = cas([gen[p] for p in P6]); C4 = cas([gen[p] for p in P4]); Cp = cas([gen[p] for p in Pp])
CL = cas(SU_L); CR = cas(SU_R); C10 = cas([gen[p] for p in M])
def T(x): return 10*(C6(x) - C4(x)) - 2*C10(x)
print("check T = 8 C6 - 12 C4 - 2 Cp on a random element of Sym^2(16):")
rng = np.random.default_rng(7); xr = rng.normal(size=(16, 16)) + 1j*rng.normal(size=(16, 16)); xr = xr + xr.T
print("   max|T - (8C6 - 12C4 - 2Cp)| =", np.abs(T(xr) - (8*C6(xr) - 12*C4(xr) - 2*Cp(xr))).max())
print("   so(4) Casimir = 2 (C_L + C_R) in this normalisation? max dev =",
      np.abs(C4(xr) - 2*(CL(xr) + CR(xr))).max())
# --- (1)+(2): Majorana space RR + LL, Dirac space LR (symmetric), Dirac space LR (antisymmetric = inside 120)
QRR = orth(basis_sym(PR)); QLL = orth(basis_sym(PL)); QMaj = orth(basis_sym(PR) + basis_sym(PL))
QLRs = orth(basis_mixed(PL, PR, True)); QLRa = orth(basis_mixed(PL, PR, False))
print("\nleak of T out of RR+LL (should be 0):", leak(T, QMaj), "  out of RR alone:", leak(T, QRR))
print("leak of T out of LR-sym:", leak(T, QLRs), "  out of LR-antisym:", leak(T, QLRa))
def spectrum(op, Q, extra):           # eigen-decompose op on Q; label by (C6, CR+CL) via a generic combination
    A = opmat(op, Q); B = sum(c*opmat(o, Q) for c, o in extra)
    w, U = np.linalg.eigh((A + A.conj().T)/2 + 1e-4*(B + B.conj().T)/2)
    rows = {}
    for i in range(len(w)):
        u = U[:, i]
        key = tuple(np.round([np.real(np.vdot(u, opmat(o, Q) @ u)) for o in (op, C6, CL, CR, Cp, C10)], 3))
        rows[key] = rows.get(key, 0) + 1
    return rows
lab = "(T, C6, C_L, C_R, Cp, C10): mult"
print("\n(2) T on the Majorana space RR+LL (exact parity: degenerate zeroth order) --", lab)
for k, v in sorted(spectrum(T, QMaj, [(1.0, C6), (0.37, CL), (0.11, CR)]).items()): print("   ", k, v)
print("    T compressed to RR only (G's reading) --", lab)
for k, v in sorted(spectrum(lambda x: T(x), QRR, [(1.0, C6), (0.37, CL), (0.11, CR)]).items()): print("   ", k, v)
print("(1) T on the Dirac block, symmetric (10+126) --", lab)
for k, v in sorted(spectrum(T, QLRs, [(1.0, C6)]).items()): print("   ", k, v)
print("    T on the Dirac block, antisymmetric (inside the 120) --", lab)
for k, v in sorted(spectrum(T, QLRa, [(1.0, C6)]).items()): print("   ", k, v)
# --- (3): channel-weighted Casimirs: margins as linear forms in (w6, wL, wR, wp)
def W(w6, wL, wR, wp): return lambda x: w6*C6(x) + wL*CL(x) + wR*CR(x) + wp*Cp(x)
def lowest_states(Q, weights_list):
    pass
# identify the states: decuplet (10,1,3) and RR sextet inside RR (by C6 = 9 / 5); the two T-eigen-sextets on RR+LL
aRR = opmat(C6, QRR); wRR, URR = np.linalg.eigh((aRR + aRR.conj().T)/2)
dec = (QRR @ URR[:, -1]).reshape(16, 16)                                          # C6 = 9 (decuplet)
sxRR = (QRR @ URR[:, 0]).reshape(16, 16)                                          # C6 = 5 (RR sextet)
# a matching LL sextet: the parity image is not needed; take the T-eigenvectors inside span(sextets of RR and LL)
aLL = opmat(C6, QLL); wLL, ULL = np.linalg.eigh((aLL + aLL.conj().T)/2)
S6 = np.hstack([QRR @ URR[:, :6], QLL @ ULL[:, :6]])                              # 12-dim: both sextets
S6 = np.linalg.qr(S6)[0]
aT = opmat(T, S6); wT, UT = np.linalg.eigh((aT + aT.conj().T)/2)
print("\nT eigenvalues on the 12-dim span of the RR and LL sextets:", np.round(wT, 4))
sx126 = (S6 @ UT[:, 0]).reshape(16, 16)                                           # lowest T (expected 0)
sx10 = (S6 @ UT[:, -1]).reshape(16, 16)                                           # highest T (expected 32)
A2 = opmat(C6, QLRs); w2, U2 = np.linalg.eigh((A2 + A2.conj().T)/2)
bid = (QLRs @ U2[:, 0]).reshape(16, 16); s15 = (QLRs @ U2[:, -1]).reshape(16, 16)  # (1,2,2): C6 0 ; (15,2,2): C6 8
A3 = opmat(C6, QLRa); w3, U3 = np.linalg.eigh((A3 + A3.conj().T)/2)
bid_a = (QLRa @ U3[:, 0]).reshape(16, 16); s15_a = (QLRa @ U3[:, -1]).reshape(16, 16)
def ev(op, x): return np.real(np.vdot(x.flatten(), op(x).flatten())/np.vdot(x.flatten(), x.flatten()))
print("\n(3) Casimir data of the states used (C6, C_L, C_R, Cp, C10):")
for nm, x in [("decuplet (10,1,3)", dec), ("sextet in 10", sx10), ("sextet in 126", sx126), ("RR sextet", sxRR),
              ("(1,2,2) sym", bid), ("(15,2,2) sym", s15), ("(1,2,2) antisym/120", bid_a), ("(15,2,2) antisym/120", s15_a)]:
    print(f"   {nm:22s}", np.round([ev(o, x) for o in (C6, CL, CR, Cp, C10)], 3), "  T =", round(ev(T, x), 3))
names = ["w6", "wL", "wR", "wp"]
def lin(xa, xb):     # margin m(xa) - m(xb) as a linear form in (w6, wL, wR, wp)
    return np.round([ev(o, xa) - ev(o, xb) for o in (C6, CL, CR, Cp)], 3)
print("\nmargins as linear forms in (w6, wL, wR, wp) [mass^2 = sum_a w_a rho(T_a)^2]:")
print("   orientation, sextet(10) - decuplet  :", lin(sx10, dec))
print("   orientation, sextet(126) - decuplet :", lin(sx126, dec))
print("   orientation, RR sextet - decuplet   :", lin(sxRR, dec), " (compression, R-only content)")
print("   (iv), (15,2,2) - (1,2,2), sym (10/126):", lin(s15, bid))
print("   (iv), (15,2,2) - (1,2,2), antisym (120):", lin(s15_a, bid_a))
# normalisation: here C_so(4) = sum over the 6 M_ab of so(4) = (C_L + C_R)/2 with C_L, C_R built from the self-dual /
# anti-self-dual combinations (so C_R = 4 C_R(standard)); equal weight on every M_ab of so(4) is wL = wR = w/2.
print("\n    check C_so(4) = (C_L + C_R)/2 here: max dev =", np.abs(C4(xr) - 0.5*(CL(xr) + CR(xr))).max())
print("\n(4) weights (w6, wL, wR, wp) on (C6, C_L, C_R, Cp); G's T = 8C6 - 12C4 - 2Cp = (8, -6, -6, -2) here")
for wts, nm in [((8, -6, -6, -2), "T (54 spurion, first order)"), ((8, -6, -6, 0), "pure PS form 8C6 - 12C4"),
                ((1, .5, .5, 0), "healthy PS gauge loop, unified coupling"), ((1, .5, .5, -1), "Killing-signed (p ghosts)")]:
    op = W(*wts)
    print(f"   {nm:40s} sextet10-dec {ev(op, sx10)-ev(op, dec):8.3f}  sextet126-dec {ev(op, sx126)-ev(op, dec):8.3f}"
          f"  RRsextet-dec {ev(op, sxRR)-ev(op, dec):8.3f}  (iv)sym {ev(op, s15)-ev(op, bid):8.3f}"
          f"  (iv)120 {ev(op, s15_a)-ev(op, bid_a):8.3f}")
# (5) positivity scan: all weights of one sign (healthy mediators, one scheme) -> are orientation (both sextets above
# the decuplet) and (iv)-sym ever simultaneously right?  Exhaustive check on a grid + random draws.
both = 0; tot = 0
vec_or10, vec_or126, vec_iv = lin(sx10, dec), lin(sx126, dec), lin(s15, bid)
for sgn in (+1, -1):
    for _ in range(200000):
        a = rng.exponential(size=4)*sgn
        tot += 1
        if a @ vec_or10 > 0 and a @ vec_or126 > 0 and a @ vec_iv > 0: both += 1
print(f"\n(5) same-sign channel weights (random, both overall signs, {tot} draws): orientation (both sextets) and (iv)-sym "
      f"together in {both} draws")
both_rr = 0; vec_orRR = lin(sxRR, dec)
for sgn in (+1, -1):
    for _ in range(200000):
        a = rng.exponential(size=4)*sgn
        if a @ vec_orRR > 0 and a @ vec_iv > 0: both_rr += 1
print(f"    same with the RR-only compression (no LL sextet): {both_rr} draws")
