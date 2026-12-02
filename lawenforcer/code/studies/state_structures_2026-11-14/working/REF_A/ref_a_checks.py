# Referee A, independent checks of Q_SCREEN_A sec. 1.1 (H6 parity tie) and sec. 1.4 (channel-weighted
# anti-correlation). Written fresh; does not import QA's or G's scripts. numpy only.
#
# Construction (deliberately different from QA's):
#  - Cl(10,0) from 5 fermionic modes a_k on C^32 = Lambda(C^5) (explicit Fock basis, not Kronecker strings),
#    Gamma_{2k-1} = a_k + a_k^+, Gamma_{2k} = i(a_k - a_k^+).
#  - A random rotation O in SO(10) defines the "6" (rows 0-5 of O) and the "4" (rows 6-9). The 54 spurion is
#    S = O^T diag(4 1_6, -6 1_4) O, NON-diagonal in the Fock frame, and T is built from the full triple sum
#    T = - sum_{A,B,C} S_AC rho(M_AB) rho(M_CB) with the Fock-frame generators, not from Casimirs.
#  - A random unitary on the 16 scrambles the basis.
#  - su(2)_+/- are built as M_ab (1 +/- Gamma^(4))/2 on the 16 (Gamma^(4) = product of the four rotated gammas).
#  - The 10 and the 126 inside Sym^2(16) are identified by the so(10) Casimir (9 and 25), not by construction.
# Everything acts on 16 x 16 = C^256 through R(X) = X (x) 1 + 1 (x) X (row-major vec of x -> X x + x X^T).
import numpy as np
import itertools, sys
rng = np.random.default_rng(20261114)
np.set_printoptions(precision=4, suppress=True, linewidth=150)
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

# ---------------- Fock-space Clifford algebra ----------------
n = 5; dim = 2**n
states = list(itertools.product([0, 1], repeat=n))
idx = {s: i for i, s in enumerate(states)}
def annih(k):
    A = np.zeros((dim, dim), complex)
    for s in states:
        if s[k] == 1:
            t = list(s); t[k] = 0
            A[idx[tuple(t)], idx[s]] = (-1)**sum(s[:k])
    return A
a = [annih(k) for k in range(n)]
G0 = []
for k in range(n):
    G0.append(a[k] + a[k].conj().T); G0.append(1j*(a[k] - a[k].conj().T))
G0 = np.array(G0)
for i in range(10):
    for j in range(10):
        assert np.allclose(G0[i] @ G0[j] + G0[j] @ G0[i], 2*(i == j)*np.eye(dim))
Qr, Rr = np.linalg.qr(rng.normal(size=(10, 10))); O = Qr @ np.diag(np.sign(np.diag(Rr)))
if np.linalg.det(O) < 0: O[0, :] *= -1
G = np.einsum('ab,bij->aij', O, G0)        # rotated gammas Gamma'_A = sum_B O_AB Gamma_B
chi = np.eye(dim, dtype=complex)
for g in G0: chi = chi @ g
chi = chi*(-1j)**5
assert np.allclose(chi @ chi, np.eye(dim)) and np.allclose(chi, chi.conj().T)
w, V = np.linalg.eigh(chi); P16 = V[:, w > 0]
P16 = P16 @ np.linalg.qr(rng.normal(size=(16, 16)) + 1j*rng.normal(size=(16, 16)))[0]
def r16(X): return P16.conj().T @ X @ P16
M0 = {(A, B): r16(0.25*(G0[A] @ G0[B] - G0[B] @ G0[A])) for A in range(10) for B in range(10)}
M = {(A, B): r16(0.25*(G[A] @ G[B] - G[B] @ G[A])) for A in range(10) for B in range(10)}
six, four = range(0, 6), range(6, 10)
k6 = [M[(p, q)] for p in six for q in six if p < q]
k4 = [M[(p, q)] for p in four for q in four if p < q]
kp = [M[(p, q)] for p in six for q in four]
g4 = r16(G[6] @ G[7] @ G[8] @ G[9]); g4 = (g4 + g4.conj().T)/2
assert np.allclose(g4 @ g4, np.eye(16))
Pp = (np.eye(16) + g4)/2; Pm = (np.eye(16) - g4)/2
Jp = [X @ Pp for X in [M[(6, 7)], M[(6, 8)], M[(6, 9)]]]
Jm = [X @ Pm for X in [M[(6, 7)], M[(6, 8)], M[(6, 9)]]]
def resid(Y, basis):
    A = np.array([b.flatten() for b in basis]).T
    c = np.linalg.lstsq(A, Y.flatten(), rcond=None)[0]; return np.linalg.norm(A @ c - Y.flatten())
assert max(resid(X, k4) for X in Jp + Jm) < 1e-10
assert all(np.allclose(X @ Y, Y @ X) for X in Jp for Y in Jm)
assert resid(Jp[0] @ Jp[1] - Jp[1] @ Jp[0], Jp) < 1e-10 and resid(Jm[0] @ Jm[1] - Jm[1] @ Jm[0], Jm) < 1e-10
ev4, U4 = np.linalg.eigh(g4); PR = U4[:, :8]; PL = U4[:, 8:]     # R := g4 = -1 sector (a convention)
assert np.allclose(g4 @ PR, -PR)
JR, JL = Jm, Jp
assert max(np.linalg.norm(X @ PL) for X in JR) < 1e-10 and max(np.linalg.norm(X @ PR) for X in JL) < 1e-10

# ---------------- operators on C^256 ----------------
I16 = np.eye(16)
def R(X): return np.kron(X, I16) + np.kron(I16, X)
def casR(gens): return -sum(R(X) @ R(X) for X in gens)
C6 = casR(k6); C4 = casR(k4); Cp = casR(kp); C10 = C6 + C4 + Cp
CLs = casR(JL); CRs = casR(JR)              # standard su(2) normalisation (doublet 3/4)
S = O.T @ np.diag([4.]*6 + [-6.]*4) @ O
assert abs(np.trace(S)) < 1e-12 and not np.allclose(S, np.diag(np.diag(S)))
R0 = {(A, B): R(M0[(A, B)]) for A in range(10) for B in range(10) if A != B}
T = np.zeros((256, 256), complex)
for B in range(10):
    for A in range(10):
        if A == B: continue
        W = sum(S[A, C]*R0[(C, B)] for C in range(10) if C != B)
        T -= R0[(A, B)] @ W
# ---------------- subspaces ----------------
def span_basis(mats):
    A_ = np.array([b.flatten() for b in mats]).T
    u, s, vh = np.linalg.svd(A_, full_matrices=False); return u[:, s > 1e-10]
def pair_basis(PA, PB, sign):
    return span_basis([np.outer(PA[:, i], PB[:, j]) + sign*np.outer(PB[:, j], PA[:, i])
                       for i in range(PA.shape[1]) for j in range(PB.shape[1])])
QS = pair_basis(I16, I16, +1); QA_ = pair_basis(I16, I16, -1)
QRR = pair_basis(PR, PR, +1); QLL = pair_basis(PL, PL, +1)
QMaj = span_basis([q.reshape(16, 16) for q in np.hstack([QRR, QLL]).T])
QLRs = pair_basis(PL, PR, +1); QLRa = pair_basis(PL, PR, -1)
def comp(Op, Q):
    A_ = Q.conj().T @ Op @ Q; return (A_ + A_.conj().T)/2
def leak(Op, Q):
    Y = Op @ Q; return np.linalg.norm(Y - Q @ (Q.conj().T @ Y), 2)
P("=== Part A: construction checks ===")
P("dims: Sym^2(16)", QS.shape[1], " Lambda^2(16)", QA_.shape[1], " RR", QRR.shape[1], " LL", QLL.shape[1],
  " RR+LL", QMaj.shape[1], " LR-sym", QLRs.shape[1], " LR-anti", QLRa.shape[1])
wC, UC = np.linalg.eigh(comp(C10, QS))
vals = sorted(set(np.round(wC, 6)))
P("so(10) Casimir on Sym^2(16):", vals, "multiplicities", [int(np.sum(np.isclose(wC, v))) for v in vals])
Q10 = QS @ UC[:, np.isclose(wC, 9)]; Q126 = QS @ UC[:, np.isclose(wC, 25)]
wCa = np.linalg.eigvalsh(comp(C10, QA_))
P("so(10) Casimir on Lambda^2(16):", sorted(set(np.round(wCa, 6))), "(120 = Lambda^3(10): 21)")
dps = max(np.linalg.norm(T @ R(X) - R(X) @ T, 2) for X in k6 + k4)
dpp = max(np.linalg.norm(T @ R(X) - R(X) @ T, 2) for X in kp)
P(f"max ||[T, R(PS generator)]|| = {dps:.2e};  max ||[T, R(p generator)]|| = {dpp:.2f} (nonzero: T breaks so(10) to PS)")
P(f"||T - (8C6 - 12C4 - 2Cp)|| = {np.linalg.norm(T - (8*C6 - 12*C4 - 2*Cp), 2):.2e}")
P(f"||C4 - 2(CL_std + CR_std)|| = {np.linalg.norm(C4 - 2*(CLs + CRs), 2):.2e}")
P(f"||T on the 126|| = {np.linalg.norm(T @ Q126, 2):.2e}   (T annihilates the whole 126)")
P("T eigenvalues on the 10:", np.round(np.linalg.eigvalsh(comp(T, Q10)), 6))
P(f"leak of T out of the 10: {leak(T, Q10):.1e}; out of Lambda^2(16): {leak(T, QA_):.1e}")

P("\n=== Part B: H6 on the Majorana space (claim 2) ===")
def table(Op, Q, labels):
    A_ = comp(Op, Q); Bm = sum(c*comp(L, Q) for c, L in labels)
    ww, UU = np.linalg.eigh(A_ + 1e-6*Bm)
    ops = [comp(L, Q) for L in (Op, C6, CLs, CRs, Cp, C10)]
    rows = {}
    for i in range(len(ww)):
        u = UU[:, i]; key = tuple(float(np.round(np.real(np.vdot(u, Lm @ u)), 4)) for Lm in ops)
        rows[key] = rows.get(key, 0) + 1
    return rows
lab = [(1.0, C6), (0.31, CLs), (0.17, CRs)]
P(f"leak of T out of RR+LL: {leak(T, QMaj):.1e};  out of RR alone: {leak(T, QRR):.3f}")
P("T on RR+LL; rows (T, C6, CL_std, CR_std, Cp, C10): multiplicity")
for k, v in sorted(table(T, QMaj, lab).items()): P("   ", k, v)
wc6, uc6 = np.linalg.eigh(comp(C6, QRR)); dec = QRR @ uc6[:, np.isclose(wc6, 9)]; sxR = QRR @ uc6[:, np.isclose(wc6, 5)]
wl6, ul6 = np.linalg.eigh(comp(C6, QLL)); decL = QLL @ ul6[:, np.isclose(wl6, 9)]; sxL = QLL @ ul6[:, np.isclose(wl6, 5)]
P("compression of T to RR: decuplet", sorted(set(np.round(np.linalg.eigvalsh(comp(T, dec)), 6))),
  " RR sextet", sorted(set(np.round(np.linalg.eigvalsh(comp(T, sxR)), 6))))
Q12 = span_basis([q.reshape(16, 16) for q in np.hstack([sxR, sxL]).T])
w12, u12 = np.linalg.eigh(comp(T, Q12))
P("T eigenvalues on span(RR sextet, LL sextet):", np.round(w12, 6))
low = Q12 @ u12[:, :6]; high = Q12 @ u12[:, 6:]
P(f"   T=0 sextets: weight in the 126 = {np.linalg.norm(Q126.conj().T @ low)**2/6:.6f};"
  f"  T=32 sextets: weight in the 10 = {np.linalg.norm(Q10.conj().T @ high)**2/6:.6f}")
P(f"   |<RR sextet | 126 sextet>|^2 per state = {np.linalg.norm(low.conj().T @ sxR)**2/6:.6f} (1/2: an equal mix)")
# the parity tie is basis-independent: eigenvalues of T on the whole degenerate zeroth-order space RR+LL
wM = np.linalg.eigvalsh(comp(T, QMaj))
P("   spectrum of T on RR+LL (degenerate PT, exact parity):", {float(v): int(np.sum(np.isclose(wM, v))) for v in sorted(set(np.round(wM, 6)))})

P("\n=== Part C: Dirac block, symmetric (10/126) and antisymmetric (120) ===")
for nm, Q in [("LR symmetric", QLRs), ("LR antisymmetric", QLRa)]:
    P(nm, f"leak of T: {leak(T, Q):.1e}")
    for k, v in sorted(table(T, Q, [(1.0, C6)]).items()): P("   ", k, v)

P("\n=== Part D: states, Casimirs, record values ===")
def ev(Op, x): return float(np.real(np.vdot(x, Op @ x)/np.vdot(x, x)))
def pick(Q, val):
    ww, UU = np.linalg.eigh(comp(C6, Q)); return Q @ UU[:, np.isclose(ww, val)][:, 0]
st = {"decuplet (10,1,3)": dec[:, 0], "decuplet (10,3,1)": decL[:, 0], "sextet in 10": high[:, 0],
      "sextet in 126": low[:, 0], "RR sextet": sxR[:, 0],
      "(1,2,2) sym": pick(QLRs, 0), "(15,2,2) sym": pick(QLRs, 8), "(1,2,2) 120": pick(QLRa, 0), "(15,2,2) 120": pick(QLRa, 8)}
vec = {}
P(f"{'state':20s} {'C_SU4':>7s} {'CL':>6s} {'CR':>6s} {'Cp':>6s} {'C10':>6s} {'C_PS':>6s} {'T':>7s}")
for k, x in st.items():
    c6, cl, cr, cp, c10, t = (ev(L, x) for L in (C6, CLs, CRs, Cp, C10, T))
    vec[k] = np.array([c6, 4*cl, 4*cr, cp])   # QA's normalisation: (C6, C_L = 4 CL_std, C_R = 4 CR_std, Cp)
    P(f"{k:20s} {c6/2:7.3f} {cl:6.3f} {cr:6.3f} {cp:6.3f} {c10:6.3f} {c6/2 + cl + cr:6.3f} {t:7.3f}")
P("record (BIG l.4648-4652): total PS Casimirs (15,2,2) 11/2, (1,2,2) 3/2, (6,1,1) 5/2, (10,1,3) 13/2")
F = {"or R-only (RRsext-dec)": vec["RR sextet"] - vec["decuplet (10,1,3)"],
     "or PC (sext10-dec)": vec["sextet in 10"] - vec["decuplet (10,1,3)"],
     "or PC (sext126-dec)": vec["sextet in 126"] - vec["decuplet (10,1,3)"],
     "(iv) sym": vec["(15,2,2) sym"] - vec["(1,2,2) sym"],
     "(iv) 120": vec["(15,2,2) 120"] - vec["(1,2,2) 120"],
     "(iv) mixA 126/120": vec["(15,2,2) sym"] - vec["(1,2,2) 120"],
     "(iv) mixB 120/10": vec["(15,2,2) 120"] - vec["(1,2,2) sym"]}
# the forms are exact integers; round so that 1e-14 noise times a 1e3 weight cannot fake a sign
F = {k: np.round(v, 6) + 0.0 for k, v in F.items()}
P("\nlinear forms in (w6, wL, wR, wp), QA normalisation (C_L, C_R = 4 x standard):")
for k, v in F.items(): P(f"   {k:24s}", np.round(v, 4))

P("\n=== Part E: which sign patterns of (w6, wL, wR, wp) allow (iv) and the orientation together ===")
def feasible(signs, need, N=40000):
    mags = np.exp(rng.uniform(np.log(1e-3), np.log(1e3), size=(N, 4))); W = mags*np.array(signs)
    ok = np.ones(N, bool)
    for f in need: ok &= (W @ f > 1e-12)
    return int(ok.sum())
cases = {"R-only, symmetric menu": [F["or R-only (RRsext-dec)"], F["(iv) sym"]],
         "parity-complete, symmetric menu": [F["or PC (sext10-dec)"], F["or PC (sext126-dec)"], F["(iv) sym"]],
         "R-only, 120 menu": [F["or R-only (RRsext-dec)"], F["(iv) 120"]],
         "parity-complete, 120 menu": [F["or PC (sext10-dec)"], F["or PC (sext126-dec)"], F["(iv) 120"]],
         "parity-complete, (1,2,2) in 120, (15,2,2) in 126": [F["or PC (sext10-dec)"], F["or PC (sext126-dec)"], F["(iv) mixA 126/120"]]}
pats = [p for p in itertools.product([1, -1, 0], repeat=4) if any(p)]
for cname, need in cases.items():
    good = [p for p in pats if feasible(p, need) > 0]
    one = [p for p in good if all(s >= 0 for s in p) or all(s <= 0 for s in p)]
    same64 = [p for p in good if p[0] != 0 and p[0] == p[2]]
    P(f"{cname}: {len(good)} feasible patterns; one-signed {one}; with sign(w6) = sign(wR) != 0: {same64}")
# explicit witnesses
for nm, wv, need in [("PC sym, compact negative / p positive", np.array([-1, -1, -1, 1.2]), cases["parity-complete, symmetric menu"]),
                     ("R-only sym, compact negative / p positive", np.array([-1, -.5, -.5, 1.1]), cases["R-only, symmetric menu"]),
                     ("PC sym, su(2) negative (A4-type)", np.array([1, -1, -1, 0]), cases["parity-complete, symmetric menu"]),
                     ("PC 120, all negative (QA's loophole)", np.array([-1, -1, -1, -1.2]), cases["parity-complete, 120 menu"])]:
    P(f"   witness {nm:42s} w = {wv}: margins {[float(np.round(wv @ f, 3)) for f in need]}")

P("\n=== Part F: componentwise dominance (monotone generalisation of the theorem) ===")
def dom(x, y): return bool(np.all(x >= y - 1e-9))
for a_, b_ in [("decuplet (10,1,3)", "RR sextet"), ("decuplet (10,1,3)", "sextet in 10"), ("decuplet (10,1,3)", "sextet in 126"),
               ("(15,2,2) sym", "(1,2,2) sym"), ("(15,2,2) 120", "(1,2,2) 120")]:
    P(f"   {a_} >= {b_} in every channel: {dom(vec[a_], vec[b_])}   ({np.round(vec[a_], 3)} vs {np.round(vec[b_], 3)})")

P("\n=== Part G: a channel outside so(10): the u(8)_R (15,1,3) channel ===")
PRR = PR @ PR.conj().T
gens = [1j*(X @ PRR) @ Y for X in k6 for Y in JR]          # anti-Hermitian, act on 8_R only
Gm = np.real(np.array([[-np.trace(gi @ gj) for gj in gens] for gi in gens]))
ww, UU = np.linalg.eigh(Gm); keep = ww > 1e-9
basis = [sum(UU[j, i]*gens[j] for j in range(len(gens)))/np.sqrt(ww[i]) for i in range(len(ww)) if keep[i]]
nk6 = float(np.real(-np.trace(k6[0] @ k6[0])))
basis = [X*np.sqrt(nk6) for X in basis]                     # same trace norm on the 16 as an so(10) generator
P("dimension of the channel:", len(basis), "; anti-Hermitian:", all(np.allclose(X, -X.conj().T) for X in basis))
C153 = casR(basis)
P(f"   leak out of RR: {leak(C153, QRR):.1e}; out of LR-sym: {leak(C153, QLRs):.1e}")
for nm in ["decuplet (10,1,3)", "RR sextet", "(1,2,2) sym", "(15,2,2) sym"]:
    P(f"   C_(15,1,3) on {nm:20s} = {ev(C153, st[nm]):.4f}")
d_or = ev(C153, st["RR sextet"]) - ev(C153, st["decuplet (10,1,3)"]); d_iv = ev(C153, st["(15,2,2) sym"]) - ev(C153, st["(1,2,2) sym"])
wg = np.array([1, .5, .5, 0])
for w153 in [0, 1, 2, 3]:
    P(f"   all-positive weights: gauge (1,.5,.5,0) + {w153} x (15,1,3): orientation {wg @ F['or R-only (RRsext-dec)'] + w153*d_or:7.3f},"
      f" (iv) {wg @ F['(iv) sym'] + w153*d_iv:7.3f}")
open(sys.argv[1] if len(sys.argv) > 1 else "ref_a_checks_out.txt", "w").write("\n".join(out) + "\n")

P("\n=== Part H: H6 plus a parity-ODD sector weight (chi_minus-type, b on 8_R, -b on 8_L), both Majorana blocks ===")
# sector weight W = b (P_R - P_L) on the 16 induces RR: +2b, LL: -2b, LR: 0 (Dirac block untouched)
Wsec = PR @ PR.conj().T - PL @ PL.conj().T
Rsec = R(Wsec)
P(f"   sector weight on the Dirac block LR-sym (should be 0): {np.linalg.norm(Rsec @ QLRs, 2):.1e}")
for (aa, bb) in [(1, -0.1), (1, -1), (1, -10), (1, -100), (-1, -1), (1, +1)]:
    Mop = aa*T + bb*Rsec
    wM2, uM2 = np.linalg.eigh(comp(Mop, QMaj))
    u0 = QMaj @ uM2[:, 0]
    c6_0 = ev(C6, u0); inR = np.linalg.norm(QRR.conj().T @ u0)**2
    sext = [wM2[i] for i in range(len(wM2)) if abs(ev(C6, QMaj @ uM2[:, i]) - 5) < 1e-6]
    decs = [wM2[i] for i in range(len(wM2)) if abs(ev(C6, QMaj @ uM2[:, i]) - 9) < 1e-6]
    P(f"   a={aa:+}, b={bb:+}: lowest Majorana level {wM2[0]:9.3f} has C6={c6_0:.3f}, weight in RR {inR:.3f};"
      f" min sextet {min(sext):9.3f}, min decuplet {min(decs):9.3f}; orientation right: {min(sext) > min(decs) + 1e-9}")
open(sys.argv[1] if len(sys.argv) > 1 else "ref_a_checks_out.txt", "w").write("\n".join(out) + "\n")
