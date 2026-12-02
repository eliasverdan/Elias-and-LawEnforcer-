"""Q3: does the derived finite geometry supply the Clifford data of the Chamseddine-Connes-Mukhanov quantisation
(C_+ = Cliff(+++++) ~ M_2(H), C_- = Cliff(-----) ~ M_4(C), Y^2 = kappa, Y* = kappa Y, one- and two-sided identities)?
All prints prefixed '##'."""
import json, itertools
import numpy as np
import fst_check2 as F
from fst_check2 import Gam, chi_p, chi_m, chi, C, Cinv, P4, P4b, g6, g4, chi6, chi4, I8, I4, close, real_dim
np.set_printoptions(precision=4, suppress=True, linewidth=160)
rng = np.random.default_rng(2)
out = {}
def P(*a): print("##", *a, flush=True)
N = 32
def prod(ms, n=None):
    if not ms: return np.eye(n, dtype=complex)
    Pm = np.eye(ms[0].shape[0], dtype=complex)
    for m in ms: Pm = Pm @ m
    return Pm
# ---------- Q3.1: the two Clifford algebras ----------
Gm = [g6[0] @ g6[a] for a in range(1, 6)]                        # five generators of Cl^0(6,0) on C^8 : Gamma_0 Gamma_a
Gp = [1j * g for g in g4] + [prod(g4)]                            # i Gamma_6..9 and the volume element, on C^4
def cliff_check(G, kappa):
    ok = all(close(G[a] @ G[b] + G[b] @ G[a], (2 * kappa * np.eye(G[0].shape[0]) if a == b else 0 * G[a])) for a in range(5) for b in range(5))
    herm = all(close(g.conj().T, kappa * g) for g in G)
    return ok, herm
okm, hm = cliff_check(Gm, -1); okp, hp = cliff_check(Gp, +1)
def gen_algebra_dim(G):
    els = []
    for r in range(0, 6):
        for S in itertools.combinations(range(5), r):
            els.append(prod([G[a] for a in S], G[0].shape[0]))
    return real_dim(els)
P(f"Q3.1: C_- candidate {{Gamma_0 Gamma_a}}: Clifford relations with kappa=-1 {okm}, (Gamma)^* = kappa Gamma {hm}, real algebra dimension {gen_algebra_dim(Gm)} (M_4(C) = 32)")
P(f"      C_+ candidate {{i Gamma_6..9, omega}}: Clifford relations with kappa=+1 {okp}, (Gamma)^* = kappa Gamma {hp}, real algebra dimension {gen_algebra_dim(Gp)} (M_2(H) = 16)")
# even part of C_+ w.r.t. the weak chirality = H+H (the derived algebra's weak part)
evenp = [prod([Gp[a] for a in S], 4) for r in (0, 2, 4) for S in itertools.combinations(range(5), r)]
P(f"      even part of C_+ (products of an even number of generators): real dimension {real_dim(evenp)} (H+H = 8); commutes with chi_4: {all(close(e @ chi4, chi4 @ e) for e in evenp)}")
P(f"      C_- = Cl^0(6,0) commutes with chi_6: {all(close(g @ chi6, chi6 @ g) for g in Gm)}  (it acts on each colour-chirality half as M_4(C))")
# ---------- Q3.2: one-sided identity per block ----------
def slash(G, y): return sum(yi * g for yi, g in zip(y, G))
def eps5(y, d1, d2, d3, d4):
    M = np.array([y, d1, d2, d3, d4]); return np.linalg.det(M)
def one_sided(G, kappa, trials=5):
    n = G[0].shape[0]; ratios = []
    for _ in range(trials):
        y = rng.normal(size=5); y /= np.linalg.norm(y)
        ds = [rng.normal(size=5) for _ in range(4)]
        ds = [d - (d @ y) * y for d in ds]                          # tangent to the sphere
        Y = slash(G, y); dY = [slash(G, d) for d in ds]
        tot = 0
        for perm in itertools.permutations(range(4)):
            sgn = np.linalg.det(np.eye(4)[list(perm)])
            tot = tot + sgn * Y @ dY[perm[0]] @ dY[perm[1]] @ dY[perm[2]] @ dY[perm[3]]
        tr = np.trace(tot) / n / 24.0                               # normalised trace, 1/n! with n = 4
        ratios.append(tr / eps5(y, *ds))
    return np.array(ratios)
rm = one_sided(Gm, -1); rp = one_sided(Gp, +1)
P(f"Q3.2: <Y dY^4>/(n! eps(y,dy)) for C_-: {np.round(rm, 6)} (constant, purely imaginary expected: sqrt(kappa) = i); for C_+: {np.round(rp, 6)} (constant, real expected)")
P(f"      |c_-| = {abs(rm[0]):.6f}, |c_+| = {abs(rp[0]):.6f}; c_-/c_+ = {rm[0]/rp[0]:.4f} (expect +-i)")
# the C_- one-sided constant on each colour-chirality half separately (the volume element of C_- is proportional to chi_6)
def one_sided_half(G, proj, trials=3):
    ratios = []
    for _ in range(trials):
        y = rng.normal(size=5); y /= np.linalg.norm(y)
        ds = [rng.normal(size=5) for _ in range(4)]; ds = [d - (d @ y) * y for d in ds]
        Y = slash(G, y); dY = [slash(G, d) for d in ds]; tot = 0
        for perm in itertools.permutations(range(4)):
            sgn = np.linalg.det(np.eye(4)[list(perm)])
            tot = tot + sgn * Y @ dY[perm[0]] @ dY[perm[1]] @ dY[perm[2]] @ dY[perm[3]]
        ratios.append(np.trace(proj @ tot) / np.trace(proj) / 24.0 / eps5(y, *ds))
    return np.array(ratios)
vol_m = prod(Gm); Pp6 = 0.5 * (np.eye(8) + chi6); Pm6 = 0.5 * (np.eye(8) - chi6)
P(f"      volume element Y_1...Y_5 of C_- = ({[ph for ph in (1,-1,1j,-1j) if close(vol_m, ph * chi6)]}) chi_6 : the two colour chiralities carry the two inequivalent irreps")
P(f"      one-sided constant of C_- on the chi_6=+1 half: {np.round(one_sided_half(Gm, Pp6), 6)}; on the chi_6=-1 half: {np.round(one_sided_half(Gm, Pm6), 6)}  (expect +-i on each half, cancelling on C^8)")
# also: Y^2 = kappa, Y^* = kappa Y
y = rng.normal(size=5); y /= np.linalg.norm(y)
Ym, Yp = slash(Gm, y), slash(Gp, y)
P(f"      Y^2 = kappa: C_- {close(Ym @ Ym, -np.eye(8))}, C_+ {close(Yp @ Yp, np.eye(4))}; Y^* = kappa Y: C_- {close(Ym.conj().T, -Ym)}, C_+ {close(Yp.conj().T, Yp)}")
# ---------- Q3.3: two-sided structure on the derived module ----------
def Jc(X): return C @ np.conj(X) @ Cinv
def E_of(y, yp):
    Yhat = slash(Gp, y)                                             # kappa=+1 block: Hermitian involution
    Yphat = 1j * slash(Gm, yp)                                      # kappa=-1 block: i Y' is a Hermitian involution
    return P4 @ np.kron(I8, 0.5 * (np.eye(4) + Yhat)) + P4b @ np.kron(0.5 * (np.eye(8) + Yphat), I4)
y0 = rng.normal(size=5); y0 /= np.linalg.norm(y0); yp0 = rng.normal(size=5); yp0 /= np.linalg.norm(yp0)
E = E_of(y0, yp0)
JEJ = Jc(E)
P(f"Q3.3: E projection: E^2=E {close(E @ E, E)}, E^dag=E {close(E, E.conj().T)}; [E, JEJ^-1] = 0 (order zero for the enlarged algebra): {close(E @ JEJ, JEJ @ E)}")
# order zero for the enlarged algebra C_+ (+) C_- in the CC representation
def pi_ext(a_p, a_m): return P4 @ np.kron(I8, a_p) + P4b @ np.kron(a_m, I4)
worst = 0.0
for _ in range(5):
    A1 = pi_ext(sum(rng.normal() * g for g in Gp + [np.eye(4)]), sum(rng.normal() * g for g in Gm + [np.eye(8)]))
    A2 = pi_ext(sum(rng.normal() * g for g in Gp + [np.eye(4)]), sum(rng.normal() * g for g in Gm + [np.eye(8)]))
    B = C @ A2.T @ Cinv
    worst = max(worst, np.linalg.norm(A1 @ B - B @ A1) / (np.linalg.norm(A1) * np.linalg.norm(B)))
P(f"      order zero [pi(a), J pi(b)^* J^-1] = 0 for the enlarged algebra C_+ (+) C_-: worst relative residual {worst:.1e}")
Z = 2 * E @ JEJ - np.eye(N)
P(f"      Z = 2 E J E J^-1 - 1: Z^2 = 1 {close(Z @ Z, np.eye(N))}, Z^dag = Z {close(Z, Z.conj().T)}, J Z J^-1 = Z {close(Jc(Z), Z)}, [Z, gamma_F] = 0 {close(Z @ chi, chi @ Z)}")
# antisymmetrised <Z dZ^4> as a function of (y, y') variations: expect a eps(y,dy) + b eps(y',dy')
def Z_of(y, yp):
    Ee = E_of(y, yp); return 2 * Ee @ Jc(Ee) - np.eye(N)
def dZ(y, yp, dy, dyp, h=1e-5):
    return (Z_of(y + h * dy, yp + h * dyp) - Z_of(y - h * dy, yp - h * dyp)) / (2 * h)
def two_sided(y, yp, dys, dyps):
    Zc = Z_of(y, yp); dZs = [dZ(y, yp, dys[i], dyps[i]) for i in range(4)]
    tot = 0
    for perm in itertools.permutations(range(4)):
        sgn = np.linalg.det(np.eye(4)[list(perm)])
        tot = tot + sgn * Zc @ dZs[perm[0]] @ dZs[perm[1]] @ dZs[perm[2]] @ dZs[perm[3]]
    return np.trace(tot) / N / 24.0
def tangent(y): d = rng.normal(size=5); return d - (d @ y) * y
# vary only y (dy' = 0), only y', and both
dys = [tangent(y0) for _ in range(4)]; dyps = [tangent(yp0) for _ in range(4)]
zeros = [np.zeros(5)] * 4
a = two_sided(y0, yp0, dys, zeros) / eps5(y0, *dys)
b = two_sided(y0, yp0, zeros, dyps) / eps5(yp0, *dyps)
both = two_sided(y0, yp0, dys, dyps)
P(f"      <Z dZ^4>/eps: varying y only: a = {a:.6f}; varying y' only: b = {b:.6f}; a = b: {abs(a - b) < 1e-4 * max(abs(a), 1e-12)}; a real: {abs(a.imag) < 1e-6}")
P(f"      mixed variation: <Z dZ^4> = {both:.6f} vs a eps(y,dy) + b eps(y',dy') = {a * eps5(y0, *dys) + b * eps5(yp0, *dyps):.6f} (equality means the two spheres contribute additively)")
# the other square root sqrt(kappa) = -i for the C_- block: E' = (1 - i Y')/2
def E_of2(y, yp):
    return P4 @ np.kron(I8, 0.5 * (np.eye(4) + slash(Gp, y))) + P4b @ np.kron(0.5 * (np.eye(8) - 1j * slash(Gm, yp)), I4)
def Z_of2(y, yp):
    Ee = E_of2(y, yp); return 2 * Ee @ Jc(Ee) - np.eye(N)
def two_sided2(y, yp, dys, dyps, h=1e-5):
    Zc = Z_of2(y, yp); dZs = [(Z_of2(y + h * dys[i], yp + h * dyps[i]) - Z_of2(y - h * dys[i], yp - h * dyps[i])) / (2 * h) for i in range(4)]
    tot = 0
    for perm in itertools.permutations(range(4)):
        sgn = np.linalg.det(np.eye(4)[list(perm)])
        tot = tot + sgn * Zc @ dZs[perm[0]] @ dZs[perm[1]] @ dZs[perm[2]] @ dZs[perm[3]]
    return np.trace(tot) / N / 24.0
a2 = two_sided2(y0, yp0, dys, zeros) / eps5(y0, *dys); b2 = two_sided2(y0, yp0, zeros, dyps) / eps5(yp0, *dyps)
P(f"      with the other square root (E' = (1 - iY')/2): a = {a2:.6f}, b = {b2:.6f}  (the relative sign of the two spheres is the choice of sqrt(kappa) = +-i, i.e. the orientation of the C_- sphere)")
out.update(Q31=dict(Cm=bool(okm and hm), Cp=bool(okp and hp), dim_m=gen_algebra_dim(Gm), dim_p=gen_algebra_dim(Gp)), Q32=dict(cm=str(rm[0]), cp=str(rp[0])),
           Q33=dict(a=str(a), b=str(b), both=str(both), a_other_root=str(a2), b_other_root=str(b2)))
json.dump(out, open("../results/qg_q3_numbers.json", "w"), indent=1, default=str)
P("saved ../results/qg_q3_numbers.json")
