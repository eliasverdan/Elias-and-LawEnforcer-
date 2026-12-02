# Q3c: structure of the matter correction to the two-sided volume identity on the derived module, and the frozen weak quantum.
# Same finite model as qg_q3b_ccm_dirac.py (exact dZ, Euclidean 4x4 gammas, a = b orientation convention).  All prints prefixed '## Q3c'.
import json, itertools
import numpy as np
import fst_check2 as F
from fst_check2 import C, Cinv, P4, P4b, g6, g4, I8, I4, close, Gam, chi, chi_p, chi_m
import cl_onefamily as CL
import fst_check3 as F3
np.set_printoptions(precision=4, suppress=True, linewidth=170)
rng = np.random.default_rng(7)
N = 32
out = {}
def P(*a): print("## Q3c", *a, flush=True)
def prod(ms, n):
    Pm = np.eye(n, dtype=complex)
    for m in ms: Pm = Pm @ m
    return Pm
Gm = [g6[0] @ g6[a] for a in range(1, 6)]
Gp = [1j * g for g in g4] + [prod(g4, 4)]                    # C_+ generators: the four vectors i g4[b] and the fifth, omega = chi4
def slash(G, y): return sum(yi * g for yi, g in zip(y, G))
def Jc(X): return C @ np.conj(X) @ Cinv
SGN = -1
def E_of(y, yp): return P4 @ np.kron(I8, 0.5 * (I4 + slash(Gp, y))) + P4b @ np.kron(0.5 * (I8 + SGN * 1j * slash(Gm, yp)), I4)
def dE_of(dy, dyp): return P4 @ np.kron(I8, 0.5 * slash(Gp, dy)) + P4b @ np.kron(0.5 * SGN * 1j * slash(Gm, dyp), I4)
def Z_of(y, yp): E = E_of(y, yp); return 2 * E @ Jc(E) - np.eye(N)
def dZ_of(y, yp, dy, dyp): E = E_of(y, yp); dE = dE_of(dy, dyp); return 2 * (dE @ Jc(E) + E @ Jc(dE))
def eps5(y, ds): return np.linalg.det(np.array([y] + list(ds)))
def tangent(y):
    d = rng.normal(size=5); d = d - (d @ y) * y; return d / np.linalg.norm(d)
def unit(v): return v / np.linalg.norm(v)
# ---------- spinor algebra ----------
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0]).astype(complex)
gam = [np.kron(sx, sx), np.kron(sx, sy), np.kron(sx, sz), np.kron(sy, np.eye(2))]
gM = gam[0] @ gam[1] @ gam[2] @ gam[3]
cliff = [("1", np.eye(4, dtype=complex))] + [(f"g{m+1}", gam[m]) for m in range(4)] + [(f"g{m+1}{n+1}", gam[m] @ gam[n]) for m in range(4) for n in range(m + 1, 4)] \
        + [(f"g{m+1}gM", gam[m] @ gM) for m in range(4)] + [("gM", gM)]
def decompose(T4): return {name: np.trace(A.conj().T @ T4) / 4 for name, A in cliff}
NV = ["g1", "g2", "g3", "g4"]; NA = ["g1gM", "g2gM", "g3gM", "g4gM"]; N2 = [n for n, _ in cliff if len(n) == 3 and n[1:].isdigit()]
def by_type(c): return {"scalar": abs(c["1"]), "vector": max(abs(c[n]) for n in NV), "2-form": max(abs(c[n]) for n in N2), "axial": max(abs(c[n]) for n in NA), "gM": abs(c["gM"])}
def T_model(Z, Zmu, K):
    Zt = np.kron(np.eye(4), Z); DZ = sum(np.kron(gam[m], Zmu[m]) for m in range(4)) + np.kron(gM, K)
    Tf = Zt @ np.linalg.matrix_power(DZ, 4) / 24.0
    return np.array([[np.trace(Tf[i * N:(i + 1) * N, j * N:(j + 1) * N]) / N for j in range(4)] for i in range(4)])
def T_orders(Z, Zmu, K):
    ts = np.array([-2.0, -1.0, 0.0, 1.0, 2.0]); Ts = np.array([T_model(Z, Zmu, t * K) for t in ts])
    V = np.vander(ts, 5, increasing=True); return np.linalg.solve(V, Ts.reshape(5, -1)).reshape(5, 4, 4)
def K_of(D, Z): return D @ Z - Z @ D
# ---------- Q3c.0: the blocks and their Clifford types ----------
D_A = CL.D_dir1; D_maj = CL.D_maj1 / np.sqrt(2); D_H = F3.D_dir
basisK = [1j * Gam[b] @ chi for b in range(6, 10)]          # J-real, Krein-self-adjoint fibre-vector directions: i Gamma(d) gamma_F
basisH = [1j * chi_p @ Gam[b] for b in range(6, 10)]        # J-real, Hermitian: i chi_+ Gamma(d)
def fit_real(basis, D):
    A = np.array([b.ravel() for b in basis]).T; Ar = np.vstack([A.real, A.imag]); tr = np.concatenate([D.ravel().real, D.ravel().imag])
    x, *_ = np.linalg.lstsq(Ar, tr, rcond=None); return x, np.linalg.norm(Ar @ x - tr) / np.linalg.norm(tr)
dA, resA = fit_real(basisK, D_A); dH, resH = fit_real(basisH, D_H)
P(f"Q3c.0 reading-A block in span{{i Gamma_b gamma_F}}: coefficients {np.round(dA, 4)}, relative residual {resA:.1e}; Hermitian block in span{{i chi_+ Gamma_b}}: coefficients {np.round(dH, 4)} (fst_check3 y = {np.round(F3.y, 4)}), residual {resH:.1e}")
P(f"      i chi_+ Gamma_b = 1 (x) Gp_b: {all(close(1j * chi_p @ Gam[6 + b], np.kron(I8, Gp[b])) for b in range(4))}; i Gamma_b gamma_F = 1 (x) Gp_b omega: {all(close(1j * Gam[6 + b] @ chi, np.kron(I8, Gp[b] @ Gp[4])) for b in range(4))}")
d5A = np.concatenate([dA, [0.0]]); d5H = np.concatenate([dH, [0.0]])
basis8 = [Gam[b] for b in range(6, 10)] + basisK
x8, res8 = fit_real(basis8, D_A)
P(f"      reading-A block in the full bidoublet span{{Gamma_b, i Gamma_b gamma_F}}: Gamma part {np.round(x8[:4], 4)}, i Gamma gamma_F part {np.round(x8[4:], 4)}, residual {res8:.1e} (the Gamma_b are colour-odd C_+ vectors, the i Gamma_b gamma_F colour-even C_+ bivectors)")
def kvec_A(y): return y[4] * d5A - (dA @ y[:4]) * np.eye(5)[4]          # K of the reading-A block is Gamma(k) with k = y5 d - (d.y) e5
y0 = unit(rng.normal(size=5)); yp0 = unit(rng.normal(size=5))
Z0 = Z_of(y0, yp0)
# vanishing loci of K
ycirc = np.concatenate([unit(np.cross(np.append(dA[:3], 0)[:3], rng.normal(size=3))), [0.0, 0.0]]) if False else None
w4 = rng.normal(size=4); w4 -= (w4 @ dA) / (dA @ dA) * dA; ycirc = np.concatenate([unit(w4), [0.0]])           # y perpendicular to d, y5 = 0
ypole = unit(d5A); ypoleH = unit(d5H)
for name, D, pts in (("reading-A", D_A, (("generic y0", y0), ("circle y _|_ d, y5 = 0", ycirc), ("pole y = d-hat", ypole))),
                     ("Hermitian", D_H, (("generic y0", y0), ("pole y = d-hat", ypoleH), ("circle of the reading-A block", ycirc)))):
    P(f"      ||K|| for the {name} block: " + "; ".join(f"{lab}: {np.linalg.norm(K_of(D, Z_of(y, yp0))):.3e}" for lab, y in pts))
# vector structure of K for the reading-A block: K restricted to the P4 half acts on the weak factor as Gamma(k) (x) (colour projector); test proportionality
Kx = K_of(D_A, Z0); kA = kvec_A(y0)
P(f"      reading-A block: k(y0) = y5 d - (d.y) e5 = {np.round(kA, 4)}; ||K|| = {np.linalg.norm(Kx):.4f}")
# ---------- frames ----------
def frame(y, yp): return [tangent(y) for _ in range(4)], [tangent(yp) for _ in range(4)]
dys, dyps = frame(y0, yp0)
e1, e2 = eps5(y0, dys), eps5(yp0, dyps)
zeros = [np.zeros(5)] * 4
blocks = (("reading-A Yukawa", D_A), ("Hermitian Yukawa", D_H), ("Majorana", D_maj), ("reading-A + Majorana", D_A + D_maj))
# ---------- Q3c.1: frozen weak quantum ----------
for lab, y in (("generic y0", y0), ("pole y = d-hat", ypole), ("circle", ycirc)):
    Z = Z_of(y, yp0); Zmu = [dZ_of(y, yp0, zeros[m], dyps[m]) for m in range(4)]
    line = []
    for name, D in blocks:
        coef = T_orders(Z, Zmu, K_of(D, Z)); mx = [max(by_type(decompose(coef[k])).values()) for k in range(1, 5)]
        line.append(f"{name}: k=1..4 max {', '.join(f'{v:.1e}' for v in mx)}")
    gM0 = decompose(T_orders(Z, Zmu, 0 * Z)[0])["gM"]
    P(f"Q3c.1 frozen weak quantum (dy = 0) at {lab}: gM coefficient {gM0:.6f} vs (1/2) eps' = {0.5 * e2:.6f}; " + " | ".join(line))
# ---------- Q3c.2: colour independence ----------
def c_of(D, y, yp, dys_, dyps_, names):
    Z = Z_of(y, yp); Zmu = [dZ_of(y, yp, dys_[m], dyps_[m]) for m in range(4)]
    c = decompose(T_orders(Z, Zmu, K_of(D, Z))[1]); return np.array([c[n] for n in names])
for name, D, names in (("reading-A (vector)", D_A, NV), ("Hermitian (axial)", D_H, NA)):
    cf = c_of(D, y0, yp0, dys, dyps, names); cn = c_of(D, y0, yp0, dys, zeros, names)
    P(f"Q3c.2 {name}: k=1 coefficients with colour variations {np.round(cf, 6)}; without {np.round(cn, 6)}; difference {np.linalg.norm(cf - cn):.2e}")
# ---------- Q3c.3: closed form ----------
def cands(k, y, dys_, dyps_):
    Weps = np.zeros(4)
    for p in itertools.permutations(range(4)):
        s = np.linalg.det(np.eye(4)[list(p)]); Weps[p[0]] += s * np.linalg.det(np.array([k, y, dys_[p[1]], dys_[p[2]], dys_[p[3]]]))
    W1 = np.array([sum((dys_[m] @ dys_[m]) * (k @ dys_[s]) for m in range(4)) for s in range(4)])
    W2 = np.array([sum((dys_[m] @ dys_[s]) * (k @ dys_[m]) for m in range(4)) for s in range(4)])
    X1 = np.array([sum((dyps_[m] @ dyps_[m]) * (k @ dys_[s]) for m in range(4)) for s in range(4)])
    X2 = np.array([sum((dyps_[m] @ dyps_[s]) * (k @ dys_[m]) for m in range(4)) for s in range(4)])
    return np.array([Weps, W1, W2, X1, X2]).T
frames = [frame(y0, yp0) for _ in range(3)]
for name, D, names, kk in (("reading-A (vector)", D_A, NV, kvec_A(y0)), ("Hermitian (axial)", D_H, NA, d5H)):
    A = np.vstack([cands(kk, y0, f[0], f[1]) for f in frames]); c = np.concatenate([c_of(D, y0, yp0, f[0], f[1], names) for f in frames])
    x, *_ = np.linalg.lstsq(A.astype(complex), c, rcond=None); res = np.linalg.norm(A @ x - c) / np.linalg.norm(c)
    xe, *_ = np.linalg.lstsq(A[:, :1].astype(complex), c, rcond=None); rese = np.linalg.norm(A[:, :1] @ xe - c) / np.linalg.norm(c)
    xd, *_ = np.linalg.lstsq(A[:, 1:].astype(complex), c, rcond=None); resd = np.linalg.norm(A[:, 1:] @ xd - c) / np.linalg.norm(c)
    P(f"Q3c.3 {name}: fit to (W_eps, W1, W2, X1, X2): coefficients {np.round(x, 6)}, relative residual {res:.2e}; W_eps alone: {np.round(xe, 6)} residual {rese:.2e}; delta-types alone: residual {resd:.2e}")
    out[name] = dict(coef=[str(v) for v in x], res=float(res), res_eps=float(rese), res_delta=float(resd))
# ---------- pure-type blocks (diagnostic added after the first run) ----------
dpure = unit(rng.normal(size=4))
D_vec = sum(dpure[b] * Gam[6 + b] for b in range(4))
D_biv = sum(dpure[b] * (1j * Gam[6 + b] @ chi) for b in range(4))
Zmu0 = [dZ_of(y0, yp0, dys[m], dyps[m]) for m in range(4)]
for name, D in (("pure Gamma(d), colour-odd vector type", D_vec), ("pure i Gamma(d) gamma_F, colour-even bivector type", D_biv)):
    K = K_of(D, Z0); coef = T_orders(Z0, Zmu0, K)
    line = " | ".join(f"k={k}: " + ", ".join(f"{t} {v:.1e}" for t, v in by_type(decompose(coef[k])).items()) for k in range(1, 5))
    P(f"      {name}: Krein-s.a. {close(chi_m @ D.conj().T @ chi_m, D)}, J-real {close(Jc(D), D)}, ||K|| = {np.linalg.norm(K):.3f}; " + line)
d5 = np.concatenate([dpure, [0.0]]); kp = y0[4] * d5 - (dpure @ y0[:4]) * np.eye(5)[4]
A = np.vstack([cands(kp, y0, f[0], f[1]) for f in frames]); c = np.concatenate([c_of(D_biv, y0, yp0, f[0], f[1], NV) for f in frames])
xe, *_ = np.linalg.lstsq(A[:, :1].astype(complex), c, rcond=None)
P(f"      pure bivector block: vector current = {np.round(xe, 6)} x W_eps(k), k = y5 d - (d.y) e5, residual {np.linalg.norm(A[:, :1] @ xe - c) / np.linalg.norm(c):.1e}")
# ---------- Q3c.4: sizes ----------
cA = c_of(D_A, y0, yp0, dys, dyps, NV); cH = c_of(D_H, y0, yp0, dys, dyps, NA)
gMc = decompose(T_orders(Z0, [dZ_of(y0, yp0, dys[m], dyps[m]) for m in range(4)], 0 * Z0)[0])["gM"]
P(f"Q3c.4 sizes at y0 with unit frames: |c| reading-A (norm {np.linalg.norm(D_A):.3f}) = {np.linalg.norm(cA):.4f}, Hermitian (norm {np.linalg.norm(D_H):.3f}) = {np.linalg.norm(cH):.4f}, volume term |gM| = {abs(gMc):.4f}; "
  f"on the exactness circle the reading-A vector term is {np.linalg.norm(c_of(D_A, ycirc, yp0, *frame(ycirc, yp0), NV)):.2e} and at the pole {np.linalg.norm(c_of(D_A, ypole, yp0, *frame(ypole, yp0), NV)):.4f}")
out.update(dA=dA.tolist(), dH=dH.tolist(), resA=float(resA), resH=float(resH), eps=(float(e1), float(e2)))
json.dump(out, open("../results/qg_q3c_numbers.json", "w"), indent=1, default=str)
P("saved ../results/qg_q3c_numbers.json")
