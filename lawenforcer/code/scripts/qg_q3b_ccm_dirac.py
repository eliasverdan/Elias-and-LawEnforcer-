# Q3b: the Chamseddine-Connes-Mukhanov two-sided identity on the derived module with the finite Dirac operator of reading A.
# Finite model of the manifold part: [D_M, Z] -> sum_mu gamma^mu (x) Z_mu with Z_mu = dZ(dy_mu, dy'_mu) exact; [gamma_M D_F, Z] -> gamma_M (x) K.
# All Q3b prints prefixed '## Q3b'.
import json, itertools
import numpy as np
import fst_check2 as F
from fst_check2 import C, Cinv, P4, P4b, g6, g4, I8, I4, close, Jvec
import cl_onefamily as CL
np.set_printoptions(precision=4, suppress=True, linewidth=170)
rng = np.random.default_rng(3)
N = 32
out = {}
def P(*a): print("## Q3b", *a, flush=True)
def prod(ms, n):
    Pm = np.eye(n, dtype=complex)
    for m in ms: Pm = Pm @ m
    return Pm
# ---------- the two Clifford algebras on the derived module (as in qg_q3_ccm.py) ----------
Gm = [g6[0] @ g6[a] for a in range(1, 6)]                  # C_- on C^8, kappa = -1
Gp = [1j * g for g in g4] + [prod(g4, 4)]                  # C_+ on C^4, kappa = +1
def slash(G, y): return sum(yi * g for yi, g in zip(y, G))
def Jc(X): return C @ np.conj(X) @ Cinv
def E_of(y, yp, sgn): return P4 @ np.kron(I8, 0.5 * (I4 + slash(Gp, y))) + P4b @ np.kron(0.5 * (I8 + sgn * 1j * slash(Gm, yp)), I4)
def dE_of(dy, dyp, sgn): return P4 @ np.kron(I8, 0.5 * slash(Gp, dy)) + P4b @ np.kron(0.5 * sgn * 1j * slash(Gm, dyp), I4)
def Z_of(y, yp, sgn): E = E_of(y, yp, sgn); return 2 * E @ Jc(E) - np.eye(N)
def dZ_of(y, yp, dy, dyp, sgn): E = E_of(y, yp, sgn); dE = dE_of(dy, dyp, sgn); return 2 * (dE @ Jc(E) + E @ Jc(dE))
def eps5(y, ds): return np.linalg.det(np.array([y] + list(ds)))
def tangent(y): d = rng.normal(size=5); return d - (d @ y) * y
# ---------- Euclidean spinor Clifford algebra ----------
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0]).astype(complex)
gam = [np.kron(sx, sx), np.kron(sx, sy), np.kron(sx, sz), np.kron(sy, np.eye(2))]
gM = gam[0] @ gam[1] @ gam[2] @ gam[3]
assert all(close(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * np.eye(4) * (a == b)) for a in range(4) for b in range(4)) and close(gM, gM.conj().T) and close(gM @ gM, np.eye(4))
cliff = [("1", np.eye(4, dtype=complex))] + [(f"g{m+1}", gam[m]) for m in range(4)] + [(f"g{m+1}{n+1}", gam[m] @ gam[n]) for m in range(4) for n in range(m + 1, 4)] \
        + [(f"g{m+1}gM", gam[m] @ gM) for m in range(4)] + [("gM", gM)]
assert len(cliff) == 16 and all(abs(np.trace(A.conj().T @ B) - 4 * (i == j)) < 1e-12 for i, (_, A) in enumerate(cliff) for j, (_, B) in enumerate(cliff))
def decompose(T4): return {name: np.trace(A.conj().T @ T4) / 4 for name, A in cliff}
def by_type(coeffs):
    grp = {"scalar": ["1"], "vector": ["g1", "g2", "g3", "g4"], "2-form": [c for c in coeffs if len(c) == 3 and c[1:].isdigit()],
           "axial": [c for c in coeffs if c.endswith("gM") and c != "gM"], "gM": ["gM"]}
    return {k: max(abs(coeffs[c]) for c in v) for k, v in grp.items()}
# ---------- the model trace ----------
def T_model(Z, Zmu, K):
    Zt = np.kron(np.eye(4), Z); DZ = sum(np.kron(gam[m], Zmu[m]) for m in range(4)) + np.kron(gM, K)
    Tf = Zt @ np.linalg.matrix_power(DZ, 4) / 24.0
    return np.array([[np.trace(Tf[i * N:(i + 1) * N, j * N:(j + 1) * N]) / N for j in range(4)] for i in range(4)])
def T_orders(Z, Zmu, K):
    ts = np.array([-2.0, -1.0, 0.0, 1.0, 2.0]); Ts = np.array([T_model(Z, Zmu, t * K) for t in ts])   # degree-4 polynomial in t
    V = np.vander(ts, 5, increasing=True); coef = np.linalg.solve(V, Ts.reshape(5, -1)).reshape(5, 4, 4)
    return coef   # coef[k] = T_k, the part with k factors of K
# ---------- point, frames, operators ----------
y0 = rng.normal(size=5); y0 /= np.linalg.norm(y0); yp0 = rng.normal(size=5); yp0 /= np.linalg.norm(yp0)
dys = [tangent(y0) for _ in range(4)]; dyps = [tangent(yp0) for _ in range(4)]
e1, e2 = eps5(y0, dys), eps5(yp0, dyps)
D_yuk = CL.D_dir1; D_maj = CL.D_maj1 / np.sqrt(2)        # one-family Yukawa block (m_u = 0.105, m_d = 0.227) and Majorana line of norm 1 (w = 1)
D_gen = F.__dict__.get("D_dir", None)
import fst_check3 as F3
D_gen = F3.D_dir                                            # generic negative-block vector (fst_check3), for robustness
for name, D in (("Yukawa", D_yuk), ("Majorana", D_maj), ("generic", D_gen)):
    P(f"operator {name}: Hermitian {close(D, D.conj().T)}, J-real {close(Jc(D), D)}, odd w.r.t. gamma_F {close(F.chi @ D, -D @ F.chi)}, norm {np.linalg.norm(D):.4f}")
# analytic dZ check
h = 1e-6; Zc = Z_of(y0, yp0, -1)
fd = (Z_of(y0 + h * dys[0], yp0 + h * dyps[0], -1) - Z_of(y0 - h * dys[0], yp0 - h * dyps[0], -1)) / (2 * h)
P(f"analytic dZ vs central difference: relative residual {np.linalg.norm(fd - dZ_of(y0, yp0, dys[0], dyps[0], -1)) / np.linalg.norm(fd):.1e}; Z^2 = 1 {close(Zc @ Zc, np.eye(N))}")
results = {}
for sgn, conv in ((-1, "a = b convention (E' = (1 - iY')/2)"), (+1, "paper convention (E' = (1 + iY')/2)")):
    Z = Z_of(y0, yp0, sgn); Zmu = [dZ_of(y0, yp0, dys[m], dyps[m], sgn) for m in range(4)]
    # Q3b.1 control
    T0 = T_model(Z, Zmu, 0 * Z); c0 = decompose(T0); typ = by_type(c0)
    anti = sum(np.linalg.det(np.eye(4)[list(p)]) * np.trace(Z @ Zmu[p[0]] @ Zmu[p[1]] @ Zmu[p[2]] @ Zmu[p[3]]) for p in itertools.permutations(range(4))) / N / 24
    P(f"[{conv}] Q3b.1 control K = 0: gM coefficient {c0['gM']:.6f}; antisymmetrised trace {anti:.6f}; eps(y,dy) = {e1:.4f}, eps(y',dy') = {e2:.4f}; "
      f"other coefficients by type: " + ", ".join(f"{k} {v:.2e}" for k, v in typ.items() if k != "gM"))
    # separate a and b by varying only y or only y'
    Zmu_y = [dZ_of(y0, yp0, dys[m], 0 * dyps[m], sgn) for m in range(4)]; Zmu_yp = [dZ_of(y0, yp0, 0 * dys[m], dyps[m], sgn) for m in range(4)]
    a = decompose(T_model(Z, Zmu_y, 0 * Z))["gM"] / e1; b = decompose(T_model(Z, Zmu_yp, 0 * Z))["gM"] / e2
    P(f"[{conv}]        a = {a:.6f}, b = {b:.6f}; a eps + b eps' = {a * e1 + b * e2:.6f} (equals the gM coefficient: {abs(a * e1 + b * e2 - c0['gM']) < 1e-8})")
    results[conv] = {"a": str(a), "b": str(b), "control_other_max": max(v for k, v in typ.items() if k != "gM")}
    for dname, D in (("Yukawa", D_yuk), ("Majorana", D_maj), ("Yukawa + Majorana", D_yuk + D_maj), ("generic Yukawa", D_gen)):
        K = D @ Z - Z @ D
        pureK2 = np.trace(Z @ K @ K) / N; pureK4 = np.trace(Z @ np.linalg.matrix_power(K, 4)) / N
        coef = T_orders(Z, Zmu, K)
        line = []
        for k in range(1, 5):
            ck = decompose(coef[k]); tk = by_type(ck)
            line.append(f"k={k}: " + ", ".join(f"{t} {v:.2e}" for t, v in tk.items()))
        P(f"[{conv}] {dname}: ||K|| = {np.linalg.norm(K):.3f}; Q3b.2 pure-K: tr(Z K^2)/N = {pureK2:.2e}, tr(Z K^4)/N = {pureK4:.2e}; Q3b.3 mixed terms, max |coefficient| by Clifford type: " + " | ".join(line))
        P(f"[{conv}] {dname}: gM coefficient with K: {decompose(sum(coef))['gM']:.6f} vs without {c0['gM']:.6f}")
        results[conv][dname] = {"K2": str(pureK2), "K4": str(pureK4), "orders": [by_type(decompose(coef[k])) for k in range(5)]}
    # Q3b.4 scaling with the mass scale
    sc = []
    for m in (1.0, 0.1, 0.01):
        K = m * (D_yuk @ Z - Z @ D_yuk); coef = T_orders(Z, Zmu, K)
        sc.append((m, [max(by_type(decompose(coef[k])).values()) for k in range(1, 5)]))
    P(f"[{conv}] Q3b.4 scaling, max |coefficient| of the k = 1..4 parts for D_F scaled by m: " + "; ".join(f"m = {m}: " + ", ".join(f"{v:.2e}" for v in vals) for m, vals in sc))
    results[conv]["scaling"] = [(m, [float(v) for v in vals]) for m, vals in sc]
# Q3b.5 commutation with the represented Clifford algebras and with Z
def pi_p(a): return P4 @ np.kron(I8, a)
def pi_m(b): return P4b @ np.kron(b, I4)
for dname, D in (("Yukawa", D_yuk), ("Majorana", D_maj), ("generic Yukawa", D_gen)):
    cp = max(np.linalg.norm(D @ pi_p(a) - pi_p(a) @ D) for a in Gp); cm = max(np.linalg.norm(D @ pi_m(b) - pi_m(b) @ D) for b in Gm)
    cz = np.linalg.norm(D @ Zc - Zc @ D)
    P(f"Q3b.5 {dname}: max ||[D_F, pi(C_+ generator)]|| = {cp:.3f}, max ||[D_F, pi(C_- generator)]|| = {cm:.3f}, ||[D_F, Z]|| = {cz:.3f} (norm of D_F {np.linalg.norm(D):.3f})")

# ---------- alignment check (INFORMATIVE, not frozen): sphere point y aligned with the Yukawa direction of the generic block ----------
yal = np.concatenate([F3.y, [0.0]]); yal /= np.linalg.norm(yal)
for label, ypt in (("aligned y = d/|d|", yal), ("generic y0", y0)):
    Zal = Z_of(ypt, yp0, -1); dal = [tangent(ypt) for _ in range(4)]
    Zmu_al = [dZ_of(ypt, yp0, dal[m], dyps[m], -1) for m in range(4)]
    Kal = D_gen @ Zal - Zal @ D_gen; coef = T_orders(Zal, Zmu_al, Kal)
    P(f"alignment check, generic Hermitian block, {label}: odd-order maxima: k=1 " + ", ".join(f"{t} {v:.2e}" for t, v in by_type(decompose(coef[1])).items()) + " | k=3 " + ", ".join(f"{t} {v:.2e}" for t, v in by_type(decompose(coef[3])).items()))
out.update(results=results, eps=(e1, e2))
json.dump(out, open("../results/qg_q3b_numbers.json", "w"), indent=1, default=str)
P("saved ../results/qg_q3b_numbers.json")
