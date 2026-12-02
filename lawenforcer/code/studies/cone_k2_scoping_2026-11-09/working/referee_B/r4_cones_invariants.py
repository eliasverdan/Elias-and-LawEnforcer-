"""Referee B, check 4 (9 Nov 2026): B secs. 2.1-2.2 and 3.4.

(a) C1 and C2 as the two Schur components of the one dimension-five structure: C2 = (P10 + P6)(z z^T) = z z^T and
    C1 = (P10 - P6)(z z^T) (the colour swap), z = vec X; Takagi values of each.
(b) The record's one-loop gauge dressing (crux prop:dressing, l.1975-1981; RS l.2184-2198) applied to the composite
    block C2(X) = vec(X) vec(X)^T: rank of H + eps D(H) on the product and the entangled X.
(c) Invariant counts by the Racah formula (exact integer arithmetic on weights; Weyl group S4 x S2 x S2):
    - quartic invariants of X_R alone of bidegree (4,0), (3,1), (2,2);
    - PS invariants linear in X_L (or X_L^*) at dimension 3 and 4 with X_R, X_R^*, Phi, Phi^*, in both conventions
      (X_R in (4bar,1,2) with X_L in (4,2,1) [TS l.177]; X_R in (4,1,2) with X_L in (4,2,1) [TJ l.82, l.91]);
    - the same with the fermion-bilinear partner psi_L N (y_N' (psi_L . X_L^*) N): gauge-invariant iff ... (counted).
(d) P1 tree level: Hessian of V = -mu^2 t + alpha t^2 + beta q (X_R alone) at the product vacuum, beta < 0.
Run: py -3.11 -B r4_cones_invariants.py > r4_cones_invariants_output.txt
"""
import itertools
from fractions import Fraction
from collections import Counter
import numpy as np

rng = np.random.default_rng(1109)

# ------------------------------------------------------------------ (a) Schur components of z z^T
I8 = np.eye(8)
idx = lambda I, a: 2 * I + a
SWc = np.zeros((64, 64))   # colour swap on C^8 (x) C^8: (I a)(J b) -> (J a)(I b)
SWw = np.zeros((64, 64))   # weak swap: (I a)(J b) -> (I b)(J a)
for I, a, J, b in itertools.product(range(4), range(2), range(4), range(2)):
    src = idx(I, a) * 8 + idx(J, b)
    SWc[idx(J, a) * 8 + idx(I, b), src] = 1
    SWw[idx(I, b) * 8 + idx(J, a), src] = 1
SYM = 0.5 * (np.eye(64) + SWc @ SWw)            # full swap = colour swap x weak swap
P10 = 0.25 * (np.eye(64) + SWc) @ (np.eye(64) + SWw)   # Sym2(C4) (x) Sym2(C2)
P6 = 0.25 * (np.eye(64) - SWc) @ (np.eye(64) - SWw)    # Lam2(C4) (x) Lam2(C2)
assert np.allclose(P10 + P6, SYM)


def takagi(H):
    return np.sort(np.linalg.svd(H, compute_uv=False))[::-1]


print("(a) C1 AND C2 AS SCHUR COMPONENTS OF THE DIMENSION-FIVE STRUCTURE")
for name, X in (("product", np.outer([0, 0, 0, 1], [1, 0]).astype(complex)),
                ("entangled", np.array([[1, 0], [0, 1], [0, 0], [0, 0]], complex) / np.sqrt(2)),
                ("random", None)):
    if X is None:
        X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
        X /= np.linalg.norm(X)
    z = X.reshape(8)
    zz = np.kron(z, z)
    C2 = ((P10 + P6) @ zz).reshape(8, 8)
    C1 = ((P10 - P6) @ zz).reshape(8, 8)
    H1 = np.array([[X[Jb // 2, Ia % 2] * X[Ia // 2, Jb % 2] for Jb in range(8)] for Ia in range(8)])
    s = np.linalg.svd(X, compute_uv=False)
    print(f"    {name:9s}: |C2 - zz^T| = {np.abs(C2 - np.outer(z, z)).max():.1e}; |C1 - colourswap(X)| ="
          f" {np.abs(C1 - H1).max():.1e}; Takagi C2 {np.round(takagi(C2)[:4], 6)}; Takagi C1"
          f" {np.round(takagi(C1)[:4], 6)} vs (x^2,y^2,xy,xy) = {np.round(sorted([s[0]**2, s[1]**2, s[0]*s[1], s[0]*s[1]])[::-1], 6)}")

# ------------------------------------------------------------------ (b) dressing of the composite block
def gens(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; out.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; out.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex); m[:k, :k] = np.eye(k); m[k, k] = -k
        out.append(m / np.sqrt(2 * k * (k + 1)))
    return out


T8 = [(0.568, np.kron(T, np.eye(2))) for T in gens(4)] + [(0.541, np.kron(np.eye(4), t)) for t in gens(2)]


def dress(H):
    return sum(gg ** 2 * T @ H @ T.T for gg, T in T8)


print()
print("(b) RECORD'S ONE-LOOP DRESSING D(H) = sum g_A^2 T_A H T_A^T APPLIED TO THE COMPOSITE BLOCK C2(X) = vec X vec X^T")
for name, X in (("product", np.outer([0, 0, 0, 1], [1, 0]).astype(complex)),
                ("entangled", np.array([[1, 0], [0, 1], [0, 0], [0, 0]], complex) / np.sqrt(2)),
                ("partly entangled", np.array([[0.9, 0], [0, np.sqrt(1 - 0.81)], [0, 0], [0, 0]], complex))):
    z = X.reshape(8)
    H = np.outer(z, z)
    for eps in (1e-2,):
        s = takagi(H + eps * dress(H))
        print(f"    {name:16s} eps={eps}: Takagi values of H + eps D(H): {np.array2string(s[:5], precision=3)}"
              f"  rank {np.sum(s > 1e-10 * s[0])}")
print("    => on C2 rank one is kinematic at tree level only; the one-loop gauge dressing raises an entangled X's block")
print("       to rank four, as on the linear arena (COMPUTER-ASSISTED; the dressing is the record's, applied unchanged).")

# ------------------------------------------------------------------ (c) invariant counting (Racah formula)
# weight of one field component: (su4 4-vector, 2*T3L, 2*T3R); su4 weights compared modulo (1,1,1,1)
def rep_weights(kind):
    """kind = 'su4,dimL,dimR' with su4 in {'4', '4b', '1'}; weights (su4 4-vector, 2 T3L, 2 T3R)."""
    s4, dL, dR = kind.split(',')
    if s4 == '4':
        w4 = [tuple(1 if k == I else 0 for k in range(4)) for I in range(4)]
    elif s4 == '4b':
        w4 = [tuple(-1 if k == I else 0 for k in range(4)) for I in range(4)]
    else:
        w4 = [(0, 0, 0, 0)]
    wl = [1, -1] if dL == '2' else [0]
    wr = [1, -1] if dR == '2' else [0]
    return [(a, b, c) for a in w4 for b in wl for c in wr]


def conj(ws):
    return [(tuple(-x for x in w), -a, -b) for (w, a, b) in ws]


def add(u, v):
    return (tuple(x + y for x, y in zip(u[0], v[0])), u[1] + v[1], u[2] + v[2])


def sym_power(ws, k):
    out = Counter()
    for comb in itertools.combinations_with_replacement(range(len(ws)), k):
        acc = ((0, 0, 0, 0), 0, 0)
        for c in comb:
            acc = add(acc, ws[c])
        out[acc] += 1
    return out


def tensor(c1, c2):
    out = Counter()
    for u, m in c1.items():
        for v, n in c2.items():
            out[add(u, v)] += m * n
    return out


def normalise(w):
    s = Fraction(sum(w[0]), 4)
    return (tuple(Fraction(x) - s for x in w[0]), w[1], w[2])


rho4 = (3, 2, 1, 0)
W4 = []
for p in itertools.permutations(range(4)):
    sign = 1
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]:
                sign = -sign
    W4.append((p, sign))


def n_invariants(counter):
    mult = Counter()
    for w, m in counter.items():
        mult[normalise(w)] += m
    tot = 0
    for p, s4 in W4:
        wr = tuple(rho4[p[i]] for i in range(4))
        d4 = tuple(r - x for r, x in zip(rho4, wr))     # rho - w(rho), sums to zero
        for sL in (1, -1):
            for sR in (1, -1):
                dL = 1 - sL * 1     # rho_SU2 = 1 in units of 2*T3
                dR = 1 - sR * 1
                key = (tuple(Fraction(x) for x in d4), dL, dR)
                tot += s4 * sL * sR * mult.get(key, 0)
    return tot


# sanity: 8 (x) 8bar contains one singlet; Sym2(8) (x) Sym2(8bar) for X_R gives t^2 and q
XR = rep_weights('4b,1,2')
c88 = tensor(Counter({w: 1 for w in XR}), Counter({w: 1 for w in conj(XR)}))
print()
print("(c) INVARIANT COUNTS (Racah formula, exact)")
print(f"    sanity: 8 (x) 8bar -> {n_invariants(c88)} singlet (expected 1)")
for (a, b) in ((4, 0), (3, 1), (2, 2), (1, 3), (0, 4)):
    c = tensor(sym_power(XR, a) if a else Counter({((0, 0, 0, 0), 0, 0): 1}),
               sym_power(conj(XR), b) if b else Counter({((0, 0, 0, 0), 0, 0): 1}))
    print(f"    X_R alone, bidegree ({a},{b}) in (X_R, X_R^*): {n_invariants(c)} invariant(s)")

ONE = Counter({((0, 0, 0, 0), 0, 0): 1})


def count_linear_XL(XRk, XLk, total_deg):
    XRw = rep_weights(XRk)
    XLw = rep_weights(XLk)
    PH = rep_weights('1,2,2')
    res = {}
    for lead_name, lead in (("X_L", XLw), ("X_L^*", conj(XLw))):
        for degs in itertools.product(range(total_deg), repeat=4):
            if sum(degs) != total_deg - 1:
                continue
            parts = [sym_power(XRw, degs[0]) if degs[0] else ONE,
                     sym_power(conj(XRw), degs[1]) if degs[1] else ONE,
                     sym_power(PH, degs[2]) if degs[2] else ONE,
                     sym_power(conj(PH), degs[3]) if degs[3] else ONE]
            c = Counter({w: 1 for w in lead})
            for p in parts:
                c = tensor(c, p)
            n = n_invariants(c)
            if n:
                res[(lead_name,) + degs] = n
    return res


for conv, (xr, xl) in (("X_R (4bar,1,2), X_L (4,2,1) [TS l.177]", ('4b,1,2', '4,2,1')),
                       ("X_R (4,1,2), X_L (4,2,1) [TJ l.82, l.91]", ('4,1,2', '4,2,1'))):
    for deg in (3, 4):
        r = count_linear_XL(xr, xl, deg)
        txt = ", ".join(f"{k[0]} X_R^{k[1]} X_R*^{k[2]} Phi^{k[3]} Phi*^{k[4]}: {v}" for k, v in r.items()) or "none"
        print(f"    {conv}: invariants linear in X_L at dimension {deg}: {txt}")

# the Yukawa partner: is (psi_L . X_L^*) N (psi_L in (4,2,1), N singlet) a dimension-four invariant linear in X_L?
psiL = rep_weights('4,2,1')
for conv, xl in (("X_L (4,2,1)", '4,2,1'),):
    XLw = rep_weights(xl)
    c1 = tensor(Counter({w: 1 for w in psiL}), Counter({w: 1 for w in conj(XLw)}))
    c2 = tensor(Counter({w: 1 for w in psiL}), Counter({w: 1 for w in XLw}))
    print(f"    fermion partner, {conv}: psi_L X_L^* N invariants = {n_invariants(c1)}, psi_L X_L N = {n_invariants(c2)}"
          "  (N a gauge singlet)")

# ------------------------------------------------------------------ (d) P1 tree level
print()
print("(d) P1 TREE LEVEL: Hessian of V = -mu^2 t + alpha t^2 + beta q at the product vacuum (X_R alone)")
for alpha, beta in ((0.05, -0.01), (0.05, -1e-4)):
    mu2 = 1.0
    tv = mu2 / (2 * (alpha + beta))           # t at the minimum along the product ray
    def Vf(phi):
        X = (phi[:8] + 1j * phi[8:]).reshape(4, 2) / np.sqrt(2)
        M = X.conj().T @ X
        t = np.trace(M).real
        return -mu2 * t + alpha * t * t + beta * np.trace(M @ M).real
    X0 = np.zeros((4, 2), complex); X0[3, 0] = np.sqrt(tv)
    z = X0.reshape(8); phi0 = np.sqrt(2) * np.concatenate([z.real, z.imag])
    h = 1e-4
    Hm = np.zeros((16, 16))
    for i in range(16):
        for j in range(16):
            e_i = np.zeros(16); e_i[i] = h
            e_j = np.zeros(16); e_j[j] = h
            Hm[i, j] = (Vf(phi0 + e_i + e_j) - Vf(phi0 + e_i - e_j) - Vf(phi0 - e_i + e_j) + Vf(phi0 - e_i - e_j)) / (4 * h * h)
    ev = np.sort(np.linalg.eigvalsh(Hm))
    print(f"    alpha={alpha}, beta={beta}: eigenvalues {np.array2string(ev, precision=6)}")
    print(f"      expected: zeros (Goldstones), shape modes at -2 beta t = {-2 * beta * tv:.6f}, radial 2 mu^2 = {2 * mu2:.6f}")
