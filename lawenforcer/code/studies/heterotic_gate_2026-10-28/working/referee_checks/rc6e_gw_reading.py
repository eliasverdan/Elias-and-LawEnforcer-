"""Second referee, rc6e: claim 6 -- the radiative (Gildener-Weinberg-type) reading, with and without F-terms.

Leading log along a unit direction n (light mode chi = |chi| n):
    lambda(n; t) = lambda0(n) - t b(n),   t = ln(M_s^2/mu^2) in [0, L],
    lambda0 = x g^2 V_D + F(n),   b = (g^4/64pi^2) [3 Tr m_V^4 - 2 n_f (f/g)^4 cos^4 th S_F + s x^2 Tr m_S^4].
lambda(n; t) is the K11 indicator with L -> t, plus tree F-terms. The vacuum criterion at this order:
  * if min_n lambda(n; L) > 0 every quartic is positive at m_R: the fixed-|chi| comparison at L is meaningful and the
    global minimiser of lambda(.; L) is the vacuum direction;
  * otherwise some direction crosses zero first, at t_c = min{t : min_n lambda(n; t) = 0} < L: that direction (the
    argmin of lambda(.; t_c)) destabilises first (GW); the vev forms near mu_c = M_s exp(-t_c/2) > m_R.
  The note's "smallest tree quartic per unit one-loop coefficient destabilises first" is the second case:
  argmin_n lambda0(n)/b(n) over b > 0 = argmin of lambda(.; t_c).
F-terms on the light mode (Delta = cos th chi, Delta-bar = sin th e^{ia} conj chi), channel by channel, at |chi| = 1:
  X in R from Delta Delta:          w_R cos^4 th |P_R(chi (x) chi)|^2         [only (20',1,1) is level-allowed]
  X' in R from Delta-bar Delta-bar: w'_R sin^4 th |P_R(chi (x) chi)|^2       [a separate field; no cross term]
  Y in R from Delta Delta-bar:      w_R cos^2 th sin^2 th |P_R(chi (x) conj chi)|^2 = w_R (1-x)/4 f_db,R(chi)
  with w = |coupling|^2/g^2 in the PROJECTOR (unit-Clebsch) normalisation. Per-component couplings y (W = y Y Delta.Delta-bar
  for the singlet) give w_(1,1,1) = 30 |y/g|^2 and w_(1,1,5) = 10 |y/g|^2 (computed below).
"""
import sys
import time
import numpy as np
from scipy.optimize import minimize
import rc6_common as C

NRAND = int(sys.argv[1]) if len(sys.argv) > 1 else 30
rng = np.random.default_rng(77)
np.set_printoptions(precision=5, suppress=True)
I10, I3 = np.eye(10), np.eye(3)


# ---------------------------------------------------------------- projectors by Casimir eigenspaces (own basis)
def eig_projectors(gens):
    Cas = sum(g @ g for g in gens)
    Cas = 0.5 * (Cas + Cas.conj().T)
    w, U = np.linalg.eigh(Cas)
    out = {}
    for val in np.unique(np.round(w, 6)):
        idx = np.abs(w - val) < 1e-6
        out[float(val)] = U[:, idx] @ U[:, idx].conj().T
    return out


Pc_dd = eig_projectors([np.kron(t, I10) + np.kron(I10, t) for t in C.T10])                 # 10 x 10
Pc_db = eig_projectors([np.kron(t, I10) - np.kron(I10, t.conj()) for t in C.T10])          # 10 x 10bar
Ps_dd = eig_projectors([np.kron(l, I3) + np.kron(I3, l) for l in C.L3])                    # 3 x 3
Ps_db = eig_projectors([np.kron(l, I3) - np.kron(I3, l.conj()) for l in C.L3])             # 3 x 3bar
assert sorted(Pc_dd) == [6.0, 8.0, 12.0] and sorted(Pc_db) == [0.0, 4.0, 10.0]
assert sorted(Ps_dd) == [0.0, 2.0, 6.0] and sorted(Ps_db) == [0.0, 2.0, 6.0]
COL = {"20'": Pc_dd[6.0], "45": Pc_dd[8.0], "35": Pc_dd[12.0], "1": Pc_db[0.0], "15": Pc_db[4.0], "84": Pc_db[10.0]}
SDD = {0: Ps_dd[0.0], 1: Ps_dd[2.0], 2: Ps_dd[6.0]}
SDB = {0: Ps_db[0.0], 1: Ps_db[2.0], 2: Ps_db[6.0]}


def f_dd(psi, R, j):
    """|P_(R,j)(v (x) v)|^2 and gradient wrt psi."""
    v = C.to_complex(psi).reshape(10, 3)
    Pc, Ps = COL[R], SDD[j]
    X = np.einsum('km,ln->klmn', v, v).reshape(100, 9)
    Y = Pc @ X @ Ps.T
    Z = (Pc @ Y @ Ps.conj()).reshape(10, 10, 3, 3)
    # exact gradient: dF/dconj(v_km) = sum_ln Z[k,l,m,n] conj(v_ln) + sum_ln Z[l,k,n,m] conj(v_ln)
    g = np.einsum('klmn,ln->km', Z, v.conj()) + np.einsum('lknm,ln->km', Z, v.conj())
    g = g.reshape(30)
    return float(np.sum(np.abs(Y) ** 2)), np.concatenate([2 * g.real, 2 * g.imag])


def f_db(psi, R, j):
    """|P_(R,j)(v (x) conj v)|^2 and gradient wrt psi."""
    v = C.to_complex(psi).reshape(10, 3)
    Pc, Ps = COL[R], SDB[j]
    X = np.einsum('km,ln->klmn', v, v.conj()).reshape(100, 9)
    Y = Pc @ X @ Ps.T
    Z = (Pc @ Y @ Ps.conj()).reshape(10, 10, 3, 3)
    # dF/dconj(v_km) = sum_{l n} Z[k,l,m,n] v_ln (from conj(Y)) + sum_{k' m'} conj(Z)[k',k,m',m] v_k'm' (from Y)
    g = np.einsum('klmn,ln->km', Z, v) + np.einsum('lknm,ln->km', Z.conj(), v)
    g = g.reshape(30)
    return float(np.sum(np.abs(Y) ** 2)), np.concatenate([2 * g.real, 2 * g.imag])


# ---- gradient checks
p0 = C.random_psi(rng)
for fn, R, j in ((f_dd, "20'", 0), (f_db, "1", 2), (f_db, "15", 1)):
    val, gr = fn(p0, R, j)
    worst = 0
    for k in rng.choice(60, 6, replace=False):
        d = np.zeros(60); d[k] = 1e-6
        num = (fn(p0 + d, R, j)[0] - fn(p0 - d, R, j)[0]) / 2e-6
        worst = max(worst, abs(num - gr[k]))
    assert worst < 1e-7, (R, j, worst)
print("rc6e  F-term projectors (Casimir eigenspaces, own basis); analytic gradients checked by finite differences")

# ---- table cross-check against NOTE Sec. 3.3 (|Delta| = 1, Delta-bar = conj Delta for the DDbar rows) and LK
LK = C.locked_rank2()
names = ["D5", "CB", "KB", "KB-real", "rank-2"]
rows = [("dd", "20'", 0), ("db", "1", 0), ("db", "1", 1), ("db", "1", 2), ("db", "15", 0), ("db", "15", 1)]
note = {("dd", "20'", 0): [0, 0, 0, .167, 0], ("db", "1", 0): [.033] * 5, ("db", "1", 1): [.05, 0, .05, 0, .05],
        ("db", "1", 2): [.017, .067, .017, .067, .017], ("db", "15", 0): [.167, .167, 0, 0, .056],
        ("db", "15", 1): [.25, 0, 0, 0, .083]}
print("      channel        " + "".join(f"{n:>9s}" for n in names + ["LK"]) + "   max dev from the note's table")
for kind, R, j in rows:
    fn = f_dd if kind == "dd" else f_db
    vals = [fn(C.ORB[n], R, j)[0] for n in names] + [fn(LK, R, j)[0]]
    dev = max(abs(a - b) for a, b in zip(vals[:5], note[(kind, R, j)]))
    print(f"      {kind} ({R},1,{2 * j + 1})".ljust(21) + "".join(f"{x:9.4f}" for x in vals) + f"   {dev:.1e}")

# per-component normalisations
v = C.to_complex(C.random_psi(rng)).reshape(10, 3)
Gam = v.T @ v.conj()                                     # Gamma_mn = sum_k v_km conj(v_kn)
sing = abs(np.trace(Gam)) ** 2
S5 = 0.5 * (Gam + Gam.T) - np.trace(Gam) / 3 * np.eye(3)
psi_v = np.concatenate([v.reshape(30).real, v.reshape(30).imag])
print(f"      per-component normalisation: |Tr Gamma|^2 / f_db(1,1,1) = {sing / f_db(psi_v, '1', 0)[0]:.4f} (30); "
      f"|Gamma_sym,traceless|^2 / f_db(1,1,5) = {np.sum(np.abs(S5) ** 2) / f_db(psi_v, '1', 2)[0]:.4f} (10)")


# ---------------------------------------------------------------- the leading-log quartic with F-terms
class Quartic:
    def __init__(self, x, t, s=1, g2=0.5, fg=1.0, nf=3, w=None):
        self.ind = C.Indicator(x, g2=g2, fg=fg, nf=nf, s=s, L=t)
        self.x, self.g2 = x, g2
        self.w = w or {}
        c2 = (1 + np.sqrt(x)) / 2
        s2 = 1 - c2
        self.fac = {"dd": c2 ** 2, "dbdb": s2 ** 2, "db": c2 * s2}

    def value_grad(self, psi):
        val, grad = self.ind.value_grad(psi)
        for (kind, R, j), wt in self.w.items():
            if wt == 0:
                continue
            fn = f_db if kind == "db" else f_dd
            fv, fg_ = fn(psi, R, j)
            a = wt * self.g2 * self.fac[kind]
            val += a * fv
            grad = grad + a * fg_
        return val, grad

    def __call__(self, psi):
        return self.value_grad(psi / np.linalg.norm(psi))[0]


def starts_list(nrand=NRAND):
    starts = []
    for p in list(C.ORB.values()) + [LK]:
        starts.append(p.copy())
        for sc in (0.05, 0.3):
            z = p + sc * C.random_psi(rng)
            starts.append(z / np.linalg.norm(z))
    return starts + [C.random_psi(rng) for _ in range(nrand)]


def gmin(q, nrand=NRAND):
    f = C.fixed_norm(q.value_grad)
    best = (np.inf, None)
    for s0 in starts_list(nrand):
        res = minimize(f, s0, jac=True, method="L-BFGS-B", options={"maxiter": 4000, "gtol": 1e-10, "ftol": 1e-15})
        if res.fun < best[0]:
            best = (res.fun, res.x / np.linalg.norm(res.x))
    return best


def ratio_min(x, s, w, nrand=NRAND, **kw):
    """t_c = min over the sphere of lambda0(n)/b(n) (b > 0 everywhere here: 3 Tr m_V^4 >= 3*169/18 exceeds the
    Majorana term for these couplings). lambda0 = Quartic(t=0); b = Quartic(t=0) - Quartic(t=1)."""
    q0 = Quartic(x, 0.0, s=s, w=w, **kw)
    q1 = Quartic(x, 1.0, s=s, w=w, **kw)

    def f(psi):
        l0, g0 = q0.value_grad(psi)
        l1, g1 = q1.value_grad(psi)
        b, gb = l0 - l1, g0 - g1
        return l0 / b, (g0 * b - l0 * gb) / b ** 2

    best = (np.inf, None)
    bmin = np.inf
    for s0 in starts_list(nrand):
        res = minimize(f, s0, jac=True, method="L-BFGS-B", options={"maxiter": 4000, "gtol": 1e-12, "ftol": 1e-15})
        p = res.x / np.linalg.norm(res.x)
        l0, _ = q0.value_grad(p); l1, _ = q1.value_grad(p)
        bmin = min(bmin, l0 - l1)
        if res.fun < best[0]:
            best = (res.fun, p)
    return best[0], best[1], bmin


def name_of(psi):
    t = C.table(psi)
    if t["VD"] > 1.25 - 1e-6:
        return "D5"
    for n, p in list(C.ORB.items()) + [("LK", LK)]:
        tp = C.table(p)
        if all(abs(t[k] - tp[k]) < 1e-5 for k in ("VD", "TV", "SF", "TS")):
            return n
    m4, m2 = C.moment_norms(psi)
    return f"other(V_D {t['VD']:.3f}, |mu4|^2 {m4:.3f}, |mu2|^2 {m2:.3f}, stab {C.stabiliser(psi, 1e-5)[0]})"


L_FULL = 2 * np.log(5e17 / 4.43e13)


def vacuum(x, s=1, w=None, L=L_FULL, **kw):
    tc, p, bmin = ratio_min(x, s, w, **kw)
    if bmin <= 0:
        return "b<=0 somewhere", tc, name_of(p)
    if tc >= L:
        m, pL = gmin(Quartic(x, L, s=s, w=w, **kw))
        return "positive at m_R", L, name_of(pL)
    return ("crosses at M_s" if tc < 1e-6 else "GW crossing"), tc, name_of(p)


def show(tag, x, s, w=None, **kw):
    t0 = time.time()
    reg, t, win = vacuum(x, s=s, w=w, **kw)
    mu = f"mu_c/M_s = {np.exp(-t / 2):.2e}" if reg != "positive at m_R" else "vev at m_R"
    td5 = None
    q0 = Quartic(x, 0.0, s=s, w=w, **kw); q1 = Quartic(x, 1.0, s=s, w=w, **kw)
    l0 = q0(C.ORB["D5"]); b = l0 - q1(C.ORB["D5"])
    print(f"  {tag:58s} x {x:4.2f} s {s}: {reg:16s} t_c = {t:7.3f} ({mu}); t*(D5) = {l0 / b:6.3f}; winner {win}"
          f"   [{time.time() - t0:.0f} s]", flush=True)
    return win


print(f"\nrc6e  (a) small mixing x = 1 (Delta-bar heavy): only the (20',1,1) Delta Delta F-term can act")
for s in (0, 1):
    for w20 in (0, 1, 10, 100):
        show(f"(20',1,1) weight {w20}", 1.0, s, w={("dd", "20'", 0): w20})
print("      analytic: KB has F = 0 on (20',1,1) and V_D = 0.5 vs D5's 1.25; t*(KB)/t*(D5) = 0.4 b(D5)/b(KB):")
for s in (0, 1):
    for fg, nf in ((0.0, 3), (1.0, 3), (1.633, 3), (2.828, 1)):
        T = {n: C.table(C.ORB[n]) for n in ("D5", "KB")}
        b = {n: 3 * T[n]["TV"] - 2 * nf * fg ** 4 * T[n]["SF"] + s * T[n]["TS"] for n in T}
        print(f"        s {s}, f/g {fg}, n_f {nf}: b(D5)/b(KB) = {b['D5'] / b['KB']:.3f}  -> t*(KB)/t*(D5) = "
              f"{0.4 * b['D5'] / b['KB']:.3f}" + ("  (b(D5) <= 0: D5 never destabilises)" if b['D5'] <= 0 else ""))

print(f"\nrc6e  (b) B alone (no F-terms)")
for s in (0, 1):
    for x in (0.6, 0.3, 0.1, 0.03):
        show("no F-terms", x, s)

print(f"\nrc6e  (c) B with the (C3)-allowed channels: (1,1,1), (1,1,5) on Delta Delta-bar; (20',1,1) on DD and DbarDbar")
nat = {("db", "1", 0): 30.0, ("db", "1", 2): 10.0, ("dd", "20'", 0): 1.0, ("dbdb", "20'", 0): 1.0}
unit = {("db", "1", 0): 1.0, ("db", "1", 2): 1.0, ("dd", "20'", 0): 1.0, ("dbdb", "20'", 0): 1.0}
for s in (0, 1):
    for x in (0.6, 0.3, 0.1):
        show("unit projector weights on all four", x, s, w=unit)
        show("per-component |y| = g: w(1,1,1) 30, w(1,1,5) 10, w(20') 1", x, s, w=nat)
        show("singlet only, per-component |y| = g (w 30)", x, s, w={("db", "1", 0): 30.0})

print("\nrc6e  (d) singlet weight needed for D5, other channels off; w(1,1,1) = 30 |y/g|^2")
for s in (1, 0):
    for x in (0.6, 0.3, 0.1):
        for w1 in (10, 30, 100, 300, 1000, 3000):
            win = show(f"singlet weight {w1} (|y|/g = {np.sqrt(w1 / 30):.2f})", x, s, w={("db", "1", 0): w1})
            if win == "D5":
                break

print("\nrc6e  (e) the record's couplings: f/g 1.633 (3 families) and 2.828 (1 family), singlet |y| = g")
for fg, nf in ((1.633, 3), (2.828, 1)):
    for s in (0, 1):
        for x in (0.3, 0.1):
            show(f"f/g {fg} n_f {nf}, singlet w 30", x, s, w={("db", "1", 0): 30.0}, fg=fg, nf=nf)

print("\nrc6e  (f) the singlet coupling needed for D5 (bisection on w(1,1,1) = 30 |y/g|^2), other channels as stated")


def need_w1(x, s, extra=None, lo=1.0, hi=3000.0, **kw):
    def wins(w1):
        w = {("db", "1", 0): w1}
        w.update(extra or {})
        reg, t, win = vacuum(x, s=s, w=w, **kw)
        return win == "D5", reg, t
    ok, reg, t = wins(hi)
    if not ok:
        return None, reg, t
    for _ in range(7):
        mid = np.sqrt(lo * hi)
        if wins(mid)[0]:
            hi = mid
        else:
            lo = mid
    ok, reg, t = wins(hi)
    return hi, reg, t


for s in (1, 0):
    for x in (0.6, 0.3, 0.2, 0.1):
        for lab, extra in (("singlet only", None),
                           ("+ (20',1,1) on DD and DbarDbar, w 1", {("dd", "20'", 0): 1.0, ("dbdb", "20'", 0): 1.0}),
                           ("+ (1,1,5) per-component w 10", {("db", "1", 2): 10.0})):
            t0 = time.time()
            w1, reg, t = need_w1(x, s, extra)
            if w1 is None:
                print(f"  s {s} x {x:4.2f} {lab:40s}: D5 never wins up to w(1,1,1) = 3000   [{time.time() - t0:.0f} s]",
                      flush=True)
            else:
                print(f"  s {s} x {x:4.2f} {lab:40s}: D5 needs w(1,1,1) >= {w1:7.1f}  (|y|/g >= {np.sqrt(w1 / 30):.2f});"
                      f" at threshold: {reg}, t = {t:.2f} (mu/M_s {np.exp(-t / 2):.1e})   [{time.time() - t0:.0f} s]",
                      flush=True)
print("      string-natural per-component Yukawas are ~ g to sqrt2 g, i.e. w(1,1,1) ~ 30-60.")
print("\nrc6e DONE")
