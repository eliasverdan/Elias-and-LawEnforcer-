"""Ua3 (auditor Ua, 30 Oct 2026): scope checks behind three kinds of citing line.

(A) OPTIONS.md l.147 (O8): "the Karamata step does not depend on dimension, so any positive trace on Y prefers the
    spread vacuum".  Flat R^d with constant finite fields: Tr f(D^2/L^2) per volume = sum_k F_d(mu_k), with
    F_d(mu) = int_0^inf u^{d/2-1} f(u + mu) du (mu_k the eigenvalues of D_F^2).  Schur convexity in (mu_k) at fixed
    sum needs F_d convex.  Claim tested: for f >= 0, F_d'' >= 0 for every d >= 4 (any f >= 0, monotone or not,
    compactly supported or not).  Controls: d = 2 and d = 3 with a positive NON-monotone f (convexity must fail), and
    a compact circle at the cutoff scale (a discrete mode sum; convexity must fail for a positive non-monotone f).
(B) The class-weighted / curved extensions need more than f >= 0 (L-7): shown by the compact-circle control in (A).
(C) L-2 (lock at phi != 0): with the record's one-family D_E (RS l.1149-1156) and the 4D flat density for the heat
    kernel, F_4(mu) = e^{-mu}, compare rank-one H with the maximally spread H at equal Majorana norm tr HH^dag:
    at phi = 0 rank one must lose (prop:schur; control); with the bidoublet on, look for a phi at which rank one wins.
"""
import numpy as np
from math import gamma as Gamma

OUT = []
NP = [0, 0]


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def check(name, ok, detail=""):
    NP[1] += 1
    NP[0] += bool(ok)
    say(("PASS " if ok else "FAIL ") + name + ("  [" + detail + "]" if detail else ""))


def control(name, wrong_claim_holds, detail=""):
    NP[1] += 1
    NP[0] += (not wrong_claim_holds)
    say(("PASS " if not wrong_claim_holds else "FAIL ") + "CONTROL (must fail) " + name + ("  [" + detail + "]" if detail else ""))


# ---------------- cutoffs (all f >= 0)
CUTS = {
    "heat e^-u (CM)": lambda u: np.exp(-u),
    "(1+u)^-3 (CM)": lambda u: (1 + u) ** -3.0,
    "sharp theta(1-u) (monotone, compact)": lambda u: (u < 1).astype(float),
    "(1-u)_+^2 (monotone, compact)": lambda u: np.clip(1 - u, 0, None) ** 2,
    "e^-u (1 + 0.9 cos 4u) (positive, non-monotone)": lambda u: np.exp(-u) * (1 + 0.9 * np.cos(4 * u)),
    "u^2 e^-u (positive, non-monotone, f(0)=0)": lambda u: u ** 2 * np.exp(-u),
}

# Gauss-Laguerre-free quadrature: fine trapezoid in t = sqrt(u) to absorb the u^{d/2-1} endpoint behaviour
T = np.linspace(0, 12, 240001)
U = T ** 2


def Fd(f, d, mu):
    """F_d(mu) = int_0^inf u^{d/2-1} f(u + mu) du = int 2 t^{d-1} f(t^2 + mu) dt."""
    y = 2 * T ** (d - 1) * f(U + mu)
    return np.trapz(y, T)


MUS = np.linspace(0.0, 3.0, 61)
say("=== (A) flat R^d: convexity of F_d for f >= 0 (second differences on mu in [0, 3]) ===")
worst_ok = {}
for d in (4, 6, 10, 14):
    for name, f in CUTS.items():
        Fv = np.array([Fd(f, d, m) for m in MUS])
        sec = Fv[2:] - 2 * Fv[1:-1] + Fv[:-2]
        rel = sec.min() / max(np.abs(sec).max(), 1e-300)
        worst_ok[(d, name)] = rel
    rels = [worst_ok[(d, n)] for n in CUTS]
    check(f"(A) d = {d}: F_d convex for all six positive cutoffs", min(rels) > -1e-6, f"min normalised 2nd difference {min(rels):.2e}")

# analytic statement: F_d'' = (d/2-1)(d/2-2) int u^{d/2-3} f(u+mu) du for d > 4 (>= 0 when f >= 0), F_4'' = f(mu)
f = CUTS["e^-u (1 + 0.9 cos 4u) (positive, non-monotone)"]
mu0, h = 0.7, 1e-3
for d in (4, 6, 14):
    num = (Fd(f, d, mu0 + h) - 2 * Fd(f, d, mu0) + Fd(f, d, mu0 - h)) / h ** 2
    ana = f(np.array(mu0)) if d == 4 else (d / 2 - 1) * (d / 2 - 2) * np.trapz(2 * T ** (d - 5) * f(U + mu0), T)
    check(f"(A) d = {d}: F_d'' matches (d/2-1)(d/2-2) int u^(d/2-3) f (d = 4: f(mu))", abs(num - float(ana)) < 2e-3 * abs(float(ana)) + 1e-6,
          f"numeric {num:.6f}, analytic {float(ana):.6f}")

for d in (2, 3):
    Fv = np.array([Fd(f, d, m) for m in MUS])
    sec = Fv[2:] - 2 * Fv[1:-1] + Fv[:-2]
    control(f"(A) d = {d} with the positive non-monotone cutoff: F_d convex", sec.min() > -1e-9,
            f"min 2nd difference {sec.min():.3e} (negative: Schur convexity fails below d = 4)")

say("\n=== (B) compact circle S^1 of circumference L times flat R^3 (discrete KK sum), positive non-monotone f ===")


def F_circle(f, L, mu, nmax=400):
    # per unit 3-volume and per unit length: (1/L) sum_n int d^3k f(k^2 + (2 pi n/L)^2 + mu) -> (1/L) sum_n F_3(m_n + mu)
    tot = 0.0
    for n in range(-nmax, nmax + 1):
        tot += Fd(f, 3, (2 * np.pi * n / L) ** 2 + mu)
    return tot / L


for L in (2.0, 4.0, 30.0):
    Fv = np.array([F_circle(f, L, m, nmax=60 if L < 10 else 400) for m in MUS])
    sec = Fv[2:] - 2 * Fv[1:-1] + Fv[:-2]
    rel = sec.min() / np.abs(sec).max()
    if L < 10:
        control(f"(B) L*Lambda = {L}: the circle density is convex for a positive cutoff", rel > -1e-6,
                f"min normalised 2nd difference {rel:.3f}")
    else:
        check(f"(B) L*Lambda = {L}: the circle density is convex (flat limit)", rel > -1e-3, f"min normalised 2nd difference {rel:.2e}")

say("\n=== (C) L-2: rank one versus maximally spread H at equal norm, bidoublet on (one-family D_E, heat kernel) ===")
I4 = np.eye(4)


def Tmat():
    Tm = np.zeros((16, 8))
    for I in range(4):
        for a in range(2):
            Tm[4 * I + 2 + a, 2 * I + a] = 1.0
    return Tm


TEMB = Tmat()


def D_F(phi, H):
    blk = np.zeros((4, 4), complex)
    blk[:2, 2:] = phi
    blk[2:, :2] = phi.conj().T
    A = np.kron(I4, blk)
    M = TEMB @ H @ TEMB.T
    D = np.zeros((32, 32), complex)
    D[:16, :16] = A
    D[:16, 16:] = M
    D[16:, :16] = M.conj().T
    D[16:, 16:] = A.conj()
    return D


def E(phi, H):
    lam = np.linalg.eigvalsh(D_F(phi, H))
    return np.sum(np.exp(-lam ** 2))          # 4D flat heat-kernel density, F_4(mu) = e^{-mu} (Lambda = 1)


eNu = np.zeros(8)
eNu[2 * 3 + 0] = 1.0                          # (lepton colour, R-up)
H_rank1 = lambda w: w * np.outer(eNu, eNu)
H_spread = lambda w: (w / np.sqrt(8)) * np.eye(8)   # tr HH^dag = w^2 in both
phi_up = lambda v: np.array([[v, 0], [0, 0]], complex)          # up-type doublet column (couples to R-up)
phi_dn = lambda v: np.array([[0, v], [0, 0]], complex)          # down-type column
phi_un = lambda v: v / np.sqrt(2) * np.eye(2, dtype=complex)    # unitary (both columns)

ws = [0.3, 0.6, 1.0, 1.5]
d0 = [E(np.zeros((2, 2)), H_rank1(w)) - E(np.zeros((2, 2)), H_spread(w)) for w in ws]
check("(C) phi = 0: E(rank one) - E(spread) > 0 at every w (prop:schur / thm:lock: the spread is preferred)",
      min(d0) > 0, f"min {min(d0):.3e}")
best = None
for kind, pf in (("up", phi_up), ("down", phi_dn), ("unitary", phi_un)):
    for w in ws:
        for r in (0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.2):
            diff = E(pf(r * w), H_rank1(w)) - E(pf(r * w), H_spread(w))
            if best is None or diff < best[0]:
                best = (diff, kind, w, r)
            if diff < 0:
                say(f"   rank one preferred: phi {kind}, w/Lambda = {w}, |phi|/w = {r}: E(rank one) - E(spread) = {diff:.4e}")
check("(C) with the bidoublet on, some positive-cutoff configuration has rank one preferred (L-2 confirmed)", best[0] < 0,
      f"most negative: {best[0]:.3e} at phi {best[1]}, w = {best[2]}, |phi|/w = {best[3]}")
# scaling of the violation with |phi| at fixed w (L-2: ~ (|phi|/m)^2)
w = 1.0
rs = np.array([0.02, 0.04, 0.08])
dd = np.array([E(phi_up(r * w), H_rank1(w)) - E(phi_up(r * w), H_spread(w)) for r in rs]) - (E(np.zeros((2, 2)), H_rank1(w)) - E(np.zeros((2, 2)), H_spread(w)))
slope = np.polyfit(np.log(rs), np.log(np.abs(dd)), 1)[0]
check("(C) the phi-induced shift of E(rank one) - E(spread) scales as |phi|^2 at small |phi|", abs(slope - 2) < 0.05, f"log-log slope {slope:.3f}")

say(f"\nSUMMARY: {NP[0]}/{NP[1]} checks and controls behave as required")
with open(__file__.replace(".py", "_output.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
