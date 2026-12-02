"""Referee check C2 (18 Oct 2026): sign of the one-loop pair functional Gamma1 = (1/2) sum_{k,l} log f'[l_k, l_l].

The note (sec. 2.3, table A3, Fact 3) reads Gamma1 as a Coleman-Weinberg potential whose sign favours the spread.
van Nuland-van Suijlekom (2107.08485) integrate over ALL Hermitian matrices Q, with quadratic form
(1/2) sum_{kl} Q_kl Q_lk f'[l_k, l_l], f'[x,y] = (f'(x) - f'(y))/(x - y) (assumed positive); the Gaussian then gives
Gamma1 = (1/2) sum_{k,l} log f'[l_k, l_l] + const.  This is a TOY: no renormalisation, convex polynomial f.

Part A, finite-only: the 32 eigenvalues of D_F at phi = 0, {+-sigma_k} + 16 zeros, for
  f(x) = g x^2 + x^4  (f'[x,y] = 2g + 4(x^2 + xy + y^2)),
  f(x) = cosh(x) - 1  (f'[x,y] = (sinh x - sinh y)/(x - y)).
Compare rank one sigma = (s, 0, ..., 0) with the spread sigma_k = s/sqrt8 at equal norm t = s^2, and the
entangled-free U(8)-invariant quartic coefficients. Small-field prediction for f = g x^2 + x^4 [A, referee]:
  Gamma1 = const + 128 t/g - (128 q + 12 t^2)/g^2 + O(H^6),  q = tr (H H^dag)^2 = sum sigma^4, t = sum sigma^2,
i.e. a NEGATIVE single trace (Li's sign) and a negative double trace.
Part B, with a crude spacetime factor: eigenvalues +-sqrt(p_n^2 + mu_j), p_n = n*dp (n = 0..P), mu_j in spec D_F^2,
same pair sum over all modes.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

PASS = []


def check(name, ok, detail):
    PASS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def dd_poly(g):
    def dd(L1, L2):
        return 2 * g + 4 * (L1 ** 2 + L1 * L2 + L2 ** 2)
    return dd


def dd_cosh(L1, L2):
    with np.errstate(divide="ignore", invalid="ignore"):
        out = (np.sinh(L1) - np.sinh(L2)) / (L1 - L2)
    diag = np.abs(L1 - L2) < 1e-10
    out[diag] = np.cosh(((L1 + L2) / 2)[diag])
    return out


def gamma1(lam, dd):
    L1, L2 = np.meshgrid(lam, lam, indexing="ij")
    vals = dd(L1, L2)
    assert np.all(vals > 0), "divided difference not positive"
    return 0.5 * np.sum(np.log(vals))


def finite_spec(sig):
    return np.concatenate([sig, -sig, np.zeros(16)])


def rank_one(s):
    sig = np.zeros(8); sig[0] = s
    return sig


def spread(s):
    return np.full(8, s / np.sqrt(8))


print("Part A: finite-only pair functional, Delta = Gamma1(rank one) - Gamma1(spread) at equal norm t = s^2")
for g in (0.5, 1.0, 4.0):
    dd = dd_poly(g)
    for s in (0.05, 0.2, 0.5, 1.0, 2.0):
        d = gamma1(finite_spec(rank_one(s)), dd) - gamma1(finite_spec(spread(s)), dd)
        cl = 2 * np.sum(rank_one(s) ** 4) - 2 * np.sum(spread(s) ** 4)   # classical Tr f difference
        print(f"  f = {g} x^2 + x^4, s = {s:4}:  Delta Gamma1 = {d:+.6e}   (classical Delta Tr f = {cl:+.6e})")
for s in (0.05, 0.2, 0.5, 1.0, 2.0):
    d = gamma1(finite_spec(rank_one(s)), dd_cosh) - gamma1(finite_spec(spread(s)), dd_cosh)
    cl = 2 * np.sum(np.cosh(rank_one(s)) - 1) - 2 * np.sum(np.cosh(spread(s)) - 1)
    print(f"  f = cosh x - 1,     s = {s:4}:  Delta Gamma1 = {d:+.6e}   (classical Delta Tr f = {cl:+.6e})")

# small-field coefficients for the polynomial case: fit Gamma1 on random spectra
g = 1.0
dd = dd_poly(g)
rng = np.random.default_rng(7)
rows, rhs = [], []
eps = 1e-2
base = gamma1(np.zeros(32), dd)
for _ in range(80):
    sig = np.abs(rng.normal(size=8)) * eps
    t = np.sum(sig ** 2); q = np.sum(sig ** 4); p6 = np.sum(sig ** 6)
    rows.append([t, q, t ** 2, p6, t * q, t ** 3])   # sextic invariants fitted too (run 2; run 1 fitted only to quartic order)
    rhs.append(gamma1(finite_spec(sig), dd) - base)
coef, *_ = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)
coef = coef[:3]
pred = np.array([128 / g, -128 / g ** 2, -12 / g ** 2])
check("A1 small-field Gamma1 = 128 t/g - (128 q + 12 t^2)/g^2 (g = 1)", np.max(np.abs(coef - pred) / np.abs(pred)) < 2e-3,
      f"fit {np.round(coef, 3)} vs {pred}")
dA = gamma1(finite_spec(rank_one(0.2)), dd_poly(1.0)) - gamma1(finite_spec(spread(0.2)), dd_poly(1.0))
check("A2 the finite toy's one-loop pair term prefers rank one (Delta < 0) at s = 0.2", dA < 0, f"Delta = {dA:+.4e}")

print("\nPart B: with a crude spacetime factor, eigenvalues +-sqrt(p_n^2 + mu_j), p_n = n*dp, n = 0..P")


def full_spec(sig, P=24, dp=0.25):
    mu = np.concatenate([sig ** 2, sig ** 2, np.zeros(16)])
    p = dp * np.arange(P + 1)
    E = np.sqrt(p[:, None] ** 2 + mu[None, :]).ravel()
    return np.concatenate([E, -E])


signs = []
for g in (0.5, 1.0, 4.0):
    for s in (0.2, 0.5, 1.0):
        d = gamma1(full_spec(rank_one(s)), dd_poly(g)) - gamma1(full_spec(spread(s)), dd_poly(g))
        signs.append(np.sign(d))
        print(f"  f = {g} x^2 + x^4, s = {s:4}:  Delta Gamma1 = {d:+.6e}")
for s in (0.2, 0.5, 1.0):
    d = gamma1(full_spec(rank_one(s), P=12, dp=0.25), dd_cosh) - gamma1(full_spec(spread(s), P=12, dp=0.25), dd_cosh)
    signs.append(np.sign(d))
    print(f"  f = cosh x - 1 (P = 12), s = {s:4}:  Delta Gamma1 = {d:+.6e}")
check("B1 with the spacetime factor the pair term still prefers rank one in every case run", all(x < 0 for x in signs),
      f"signs {signs}")
print(f"\n{sum(PASS)}/{len(PASS)} checks passed")
