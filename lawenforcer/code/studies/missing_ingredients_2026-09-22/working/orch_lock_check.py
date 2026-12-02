"""Orchestrator's independent spot-check of the referee's lock theorem (R1-12).

Claim: for flat constant fields, V = sum_i G(m_i) with G(m) = int_m^inf (v-m) F(v) dv.
If pi(q) = 4 int_0^1 xi(1-xi) F(xi(1-xi) q) dxi >= 0 for all 0 < q <= 4M, then the rank-one spectrum
(M,0,0,0) is never below any equal-sum spread spectrum. Contrapositive tested here: every cutoff for
which some cone spread (M p^2, M pq, M pq, M q^2) lies BELOW rank one must have pi < 0 somewhere on (0, 4M].
Also a control: F >= 0 never gives rank-one preference (Karamata).
Written independently of the referee's scripts (only the statement was taken from P4_referee.md).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.integrate import quad

rng = np.random.default_rng(20260922)

def make_F(kind, pars):
    if kind == "heat":
        return lambda v: np.exp(-v)
    if kind == "dip":  # smooth positive profile minus a Gaussian dip
        A, c, w = pars
        return lambda v: np.exp(-v) - A * np.exp(-((v - c) / w) ** 2)
    if kind == "osc":
        A, k = pars
        return lambda v: np.exp(-v) * (1 + A * np.cos(k * v))
    raise ValueError

def G(F, m, vmax=60.0):
    val, _ = quad(lambda v: (v - m) * F(v), m, vmax, limit=400, points=None)
    return val

def pi_ff(F, q):
    val, _ = quad(lambda x: 4 * x * (1 - x) * F(x * (1 - x) * q), 0, 1, limit=200)
    return val

def dV_min(F, M):
    """min over cone spreads of V(spread) - V(rank one); negative => spread preferred.
    returns (min over spreads of V(rank1) - V(spread)) i.e. positive means rank one higher."""
    g0 = G(F, 0.0)
    Vr = G(F, M) + 3 * g0
    best = np.inf  # V(rank1) - V(spread); we look for its minimum (most rank-one-favouring)
    for p in np.linspace(0.02, 0.5, 25):
        q = 1 - p
        spec = M * np.array([p * p, p * q, p * q, q * q])
        Vs = sum(G(F, s) for s in spec)
        best = min(best, Vr - Vs)
    return best  # < 0  => rank one BELOW some spread (rank one preferred against it)

M = 0.3
results = []
# control
F = make_F("heat", None)
results.append(("heat", None, dV_min(F, M), min(pi_ff(F, q) for q in np.linspace(1e-3, 4 * M, 60))))
for trial in range(40):
    if trial % 2 == 0:
        A = rng.uniform(0.5, 6.0); c = rng.uniform(0.0, M); w = rng.uniform(0.02, 0.3)
        kind, pars = "dip", (A, c, w)
    else:
        A = rng.uniform(0.5, 3.0); k = rng.uniform(2.0, 40.0)
        kind, pars = "osc", (A, k)
    F = make_F(kind, pars)
    d = dV_min(F, M)
    pmin = min(pi_ff(F, q) for q in np.linspace(1e-3, 4 * M, 80))
    results.append((kind, pars, d, pmin))

n_pref = 0; n_violate = 0
for kind, pars, d, pmin in results:
    tag = ""
    if d < -1e-9:
        n_pref += 1
        if pmin >= 0:
            n_violate += 1; tag = "  <-- VIOLATION of the lock theorem"
    print(f"{kind:5s} {str(tuple(np.round(pars,3)) if pars else ''):28s} min[V(r1)-V(spread)] = {d:+.3e}   min pi on (0,4M] = {pmin:+.3e}{tag}")
print(f"\ncutoffs with rank-one preference against some cone spread: {n_pref}; of these with pi >= 0 on (0,4M]: {n_violate}")
