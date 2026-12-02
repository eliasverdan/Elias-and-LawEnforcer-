"""Referee check rc3b: minimisations of the tree potential with ANALYTIC gradients (projectors from rc3_fterms).

  (a) Delta-bar free: global minimum on |Delta|^2 + |Delta-bar|^2 = 1 against the SM point and the KB point;
  (b) the note's K6 best case on the D-flat branch;
  (c) Delta alone (Delta-bar heavy): D-terms plus the (20',1,1) F-term;
  (d) counterfactual k4 >= 7: with (84,1,1) allowed, can the D-flat-branch F-terms select D5?
"""
import contextlib
import io
import numpy as np
from scipy.optimize import minimize

with contextlib.redirect_stdout(io.StringIO()):
    import rc3_fterms as F          # builds the projectors (its own printout is in rc3_fterms_output.txt)
from rc_common import CONF, GEN4, GEN2, Y30, random_unit, stabiliser_dim

GENS_ALL = GEN4 + GEN2
SU3 = F.SU3
rng = np.random.default_rng(31)


class Pot:
    """V(v, vb) = D-terms + sum_R w_R |(Delta Delta-bar)_R|^2 + w_dd |(Delta Delta)_20'|^2 + w_ddbar |(Dbar Dbar)_20'|^2,
    Delta = v, Delta-bar = conj(vb) in the conjugate representation. Returns V, dV/dconj(v), dV/dconj(vb)."""

    def __init__(self, w_db, w_dd=0.0, w_ddbar=0.0, g4=1.0, gR=1.0, dterms=True):
        self.db = [(F.COL_DB[R], F.SU2_DB[j], w) for (R, j), w in w_db.items() if w]
        self.w_dd, self.w_ddbar, self.dterms = w_dd, w_ddbar, dterms
        self.c = np.array([g4 ** 2] * 15 + [gR ** 2] * 3)

    @staticmethod
    def _dd(v):
        Pc, Ps = F.P20c, F.P0s
        V = v.reshape(10, 3)
        X = np.einsum('km,ln->klmn', V, V).reshape(100, 9)
        Y = Pc @ X @ Ps.T
        G = (Pc @ Y @ Ps.conj()).reshape(10, 10, 3, 3)
        return np.sum(np.abs(Y) ** 2), 2 * np.einsum('klmn,ln->km', G, V.conj()).reshape(30)

    def __call__(self, v, vb):
        V, gv, gb = 0.0, np.zeros(30, complex), np.zeros(30, complex)
        Vm, Vb = v.reshape(10, 3), vb.reshape(10, 3)
        if self.db:
            X = np.einsum('km,ln->klmn', Vm, Vb.conj()).reshape(100, 9)
            for Pc, Ps, w in self.db:
                Y = Pc @ X @ Ps.T
                G = (Pc @ Y @ Ps.conj()).reshape(10, 10, 3, 3)
                V += w * np.sum(np.abs(Y) ** 2)
                gv += w * np.einsum('klmn,ln->km', G, Vb).reshape(30)
                gb += w * np.einsum('klmn,km->ln', G.conj(), Vm).reshape(30)
        if self.w_dd:
            f, g = self._dd(v); V += self.w_dd * f; gv += self.w_dd * g
        if self.w_ddbar:
            f, g = self._dd(vb); V += self.w_ddbar * f; gb += self.w_ddbar * g
        if self.dterms:
            mu = np.array([np.vdot(v, T @ v).real - np.vdot(vb, T @ vb).real for T in GENS_ALL])
            V += 0.5 * np.sum(self.c * mu ** 2)
            gv = gv + sum(c * m * (T @ v) for c, m, T in zip(self.c, mu, GENS_ALL))
            gb = gb - sum(c * m * (T @ vb) for c, m, T in zip(self.c, mu, GENS_ALL))
        return V, gv, gb


def _run(Fun, n, nstart, seed):
    r = np.random.default_rng(seed)
    best = None
    for _ in range(nstart):
        res = minimize(Fun, r.normal(size=n), jac=True, method="L-BFGS-B", options={"maxiter": 8000, "gtol": 1e-12})
        if best is None or res.fun < best.fun:
            best = res
    return best


def minimise_free(pot, nstart=8, seed=0):
    def Fun(x):
        v = x[:30] + 1j * x[30:60]; vb = x[60:90] + 1j * x[90:]
        n2 = np.dot(x, x)
        V, gv, gb = pot(v, vb)
        gr = np.concatenate([2 * gv.real, 2 * gv.imag, 2 * gb.real, 2 * gb.imag])
        return V / n2 ** 2, gr / n2 ** 2 - 4 * V * x / n2 ** 3
    best = _run(Fun, 120, nstart, seed)
    x = best.x / np.linalg.norm(best.x)
    return best.fun, x[:30] + 1j * x[30:60], x[60:90] + 1j * x[90:]


def minimise_conj(pot, nstart=8, seed=0):
    def Fun(x):
        v = x[:30] + 1j * x[30:]
        n2 = np.dot(x, x)
        V, gv, gb = pot(v, v)
        g = gv + gb
        return V / n2 ** 2, np.concatenate([2 * g.real, 2 * g.imag]) / n2 ** 2 - 4 * V * x / n2 ** 3
    best = _run(Fun, 60, nstart, seed)
    x = best.x / np.linalg.norm(best.x)
    return best.fun, x[:30] + 1j * x[30:]


def minimise_alone(pot, nstart=8, seed=0):
    z = np.zeros(30, complex)

    def Fun(x):
        v = x[:30] + 1j * x[30:]
        n2 = np.dot(x, x)
        V, gv, _ = pot(v, z)
        return V / n2 ** 2, np.concatenate([2 * gv.real, 2 * gv.imag]) / n2 ** 2 - 4 * V * x / n2 ** 3
    best = _run(Fun, 60, nstart, seed)
    x = best.x / np.linalg.norm(best.x)
    return best.fun, x[:30] + 1j * x[30:]


# ---------------------------------------------------------------- gradient and consistency checks
wtest = {("1", 1): 0.7, ("15", 0): 1.3, ("1", 2): 0.4}
pot_t = Pot(wtest, w_dd=0.9, w_ddbar=0.5, g4=1.2, gR=0.8)
v0, b0 = random_unit(rng), random_unit(rng)
V0, gv0, gb0 = pot_t(v0, b0)
assert abs(V0 - F.V_full(v0, b0, wtest, 0.9, 1.2, 0.8, 0.5)) < 1e-12
h = 1e-6
for k in (0, 7, 19, 29):
    dv = np.zeros(30, complex); dv[k] = h
    num_re = (pot_t(v0 + dv, b0)[0] - pot_t(v0 - dv, b0)[0]) / (2 * h)
    num_im = (pot_t(v0, b0 + 1j * dv)[0] - pot_t(v0, b0 - 1j * dv)[0]) / (2 * h)
    assert abs(num_re - 2 * gv0[k].real) < 1e-6 and abs(num_im - 2 * gb0[k].imag) < 1e-6
print("rc3b analytic gradients agree with finite differences; V agrees with rc3's V_full: PASS")


def sm_best(pot):
    return min(pot(np.sqrt(a2) * CONF["D5"], np.sqrt(1 - a2) * CONF["D5"])[0] for a2 in np.linspace(0, 1, 401))


def kb_best(pot):
    return min(pot(np.sqrt(a2) * CONF["KB"], np.sqrt(1 - a2) * CONF["KB"])[0] for a2 in np.linspace(0, 1, 401))


from rc_common import orbit_diagnostics  # noqa: E402


def describe(v, vb):
    return orbit_diagnostics(v, vb, lambda u: F.f_dd("35", 2, u))


# ---------------------------------------------------------------- (a) Delta-bar free
print("\nrc3b (a) Delta-bar FREE: global min on |Delta|^2 + |Delta-bar|^2 = 1, against the SM point (best |a|, |b|) and KB")
CH5 = [("1", 0), ("1", 1), ("1", 2), ("15", 0), ("15", 1)]
cases = [("best case: (20',1,1) on DD and on DbarDbar, + (1,1,5)", {("1", 2): 1.0}, 1.0, 1.0)]
for s in range(4):
    rr = np.random.default_rng(100 + s)
    cases.append((f"random weights on all six (5;5,5)-allowed channels, #{s}",
                  {k: rr.uniform(0.1, 2) for k in CH5}, rr.uniform(0.1, 2), rr.uniform(0.1, 2)))
cases.append(("(1,1,j) channels only, j = 0, 1, 2", {("1", 0): 1.0, ("1", 1): 1.0, ("1", 2): 1.0}, 0.0, 0.0))
cases.append(("(1,1,1) + (15,1,1) + (15,1,3), all colour channels", {("1", 0): 1.0, ("15", 0): 1.0, ("15", 1): 1.0}, 0, 0))
for label, wdb, wdd, wddb in cases:
    pot = Pot(wdb, wdd, wddb)
    vmin, v, vb = minimise_free(pot, nstart=8, seed=1)
    print(f"     {label}:")
    print(f"        global min {vmin:.2e} | SM point {sm_best(pot):.4e} | KB point {kb_best(pot):.4e} | minimiser: "
          + describe(v, vb))

# ---------------------------------------------------------------- (b) K6 best case on the D-flat branch
print("\nrc3b (b) K6 best case on the D-flat branch (Delta-bar = conj Delta, |Delta| = 1): (20',1,1)_DD + (1,1,5)_DDbar")
pot6 = Pot({("1", 2): 1.0}, w_dd=1.0, dterms=False)
for n in ("D5", "KB", "R2", "CB", "KBr"):
    print(f"     V({n}) = {pot6(CONF[n], CONF[n])[0]:.6f}")
vmin, u = minimise_conj(pot6, nstart=8, seed=2)
print(f"     numerical minimum {vmin:.2e}; minimiser stabiliser dim {stabiliser_dim(u, tol=1e-6)[0]}; " + describe(u, u))

# ---------------------------------------------------------------- (c) Delta alone
print("\nrc3b (c) Delta ALONE (Delta-bar heavy, at zero): V_D + w |(Delta Delta)_(20',1,1)|^2 at |Delta| = 1")
z = np.zeros(30, complex)
for w in (0.0, 1.0, 10.0):
    pot_a = Pot({}, w_dd=w)
    vmin, u = minimise_alone(pot_a, nstart=6, seed=3)
    print(f"     w = {w:4.1f}: min {vmin:.2e} (D5: {pot_a(CONF['D5'], z)[0]:.3f}); minimiser " + describe(u, z))

# ---------------------------------------------------------------- (d) k4 >= 7 counterfactual
print("\nrc3b (d) counterfactual k4 >= 7 ((84,1,1) passes the Sugawara bound): D-flat branch, w84 f(84,1,1) + w5 f(1,1,5)")
for w84, w5 in ((1, 0), (1, 0.3), (1, 1), (1, 3)):
    pot7 = Pot({("84", 0): w84, ("1", 2): w5}, dterms=False)
    vmin, u = minimise_conj(pot7, nstart=10, seed=4)
    d5 = pot7(CONF["D5"], CONF["D5"])[0]
    print(f"     w84 = {w84}, w5 = {w5}: V(D5) = {d5:.5f}, numerical min = {vmin:.5f}, minimiser stabiliser "
          f"{stabiliser_dim(u, tol=1e-5)[0]}; " + describe(u, u))
print("\nrc3b DONE")
