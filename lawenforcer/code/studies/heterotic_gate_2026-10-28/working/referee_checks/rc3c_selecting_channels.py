"""Referee check rc3c: WHICH F-term channels could select D5 if the level bound did not forbid them?

Kostant: the cone over the highest-weight orbit (here exactly the D5 orbit: rank-one colour x isotropic t) is cut out by
the quadrics (Delta Delta)_R = 0 for every R in Sym^2(10,1,3) except the Cartan component (35,1,5). So a tree potential
built from X fields in (20',1,1), (20',1,5), (35,1,1), (45,1,3) coupling to Delta Delta (and their conjugates to
Delta-bar Delta-bar) vanishes exactly on the SM vacuum. This script tests that positive control and subsets of it,
and compares with the note's list "(84,1,1), (20',1,5), (45,1,3)".
"""
import contextlib
import io
import numpy as np
from scipy.optimize import minimize

with contextlib.redirect_stdout(io.StringIO()):
    import rc3_fterms as F
from rc_common import CONF, GEN4, GEN2, Y30, stabiliser_dim

GENS_ALL = GEN4 + GEN2
SU3 = F.SU3


class Pot2:
    """D-terms + sum over DD channels on Delta and on Delta-bar (mirrored) + DDbar channels."""

    def __init__(self, dd, db, mirror=True, dterms=True):
        self.dd = [(F.COL_DD[R], F.SU2_DD[j], w) for (R, j), w in dd.items() if w]
        self.db = [(F.COL_DB[R], F.SU2_DB[j], w) for (R, j), w in db.items() if w]
        self.mirror, self.dterms = mirror, dterms

    @staticmethod
    def _dd(v, Pc, Ps):
        V = v.reshape(10, 3)
        X = np.einsum('km,ln->klmn', V, V).reshape(100, 9)
        Y = Pc @ X @ Ps.T
        G = (Pc @ Y @ Ps.conj()).reshape(10, 10, 3, 3)
        G = 0.5 * (G + G.transpose(1, 0, 3, 2))
        return np.sum(np.abs(Y) ** 2), 2 * np.einsum('klmn,ln->km', G, V.conj()).reshape(30)

    def __call__(self, v, vb):
        V, gv, gb = 0.0, np.zeros(30, complex), np.zeros(30, complex)
        for Pc, Ps, w in self.dd:
            f, g = self._dd(v, Pc, Ps); V += w * f; gv += w * g
            if self.mirror:
                f, g = self._dd(vb, Pc, Ps); V += w * f; gb += w * g
        if self.db:
            Vm, Vb = v.reshape(10, 3), vb.reshape(10, 3)
            X = np.einsum('km,ln->klmn', Vm, Vb.conj()).reshape(100, 9)
            for Pc, Ps, w in self.db:
                Y = Pc @ X @ Ps.T
                G = (Pc @ Y @ Ps.conj()).reshape(10, 10, 3, 3)
                V += w * np.sum(np.abs(Y) ** 2)
                gv += w * np.einsum('klmn,ln->km', G, Vb).reshape(30)
                gb += w * np.einsum('klmn,km->ln', G.conj(), Vm).reshape(30)
        if self.dterms:
            mu = np.array([np.vdot(v, T @ v).real - np.vdot(vb, T @ vb).real for T in GENS_ALL])
            V += 0.5 * np.sum(mu ** 2)
            gv = gv + sum(m * (T @ v) for m, T in zip(mu, GENS_ALL))
            gb = gb - sum(m * (T @ vb) for m, T in zip(mu, GENS_ALL))
        return V, gv, gb


def minimise_free(pot, nstart=10, seed=0):
    r = np.random.default_rng(seed)

    def Fun(x):
        v = x[:30] + 1j * x[30:60]; vb = x[60:90] + 1j * x[90:]
        n2 = np.dot(x, x)
        V, gv, gb = pot(v, vb)
        gr = np.concatenate([2 * gv.real, 2 * gv.imag, 2 * gb.real, 2 * gb.imag])
        return V / n2 ** 2, gr / n2 ** 2 - 4 * V * x / n2 ** 3
    out = []
    for _ in range(nstart):
        res = minimize(Fun, r.normal(size=120), jac=True, method="L-BFGS-B", options={"maxiter": 8000, "gtol": 1e-13})
        x = res.x / np.linalg.norm(res.x)
        out.append((res.fun, x[:30] + 1j * x[30:60], x[60:90] + 1j * x[90:]))
    return sorted(out, key=lambda t: t[0])


from rc_common import orbit_diagnostics  # noqa: E402


def is_sm_type(v, vb):
    """orbit-invariant SM test: Delta on the D5 orbit and Delta-bar proportional to conj(Delta) with equal norms."""
    nv, nb = np.linalg.norm(v), np.linalg.norm(vb)
    if nv < 1e-3 or nb < 1e-3:
        return False
    return F.f_dd("35", 2, v / nv) > 1 - 1e-4 and abs(np.vdot(vb, v)) / (nv * nb) > 1 - 1e-4


# gradient check for a mixed potential
rng = np.random.default_rng(5)
pt = Pot2({("35", 0): 1.0, ("45", 1): 0.7}, {("84", 0): 0.5})
v0 = rng.normal(size=30) + 1j * rng.normal(size=30); b0 = rng.normal(size=30) + 1j * rng.normal(size=30)
V0, g0, gb0 = pt(v0, b0)
h = 1e-6
for k in (3, 17):
    d = np.zeros(30, complex); d[k] = h
    assert abs((pt(v0 + d, b0)[0] - pt(v0 - d, b0)[0]) / (2 * h) - 2 * g0[k].real) < 1e-5
    assert abs((pt(v0, b0 + 1j * d)[0] - pt(v0, b0 - 1j * d)[0]) / (2 * h) - 2 * gb0[k].imag) < 1e-5
print("rc3c gradient check: PASS")
print("rc3c D5 x D5 lies entirely in the Cartan component (35,1,5):",
      {f"({R},1,{2*j+1})": round(F.f_dd(R, j, CONF['D5']), 12) for R in F.COL_DD for j in F.SU2_DD
       if (R, j) in (("20'", 0), ("20'", 2), ("35", 0), ("35", 2), ("45", 1))})

TESTS = [
    ("Kostant set: (20',1,1)+(20',1,5)+(35,1,1)+(45,1,3) on DD and DbarDbar",
     {("20'", 0): 1, ("20'", 2): 1, ("35", 0): 1, ("45", 1): 1}, {}),
    ("without (45,1,3)", {("20'", 0): 1, ("20'", 2): 1, ("35", 0): 1}, {}),
    ("without (35,1,1)", {("20'", 0): 1, ("20'", 2): 1, ("45", 1): 1}, {}),
    ("without (20',1,5)", {("20'", 0): 1, ("35", 0): 1, ("45", 1): 1}, {}),
    ("the note's list: (84,1,1) [DDbar] + (20',1,5) + (45,1,3)", {("20'", 2): 1, ("45", 1): 1}, {("84", 0): 1}),
    ("the note's list + (20',1,1) + (1,1,5) (all allowed-or-listed favouring channels)",
     {("20'", 0): 1, ("20'", 2): 1, ("45", 1): 1}, {("84", 0): 1, ("1", 2): 1}),
    ("only the level-allowed ones: (20',1,1) + (1,1,5)", {("20'", 0): 1}, {("1", 2): 1}),
]
print("\nrc3c global minimum on |Delta|^2 + |Delta-bar|^2 = 1 (D-terms included, equal couplings), 10 starts:")
for label, dd, db in TESTS:
    pot = Pot2(dd, db)
    vsm = min(pot(np.sqrt(a) * CONF["D5"], np.sqrt(1 - a) * CONF["D5"])[0] for a in np.linspace(0, 1, 401))
    res = minimise_free(pot, nstart=10, seed=11)
    vmin, v, vb = res[0]
    nzero = sum(1 for r in res if r[0] < 1e-8)
    nsm = sum(1 for r in res if r[0] < 1e-8 and is_sm_type(r[1], r[2]))
    print(f"     {label}")
    print(f"        SM point {vsm:.3e} | global min {vmin:.3e} | starts reaching ~0: {nzero}/10, of which SM-type: {nsm}")
    print("        best minimiser: " + orbit_diagnostics(v, vb, lambda u: F.f_dd("35", 2, u)))
    if nzero > nsm:
        bad = [r for r in res if r[0] < 1e-8 and not is_sm_type(r[1], r[2])][0]
        print("        a non-SM zero:  " + orbit_diagnostics(bad[1], bad[2], lambda u: F.f_dd("35", 2, u)))
print("\nrc3c DONE")
