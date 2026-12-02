"""Referee check r2: is the comass of omega(H) a function of the PS moment map (Theorem T's class)?

Reuses r1's construction (imported by exec of its set-up part, no re-implementation of the physics).
Tests:
 (1) states with equal marginal spectra but different structure: S-invertible decuplet (colour spread, weak pure),
     rank-2 colour states, random states;
 (2) points of the polystable locus mu_PS = 0 reached by gradient flow of |mu|^2 from random starts: if the comass
     varies there, it is not a function of mu;
 (3) for every state: comass/(4 sqrt 2), the top marginal eigenvalues, |mu|^2.
"""
import numpy as np

src = open(__file__.replace("r2_comass_vs_moment_map.py", "r1_comass_and_moments.py"), encoding="utf-8").read()
setup = src.split("# ---------------------------------------------------------------- the reference states")[0]
exec(compile(setup, "r1_setup", "exec"))
# r1's comass and omega_tensor live after the reference states; pull those definitions too
part = src.split("# ---------------------------------------------------------------- (A) the 5-form and its comass")[1]
defs = part.split("# sanity: a decomposable unit 5-form and a random one")[0]
exec(compile(defs, "r1_defs", "exec"))

rng2 = np.random.default_rng(7)


def marg(H):
    """Marginal spectra from the moment map (basis- and phase-independent):
    rho_A = 1/4 + sum_a mu_a T_a, so spec(sum_a mu_a X_a) on C^8 = spec(rho_A - 1/4), each value twice;
    rho_B = 1/2 + sum_a mu_a tau_a/2, so spec(sum_a mu^R_a Y_a) on C^8 = spec(rho_B - 1/2), each value four times."""
    Hn = H / np.linalg.norm(H)
    m4, mR = moment(Hn)
    eA8 = np.linalg.eigvalsh(sum(m * x for m, x in zip(m4, X4)))
    eB8 = np.linalg.eigvalsh(sum(m * x for m, x in zip(mR, XR)))
    eA = np.sort(eA8)[::-1][::2] + 0.25
    eB = np.sort(eB8)[::-1][::4] + 0.5
    rho = Hn @ Hn.conj().T
    return eA, eB, np.sort(np.linalg.eigvalsh(rho))[::-1]


def report(nm, H, starts=16, iters=60):
    Hn = H / np.linalg.norm(H)
    T, n126, n10 = omega_tensor(Hn)
    cm = comass(T, starts=starts, iters=iters)
    m4, mR = moment(Hn)
    eA, eB, er = marg(Hn)
    print("  %-26s comass/4sqrt2 = %.5f  |omega|/4sqrt2 = %.5f  |mu|^2 = %.5f  spec rhoA %s  rhoB %s  rank(H) %d" % (
        nm, cm / (4 * np.sqrt(2)), n126 / (4 * np.sqrt(2)), m4 @ m4 + mR @ mR, np.round(eA, 4), np.round(eB, 4),
        int(np.sum(er > 1e-9))))
    return cm


r_up = 0
print("(1) structured states")
SA = sum(np.outer(vec(a, r_up), vec(a, r_up)) for a in range(4))  # colour spread (x) weak pure: S-invertible decuplet
report("S-inv decuplet", SA)
T2 = sum(np.outer(vec(a, b), vec(a, b)) for a in range(2) for b in range(2))  # colour rank 2, weak spread
report("colour rank 2, weak spread", T2)
T3 = np.outer(vec(0, 0), vec(0, 0)) + np.outer(vec(1, 0), vec(1, 0))  # colour rank 2, weak pure
report("colour rank 2, weak pure", T3)
report("D5", np.outer(vec(0, 0), vec(0, 0)))

print("(2) random points of the polystable locus mu_PS = 0 (gradient flow of |mu|^2 inside Sym^2(C^8))")


def mu2(c):
    H = from_coords(c)
    m4, mR = moment(H)
    return float(m4 @ m4 + mR @ mR)


def flow_to_zero(c, steps=4000, lr=0.2):
    """Moment-map gradient flow H <- H - lr sum_a mu_a X_a.H (renormalised): decreases |mu|^2 (Kempf-Ness)."""
    H = from_coords(c)
    H = H / np.linalg.norm(H)
    for _ in range(steps):
        m4, mR = moment(H)
        if float(m4 @ m4 + mR @ mR) < 1e-14:
            break
        step = sum(m * act(x, H) for m, x in zip(m4, X4)) + sum(m * act(x, H) for m, x in zip(mR, XR))
        H = H - lr * step
        H = H / np.linalg.norm(H)
    return to_coords(H)


vals = []
for t in range(5):
    c = rng2.normal(size=dimS) + 1j * rng2.normal(size=dimS)
    c /= np.linalg.norm(c)
    c = flow_to_zero(c)
    H = from_coords(c)
    print("   |mu|^2 after flow: %.2e" % mu2(c))
    vals.append(report("mu=0 point %d" % t, H, starts=20, iters=60))
print("  spread of comass/4sqrt2 on mu = 0: min %.5f max %.5f" % (min(vals) / (4 * np.sqrt(2)), max(vals) / (4 * np.sqrt(2))))

print("(3) random states")
for t in range(4):
    c = rng2.normal(size=dimS) + 1j * rng2.normal(size=dimS)
    report("random %d" % t, from_coords(c / np.linalg.norm(c)))
