"""a3_common.py -- Test L3F, Agent A: the cutoff family of A3 and helpers shared by a3ab.py and a3c.py.
Cutoff family (brief sec. 4 A3): completely monotone, sums of exponentials of either sign, damped oscillations
e^{-u} cos(a u) (and variants), C^2 compact-support cutoffs (polynomial steps and bumps, either sign).
26 named cutoffs + 110 random ones (numpy default_rng(41114))."""
import math
import numpy as np
import l3f_lib as L

SCALES = [1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0]       # M_1 = (m_R,max / Lambda)^2  (DV1)
GHOST_TOL = 1e-12                                      # DV5
MARGINAL_TOL = 1e-8


def named_cutoffs():
    C = L.Cutoff
    E, D, Pw, B, S = L.Exp, L.DampOsc, L.Power, L.Bump, L.PolyStep
    out = [
        C([E(1, 1)], "N01 e^-u", "cm"),
        C([Pw(1, 1, 3)], "N02 (1+u)^-3", "cm"),
        C([E(1, 1), E(0.5, 5), Pw(0.2, 0.3, 4)], "N03 e^-u+.5e^-5u+.2(1+u/.3)^-4", "cm"),
        C([E(1, 10), E(0.3, 0.3)], "N04 e^-10u+.3e^-.3u", "cm"),
        C([E(2, 2), E(-1, 1)], "N05 2e^-2u-e^-u", "exp-sc"),
        C([E(1, 3), E(-0.5, 1)], "N06 e^-3u-.5e^-u", "exp-sc"),
        C([E(3, 2), E(-1, 1), E(-1, 4)], "N07 3e^-2u-e^-u-e^-4u", "exp-sc"),
        C([E(1, 1), E(-2, 2)], "N08 e^-u-2e^-2u (f(0)<0)", "exp-sc"),
        C([E(1.2, 1), E(-1, 0.5)], "N09 1.2e^-u-e^-.5u", "exp-sc"),
    ]
    for k, a in enumerate([0.5, 1, 2, 3, 6, 12, 30]):
        out.append(C([D(1, 1, a)], "N%02d e^-u cos(%gu)" % (10 + k, a), "damped"))
    out += [
        C([D(1, 0.3, 2)], "N17 e^-.3u cos2u", "damped"),
        C([D(1, 0.5, 4, 1.0), E(0.3, 1)], "N18 e^-.5u cos(4u+1)+.3e^-u", "damped"),
        C([S(1, 2.0)], "N19 (1-u/2)^3_+", "c2-pos"),
        C([S(1, 0.5)], "N20 (1-u/.5)^3_+", "c2-pos"),
        C([B(1, 0.5, 0.45), E(0.05, 1)], "N21 bump(.5,.45)+.05e^-u", "c2-pos"),
        C([B(20, 0.10, 0.14), B(-1, 0.425, 0.17)], "N22 20bump(.1,.14)-bump(.425,.17)", "c2-sc"),
        C([S(1, 1.5), B(-0.6, 0.9, 0.3)], "N23 (1-u/1.5)^3_+-.6bump(.9,.3)", "c2-sc"),
        C([B(1, 0.3, 0.35), B(-0.5, 1.2, 0.5)], "N24 bump(.3,.35)-.5bump(1.2,.5)", "c2-sc"),
        C([B(1, 2.0, 0.5)], "N25 bump(2,.5) [f=0 on [0,1.5]]", "c2-pos"),
        C([S(1, 3.0), B(-0.35, 1.0, 0.6)], "N26 (1-u/3)^3_+-.35bump(1,.6)", "c2-sc"),
    ]
    return out


def random_cutoffs(seed=41114):
    rng = np.random.default_rng(seed)
    E, D, Pw, B, S = L.Exp, L.DampOsc, L.Power, L.Bump, L.PolyStep
    out = []
    plan = [("cm", 15), ("nonmono-pos", 15), ("exp-sc", 20), ("damped", 20), ("c2-sc", 20), ("c2-step-sc", 20)]
    k = 0
    for kind, n in plan:
        for _ in range(n):
            k += 1
            if kind == "cm":
                atoms = [E(abs(rng.normal()) + 0.05, 10 ** rng.uniform(-0.7, 1.3)) for _ in range(rng.integers(1, 4))]
                if rng.random() < 0.5:
                    atoms.append(Pw(abs(rng.normal()) + 0.05, 10 ** rng.uniform(-0.5, 0.5), rng.uniform(2.5, 5)))
            elif kind == "nonmono-pos":
                atoms = [E(0.05 + 0.2 * rng.random(), 1.0)]
                for _ in range(rng.integers(1, 4)):
                    atoms.append(B(abs(rng.normal()) + 0.1, rng.uniform(0.0, 2.0), 10 ** rng.uniform(-1.5, -0.2)))
            elif kind == "exp-sc":
                atoms = [E(rng.normal(), 10 ** rng.uniform(-0.7, 1.5)) for _ in range(rng.integers(2, 5))]
            elif kind == "damped":
                atoms = [D(1.0, 10 ** rng.uniform(-0.6, 0.7), rng.uniform(0, 40), rng.uniform(0, 2 * np.pi))]
                if rng.random() < 0.5:
                    atoms.append(E(rng.normal(), 10 ** rng.uniform(-0.5, 1)))
            elif kind == "c2-sc":
                atoms = [B(rng.normal(), rng.uniform(0.0, 1.5), 10 ** rng.uniform(-1.5, -0.2)) for _ in range(rng.integers(2, 5))]
                atoms.append(E(rng.normal() * 0.3, 1.0))
            else:   # c2-step-sc: positive C^2 step near 0, negative bump further out (ghost-free on small windows)
                atoms = [S(1.0, 10 ** rng.uniform(-0.5, 0.6)),
                         B(-rng.uniform(0.1, 1.5), rng.uniform(0.2, 2.0), 10 ** rng.uniform(-1.0, -0.1))]
            out.append(L.Cutoff(atoms, "R%03d %s" % (k, kind), kind))
    return out


def all_cutoffs():
    return named_cutoffs() + random_cutoffs()


def pi_grid(C, qmax):
    """pi_f on a grid of [0, qmax] (linear + log-spaced near 0)."""
    qs = np.unique(np.concatenate([[0.0], np.linspace(0.0, qmax, 1000), qmax * np.logspace(-9, 0, 300)]))
    ps = C.pi(qs, n=300)
    return qs, ps


def min_on(qs, ps, Q, C=None, refine=True):
    """min of pi_f on [0, Q] from the grid; golden refinement around the grid minimum (if C given)."""
    sel = qs <= Q * (1 + 1e-12)
    q = qs[sel]; p = ps[sel]
    j = int(np.argmin(p)); best = float(p[j]); qb = float(q[j])
    if C is not None and refine and 0 < j < len(q) - 1:
        a, b = q[j - 1], q[j + 1]
        g = (math.sqrt(5) - 1) / 2
        c, d = b - g * (b - a), a + g * (b - a)
        fc, fd = float(C.pi([c], n=600)[0]), float(C.pi([d], n=600)[0])
        for _ in range(30):
            if fc < fd:
                b, d, fd = d, c, fc; c = b - g * (b - a); fc = float(C.pi([c], n=600)[0])
            else:
                a, c, fc = c, d, fd; d = a + g * (b - a); fd = float(C.pi([d], n=600)[0])
        if min(fc, fd) < best:
            best = min(fc, fd); qb = c if fc < fd else d
    if C is not None:
        vQ = float(C.pi([Q], n=600)[0])
        if vQ < best:
            best, qb = vQ, Q
    return best, qb


def ghost_status(pmin, pi0):
    """('ghost' | 'ghost-free', marginal flag).  ghost iff min pi_f < -1e-12 |pi_f(0)| (DV5); marginal iff
    0 < |min pi_f| < 1e-8 |pi_f(0)|.  min pi_f == 0 exactly (f == 0 on the window) is ghost-free and 'degenerate'."""
    scale = abs(pi0) if pi0 != 0 else 1.0
    st = "ghost" if pmin < -GHOST_TOL * scale else "ghost-free"
    marg = bool(0.0 < abs(pmin) < MARGINAL_TOL * scale)
    return st, marg


def family_norms(F, M1):
    s = L.takagi_vals(F)
    return M1 * (s / s[0]) ** 2
