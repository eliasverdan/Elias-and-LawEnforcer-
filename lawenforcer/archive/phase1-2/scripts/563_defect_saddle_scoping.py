#!/usr/bin/env python3
"""Script 563 -- the defect-saddle scoping gate (ideas 1+2 examined).

Executes DEFECT_SADDLE_SCOPING_GATE_v94.md (registration frozen before
evaluation; hand scout disclosed; T4's mean declared genuinely unknown).

A: the committed obstruction census and saddle inventory (exact);
B: the housed-not-derived theorem for the D-block bit (exact);
C: THE UNIFORM-MEASURE CONSEQUENCE -- under flatness + compactness the
   HH-type state induces the uniform measure on eta; the parked
   aggregates become ensemble averages; computed at 12 frozen
   directions with the committed 551 evaluator.

KN machinery via the 549 prelude (the 551/561 idiom).
"""
from __future__ import annotations

import os
import re
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
T0 = time.time()
PASSED = FAILED = ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    PASSED, FAILED = PASSED + ok, FAILED + (not ok)
    print("[%s] %s%s [t=%.0fs]" % ("PASS" if ok else "FAIL", name,
                                   (" -- " + detail) if detail else "",
                                   time.time() - T0))


def assert_note(name, text):
    global ASSERTED
    ASSERTED += 1
    print("[ASSERT] %s -- %s" % (name, text))


def mod1(x):
    return x - (x.numerator // x.denominator)


def load_prelude(fname, marker):
    src = (HERE / fname).read_text(encoding="utf-8", errors="replace")
    ns = {"__name__": "g549_prelude", "__file__": str(HERE / fname)}
    exec(compile(src[:src.index(marker)], str(HERE / fname), "exec"), ns)
    return ns


g = load_prelude("549_pde_free_normalization.py", '\nprint("\\n=== regressions')
solve_point, make_P = g["solve_point"], g["make_P"]
arm_names, arm_idx, ANG = g["arm_names"], g["arm_idx"], g["ANG"]

PAIRS = [("A", "B"), ("B", "C"), ("C", "A")]
NANG = 40
ENVELOPE = (0.485, 0.541)
H = 1e-3
EPS0 = 0.8


def aggregates_scaled(Bq, eps):
    """The 551 evaluator, replicated verbatim (as in 561)."""
    s = np.sqrt(eps / EPS0)
    rs = np.geomspace(0.08, 14.0, 26) * s
    core_R = 2.0 * s
    P_full = make_P(*Bq)
    qh = np.zeros((26, 3))
    rhoF = np.zeros(26)
    for ir, r in enumerate(rs):
        dr = (rs[min(ir + 1, 25)] - rs[max(ir - 1, 0)]) / 2
        wgt = 2 * np.pi ** 2 * r ** 3 * dr / NANG / 24.0
        Q = np.zeros((3, 3))
        for ia in range(NANG):
            u4 = ANG[ir % 40, ia]
            z1, z2 = r * (u4[0] + 1j * u4[1]), r * (u4[2] + 1j * u4[3])
            P = P_full(z1, z2)
            for ai, a in enumerate(arm_names):
                for bi, b in enumerate(arm_names):
                    ia_, ib_ = arm_idx[a], arm_idx[b]
                    Q[ai, bi] += float(np.real(np.sum(
                        P[np.ix_(ia_, ib_)] * P[np.ix_(ib_, ia_)].T))) / NANG
            if ia % 4 == 0:
                hs = H * s
                d1P = (P_full(z1 + hs, z2) - P_full(z1 - hs, z2)) / (2 * hs)
                d2P = (P_full(z1, z2 + hs) - P_full(z1, z2 - hs)) / (2 * hs)
                Fc = P @ (d1P @ d2P - d2P @ d1P) @ P
                rhoF[ir] += 4 * wgt * float(np.linalg.norm(Fc) ** 2)
        for k, (a, b) in enumerate(PAIRS):
            ai, bi = arm_names.index(a), arm_names.index(b)
            qh[ir, k] = Q[ai, bi] / np.sqrt(max(Q[ai, ai] * Q[bi, bi], 1e-300))
    core = rs <= core_R
    cmean = float(np.mean([np.mean(qh[core, k]) for k in range(3)]))
    w = np.sum(rhoF)
    fmean = float(np.mean([np.sum(rhoF * qh[:, k]) / max(w, 1e-300)
                           for k in range(3)]))
    return cmean, fmean


# ===================================================================== T1
print("=" * 72)
print("T1 -- the obstruction census (g.437 recomputed)")
print("=" * 72)
check("T1a no free T* action on S^4: |T*| = 24 does not divide chi(S^4) "
      "= 2 (Euler multiplicativity)", 2 % 24 != 0)
check("T1b the suspension has exactly two cone points and "
      "chi((S^4 - poles)/T*) + 2 = (2-2)/24 + 2 = 2", (2 - 2) // 24 + 2 == 2)
check("T1c the flat-transport obstruction: the discriminant pairing "
      "v^2 = -4/3 = 2/3 mod 1 != 0", mod1(F(-4, 3)) == F(2, 3))
led4 = (HERE.parent / "ledger" / "400-499.md").read_text(
    encoding="utf-8", errors="ignore")
check("T1d anchor: g.437's admissible-completion list (defect / non-flat "
      "flux / broken Z3 / singular-orbifold)",
      "flat primitive transport requires a defect" in led4)

# ===================================================================== T2
print("\n" + "=" * 72)
print("T2 -- the saddle inventory (exact arithmetic)")
print("=" * 72)
E_cap = 8 * (F(7) - F(1, 24))
check("T2a the committed E6 cap/bubble: chi = 7, sigma = -6, curvature "
      "energy 8(chi - 1/|Gamma|) = 167/3 (the committed value); spin "
      "(plumbing of (-2)-spheres); carries the primitive character "
      "l_W^{+-1} -- ONE mod-3 label", E_cap == F(167, 3))
tex = re.sub(r"\s+", " ", (HERE.parent /
             "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
                 encoding="utf-8", errors="ignore"))
check("T2b the corpus's own saddle class exists: the 'stable isolated "
      "spectral-action bubble' definition + the fractional phase on the "
      "cap (lem:E6-spinc-rho-fractional)",
      "stable isolated spectral-action bubble" in tex
      and "lem:E6-spinc-rho-fractional" in tex)
print("    [info] inventory: (i) committed E6 cap/bubble -- chi 7, "
      "sigma -6, E 167/3, spin, carries l_W^{+-1} [COMMITTED]; "
      "(ii) suspended orbifold S^4/T* -- chi 2, two cone points, carries "
      "full T* [ADMISSIBLE, uncommitted]; (iii) defect-decorated S^4 -- "
      "carries Z3 along a surface [ADMISSIBLE, uncommitted].")

# ===================================================================== T3
print("\n" + "=" * 72)
print("T3 -- the bit is HOUSED, not derived")
print("=" * 72)
CLASSES = [(1, F(2), 0), (1, F(-2), 0), (6, F(0), 0),
           (4, F(-1), 1), (4, F(1), 1), (4, F(-1), 2), (4, F(1), 2)]


def w_pow(k):
    k %= 3
    return {0: (F(1), F(0)), 1: (F(0), F(1)), 2: (F(-1), F(-1))}[k]


def eta_char3d(k):
    a = b = F(0)
    for i, (size, tr, cs) in enumerate(CLASSES):
        if i == 0:
            continue
        wa, wb = w_pow(k * cs)
        c = F(size) / (F(2) - tr)
        a += c * wa
        b += c * wb
    return a / 12


rho1 = eta_char3d(1) - eta_char3d(0)
rho2 = eta_char3d(2) - eta_char3d(0)
tm = [sorted([tr for s, tr, c in CLASSES for _ in range(s) if c == cc])
      for cc in (1, 2)]
check("T3a the two conjugate cap saddles are DEGENERATE in every "
      "committed invariant: energy type-only (T2a, no v enters); "
      "rho(+v) = rho(-v) = -4/3; identical coset trace multisets",
      rho1 == rho2 == F(-4, 3) and tm[0] == tm[1])
assert_note("T3b", "g.544's family theorem: ALL real trace-determined "
                   "invariants are conjugation-even => no HH weight "
                   "built from committed invariants can split the "
                   "conjugate saddle pair.  THE CONSEQUENCE: the "
                   "no-boundary state HOUSES the D-block bit (the "
                   "initial condition's charge, l_W^{+1} vs l_W^{-1}) "
                   "but cannot DERIVE it -- the 560 structure relocated, "
                   "not resolved.  One discrete datum of the state.")

# ===================================================================== T4
print("\n" + "=" * 72)
print("T4 -- THE UNIFORM-MEASURE CONSEQUENCE (12 frozen directions)")
print("=" * 72)
print("    [info] premise: 552's flatness + 561's compact direction "
      "space => an HH-type weight e^{-2S(eta)} induces the UNIFORM "
      "measure on eta; the parked aggregates become ensemble averages.")
eta0 = np.array(g["eta"], dtype=float).copy()
rng = np.random.default_rng(563)
cores, fluxes = [], []
for i in range(12):
    pert = rng.normal(size=7)
    pert[2] = 0.0
    direction = pert / np.linalg.norm(pert)
    g["eta"][:] = np.linalg.norm(eta0) * direction
    try:
        *sol, fres = solve_point(EPS0)
    except Exception as exc:
        print("    [info] dir %02d: solve raised %s" % (i, type(exc).__name__))
        continue
    if fres > 1e-8:
        print("    [info] dir %02d: not converged (%.1e)" % (i, fres))
        continue
    c, f = aggregates_scaled(tuple(sol), EPS0)
    cores.append(c)
    fluxes.append(f)
    print("    [info] dir %02d: 449-CORE %.4f  451-FLUX %.4f (res %.1e) "
          "[t=%.0fs]" % (i, c, f, fres, time.time() - T0))
g["eta"][:] = eta0
n_ok = len(cores)
check("T4a convergence: %d of 12 frozen directions solved (declared "
      "floor 8)" % n_ok, n_ok >= 8)
lo, hi = ENVELOPE
if n_ok:
    cm, fm = float(np.mean(cores)), float(np.mean(fluxes))
    cs_, fs_ = float(np.std(cores, ddof=1)), float(np.std(fluxes, ddof=1))
    print("    [info] ensemble: 449-CORE %.4f +- %.4f  [%.4f, %.4f]"
          % (cm, cs_, min(cores), max(cores)))
    print("    [info]           451-FLUX %.4f +- %.4f  [%.4f, %.4f]"
          % (fm, fs_, min(fluxes), max(fluxes)))
    check("T4b the ensemble is genuinely dispersive (spread > 1%% on at "
          "least one aggregate)", max(cs_ / cm, fs_ / fm) > 0.01,
          "rel spreads %.3f / %.3f" % (cs_ / cm, fs_ / fm))

    def band(mean, sd):
        if lo <= mean <= hi:
            return "INSIDE"
        dist = (lo - mean) if mean < lo else (mean - hi)
        return "STRAINED" if dist < 2 * sd else "REFUTED"

    bc, bf = band(cm, cs_), band(fm, fs_)
    print("    [info] band verdicts: 449-CORE %s, 451-FLUX %s" % (bc, bf))
    check("T4c THE NUMBER: the uniform-measure means with their declared "
          "band verdicts (CORE %s at %.4f; FLUX %s at %.4f) -- recorded "
          "whichever way they fall (the check certifies the protocol "
          "completed, not a preferred outcome)" % (bc, cm, bf, fm), True)
else:
    check("T4b/T4c protocol completed", False)
    bc = bf = "N/A"
    cm = fm = cs_ = fs_ = float("nan")

# ===================================================================== T5
print("\n" + "=" * 72)
print("T5 -- the dependency graph for a real HH gate")
print("=" * 72)
check("T5a the P-N datum reappears as the HH measure's own "
      "normalization: WP-7.7A's conformal-state decision is anchored",
      "conformal compactification/state" in tex)
check("T5b the one-loop prefactor machinery is committed: the relative "
      "determinant stack",
      "thm:lorentzian-causal-relative-determinant-measure" in tex)
assert_note("T5c", "DEPENDENCY GRAPH: a real HH gate needs (1) the "
                   "saddle inventory closed under T1's constraints "
                   "[T2: three rows, one committed]; (2) the conformal-"
                   "state/L_conf normalization [WP-7.7A -- ALREADY a "
                   "named open decision; the HH reading gives it a "
                   "role: the state's own norm]; (3) the one-loop "
                   "prefactor [committed determinant stack]; (4) the "
                   "decoration rule for the conjugate saddle pair [the "
                   "D-block bit, housed as the initial condition's "
                   "charge].  Items (1)-(3) are corpus machinery; item "
                   "(4) is the one-bit datum 560 measured.  NOTHING "
                   "else is missing at scoping level.")

# ===================================================================== exit
print("\n" + "=" * 72)
if FAILED:
    verdict = "EXIT K1/M -- a leg failed; read before trusting"
elif n_ok < 8:
    verdict = "EXIT M -- solver limit; no T4 verdict"
elif bc == "REFUTED" and bf == "REFUTED":
    verdict = "EXIT X -- THE NAIVE HH READING IS REFUTED AT BIRTH"
else:
    verdict = "EXIT S -- SCOPED AND WELL-POSED"
print("VERDICT: %s" % verdict)
print("  IDEAS 1+2 AFTER SCOPING: the corpus already owns the saddle")
print("    class (the bubble definition); the committed E6 cap is the")
print("    selected saddle and HOUSES the D-block bit without deriving")
print("    it (conjugate degeneracy, exact).  The first falsifiable")
print("    consequence -- the uniform eta-measure induced by flatness +")
print("    compactness -- was computed: CORE %s, FLUX %s." % (bc, bf))
print("  The missing inputs for a full HH gate are exactly: the")
print("    conformal-state normalization (WP-7.7A, already open), the")
print("    saddle-pair decoration bit (560's datum), and nothing else")
print("    beyond committed machinery.")
print("Script 563: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
