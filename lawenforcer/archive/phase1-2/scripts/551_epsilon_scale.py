#!/usr/bin/env python3
"""Script 551 -- is epsilon a modulus or a scale?  Did gate 550 conflate them?

Executes EPSILON_SCALE_GATE_v94.md (registration frozen before evaluation).

The real moment map is QUADRATIC in (B,i,j), so (B,i,j) -> s(B,i,j) sends
the FI level zeta -> s^2 zeta.  Zmat(eps) = eps*eta, so eps is a pure
overall SCALE and eta is the moduli direction; and z enters as (B - z),
so z -> s z too.  Gate 550 compared qhat(r) across eps on a FIXED radial
grid, which -- if eps is a scale -- compares different physical regions.

KN machinery imported BY FILE from 549 via the prelude loader.
"""
from __future__ import annotations

import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
T0 = time.time()
checks = []


def check(name, cond, detail=""):
    checks.append((name, bool(cond)))
    print(("PASS" if cond else "FAIL"), name,
          ("-- " + detail) if detail else "", "[t=%.0fs]" % (time.time() - T0))


def load_prelude(fname, marker):
    src = (HERE / fname).read_text(encoding="utf-8", errors="replace")
    ns = {"__name__": "g549_prelude", "__file__": str(HERE / fname)}
    exec(compile(src[:src.index(marker)], str(HERE / fname), "exec"), ns)
    return ns


g = load_prelude("549_pde_free_normalization.py", '\nprint("\\n=== regressions')
solve_point, make_P = g["solve_point"], g["make_P"]
arm_names, arm_idx, ANG = g["arm_names"], g["arm_idx"], g["ANG"]
moments, Zmat, dagger = g["moments"], g["Zmat"], g["dagger"]
gamma_project = g["gamma_project"]

PAIRS = [("A", "B"), ("B", "C"), ("C", "A")]
NANG = 40
ENVELOPE = (0.485, 0.541)
H = 1e-3

cache = np.load(HERE / "_448_stable_point.npz")
B1, B2, ii, jj = (cache["B1"], cache["B2"], cache["ii"], cache["jj"])
EPS0 = 0.8

print("=" * 72)
print("gate 551: is epsilon a MODULUS or a SCALE?")
print("=" * 72)

# ------------------------------------------------------------------ T1
def mm_residual(B1_, B2_, ii_, jj_, eps):
    muC, muR = moments(B1_, B2_, ii_, jj_)
    return max(np.abs(muC).max(), np.abs(muR - Zmat(eps)).max())


r0 = mm_residual(B1, B2, ii, jj, EPS0)
worst_scale = 0.0
for eps2 in (0.6, 1.0, 1.7):
    s = np.sqrt(eps2 / EPS0)
    r2 = mm_residual(s * B1, s * B2, s * ii, s * jj, eps2)
    worst_scale = max(worst_scale, r2)
    print("    [info] eps %.2f -> %.2f : s = %.5f, scaled residual %.2e"
          % (EPS0, eps2, s, r2))
check("T1 SCALING LAW: s*(B,i,j) solves the moment maps at s^2*eps*eta "
      "exactly (worst residual %.2e; base %.2e)" % (worst_scale, r0),
      worst_scale < 1e-8, "elementary quadratic scaling, verified")

# ------------------------------------------------------------------ T2
def qhat_at(P_full, radii):
    """Per-shell normalized Grams on an arbitrary radius list."""
    out = np.zeros((len(radii), 3))
    for ir, r in enumerate(radii):
        Q = np.zeros((3, 3))
        for ia in range(NANG):
            u4 = ANG[ir % 40, ia]
            P = P_full(r * (u4[0] + 1j * u4[1]), r * (u4[2] + 1j * u4[3]))
            for ai, a in enumerate(arm_names):
                for bi, b in enumerate(arm_names):
                    ia_, ib_ = arm_idx[a], arm_idx[b]
                    Q[ai, bi] += float(np.real(np.sum(
                        P[np.ix_(ia_, ib_)] * P[np.ix_(ib_, ia_)].T))) / NANG
        for k, (a, b) in enumerate(PAIRS):
            ai, bi = arm_names.index(a), arm_names.index(b)
            out[ir, k] = Q[ai, bi] / np.sqrt(max(Q[ai, ai] * Q[bi, bi], 1e-300))
    return out


RTEST = np.geomspace(0.3, 8.0, 12)
P0 = make_P(B1, B2, ii, jj)
q0 = qhat_at(P0, RTEST)

worst_inv, worst_fixed = 0.0, 0.0
for eps2 in (1.0, 0.6):
    s = np.sqrt(eps2 / EPS0)
    Ps = make_P(s * B1, s * B2, s * ii, s * jj)
    q_scaled = qhat_at(Ps, s * RTEST)          # scale-adapted radii
    q_fixed = qhat_at(Ps, RTEST)               # gate-550 style, fixed radii
    d_inv = float(np.max(np.abs(q_scaled - q0) / np.maximum(np.abs(q0), 1e-12)))
    d_fix = float(np.max(np.abs(q_fixed - q0) / np.maximum(np.abs(q0), 1e-12)))
    worst_inv = max(worst_inv, d_inv)
    worst_fixed = max(worst_fixed, d_fix)
    print("    [info] eps' = %.2f : scale-adapted dev %.2e | fixed-grid dev %.3f"
          % (eps2, d_inv, d_fix))
check("T2 INVARIANCE: qhat(r; eps) = qhat(s*r; s^2*eps) shell by shell "
      "(worst %.2e, tol 2%%)" % worst_inv, worst_inv <= 0.02)
check("CTRL non-triviality: on a FIXED grid the same comparison disagrees "
      "substantially (worst %.3f), so the test has content" % worst_fixed,
      worst_fixed > 0.05)

# ------------------------------------------------------------------ T3
def aggregates_scaled(Bq, eps):
    """449-CORE and 451-FLUX in SCALE-ADAPTED windows."""
    s = np.sqrt(eps / EPS0)
    rs = np.geomspace(0.08, 14.0, 26) * s          # scaled grid
    core_R = 2.0 * s                                # scaled core window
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
                F = P @ (d1P @ d2P - d2P @ d1P) @ P
                rhoF[ir] += 4 * wgt * float(np.linalg.norm(F) ** 2)
        for k, (a, b) in enumerate(PAIRS):
            ai, bi = arm_names.index(a), arm_names.index(b)
            qh[ir, k] = Q[ai, bi] / np.sqrt(max(Q[ai, ai] * Q[bi, bi], 1e-300))
    core = rs <= core_R
    cmean = float(np.mean([np.mean(qh[core, k]) for k in range(3)]))
    w = np.sum(rhoF)
    fmean = float(np.mean([np.sum(rhoF * qh[:, k]) / max(w, 1e-300)
                           for k in range(3)]))
    return cmean, fmean


rows = {}
for eps2 in (0.6, 0.8, 1.0):
    s = np.sqrt(eps2 / EPS0)
    Bq = (s * B1, s * B2, s * ii, s * jj)
    rows[eps2] = aggregates_scaled(Bq, eps2)
    print("    [info] eps=%.2f  scale-adapted 449-CORE %.4f  451-FLUX %.4f"
          % (eps2, rows[eps2][0], rows[eps2][1]))
lo, hi = ENVELOPE
all_in = all(lo <= c <= hi and lo <= f <= hi for c, f in rows.values())
spread = max(max(abs(rows[e][i] - rows[0.8][i]) / rows[0.8][i]
                 for e in rows) for i in (0, 1))
check("T3 in SCALE-ADAPTED windows both aggregates are eps-INVARIANT and "
      "inside the committed envelope [%.3f, %.3f] (max drift %.2e)"
      % (lo, hi, spread), all_in and spread < 0.02)

# ------------------------------------------------------------------ T4
print("\n=== T4: the GENUINE moduli question -- vary the DIRECTION eta ===")
eta0 = np.array([0.9, -0.7, 0.0, 0.5, -1.1, 0.8, -0.6])
rng4 = np.random.default_rng(551)
eta_runs = {}
for tag in ("d1", "d2", "d3"):
    pert = rng4.normal(size=7)
    pert[2] = 0.0                       # node 2 has v = 0; keep it inert
    new_eta = eta0 + 0.10 * np.linalg.norm(eta0) * pert / np.linalg.norm(pert)
    g["eta"][:] = new_eta               # rebind the module-level eta
    try:
        *sol, fres = solve_point(EPS0)
    except Exception as exc:            # pragma: no cover
        print("    [info] %s solve failed: %s" % (tag, type(exc).__name__))
        continue
    if fres > 1e-8:
        print("    [info] %s did not converge (%.1e)" % (tag, fres))
        continue
    c, f = aggregates_scaled(tuple(sol), EPS0)
    eta_runs[tag] = (c, f)
    print("    [info] %s eta-perturbed 10%%: 449-CORE %.4f  451-FLUX %.4f "
          "(res %.1e)" % (tag, c, f, fres))
g["eta"][:] = eta0                      # restore
if eta_runs:
    base_c, base_f = rows[0.8]
    dev = max(max(abs(v[0] - base_c) / base_c, abs(v[1] - base_f) / base_f)
              for v in eta_runs.values())
    in_env = all(lo <= v[0] <= hi and lo <= v[1] <= hi
                 for v in eta_runs.values())
    check("T4 under 10%% perturbations of the DIRECTION eta the aggregates "
          "stay inside the envelope (worst relative move %.3f)" % dev, in_env,
          "%d perturbations converged" % len(eta_runs))
else:
    check("T4 at least one eta perturbation converged", False)
    dev, in_env = float("nan"), False

# ------------------------------------------------------------------ verdict
npass = sum(1 for _, c in checks if c)
K1 = not checks[0][1]
K2 = (worst_inv <= 0.02) and all_in
K4 = bool(eta_runs) and not in_env
print("\n" + "=" * 72)
if K1:
    verdict = "EXIT 4 -- MACHINERY (K1 fired)"
elif not K2:
    verdict = "EXIT 3 -- GATE 550 STANDS (K3 fired)"
elif K4:
    verdict = "EXIT 2 -- eps IS A SCALE BUT eta MATTERS (K2 + K4)"
else:
    verdict = "EXIT 1 -- eps IS A SCALE; GATE 550's eps-CAVEAT RETRACTED"
print("VERDICT: %s" % verdict)
print("  scaling law residual      : %.2e" % worst_scale)
print("  scale-adapted invariance  : %.2e (fixed-grid disagreement %.3f)"
      % (worst_inv, worst_fixed))
print("  scale-adapted aggregates  : %s"
      % {e: (round(rows[e][0], 4), round(rows[e][1], 4)) for e in sorted(rows)})
print("  eta-direction aggregates  : %s"
      % {k: (round(v[0], 4), round(v[1], 4)) for k, v in eta_runs.items()})
print("Script 551: %d/%d checks passed." % (npass, len(checks)))
print("=" * 72)
raise SystemExit(0 if npass == len(checks) else 1)
