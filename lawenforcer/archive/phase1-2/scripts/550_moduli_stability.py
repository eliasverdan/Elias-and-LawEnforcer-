#!/usr/bin/env python3
"""Script 550 -- are the committed 449/451 functionals epsilon-stable?

Executes MODULI_STABILITY_GATE_v94.md (registration frozen before
evaluation).  Gate 549's top named successor.

Gate 549 PART B found the RAW total-Gram ratios moving 15.6/62.0/28.3%
across epsilon and explicitly declined to conclude anything about the
committed arc, because it used a different functional.  This gate uses
the COMMITTED ones -- gate 449's per-shell-normalized core window and
gate 451's flux weight -- on the committed grid, and asks whether the
"0.49 +- 0.03, no adjustable choices remaining" claim survives moving
the hyper-Kahler moduli point.

KN machinery imported BY FILE from 549 via a prelude loader (549 has no
__main__ guard, so a normal import would re-run its certificate -- the
defect disclosed at gate 547).

numpy + scipy(optimize).  Deterministic.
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
    """Execute only the DEFINITIONS above `marker` (the gate-547 idiom)."""
    src = (HERE / fname).read_text(encoding="utf-8", errors="replace")
    ns = {"__name__": "g549_prelude", "__file__": str(HERE / fname)}
    exec(compile(src[:src.index(marker)], str(HERE / fname), "exec"), ns)
    return ns


g = load_prelude("549_pde_free_normalization.py", '\nprint("\\n=== regressions')
solve_point = g["solve_point"]
make_P = g["make_P"]
arm_names = g["arm_names"]
arm_idx = g["arm_idx"]
ANG = g["ANG"]
dagger = g["dagger"]
np_ = np
pi = np.pi

# committed grid -- verbatim sc.448/449/451
NRAD, NANG, RMAX = 26, 40, 14.0
RS = np.geomspace(0.08, RMAX, NRAD)
PAIRS = [("A", "B"), ("B", "C"), ("C", "A")]
H = 1e-3

# frozen targets (imported)
TGT_CORE = {"AB": 0.336, "BC": 0.796, "CA": 0.489}
TGT_FLUX = {"AB": 0.262, "BC": 0.802, "CA": 0.393}
MEAN_CORE, MEAN_FLUX = 0.541, 0.486
ENVELOPE = (0.485, 0.541)
EPS_LIST = [0.6, 0.8, 1.0]


def shell_data(P_full):
    """Per-shell normalized Grams qhat and the flux weight rho_F --
    the committed 449/451 objects."""
    Q = np.zeros((NRAD, 3, 3))
    rhoF = np.zeros(NRAD)
    for ir, r in enumerate(RS):
        dr = (RS[min(ir + 1, NRAD - 1)] - RS[max(ir - 1, 0)]) / 2
        wgt = 2 * pi * pi * r ** 3 * dr / NANG / 24.0
        for ia in range(NANG):
            u4 = ANG[ir % 40, ia]
            z1 = r * (u4[0] + 1j * u4[1])
            z2 = r * (u4[2] + 1j * u4[3])
            P = P_full(z1, z2)
            for ai, a in enumerate(arm_names):
                for bi, b in enumerate(arm_names):
                    ia_, ib_ = arm_idx[a], arm_idx[b]
                    Q[ir, ai, bi] += float(np.real(np.sum(
                        P[np.ix_(ia_, ib_)] * P[np.ix_(ib_, ia_)].T))) / NANG
            if ia % 4 == 0:
                d1P = (P_full(z1 + H, z2) - P_full(z1 - H, z2)) / (2 * H)
                d2P = (P_full(z1, z2 + H) - P_full(z1, z2 - H)) / (2 * H)
                F = P @ (d1P @ d2P - d2P @ d1P) @ P
                rhoF[ir] += 4 * wgt * float(np.linalg.norm(F) ** 2)
    qhat = np.zeros((NRAD, 3))
    for ir in range(NRAD):
        for k, (a, b) in enumerate(PAIRS):
            ai, bi = arm_names.index(a), arm_names.index(b)
            den = np.sqrt(max(Q[ir, ai, ai] * Q[ir, bi, bi], 1e-300))
            qhat[ir, k] = Q[ir, ai, bi] / den
    return qhat, rhoF


def aggregates(qhat, rhoF):
    core = RS <= 2.0
    out_core = {("%s%s" % p): float(np.mean(qhat[core, k]))
                for k, p in enumerate(PAIRS)}
    wsum = float(np.sum(rhoF))
    out_flux = {("%s%s" % p): float(np.sum(rhoF * qhat[:, k]) / max(wsum, 1e-300))
                for k, p in enumerate(PAIRS)}
    core_frac = float(np.sum(rhoF[core]) / max(wsum, 1e-300))
    return out_core, out_flux, core_frac


print("=" * 72)
print("gate 550: are the COMMITTED 449/451 functionals epsilon-stable?")
print("=" * 72)

res = {}
cache = HERE / "_448_stable_point.npz"
for eps in EPS_LIST:
    if abs(eps - 0.8) < 1e-12 and cache.exists():
        d = np.load(cache)
        Bq = (d["B1"], d["B2"], d["ii"], d["jj"])
        fres = float(d["fres"])
    else:
        *sol, fres = solve_point(eps)
        Bq = tuple(sol)
    if fres > 1e-8:
        print("    [info] eps = %.2f did NOT converge (%.2e) -- excluded"
              % (eps, fres))
        continue
    qhat, rhoF = shell_data(make_P(*Bq))
    c, f, cf = aggregates(qhat, rhoF)
    res[eps] = {"core": c, "flux": f, "core_frac": cf, "fres": fres}
    print("    [info] eps=%.2f res=%.1e | 449-CORE %s mean %.4f | "
          "451-FLUX %s mean %.4f | rho_F core frac %.3f"
          % (eps, fres, {k: round(x, 4) for k, x in c.items()},
             np.mean(list(c.values())),
             {k: round(x, 4) for k, x in f.items()},
             np.mean(list(f.values())), cf))

check("K1a at least two epsilon points converged", len(res) >= 2,
      "%d converged" % len(res))
if len(res) < 2:
    raise SystemExit(1)

# ---------------------------------------------------------------- R1
if 0.8 in res:
    dev_c = max(abs(res[0.8]["core"][k] - TGT_CORE[k]) / TGT_CORE[k]
                for k in TGT_CORE)
    dev_f = max(abs(res[0.8]["flux"][k] - TGT_FLUX[k]) / TGT_FLUX[k]
                for k in TGT_FLUX)
    check("R1 at eps=0.8 both functionals reproduce their committed triples "
          "within 5%% (core dev %.3f, flux dev %.3f)" % (dev_c, dev_f),
          dev_c <= 0.05 and dev_f <= 0.05)
else:
    check("R1 the committed point is present", False)

# ---------------------------------------------------------------- T1
means = {e: {"core": float(np.mean(list(res[e]["core"].values()))),
             "flux": float(np.mean(list(res[e]["flux"].values())))}
         for e in res}
lo, hi = ENVELOPE
in_env = {e: (lo <= means[e]["core"] <= hi, lo <= means[e]["flux"] <= hi)
          for e in res}
all_in = all(a and b for a, b in in_env.values())
print("    [info] grand means by eps: %s"
      % {e: (round(means[e]["core"], 4), round(means[e]["flux"], 4))
         for e in sorted(res)})
check("T1 MAGNITUDE STABILITY: every grand mean lies inside the committed "
      "arc envelope [%.3f, %.3f] at every epsilon" % ENVELOPE, all_in,
      str({e: in_env[e] for e in sorted(res)}))

# ---------------------------------------------------------------- T2
dom = {e: (max(res[e]["core"], key=res[e]["core"].get),
           max(res[e]["flux"], key=res[e]["flux"].get)) for e in res}
bc_always = all(d == ("BC", "BC") for d in dom.values())
print("    [info] dominant pair by eps (core, flux): %s"
      % {e: dom[e] for e in sorted(res)})
check("T2 PATTERN STABILITY: BC is the largest pair in BOTH functionals at "
      "every epsilon", bc_always)

# ---------------------------------------------------------------- T3
spreads = {}
for tag in ("core", "flux"):
    for k in ("AB", "BC", "CA"):
        vals = [res[e][tag][k] for e in res]
        spreads["%s:%s" % (tag, k)] = ((max(vals) - min(vals))
                                       / max(abs(np.mean(vals)), 1e-30))
worst = max(spreads.values())
print("    [info] relative spread across eps: %s"
      % {k: round(x, 4) for k, x in spreads.items()})
check("T3 the committed functionals are markedly more stable than gate "
      "549's raw functional (worst here %.3f vs raw 0.620)" % worst,
      worst < 0.620, "improvement factor %.1fx" % (0.620 / max(worst, 1e-9)))

# ---------------------------------------------------------------- CTRL
cfs = {e: res[e]["core_frac"] for e in res}
check("CTRL rho_F stays core-concentrated at every epsilon (>= 0.70); "
      "gate 451 measured 0.958 at eps=0.8",
      all(x >= 0.70 for x in cfs.values()),
      str({e: round(cfs[e], 3) for e in sorted(res)}))

# ---------------------------------------------------------------- verdict
npass = sum(1 for _, c in checks if c)
K1 = not all(c for n, c in checks if n.startswith(("R1", "K1a")))
K2 = not all_in
K3 = not bc_always
print("\n" + "=" * 72)
if K1:
    verdict = "EXIT 4 -- MACHINERY (K1 fired)"
elif K2:
    verdict = "EXIT 2 -- QUALIFIED: the arc needs a MODULI CAVEAT (K2 fired)"
elif K3:
    verdict = "EXIT 3 -- FINGERPRINT-UNSTABLE (K3 fired)"
else:
    verdict = "EXIT 1 -- HARDENED"
print("VERDICT: %s" % verdict)
for e in sorted(res):
    print("  eps=%.2f  449-CORE mean %.4f   451-FLUX mean %.4f   "
          "rho_F core %.3f"
          % (e, means[e]["core"], means[e]["flux"], res[e]["core_frac"]))
print("  committed envelope [%.3f, %.3f]; worst entry spread %.3f "
      "(gate 549 raw: 0.620)" % (lo, hi, worst))
print("Script 550: %d/%d checks passed." % (npass, len(checks)))
print("=" * 72)
raise SystemExit(0 if npass == len(checks) else 1)
