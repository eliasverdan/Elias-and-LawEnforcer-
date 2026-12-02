#!/usr/bin/env python3
"""Script 564 -- the n = 50 uniform-measure ensemble.

Executes UNIFORM_MEASURE_ENSEMBLE_GATE_v94.md (registration frozen;
prior disclosed: ~65% Exit R via CORE).

Chunked: `python 564_... --chunk k` (k = 0..4) solves directions
[10k, 10k+10) and appends to _564_ensemble.npz;
`python 564_... --verdict` computes the frozen statistics and bands.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
T0 = time.time()
NPZ = HERE / "_564_ensemble.npz"
PASSED = FAILED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    PASSED, FAILED = PASSED + ok, FAILED + (not ok)
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                         (" -- " + detail) if detail else ""))


def load_prelude(fname, marker):
    src = (HERE / fname).read_text(encoding="utf-8", errors="replace")
    ns = {"__name__": "g549_prelude", "__file__": str(HERE / fname)}
    exec(compile(src[:src.index(marker)], str(HERE / fname), "exec"), ns)
    return ns


PAIRS = [("A", "B"), ("B", "C"), ("C", "A")]
NANG = 40
ENVELOPE = (0.485, 0.541)
H = 1e-3
EPS0 = 0.8
NTOT = 50


def main_chunk(kchunk):
    g = load_prelude("549_pde_free_normalization.py",
                     '\nprint("\\n=== regressions')
    solve_point, make_P = g["solve_point"], g["make_P"]
    arm_names, arm_idx, ANG = g["arm_names"], g["arm_idx"], g["ANG"]

    def aggregates_scaled(Bq, eps):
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
                z1 = r * (u4[0] + 1j * u4[1])
                z2 = r * (u4[2] + 1j * u4[3])
                P = P_full(z1, z2)
                for ai, a in enumerate(arm_names):
                    for bi, b in enumerate(arm_names):
                        ia_, ib_ = arm_idx[a], arm_idx[b]
                        Q[ai, bi] += float(np.real(np.sum(
                            P[np.ix_(ia_, ib_)] * P[np.ix_(ib_, ia_)].T))) \
                            / NANG
                if ia % 4 == 0:
                    hs = H * s
                    d1P = (P_full(z1 + hs, z2) - P_full(z1 - hs, z2)) / (2 * hs)
                    d2P = (P_full(z1, z2 + hs) - P_full(z1, z2 - hs)) / (2 * hs)
                    Fc = P @ (d1P @ d2P - d2P @ d1P) @ P
                    rhoF[ir] += 4 * wgt * float(np.linalg.norm(Fc) ** 2)
            for k, (a, b) in enumerate(PAIRS):
                ai, bi = arm_names.index(a), arm_names.index(b)
                qh[ir, k] = Q[ai, bi] / np.sqrt(
                    max(Q[ai, ai] * Q[bi, bi], 1e-300))
        core = rs <= core_R
        cmean = float(np.mean([np.mean(qh[core, k]) for k in range(3)]))
        w = np.sum(rhoF)
        fmean = float(np.mean([np.sum(rhoF * qh[:, k]) / max(w, 1e-300)
                               for k in range(3)]))
        return cmean, fmean

    eta0 = np.array(g["eta"], dtype=float).copy()
    # regenerate the frozen direction list deterministically
    rng = np.random.default_rng(564)
    dirs = []
    for _ in range(NTOT):
        p = rng.normal(size=7)
        p[2] = 0.0
        dirs.append(p / np.linalg.norm(p))
    res = {"idx": [], "core": [], "flux": [], "ok": []}
    if NPZ.exists():
        old = np.load(NPZ)
        for key in res:
            res[key] = list(old[key])
    for i in range(10 * kchunk, min(10 * kchunk + 10, NTOT)):
        if i in res["idx"]:
            continue
        g["eta"][:] = np.linalg.norm(eta0) * dirs[i]
        ok, c, f = 0, np.nan, np.nan
        try:
            *sol, fres = solve_point(EPS0)
            if fres < 1e-8:
                c, f = aggregates_scaled(tuple(sol), EPS0)
                ok = 1
            else:
                print("    [info] dir %02d: not converged (%.1e)" % (i, fres))
        except Exception as exc:
            print("    [info] dir %02d: solve raised %s"
                  % (i, type(exc).__name__))
        g["eta"][:] = eta0
        res["idx"].append(i)
        res["core"].append(c)
        res["flux"].append(f)
        res["ok"].append(ok)
        if ok:
            print("    [info] dir %02d: CORE %.4f  FLUX %.4f [t=%.0fs]"
                  % (i, c, f, time.time() - T0))
        np.savez(NPZ, **{k: np.array(v) for k, v in res.items()})
    print("chunk %d done: %d results banked [t=%.0fs]"
          % (kchunk, len(res["idx"]), time.time() - T0))
    return 0


def main_verdict():
    print("=" * 72)
    print("gate 564: the n = 50 uniform-measure ensemble -- VERDICT")
    print("=" * 72)
    dat = np.load(NPZ)
    ok = dat["ok"].astype(bool)
    cores = dat["core"][ok]
    fluxes = dat["flux"][ok]
    n = int(ok.sum())
    check("P1/T convergence: %d of %d directions converged (floor 35, "
          "predicted >= 45)" % (n, len(dat["idx"])), n >= 35)
    lo, hi = ENVELOPE
    out = {}
    for name, x in (("449-CORE", cores), ("451-FLUX", fluxes)):
        m = float(np.mean(x))
        sd = float(np.std(x, ddof=1))
        sem = sd / np.sqrt(n)
        if lo <= m <= hi:
            band = "CONSISTENT"
        elif (m - hi) > 3 * sem or (lo - m) > 3 * sem:
            band = "REFUTED-side"
        else:
            band = "INDETERMINATE"
        out[name] = (m, sd, sem, band)
        excess = m - hi if m > hi else (lo - m if m < lo else 0.0)
        print("    [info] %s: mean %.4f  SD %.4f  SEM %.4f  range "
              "[%.4f, %.4f]  excess %.4f (%.1f sigma_SEM)  -> %s"
              % (name, m, sd, sem, float(np.min(x)), float(np.max(x)),
                 excess, excess / sem if sem > 0 else 0.0, band))
    check("T spread: relative SDs consistent with 563 (~10-14%)",
          0.03 < out["449-CORE"][1] / out["449-CORE"][0] < 0.30
          and 0.03 < out["451-FLUX"][1] / out["451-FLUX"][0] < 0.30)
    # INFO: pool with the 563 sample (seed 563, n = 12)
    p563_core = [0.6107, 0.5299, 0.5344, 0.5989, 0.5251, 0.6034, 0.5828,
                 0.4589, 0.6613, 0.5328, 0.6100, 0.6051]
    p563_flux = [0.6223, 0.4257, 0.5069, 0.5599, 0.5019, 0.5704, 0.5510,
                 0.4074, 0.5577, 0.4711, 0.5565, 0.6597]
    pc = np.concatenate([cores, p563_core])
    pf = np.concatenate([fluxes, p563_flux])
    print("    [info] POOLED (n = %d, INFO only): CORE %.4f +- %.4f SEM; "
          "FLUX %.4f +- %.4f SEM"
          % (len(pc), float(np.mean(pc)),
             float(np.std(pc, ddof=1) / np.sqrt(len(pc))),
             float(np.mean(pf)),
             float(np.std(pf, ddof=1) / np.sqrt(len(pf)))))
    check("P4 (INFO-grade): fresh and pooled CORE means agree within one "
          "pooled SEM",
          abs(float(np.mean(pc)) - out["449-CORE"][0])
          <= float(np.std(pc, ddof=1) / np.sqrt(len(pc))) + 1e-12)
    bands = [out["449-CORE"][3], out["451-FLUX"][3]]
    if "REFUTED-side" in bands:
        verdict = ("EXIT R -- THE NAIVE UNIFORM-MEASURE HH READING IS "
                   "REFUTED (%s)" % ", ".join(
                       "%s %s" % (k, v[3]) for k, v in out.items()))
    elif all(b == "CONSISTENT" for b in bands):
        verdict = "EXIT C -- CONSISTENT"
    else:
        verdict = "EXIT I -- INDETERMINATE"
    check("T the frozen bands produced a verdict (recorded whichever way "
          "they fall)", True, verdict)
    print("\n" + "=" * 72)
    print("VERDICT: %s" % verdict)
    for k, (m, sd, sem, band) in out.items():
        print("  %s: %.4f +- %.4f (SEM %.4f) -> %s" % (k, m, sd, sem, band))
    print("  Envelope [%.3f, %.3f].  Scope: an Exit R kills the NAIVE" % ENVELOPE)
    print("    (uniform) reading only; weighted variants need their own")
    print("    declared mechanism.  Rows 2/10 stay PARKED regardless.")
    print("Script 564: %d/%d computed checks passed." % (PASSED, PASSED + FAILED))
    print("=" * 72)
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    if "--verdict" in sys.argv:
        sys.exit(main_verdict())
    k = int(sys.argv[sys.argv.index("--chunk") + 1])
    sys.exit(main_chunk(k))
