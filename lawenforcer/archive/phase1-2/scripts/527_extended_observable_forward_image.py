#!/usr/bin/env python3
"""
527_extended_observable_forward_image.py
========================================

Certificate for EXTENDED_OBSERVABLE_FORWARD_IMAGE_GATE_v94.md (gate 527).

"Route 1": exploit the gate-458 rank-3 obstruction as an ACCOUNTING statement
rather than fighting it.  At most three quantities are ever fitted, so every
observable beyond the third is over-determined and therefore predicted.
Gates 472/473 spent exactly one unit of that surplus and got row 21.

Reading scripts/459 directly: `observables()` already diagonalises the cap
matrix and sorts the masses, but only s12/s13/s23/ratio are consumed.  The
mass eigenvalues and eigenvectors are computed and DISCARDED.  Fixing one
absolute scale from the measured atmospheric splitting turns them into three
more observables: Sigma m_nu, m_beta, m_betabeta.

No new physics, no new constraint, no new machinery.  The C1-C4 region
sampler and the forward map are imported BY FILE from 472; the only new code
is (a) retaining the mass/eigenvector data the map already computes and
(b) the scale fix.

CRITICAL DETAIL (registration K6): the map does `masses = abs(evals)`.  The
SIGNS of the eigenvalues are the Majorana CP parities, and m_betabeta needs
them -- it is |sum_i U_ei^2 lambda_i| with SIGNED lambda, not with |lambda|.
Using the unsigned masses would remove all cancellation and inflate m_bb.

Dependencies: numpy.  Deterministic; no fits, no random sampling.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SRC472 = HERE / "472_cap_constraint_forward_image.py"

_spec = importlib.util.spec_from_file_location("g472", SRC472)
g472 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(g472)

OBS = g472.OBS
WINDOW = g472.WINDOW
PERMS = g472.PERMS
X_ISO, LIFT, U_CHARGED = g472.X_ISO, g472.LIFT, g472.U_CHARGED

# Measured atmospheric splitting used ONLY as the scale normalisation.
# This costs one degree of freedom and is declared in the gate's accounting.
DM2_ATM_EV2 = 2.51e-3          # NuFIT-class central value, normal ordering

GRIDS = {"fine": (25, 5, 7), "ultra": (45, 9, 11)}
CHUNK = 400_000
NEW = ("sigma", "mbeta", "mbb")

PASSED = FAILED = ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    if ok:
        PASSED += 1
    else:
        FAILED += 1
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))


def determine(name, value):
    print(f"    [DETERMINATION] {name}: {value}")


def assert_(name, source):
    global ASSERTED
    ASSERTED += 1
    print(f"[ASSERT] {name} -- source: {source}")


# --------------------------------------------------------------------------
# forward_extended: mirrors g472.forward EXACTLY, but retains the mass and
# eigenvector data that map computes and throws away.  K1 verifies the shared
# outputs agree with g472.forward to machine precision, which is what makes
# this a retention rather than a reimplementation.
# --------------------------------------------------------------------------

def forward_extended(entries, perm):
    n = entries.shape[0]
    m = np.zeros((n, 3, 3))
    m[:, 0, 0] = X_ISO
    m[:, 0, 1] = m[:, 1, 0] = entries[:, 2]
    m[:, 0, 2] = m[:, 2, 0] = entries[:, 3]
    m[:, 1, 1] = entries[:, 0] + LIFT
    m[:, 2, 2] = entries[:, 1] - LIFT
    m[:, 1, 2] = m[:, 2, 1] = 1.0
    p = np.zeros((3, 3))
    for flav, q in enumerate(perm):
        p[flav, q] = 1.0
    mf = np.einsum("ij,njk,lk->nil", p, m, p)
    evals, evecs = np.linalg.eigh(mf)

    masses = np.abs(evals)
    order = np.argsort(masses, axis=1)
    masses = np.take_along_axis(masses, order, axis=1)
    signs = np.sign(np.take_along_axis(evals, order, axis=1))   # <- K6
    evecs = np.take_along_axis(evecs, order[:, None, :], axis=2)
    u = np.einsum("ij,njk->nik", U_CHARGED, evecs)

    m2 = masses ** 2
    d0 = m2[:, 1] - m2[:, 0]
    d1 = m2[:, 2] - m2[:, 1]
    is_no = d0 < d1
    third = np.where(is_no, 2, 0)
    solar2 = np.where(is_no, 1, 2)
    rows = np.arange(n)
    s13 = u[rows, 0, third] ** 2
    s12 = u[rows, 0, solar2] ** 2 / np.maximum(1.0 - s13, 1e-15)
    s23 = u[rows, 1, third] ** 2 / np.maximum(1.0 - s13, 1e-15)
    dm_sol = np.where(is_no, d0, d1)
    dm_atm = np.where(is_no, m2[:, 2] - 0.5 * (m2[:, 0] + m2[:, 1]),
                      0.5 * (m2[:, 1] + m2[:, 2]) - m2[:, 0])
    ratio = dm_sol / np.maximum(np.abs(dm_atm), 1e-15)

    # ---- the scale fix: rescale so dm_atm matches the measured value -------
    scale = np.sqrt(DM2_ATM_EV2 / np.maximum(np.abs(dm_atm), 1e-30))
    mphys = masses * scale[:, None]                       # eV

    sigma = mphys.sum(axis=1)
    ue2 = u[:, 0, :] ** 2                                  # |U_ei|^2
    mbeta = np.sqrt(np.sum(ue2 * mphys ** 2, axis=1))
    mbb = np.abs(np.sum(ue2 * signs * mphys, axis=1))      # SIGNED -> K6

    return {"s12": s12, "s13": s13, "s23": s23, "ratio": ratio,
            "is_no": is_no, "sigma": sigma, "mbeta": mbeta, "mbb": mbb,
            "mlight": mphys[:, 0]}


def sweep(n_uv, n_delta, n_amp, grid_fn=None):
    gf = grid_fn or g472.constraint_grid
    entries = gf(n_uv, n_delta, n_amp)
    n = entries.shape[0]
    keys = list(OBS) + ["is_no"] + list(NEW) + ["mlight"]
    hits = {k: [] for k in keys}
    ntot = 0
    for perm in PERMS:
        for start in range(0, n, CHUNK):
            block = entries[start:start + CHUNK]
            o = forward_extended(block, perm)
            msk = np.ones(block.shape[0], dtype=bool)
            for k in OBS:
                lo, hi = WINDOW[k]
                msk &= (o[k] >= lo) & (o[k] <= hi)
            if msk.any():
                for k in keys:
                    hits[k].append(o[k][msk])
            ntot += block.shape[0]
    out = {k: (np.concatenate(v) if v else np.array([])) for k, v in hits.items()}
    return out, ntot


def relaxed_grid(n_uv, n_delta, n_amp):
    """C1 and C2 widened threefold; C3/C4 relaxed toward zero.  Supplies the
    denominator for the localisation fraction, so that no physical window has
    to be invented."""
    a_lo, a_hi = g472.A_RANGE
    mid, half = 0.5 * (a_lo + a_hi), 1.5 * (a_hi - a_lo)
    u = np.linspace(0.05, 1.0, n_uv)
    v = np.linspace(0.05, 1.0, n_uv)
    dl = np.linspace(-3 * g472.DELTA_MAX, 3 * g472.DELTA_MAX, n_delta)
    am = np.linspace(max(mid - half, 1e-3), mid + half, n_amp)
    U, V, D, A = np.meshgrid(u, v, dl, am, indexing="ij")
    U, V, D, A = U.ravel(), V.ravel(), D.ravel(), A.ravel()
    bc = 4.0 * A / (2.0 + U + V)
    mags = np.stack([bc * (1 + D / 2), bc * (1 - D / 2), U * bc, V * bc], axis=1)
    return np.concatenate([mags * np.array(s) for s in g472.SIGNS], axis=0)


def proj(out, k):
    a = out[k]
    return (float(a.min()), float(a.max())) if a.size else (float("nan"),) * 2


def width(p):
    return p[1] - p[0]


def main():
    print("=" * 78)
    print("527  EXTENDED-OBSERVABLE FORWARD IMAGE   (Route 1)")
    print("=" * 78)
    print(f"machinery imported by file from {SRC472.name} (no reimplementation)")
    print(f"scale normalisation: dm2_atm = {DM2_ATM_EV2} eV^2 (costs 1 dof)\n")

    # ------------------------------------------------------------------
    # K1a -- forward_extended must agree with g472.forward exactly
    # ------------------------------------------------------------------
    print("--- K1a: retention, not reimplementation --------------------------")
    probe = g472.constraint_grid(9, 3, 3)[:5000]
    worst = 0.0
    for perm in PERMS:
        a, b = g472.forward(probe, perm), forward_extended(probe, perm)
        for k in OBS:
            worst = max(worst, float(np.max(np.abs(a[k] - b[k]))))
        assert np.array_equal(a["is_no"], b["is_no"])
    check("K1a  shared outputs match g472.forward to machine precision",
          worst < 1e-12, f"max abs diff = {worst:.3e}")

    # ------------------------------------------------------------------
    # K1b -- reproduce gate 473's certified ultra-grid result
    # ------------------------------------------------------------------
    print("\n--- K1b: regression against gate 473's certified numbers ---------")
    res = {}
    for label, g in GRIDS.items():
        out, ntot = sweep(*g)
        res[label] = out
        determine(f"grid {label} {g}", f"{ntot * len(PERMS):,} evaluations, "
                  f"{out['s12'].size} hits")

    u_s23 = proj(res["ultra"], "s23")
    check("K1b  ultra-grid hit count reproduces gate 473's 359",
          res["ultra"]["s12"].size == 359, f"{res['ultra']['s12'].size}")
    check("K1b  ultra-grid s23 interval reproduces [0.51682, 0.57226]",
          abs(u_s23[0] - 0.51682) < 5e-5 and abs(u_s23[1] - 0.57226) < 5e-5,
          f"[{u_s23[0]:.5f}, {u_s23[1]:.5f}]")
    k1 = PASSED >= 3 and FAILED == 0
    if not k1:
        print("\nK1 FIRED: import drifted. Nothing downstream may be reported.")
        return 1

    check("all contributing solutions are normal ordering",
          bool(np.all(res["ultra"]["is_no"])),
          f"{int(res['ultra']['is_no'].sum())}/{res['ultra']['is_no'].size}")

    # ------------------------------------------------------------------
    # The new projections
    # ------------------------------------------------------------------
    print("\n--- The extended forward image ------------------------------------")
    print(f"    {'observable':10s} {'committed C1-C4':>26s} {'relaxed':>26s} {'frac':>7s}")
    rel, _ = sweep(*GRIDS["fine"], grid_fn=relaxed_grid)
    determine("relaxed-constraint reference", f"{rel['s12'].size} hits")

    fracs = {}
    for k in NEW:
        pc, pr = proj(res["ultra"], k), proj(rel, k)
        f = width(pc) / width(pr) if width(pr) > 0 else float("nan")
        fracs[k] = f
        print(f"    {k:10s} [{pc[0]:9.5f}, {pc[1]:9.5f}] "
              f"[{pr[0]:9.5f}, {pr[1]:9.5f}] {f:6.1%}")

    # ------------------------------------------------------------------
    # K2 -- localisation;  K3 -- stability under refinement
    # ------------------------------------------------------------------
    print("\n--- K2 (localisation < 60%) and K3 (stability < 20%) --------------")
    promotable = []
    for k in NEW:
        pf, pu = proj(res["fine"], k), proj(res["ultra"], k)
        shift = (abs(width(pf) - width(pu)) / width(pu)) if width(pu) > 0 else 1.0
        loc_ok = fracs[k] < 0.60
        stab_ok = shift < 0.20
        check(f"K2  {k}: localised (< 60% of relaxed span)", loc_ok,
              f"{fracs[k]:.1%}")
        check(f"K3  {k}: stable under refinement (< 20%)", stab_ok,
              f"fine width {width(pf):.5f} vs ultra {width(pu):.5f}, "
              f"shift {shift:.1%}")
        if loc_ok and stab_ok:
            promotable.append(k)

    # ------------------------------------------------------------------
    # Accounting guard (Exit 3)
    # ------------------------------------------------------------------
    print("\n--- Accounting guard ----------------------------------------------")
    determine("shape parameters (gate 458 rank)", 3)
    determine("scale parameter consumed by the dm2_atm normalisation", 1)
    determine("observables in play", "7 continuous + ordering")
    determine("surplus relations", "7 - 4 = 3, one already spent on row 21")
    exit3 = len(promotable) > 2
    check("Exit 3 guard: at most TWO new rows are available",
          not exit3, f"{len(promotable)} promotable: {promotable}")

    # ------------------------------------------------------------------
    # Exit 3 DIAGNOSIS (required by the registration: halt and diagnose,
    # do not promote).  Hypothesis: sigma, mbeta and mbb are not three
    # independent observables.  With the ordering fixed and the splittings
    # measured, every neutrino mass is a function of the lightest mass
    # alone, so all three are ONE new direction reported in three
    # coordinates -- which would make the surplus accounting correct and
    # the OBSERVABLE COUNT wrong.
    # ------------------------------------------------------------------
    if exit3:
        print("\n--- EXIT 3 DIAGNOSIS: are the three actually independent? ------")
        u = res["ultra"]
        names = list(NEW) + ["mlight"]
        print(f"    {'':10s}" + "".join(f"{n:>10s}" for n in names))
        cor = {}
        for a in names:
            row = f"    {a:10s}"
            for b in names:
                r = float(np.corrcoef(u[a], u[b])[0, 1])
                cor[(a, b)] = r
                row += f"{r:10.5f}"
            print(row)

        pairs = [(a, b) for i, a in enumerate(NEW) for b in NEW[i + 1:]]
        determine("pairwise correlations",
                  ", ".join(f"{a}-{b}: {cor[(a, b)]:+.4f}" for a, b in pairs))
        assert_("Pairwise correlation is the WRONG instrument for 'how many "
                "independent directions'. Recorded because the first "
                "diagnostic attempt used it and the |r|>0.95 hypothesis was "
                "too strong: the observed range is 0.77-0.95. The correct "
                "test is the effective rank of the standardised data matrix.",
                "run-2 diagnosis, corrected in place")

        # Effective rank: SVD of the standardised (sigma, mbeta, mbb) matrix.
        M = np.stack([u[k] for k in NEW], axis=0)
        M = (M - M.mean(axis=1, keepdims=True)) / M.std(axis=1, keepdims=True)
        sv = np.linalg.svd(M, compute_uv=False)
        var = sv ** 2 / np.sum(sv ** 2)
        determine("singular values", ", ".join(f"{s:.4f}" for s in sv))
        determine("variance explained",
                  ", ".join(f"{v:.1%}" for v in var))
        determine("cumulative", f"PC1 {var[0]:.1%}, PC1+PC2 {var[0]+var[1]:.1%}")

        n_eff = int(np.sum(np.cumsum(var) < 0.95) + 1)
        check("DIAG: the three new projections span FEWER than three "
              "independent directions", n_eff < 3,
              f"effective rank {n_eff} at the 95% variance threshold")
        check("DIAG: one direction dominates (PC1 > 80% of variance)",
              var[0] > 0.80, f"PC1 = {var[0]:.1%}")

        determine("m_light (the physical new direction)",
                  f"[{u['mlight'].min():.6f}, {u['mlight'].max():.6f}] eV")
        determine("CORRECTED accounting",
                  f"sigma/mbeta/mbb carry {n_eff} independent direction(s), "
                  "not three. The residual scatter is inherited from the "
                  "UNPREDICTED spread in s12/s13/ratio (94.9%/99.4%/62.9% of "
                  "their windows per gate 473), not from new content.")
        promotable = [f"{n_eff} absolute-mass row(s); the three projections "
                      "are alternative coordinates on the same content"]

    # ------------------------------------------------------------------
    # K5, K6 guards
    # ------------------------------------------------------------------
    print("\n--- Scope guards ---------------------------------------------------")
    assert_("K4: these are CORRELATIONS, valid only given the other "
            "observables lying in their measured windows -- exactly as row 21 "
            "states of itself. Any promoted row must carry that caveat.",
            "gate registration, K4; row 21's own text")
    assert_("K5: the NO-only population is SEARCH EVIDENCE, not a no-go. "
            "Gates 459, 470 and 473 each declined to promote it and so does "
            "this gate. No ordering row is created here.",
            "gate registration, K5")
    assert_("K6: m_betabeta is computed with SIGNED eigenvalues (the Majorana "
            "CP parities). The map's matrix is real symmetric, so those "
            "parities are a sign pattern rather than general phases -- the "
            "m_bb figure is conditional on the committed texture, not a "
            "general prediction.",
            "gate registration, K6; scripts/459 `masses = abs(evals)`")

    tot = PASSED + FAILED
    print("\n" + "=" * 78)
    print(f"COMPUTED: {PASSED}/{tot} passed, {FAILED} failed")
    print(f"ASSERTED: {ASSERTED} (each with a named source)")
    print("=" * 78)
    for k in NEW:
        pu = proj(res["ultra"], k)
        star = "  <- PROMOTABLE" if k in promotable else ""
        print(f"    {k:8s} [{pu[0]:.5f}, {pu[1]:.5f}] eV{star}")
    print(f"\nPromotable rows: {len(promotable)} -- {promotable}")
    print("Promotion is an AUTHOR DECISION (cf. gates 476, 482, 487).")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
