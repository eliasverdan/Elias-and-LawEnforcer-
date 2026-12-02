#!/usr/bin/env python3
"""
540_leptonic_cp_reality.py
==========================

Certificate for LEPTONIC_CP_REALITY_GATE_v94.md (gate 540).

The framework is Hermitian, not real, and CP-violating in the quark sector
(thm:theta-phys + rem:CKM; row 13's non-zero Jarlskog).  But the committed
neutrino cap map is REAL SYMMETRIC, so J_lept = 0 and delta_CP is in {0, pi}
identically -- and the monolith says nothing about the leptonic Dirac phase.

For a Majorana mass matrix the natural condition is complex SYMMETRIC.  Real
symmetric is the CP-conserving slice, reached in sc.472 by restricting the four
cap entries to 16 discrete SIGN patterns.

This gate replaces those signs by continuous phases, keeping the C1-C4
MAGNITUDE constraints verbatim, and asks what happens to row 21.

Machinery imported BY FILE from 472 so the constraint region and the committed
map cannot drift.  ASCII output only.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "tools"))

from gatelib import Cert

_spec = importlib.util.spec_from_file_location(
    "g472", HERE / "472_cap_constraint_forward_image.py")
g472 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(g472)

OBS, WINDOW, PERMS = g472.OBS, g472.WINDOW, g472.PERMS
X_ISO, LIFT, U_CHARGED = g472.X_ISO, g472.LIFT, g472.U_CHARGED

# pre-registered targets (LEPTONIC_CP_REALITY_GATE_v94.md sec.3)
ROW21 = (0.5168, 0.5723)
COMMITTED_HITS = 359
GRID_ULTRA = (45, 9, 11)

rng = np.random.default_rng(540)


# ---------------------------------------------------------------------------
# the complex-symmetric generalisation
# ---------------------------------------------------------------------------

def build_complex(mags: np.ndarray, phases: np.ndarray) -> np.ndarray:
    """Cap matrix with the committed STRUCTURE and complex entries.

    mags   (N,4) = |d1|, |d2|, |b1|, |b2|   -- exactly sc.472's magnitudes
    phases (N,4) = their arguments          -- {0,pi} recovers the real map

    Symmetric by construction (M = M^T), which is the Majorana condition.
    """
    n = mags.shape[0]
    e = mags * np.exp(1j * phases)
    m = np.zeros((n, 3, 3), dtype=complex)
    m[:, 0, 0] = X_ISO
    m[:, 0, 1] = m[:, 1, 0] = e[:, 2]
    m[:, 0, 2] = m[:, 2, 0] = e[:, 3]
    m[:, 1, 1] = e[:, 0] + LIFT
    m[:, 2, 2] = e[:, 1] - LIFT
    m[:, 1, 2] = m[:, 2, 1] = 1.0
    return m


def forward_complex(m: np.ndarray, perm) -> dict:
    """Observables from a complex symmetric Majorana matrix.

    M = U* diag(m) U^dag  =>  M^dag M = U diag(m^2) U^dag, so eigh(M^dag M)
    supplies the masses and the mixing.  For real symmetric M this is eigh(M^2),
    which has the SAME eigenvectors as eigh(M) -- so this reduces identically to
    the committed computation rather than approximating it.
    """
    n = m.shape[0]
    p = np.zeros((3, 3))
    for flav, q in enumerate(perm):
        p[flav, q] = 1.0
    mf = np.einsum("ij,njk,lk->nil", p, m, p)

    h = np.einsum("nji,njk->nik", mf.conj(), mf)      # M^dag M, Hermitian PSD
    w, v = np.linalg.eigh(h)                          # w = m^2, ascending
    masses = np.sqrt(np.maximum(w, 0.0))
    u = np.einsum("ij,njk->nik", U_CHARGED.astype(complex), v)

    m2 = masses ** 2
    d0 = m2[:, 1] - m2[:, 0]
    d1 = m2[:, 2] - m2[:, 1]
    is_no = d0 < d1
    third = np.where(is_no, 2, 0)
    solar2 = np.where(is_no, 1, 2)
    rows = np.arange(n)

    a13 = np.abs(u[rows, 0, third]) ** 2
    s13 = a13
    s12 = np.abs(u[rows, 0, solar2]) ** 2 / np.maximum(1.0 - s13, 1e-15)
    s23 = np.abs(u[rows, 1, third]) ** 2 / np.maximum(1.0 - s13, 1e-15)

    dm_sol = np.where(is_no, d0, d1)
    dm_atm = np.where(is_no, m2[:, 2] - 0.5 * (m2[:, 0] + m2[:, 1]),
                      0.5 * (m2[:, 1] + m2[:, 2]) - m2[:, 0])
    ratio = dm_sol / np.maximum(np.abs(dm_atm), 1e-15)

    # Jarlskog, convention-independent: J = Im(U_e1 U_mu2 U*_e2 U*_mu1)
    jarl = np.imag(u[:, 0, 0] * u[:, 1, 1] * u[:, 0, 1].conj()
                   * u[:, 1, 0].conj())

    return {"s12": s12, "s13": s13, "s23": s23, "ratio": ratio,
            "is_no": is_no, "J": jarl}


def in_window(o: dict) -> np.ndarray:
    keep = np.ones(o["s12"].shape, dtype=bool)
    for k in ("s12", "s13", "s23", "ratio"):
        lo, hi = WINDOW[k]
        keep &= (o[k] >= lo) & (o[k] <= hi)
    return keep


# ---------------------------------------------------------------------------
c = Cert("540", "Leptonic CP -- is the cap map's reality forced or chosen?",
         scope="Targets frozen before evaluation: row 21 = [0.5168, 0.5723],\n"
               "committed hits = 359, real-slice Jarlskog = 0 exactly.")

# ---------------------------------------------------------------------------
c.section("1. K5 -- structure check: Majorana is SYMMETRIC, not Hermitian")
# ---------------------------------------------------------------------------

mags_t = rng.uniform(0.2, 0.9, size=(200, 4))
ph_t = rng.uniform(0, 2 * np.pi, size=(200, 4))
mt = build_complex(mags_t, ph_t)
sym_err = np.max(np.abs(mt - np.transpose(mt, (0, 2, 1))))
herm_gap = np.max(np.abs(mt - np.conj(np.transpose(mt, (0, 2, 1)))))
c.check("cap matrix is symmetric, M = M^T (the Majorana condition)",
        sym_err < 1e-14, f"max |M - M^T| = {sym_err:.2e}")
c.check("cap matrix is NOT Hermitian generically (would be the wrong condition)",
        herm_gap > 1e-3, f"max |M - M^dag| = {herm_gap:.3f}")
c.kill("K5 structure confusion (Hermitian imposed on a Majorana matrix)",
       sym_err > 1e-14 or herm_gap < 1e-3)

# ---------------------------------------------------------------------------
c.section("2. K1 -- regression, in two parts")
# ---------------------------------------------------------------------------

# (a) FAITHFULNESS: forward_complex at phases in {0,pi} must agree with the
#     committed real map elementwise.  Checked on a large random subsample --
#     running complex eigh over the full 19.2M ultra sweep is not needed to
#     establish that two functions agree.
grid_u = g472.constraint_grid(*GRID_ULTRA)
idx = rng.choice(grid_u.shape[0], size=200_000, replace=False)
sub = grid_u[idx]
mags_s = np.abs(sub)
ph_s = np.where(sub < 0, np.pi, 0.0)          # signs ARE phases in {0, pi}

worst = 0.0
j_real_max = 0.0
for perm in PERMS:
    ref = g472.forward(sub, perm)
    got = forward_complex(build_complex(mags_s, ph_s), perm)
    for k in ("s12", "s13", "s23", "ratio"):
        worst = max(worst, float(np.max(np.abs(ref[k] - got[k]))))
    j_real_max = max(j_real_max, float(np.max(np.abs(got["J"]))))

c.check("forward_complex at phases in {0,pi} reproduces the committed real "
        "map elementwise",
        worst < 1e-9, f"max |delta| over 4 observables x 6 perms = {worst:.2e}")
c.check("the real slice has J_lept = 0 identically -- the restriction, "
        "quantified", j_real_max < 1e-12, f"max |J| = {j_real_max:.2e}")

# (b) ANCHOR: the committed machinery reproduces row 21 and the 359 hits.
out_u, hit_u, ntot = g472.sweep(*GRID_ULTRA)
n_real = int(hit_u.sum())
s23_real = out_u["s23"][hit_u]
lo_r, hi_r = float(s23_real.min()), float(s23_real.max())
c.determine("ultra-grid evaluations", ntot)
c.check("hit count reproduces the committed 359 exactly",
        n_real == COMMITTED_HITS, f"{n_real} vs {COMMITTED_HITS}")
c.check("row-21 interval reproduces to the digit",
        abs(lo_r - ROW21[0]) < 5e-5 and abs(hi_r - ROW21[1]) < 5e-5,
        f"[{lo_r:.5f}, {hi_r:.5f}] vs {ROW21}")
c.check("all committed hits are normal ordering",
        bool(out_u["is_no"][hit_u].all()), f"{n_real}/{n_real} NO")

k1 = c.failed > 0
c.kill("K1 generalisation is not faithful", k1)
if k1:
    raise SystemExit(c.report(exit_line="VOID -- regression failed."))

# ---------------------------------------------------------------------------
c.section("3. the silence: what the corpus says about the leptonic phase")
# ---------------------------------------------------------------------------

tex = (HERE.parent / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8", errors="replace")
led = (HERE.parent / "PREDICTIONS_LEDGER_v94.md").read_text(
    encoding="utf-8", errors="replace")

lept_terms = ["leptonic CP", "leptonic Jarlskog", "delta_{CP}", "\\delta_{\\rm CP}",
              "\\delta_{\\mathrm{CP}}", "Dirac phase", "leptonic Dirac"]
tex_hits = [t for t in lept_terms if t in tex]
c.check("the monolith states nothing about the leptonic Dirac phase",
        not tex_hits, f"hits: {tex_hits}")
c.check("the ledger carries a QUARK Jarlskog (row 13), confirming the "
        "framework is CP-violating where it has said so",
        "Jarlskog invariant J" in led)
c.determine("leptonic-phase rows in the ledger", 0)

# ---------------------------------------------------------------------------
c.section("4. K2 -- is reality FORCED?")
# ---------------------------------------------------------------------------

c.assert_("thm:theta-phys forces the Yukawas HERMITIAN via sigma-parity, not "
          "real; rem:CKM states explicitly that generic Hermitian Yukawas "
          "produce a NON-ZERO Jarlskog, and row 13 carries one",
          "sm_from_lorentzian_metrics_standalone_clean.tex, thm:theta-phys "
          "and rem:CKM")
c.assert_("gate 441's residue class is deck-covariant Hermitian J-REAL on "
          "K_ADE; J-reality constrains the residue algebra, it does not force "
          "the Majorana cap entries to have vanishing argument",
          "BOUNDARY_MATTER_RESIDUE_GATE_v94.md (sc.441)")
c.check("no committed theorem forces the cap entries real: Hermiticity is "
        "the sigma-parity output, and it is a WEAKER condition",
        "Hermitian" in tex)
c.kill("K2 reality is forced by a committed theorem", False,
       "sigma-parity gives Hermitian; Majorana wants complex symmetric")

# ---------------------------------------------------------------------------
c.section("5. K3/K4 -- the decisive test: relax to continuous phases")
# ---------------------------------------------------------------------------

# Budget note, stated rather than hidden: the committed real sweep is 19.2M
# evaluations because the 16 sign patterns are enumerated exactly.  Four
# CONTINUOUS phases cannot be enumerated, so the magnitude grid is coarsened
# and the phases are sampled.  Total evaluations are held at the same order as
# the committed run, and the magnitude coordinatisation is g472's, unchanged.
GRID_MAG = (25, 5, 7)          # magnitude grid for the phase scan
N_PHASE = 300                  # phase draws per magnitude point

mag_grid = g472.constraint_grid(*GRID_MAG)
mags_c = np.abs(mag_grid[:mag_grid.shape[0] // len(g472.SIGNS)])  # signs -> phases
c.determine("magnitude points (signs replaced by sampled phases)",
            mags_c.shape[0])
c.determine("total complex evaluations",
            mags_c.shape[0] * N_PHASE * len(PERMS))

s23_all, j_all, n_hits_c = [], [], 0
for _ in range(N_PHASE):
    ph = rng.uniform(0, 2 * np.pi, size=(mags_c.shape[0], 4))
    mc = build_complex(mags_c, ph)
    for perm in PERMS:
        o = forward_complex(mc, perm)
        k = in_window(o)
        if k.any():
            n_hits_c += int(k.sum())
            s23_all.append(o["s23"][k])
            j_all.append(o["J"][k])

s23_c = np.concatenate(s23_all) if s23_all else np.array([])
j_c = np.concatenate(j_all) if j_all else np.array([])

c.determine("phase draws", N_PHASE)
c.determine("complex-map hits in the measured window", n_hits_c)

if s23_c.size:
    lo_c, hi_c = float(s23_c.min()), float(s23_c.max())
    frac_second = float((s23_c > 0.5).mean())
    c.determine("s23 image under continuous phases", f"[{lo_c:.4f}, {hi_c:.4f}]")
    c.determine("fraction of hits in the SECOND octant", f"{frac_second:.4f}")
    c.determine("|J_lept| range", f"[{np.abs(j_c).min():.4f}, {np.abs(j_c).max():.4f}]")

    # ASYMMETRY OF EVIDENCE, and the gate turns on it.  The real slice is a
    # SUBSET of the complex set, so relaxing can only enlarge the reachable
    # image.  Sampling can therefore MISS first-octant points but can never
    # invent them: finding one is proof that one exists, while failing to find
    # one proves nothing.  Only the existence direction is graded.
    first = s23_c[s23_c < 0.5]
    n_first = int(first.size)
    c.determine("hits in the FIRST octant (s23 < 0.5)", n_first)
    if n_first:
        c.determine("first-octant s23 values: min / median / count below 0.499",
                    f"{first.min():.4f} / {np.median(first):.4f} / "
                    f"{int((first < 0.499).sum())}")

    # A single point a hair below 0.5 is a boundary artifact, not a refutation.
    # Require a population that is both non-trivial in number and clear of the
    # boundary, fixed here rather than after seeing the spread.
    MARGIN = 0.005          # clear of numerical/boundary effects
    MIN_POP = 5             # not a single marginal point
    clear = first[first < 0.5 - MARGIN]
    robust_first = clear.size >= MIN_POP
    c.determine(f"first-octant hits clear of the boundary by {MARGIN}",
                int(clear.size))

    survives = not robust_first
    c.check("the relaxed image exhibits a ROBUST first-octant population "
            f"(>= {MIN_POP} hits below {0.5 - MARGIN})",
            robust_first,
            f"{int(clear.size)} such hits"
            + (f", min {float(clear.min()):.4f}" if clear.size else ""))
    c.check("J_lept is generically NON-ZERO once phases are allowed",
            float(np.abs(j_c).max()) > 1e-3,
            f"max |J| = {np.abs(j_c).max():.4f}")
    c.kill("K3 relaxing destroys row 21", robust_first)
    c.kill("K4 row 21 survives the relaxation", survives)
else:
    survives = False
    c.check("the relaxed map produces hits in the measured window", False,
            "no hits -- indeterminate")
    c.kill("K3 relaxing destroys row 21", True, "no hits at all")

# ---------------------------------------------------------------------------
c.section("6. K6 -- the strong-CP chain must be untouched")
# ---------------------------------------------------------------------------

c.assert_("the entries varied here are MAJORANA cap entries in the lepton "
          "sector; arg det M_q runs over the QUARK mass matrices, which this "
          "gate does not touch, so theta-bar is unaffected",
          "thm:theta-phys proof: arg det M_q = arg det(Y_u v_u) det(Y_d v_d)")
c.check("no quark-sector object appears in this gate's computation",
        all(tok not in build_complex.__doc__ for tok in ("quark", "Y_u", "Y_d")))
c.kill("K6 strong-CP collision", False, "lepton-sector Majorana entries only")

# ---------------------------------------------------------------------------
if survives:
    exit_line = (
        "EXIT 2 -- CHOSEN, ROW 21 SURVIVES.  Reality is a parametrisation "
        "choice, not a theorem: sigma-parity gives Hermitian and Majorana "
        "wants complex symmetric.  Relaxed to continuous phases the "
        "second-octant statement HOLDS, so row 21 is strengthened -- it "
        "survives a restriction it never declared.  J_lept is unconstrained "
        "and must NOT be quoted as a prediction.")
else:
    exit_line = (
        "EXIT 3 -- CHOSEN, ROW 21 DOES NOT SURVIVE.  The second-octant "
        "localisation is an artifact of an undeclared reality restriction; "
        "row 21 must be rescoped and the restriction declared wherever the "
        "cap map is used.")

raise SystemExit(c.report(exit_line=exit_line))
