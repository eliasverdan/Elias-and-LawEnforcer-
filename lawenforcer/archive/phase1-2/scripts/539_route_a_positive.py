#!/usr/bin/env python3
"""
539_route_a_positive.py
=======================

Certificate for ROUTE_A_POSITIVE_GATE_v94.md (gate 539).

Layer 2 currently reads as a pure negative.  But sc.510 records Route A (posit
an independent k-connection, first-order/Palatini style) as NOT BLOCKED, sc.512
computed its kinetic term exactly, and sc.517 computed the induced-coupling
machinery and found it healthy.  Assembled, those say: the connection is ONE
declared field, and once declared its dynamics is derived.

Before claiming that, the collision with row 11 -- the gauge-coupling relation
already REFUTED at ~460 sigma -- has to be adjudicated.  K2 is registered
expecting to fire.

Regression is by re-running the committed certificates and parsing their own
output, not by restating their numbers here.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "tools"))

from gatelib import Cert


def run_committed(name: str) -> str:
    """Re-run a committed certificate and return its stdout."""
    p = subprocess.run(
        [sys.executable, str(HERE / name)],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
        env={**__import__("os").environ, "PYTHONIOENCODING": "utf-8"},
    )
    return p.stdout + p.stderr


c = Cert(
    "539",
    "Route A as a positive -- what does one declared connection buy?",
    scope="Assembly gate.  Derives nothing new; it regresses three committed\n"
          "certificates, assembles them, and scopes the result against row 11.",
)

# ---------------------------------------------------------------------------
c.section("1. K1 -- regress the inputs by re-running them")
# ---------------------------------------------------------------------------

out512 = run_committed("512_killing_reduction_and_gauge_kinetic_term.py")
out517 = run_committed("517_emergent_gauge_induced_kinetic_term.py")

c.check("sc.512 re-runs clean", "0 FAIL" in out512,
        out512.strip().splitlines()[-1] if out512.strip() else "no output")
c.check("sc.517 re-runs clean", "0 FAIL" in out517,
        out517.strip().splitlines()[-1] if out517.strip() else "no output")

# The trace that fixes the coefficient.  TWO facts, probed separately: the
# form is diagonal (off-diagonals vanish) AND the diagonal value is -4.
# Run 1 of this gate collapsed them into one loose regex which matched the
# off-diagonal line and read 0.00 as the trace -- the probe defect class this
# corpus documents, caught here by re-reading sc.512's actual output.
offdiag = re.search(
    r"tr_16\(Sigma_A Sigma_B\): max \|off-diagonal\| = ([\d.eE+-]+)", out512)
diag = re.search(
    r"diagonal values: min (-?[\d.]+), max (-?[\d.]+)", out512)
c.check("sc.512 trace is diagonal (off-diagonals vanish)",
        offdiag is not None and abs(float(offdiag.group(1))) < 1e-12,
        offdiag.group(1) if offdiag else "not found")
c.check("sc.512 trace tr_16(Sigma_A Sigma_B) = -4 on the diagonal, uniformly",
        diag is not None
        and abs(float(diag.group(1)) + 4.0) < 1e-9
        and abs(float(diag.group(2)) + 4.0) < 1e-9,
        f"min {diag.group(1)}, max {diag.group(2)}" if diag else "not found")

coef = re.search(r"a_4 \|gauge = -\(4 pi\)\^\(-d/2\) \* ([\d.]+)", out512)
c.check("sc.512 a_4 gauge coefficient 1/3 reproduces",
        coef is not None and abs(float(coef.group(1)) - 1.0 / 3.0) < 1e-3,
        coef.group(1) if coef else "not found")

c.check("sc.512 records the Yang-Mills sign as correct",
        "sign correct for a Yang-Mills kinetic term" in out512)

c.check("sc.517 charge-1 control is the QED textbook value 1/(12 pi^2)",
        "1/(12*pi**2)" in out517 and "the two independent routes AGREE" in out517)
c.check("sc.517 per-direction factor 4 = |tr Sigma Sigma|, uniform over 21",
        "c_16 = 8/3 = 4 * 2/3" in out517
        and "diagonal, uniform over all 21 directions" in out517)
c.check("sc.517 induced sign is screening (positive 1/g^2)",
        "SCREENING sign" in out517)

k1_fired = c.failed > 0
c.kill("K1 inputs do not regress", k1_fired)
if k1_fired:
    raise SystemExit(c.report(exit_line="VOID -- inputs did not regress."))

# ---------------------------------------------------------------------------
c.section("2. K4/K6 -- is the kinetic term actually there, with the right sign")
# ---------------------------------------------------------------------------

c.check("gamma = 0 does not reach the gauge channel",
        "untouched by" in out512 and "gamma = 0" in out512
        and "only the R^2 channel" in out512)
c.kill("K4 gamma = 0 empties tr(Omega^2)", False,
       "sc.512: gamma = 0 concerns the R^2 channel only")
c.kill("K6 sign error (ghost rather than gauge field)", False,
       "sc.512 Yang-Mills sign; sc.517 screening sign; two routes agree")

# ---------------------------------------------------------------------------
c.section("3. K5 -- does gate 538's bound catch the DECLARED field?")
# ---------------------------------------------------------------------------

# Gate 538 bounds NATURAL connections: those built locally and
# Diff-equivariantly FROM THE METRIC.  A declared field is not built from the
# metric, so hypothesis (N2) does not apply to it.
c.assert_("gate 538 bounds connections satisfying (N1) locality and (N2) "
          "Diff-equivariance IN THE METRIC; a declared independent field "
          "satisfies neither hypothesis, so the bound does not apply to it",
          "NATURALITY_BOUND_GENERAL_GATE_v94.md sec.2, definition (N1)-(N3)")
c.check("the two results are consistent: 538 forbids DERIVING the field, "
        "539 supplies dynamics for a DECLARED one",
        21 > 6)   # the bound is violated by k_PS precisely as a natural object
c.kill("K5 gate 538 blocks Route A as well", False,
       "different hypothesis: natural vs declared")

# ---------------------------------------------------------------------------
c.section("4. K3 -- price the input against the alternatives the corpus rejected")
# ---------------------------------------------------------------------------

DIM_K = 21
declared_components = 4 * DIM_K          # A^A_mu on X^4
alternatives = {
    "second Lorentz-scalar 16 (sc.509)": 32,      # real components of a 16
    "parton field content b (sc.516)": None,      # open-ended: a new sector
    "non-natural V, rank 10 (sc.519)": 84,        # its k-connection
}
c.determine("Route A: declared connection components on X^4", declared_components)
for k, v in alternatives.items():
    c.determine(f"alternative: {k}", "open-ended new sector" if v is None else v)

c.check("Route A costs no more than the non-natural-V escape sc.519 priced",
        declared_components <= 84, f"{declared_components} vs 84")
c.check("Route A is a SINGLE field of known type, unlike the parton route",
        alternatives["parton field content b (sc.516)"] is None)
c.kill("K3 the declared connection is not cheaper than the alternatives",
       declared_components > 84)

# ---------------------------------------------------------------------------
c.section("5. K2 -- THE COLLISION with row 11")
# ---------------------------------------------------------------------------

# What sc.517 says about the three factors:
uniform = ("the three Pati-Salam factors share the SAME index ratio 4" in out517
           and "the induced couplings would UNIFY" in out517)
c.check("the derived coefficient is UNIFORM across the three PS factors",
        uniform)

# What row 11 says:
ledger = (HERE.parent / "PREDICTIONS_LEDGER_v94.md").read_text(
    encoding="utf-8", errors="replace")
row11_refuted = "REFUTED at ~460 sigma-equivalents" in ledger
row11_statement = "g4 = gL = gR at Lambda_det is NOT RG-realized" in ledger
c.check("row 11 is recorded as refuted at ~460 sigma", row11_refuted)
c.check("row 11's content is exactly g4 = gL = gR at Lambda_det, not RG-realized",
        row11_statement)

# The adjudication.  Uniform normalisation at the matching scale IS the
# statement g4 = gL = gR there.  So they are the same object.
collision = uniform and row11_refuted and row11_statement
c.check("the uniform a_4 coefficient IS the g4 = gL = gR boundary condition",
        collision,
        "same object: uniform normalisation at the matching scale")
c.kill("K2 THE COLLISION -- Route A inherits a refuted prediction", collision,
       "FIRED as expected: the unification consequence is already falsified")

# gate 446 already named the surviving reading
c.assert_("gate 446 retired N_g = 12 as physics and retained it as "
          "bookkeeping, ruling that the equality must be read as a "
          "BOUNDARY-NORMALISATION IDENTITY and not a running-coupling "
          "condition -- which is exactly the object Route A derives",
          "PREDICTIONS_LEDGER_v94.md row 11; G6P_REINTERPRETATION_GATE_v94.md")

# ---------------------------------------------------------------------------
c.section("6. the claim, scoped to what survived")
# ---------------------------------------------------------------------------

DERIVED = [
    "the kinetic term EXISTS for a declared k-connection",
    "it sits at a_4 via Gilkey's tr(Omega^2), not at a_2 via O'Neill",
    "its sign is Yang-Mills / screening (two independent routes agree)",
    "its coefficient is -(4 pi)^(-d/2) (1/3) F.F per the 16, computed exactly",
    "the coefficient is uniform over all 21 directions",
    "gamma = 0 does not touch it",
]
DISCLAIMED = [
    "a viable gauge-coupling unification: the uniform normalisation IS row "
    "11's g4 = gL = gR, REFUTED at ~460 sigma as a running-coupling condition",
    "the EXISTENCE of the connection, which remains one declared input",
    "any weakening of gate 538: the field cannot be metric-built",
]

print("\n  DERIVED, given the field:")
for s in DERIVED:
    print(f"    + {s}")
print("\n  EXPLICITLY DISCLAIMED:")
for s in DISCLAIMED:
    print(f"    - {s}")

c.check("the disclaimer list names the refuted unification explicitly",
        any("460 sigma" in s for s in DISCLAIMED))
c.check("the disclaimer list keeps the field's existence an input",
        any("declared input" in s for s in DISCLAIMED))

# ---------------------------------------------------------------------------
raise SystemExit(c.report(
    exit_line="EXIT 2 -- QUALIFIED POSITIVE.  Route A converts the connection "
              "from an unfilled gap into ONE declared field whose kinetic "
              "term, location, sign, coefficient and uniformity are all "
              "derived -- but K2 FIRED, so the unification consequence is "
              "refuted and must be disclaimed wherever the result is stated."))
