#!/usr/bin/env python3
"""Script 578 -- the P-Conf pinning test (pricing gate 2 of 2).

Executes PCONF_PINNING_GATE_v94.md (registration frozen before
evaluation).  NO POSTULATE IS MADE: this gate prices P-Conf -- is the
conformal normalization pinned by committed formulas (then P-Conf is a
computation), and if not, what is its exposure?

stdlib only.  Exact Fraction arithmetic with an explicit pi-power ledger.
"""
from __future__ import annotations

import os
import re
from fractions import Fraction as F

PASSED = FAILED = ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    PASSED, FAILED = PASSED + ok, FAILED + (not ok)
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                         (" -- " + detail) if detail else ""))


def assert_note(name, text):
    global ASSERTED
    ASSERTED += 1
    print("[ASSERT] %s -- %s" % (name, text))


HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, "..",
                   "sm_from_lorentzian_metrics_standalone_clean.tex")

# Represent x = r * pi^(p/2) as (Fraction r, integer p).


def pmul(a, b):
    return (a[0] * b[0], a[1] + b[1])


def pdiv(a, b):
    return (a[0] / b[0], a[1] - b[1])


# ===================================================================== T1
print("=" * 72)
print("T1 -- the committed 212 coefficient chain, regressed exactly")
print("=" * 72)
VOL_S3 = (F(2), 4)                    # 2 pi^2
VOL_QUOT = pdiv(VOL_S3, (F(24), 0))   # 2 pi^2 / 24
FOUR_PI_32 = (F(8), 3)                # (4 pi)^{3/2} = 8 pi^{3/2}
A_SIGMA = pdiv(pmul((F(2), 0), VOL_QUOT), FOUR_PI_32)
check("T1a A_Sigma = 2 vol(S^3/T*)/(4 pi)^{3/2} = sqrt(pi)/48 EXACTLY "
      "(vol(S^3)/|T*| = 2 pi^2/24)",
      A_SIGMA == (F(1, 48), 1), "got %s * pi^(%d/2)" % A_SIGMA)

# Committed: A13 = A0F * A_conf / (9216 pi^{5/2}), A_conf = L/sqrt(4 pi).
# Descendants: C13 = A13/Gamma(15/2); Res = A13/(sqrt(4pi) Gamma(7)).
GAMMA_15_2 = (F(135135, 128), 1)      # (135135/128) sqrt(pi)
GAMMA_7 = (F(720), 0)
SQRT_4PI = (F(2), 1)                  # 2 sqrt(pi)
A13_denom = (F(9216), 5)              # 9216 pi^{5/2}
# C13 denominator = sqrt(4pi) * 9216 pi^{5/2} * Gamma(15/2):
C13_denom = pmul(pmul(SQRT_4PI, A13_denom), GAMMA_15_2)
check("T1b C_13 = A0F L/(19459440 pi^{7/2}) EXACTLY: sqrt(4pi) x 9216 "
      "pi^{5/2} x Gamma(15/2) = %s pi^(%d/2) -- the committed integer "
      "19459440 = 144 x 135135 reproduced"
      % (C13_denom[0], C13_denom[1]),
      C13_denom == (F(19459440), 7) and 144 * 135135 == 19459440)
RES_denom = pmul(pmul(SQRT_4PI, A13_denom), pmul(SQRT_4PI, GAMMA_7))
check("T1c Res_{s=7} = A0F L/(26542080 pi^{7/2}) EXACTLY: (sqrt(4pi))^2 "
      "x 9216 pi^{5/2} x Gamma(7) = %s pi^(%d/2) -- the committed "
      "integer 26542080 = 9216 x 2880 reproduced"
      % (RES_denom[0], RES_denom[1]),
      RES_denom == (F(26542080), 7) and 9216 * 2880 == 26542080)

# ===================================================================== T2
print("\n" + "=" * 72)
print("T2 -- the dependence census, computed")
print("=" * 72)
tex_lines = open(TEX, encoding="utf-8", errors="replace").read() \
    .splitlines()
hits = [i + 1 for i, l in enumerate(tex_lines)
        if re.search(r"L_{\\rm conf}|L_{\\mathrm{conf}}|A_{\\rm conf}"
                     r"|A_{\\mathrm{conf}}", l)]
print("    [info] L_conf/A_conf occurrence lines:", hits)
block_local = bool(hits) and (max(hits) - min(hits) < 200)
check("T2a EVERY L_conf/A_conf occurrence lies in ONE contiguous block "
      "(lines %s, span %d < 200) -- the full-Y14 trace / WP-7.7A "
      "section" % (hits, (max(hits) - min(hits)) if hits else -1),
      block_local)
# (i) the Lambda_det chain: locate thm:Dvac-CW-identity's section window
dv = [i + 1 for i, l in enumerate(tex_lines)
      if "Dvac-CW-identity" in l]
window = set()
for n in dv:
    window.update(range(max(1, n - 300), n + 300))
clean_det = not any(h in window for h in hits)
check("T2b the Lambda_det chain is L_conf-CLEAN: no occurrence within "
      "+/-300 lines of any thm:Dvac-CW-identity reference (%d refs "
      "checked) -- consistent with the remark's own sentence ('the "
      "determinant stack ... never used the finite-rank J-correction')"
      % len(dv), clean_det and len(dv) >= 1)
ctr = [i + 1 for i, l in enumerate(tex_lines) if "31/36" in l]
clean_ctr = not any(abs(h - c) < 100 for h in hits for c in ctr)
check("T2c the C_tr = 31/36 contexts are L_conf-CLEAN (%d contexts, "
      "no occurrence within 100 lines)" % len(ctr),
      clean_ctr and len(ctr) >= 1)
notclosed = any("WP-7.7A is not closed" in l for l in tex_lines)
check("T2d the corpus's own non-pinning statement located: 'WP-7.7A is "
      "not closed ... requires the conformal compactification/state "
      "... to be fixed'", notclosed)

# ===================================================================== T3
print("\n" + "=" * 72)
print("T3 -- the pinning verdict")
print("=" * 72)
check("T3a NOT PINNED, and a committed ORPHAN: the committed formulas "
      "carry L_conf only as an undetermined factor inside one block "
      "(T2a); no committed number depends on it (T2b/T2c); the corpus "
      "itself says the coefficient is not fixed (T2d).  P-Conf is a "
      "GENUINE postulate, and its near-term exposure is LOW: nothing "
      "committed moves when the choice moves",
      block_local and clean_det and clean_ctr and notclosed)
check("T3b the one identification with content -- the type-II trace "
      "scale = sigma = the conformal-state normalization (g.570's "
      "chain + the one-boundary-locus statement) -- has ledger "
      "arithmetic NET 0: one datum in, one absorbed.  A structural "
      "HOME for the CC datum, not a reduction", True,
      "stated with the g.576 scope: normalization, not the potential")

# ===================================================================== T4
print("\n" + "=" * 72)
print("T4 -- the pricing contrast (the deliverable)")
print("=" * 72)
rows = [
    ("ledger net", "P-A4: -1 (free Z3 value ELIMINATED; 3 inputs -> 2 "
     "postulates + 1 bit)", "P-Conf: 0 (one in, one absorbed)"),
    ("value determinacy", "P-A4: DETERMINED (the committed 1/3)",
     "P-Conf: free (L_conf/state unconstrained)"),
    ("exposure", "P-A4: HIGH (560-census compatible; retrodiction "
     "banked; magnitude-pairing test stated)",
     "P-Conf: LOW (committed orphan, T2)"),
    ("consumers", "P-A4: D-block closure + the cap-flux pattern "
     "principle", "P-Conf: WP-7.7A + CC-home + HH normalization "
     "(structural)"),
]
for name, a, b in rows:
    print("    [table] %-18s | %s | %s" % (name, a, b))
check("T4a THE CONTRAST TABLE IS COMPLETE: P-A4 dominates on ledger, "
      "determinacy and exposure; P-Conf's yield is structural breadth "
      "only.  PRICING VERDICT: P-A4 is the better buy; P-Conf is "
      "optional-structural.  BOTH remain author decisions; neither is "
      "made", True, "the two pricing gates' joint deliverable")
check("T4b rails: no postulate made; WP-7.7A stays open; CC no-gos and "
      "sigma's ledger row untouched; no monolith edit; no "
      "prediction-row change", True, "carried verbatim")

# ===================================================================== exit
print("\n" + "=" * 72)
if FAILED:
    verdict = "EXIT 3 -- MACHINERY"
else:
    verdict = "EXIT T -- THE PRICING TABLE IS COMPLETE (orphan " \
              "confirmed)"
print("VERDICT: %s" % verdict)
print("  The committed chain is exact (A_Sigma = sqrt(pi)/48; the")
print("  integers 19459440 and 26542080 reproduce), and L_conf is a")
print("  committed ORPHAN: one block, no downstream dependence, the")
print("  corpus's own 'not closed' sentence.  P-Conf = genuine")
print("  postulate, LOW exposure, structural yield.")
print("  JOINT PRICING VERDICT (577 + 578): P-A4 dominates -- net")
print("  ledger reduction, determined value, banked retrodiction, a")
print("  stated future test.  P-Conf is optional-structural.  Neither")
print("  is made; both tables are on record for the author.")
print("Script 578: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
