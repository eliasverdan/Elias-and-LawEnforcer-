"""
Gate 402 -- branch (iii) of the gate-401 solar-tension fork, executed:
the tension is carried as a NAMED OPEN ITEM and propagated to every
committed consumer site (2026-07-31; author decision of the same date).

THE DECISION.  Of the three resolution branches posed by gate 401
(commit the Majorana hierarchy / derive an O(1) solar block / carry as
a named open item), the author selected (iii).  Rationale recorded in
the session: (i) contradicts the gate-384-verified flat-profile
commitment and the eps^{+-3} exclusion, with heavy knock-ons on the IO
argument; (ii) has no committed starting point in either document;
(iii) is consistent with the existing honest labels and the companion
note's historical treatment of the solar sector as input.

THE PROPAGATION (five sites, each probe-verified below):
  E1  the sc.139 PMNS paragraph: 'remain data-anchored' upgraded to
      the named-open-item statement + the NEW
      rem:solar-flavour-status (the full two-part tension with the
      gate-401 numbers displayed);
  E2  the stale companion-note citation scoped: thm:matm-from-orbifold
      (m_nu3 scale) and thm:pmns-allorders (circulant no-go) retained;
      thm:gst-pmns identified as the superseded NH/GST structure, NOT
      support for the pseudo-Dirac texture;
  E3  the pair-as-solar-doublet / inverted-ordering site
      (prop:tstar-neutrino-hierarchy): status bracket -- the
      identification is the crux of the open item; the ordering
      statement is conditional on it;
  E4  the 'sub-leading corrections control theta12/theta13' item:
      sharpened -- corrections can lift the splitting but cannot
      supply the solar doublet's flavour content (12,000-draw joint
      scan, zero viable);
  E5  the linked-predictions and DESI-pincer falsifier sites: the IO
      prediction annotated as conditional on the solar-doublet
      identification; the JUNO kill-channel logic preserved (NO
      determination still kills the branch outright).

WHAT IS NOT CHANGED: the theta23/theta13 forward statements (they are
labeling-internal texture results, engine-verified by gate 401 --
0.4888 matching the monolith's own displayed 0.488758 extraction);
the m_nu3 scale; the falsification pincer's structure.

The numeric layer re-derives the tension's headline numbers from the
committed matrices so this gate is self-contained.
Dependencies: numpy only.
"""
import math
import re
import sys

import numpy as np

checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

print("=" * 78)
print("Gate 402: branch (iii) propagation of the solar-flavour open item")
print("=" * 78)

# ---- numeric layer: the tension's headline numbers, re-derived --------------
print("\n--- N: the gate-401 numbers, re-derived ---")
S2_TH13 = 0.0220
SL = math.sqrt(2 * S2_TH13)
EPS = math.exp(-4.2)
X0 = EPS ** 4; P0 = EPS ** 3
mnu = np.array([[X0, 0, 0], [0, 0, P0], [0, P0, 0]], dtype=complex)
H = mnu @ mnu.conj().T
w, U = np.linalg.eigh(H)
cl = math.sqrt(1 - SL ** 2)
Ul = np.array([[cl, SL, 0], [-SL, cl, 0], [0, 0, 1]])
Uf = Ul.T @ U
# standard convention: nu3 = the mass-separated state (the isolated one)
d01, d12 = w[1] - w[0], w[2] - w[1]
sep = 2 if d01 <= d12 else 0
pair = (0, 1) if sep == 2 else (1, 2)
Up = Uf[:, [pair[0], pair[1], sep]]
se_std = abs(Up[0, 0]) ** 2 + abs(Up[0, 1]) ** 2
ue3_std = abs(Up[0, 2]) ** 2
s23_std = abs(Up[1, 2]) ** 2 / max(1 - ue3_std, 1e-30)
# committed fixed labeling
r2 = 1 / math.sqrt(2)
Uc = Ul.T @ np.array([[1, 0, 0], [0, r2, r2], [0, r2, -r2]])
s13_fix = abs(Uc[0, 2]) ** 2
s23_fix = abs(Uc[1, 2]) ** 2 / (1 - s13_fix)
print("    fixed labeling: sin^2 th23 = %.4f, sin^2 th13 = %.4f"
      % (s23_fix, s13_fix))
print("    standard convention: sin^2 th23 = %.3f, |U_e3|^2 = %.3f, "
      "solar-doublet e-content = %.3f" % (s23_std, ue3_std, se_std))
check("N1 the headline numbers reproduce: fixed labeling (0.4888, "
      "0.0220 -- matching the monolith's own displayed 0.488758 "
      "extraction) vs standard convention (1.000, 0.956, e-content "
      "0.044): the two-part tension is as stated in the new remark",
      abs(s23_fix - 0.4888) < 0.002 and abs(s13_fix - 0.0220) < 0.001
      and s23_std > 0.99 and ue3_std > 0.9 and se_std < 0.1)

# ---- probes: the five propagation sites -------------------------------------
TEX = r"..\sm_from_lorentzian_metrics_standalone_clean.tex"
import os
if not os.path.exists(TEX):
    TEX = "sm_from_lorentzian_metrics_standalone_clean.tex"
raw = open(TEX, encoding="utf-8").read()
txt = re.sub(r"\s+", " ", raw)
def has(*frags):
    return all(re.sub(r"\s+", " ", f) in txt for f in frags)

print("\n--- E: the propagation probes ---")
check("E1 the named-open-item remark exists with the full content "
      "(labeling clash numbers, flavour-content numbers, the "
      "12,000-draw zero-viable scan, the forbidden-hierarchy repair, "
      "the resolution requirements)",
      has(r"\label{rem:solar-flavour-status}",
          "$\\sin^2\\theta_{23}=1.000$ and $|U_{e3}|^2=0.956$",
          "electron content $0.044$ versus the",
          "finds \\emph{no} viable",
          "$M_{\\tau\\mu}/M_{ee}\\sim1/\\epsilon$",
          "neither is currently committed"))
check("E1b the sc.139 paragraph now routes to the open item ('named "
      "open item', 'not merely a data-anchored detail')",
      has("is a \\emph{named open item} of the committed $\\nu$",
          "not merely a data-anchored detail"))
check("E2 the companion-note citation is scoped: matm/allorders "
      "retained, gst-pmns identified as the superseded NH/GST "
      "structure",
      has("belongs to that note's superseded",
          "is \\emph{not} support for the",
          "citation scoped 2026-07-31"))
check("E3 the pair-as-solar-doublet / IO site carries the status "
      "bracket (identification = the crux; ordering conditional)",
      has("the pair-as-solar-doublet",
          "The ordering statement is conditional on resolving that",
          "item.]"))
check("E4 the sub-leading-corrections item is sharpened (splitting "
      "yes, flavour no; joint scan zero viable)",
      has("can lift the splitting but \\emph{cannot} supply the",
          "finds zero viable"))
check("E5 the falsifier sites are annotated with the pincer logic "
      "preserved (IO conditional on the identification; JUNO NO "
      "determination still kills outright)",
      has("the ordering prediction is",
          "conditional on it).  JUNO",
          "would sharpen, not remove, that item, while a normal-ordering",
          "determination would kill the branch outright"))
check("E6 what is NOT changed: the theta23/theta13 texture statements "
      "and the 0.488758 extraction remain in place",
      has("$\\sin^2\\theta_{23}=0.488758$",
          "the reactor--Cabibbo relation"))

print("\n" + "=" * 78)
npass = sum(checks)
print("Gate 402: %d/%d checks passed." % (npass, len(checks)))
print("""
VERDICT
  Branch (iii) is executed: the solar-sector flavour tension is now a
  NAMED OPEN ITEM (rem:solar-flavour-status) carried at every committed
  consumer site -- the PMNS paragraph, the ordering identification, the
  sub-leading-corrections item, and both falsifier sites -- with the
  theta23/theta13 texture results and the falsification pincer intact.
  The stale companion-note citation is scoped.  The open item's
  resolution branches (Majorana hierarchy / O(1) solar block) are
  stated in the remark for any future session that attacks it.
""")
sys.exit(0 if all(checks) else 1)
