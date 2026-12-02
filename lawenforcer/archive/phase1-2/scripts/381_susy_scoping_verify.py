"""
Gate 381 -- the SUSY scoping cluster (2026-07-16 ledger items A21, A24, B19)
is REPAIRED in the current monolith: text-state verification.

The A21 finding (the ledger's largest author-judgment item) was that the
Hosotani soft-mass/EWSB chain asserted a bulk 4-supercharge N=1 "in agreement
with the bulk emergent SUSY of the framework (rem:exact-susy)" -- while the
cited remark itself says the 186=186 match is representational only, and the
paper elsewhere says "No supercharge is postulated".  A24 was the residual
"all fields are massless (exact N=1 SUSY)" sentence in app:split-susy; B19
was prop:str-eta-zero's proof invoking "within each N=1 multiplet",
contradicted by rem:cc-extended(4).

ALL THREE ARE REPAIRED in the current text (verified by this gate):
  * prop:S3T-killing-spinors states the Killing spinors are "the geometric
    data that a rigid 4D N=1 SUSY would require", with "No supercharge is
    postulated on the bulk fields" and "not an installed supersymmetry
    algebra" in the statement itself;
  * rem:S3T-N1-not-N2 says the non-renormalisation theorems "are NOT implied
    by the geometry" and makes prop:soft-spectrum + prop:radiative-ewsb
    explicitly conditional;
  * rem:soft-mass-justification is restructured as "two geometric facts
    (ii, iii) and one assumption (i)", with the conditionality stated;
  * the paragraph before prop:radiative-ewsb opens "We now assume", and the
    proposition carries a "[Rigour: conditional on the MSSM-like-running
    assumption ...]" tag;
  * app:split-susy calls its own title "a naming fossil rather than a claim
    of exact N=1" (A24);
  * prop:str-eta-zero is rescoped to the field-independent representation-
    level piece only, and its proof explicitly RETRACTS the former
    N=1-multiplet argument and states the full eta does not vanish (B19);
  * the phrase "bulk emergent SUSY" no longer occurs anywhere.

COMPLETED THIS SESSION (the one missing piece): the two downstream consumers
of prop:soft-spectrum's numbers outside the conditional apparatus -- the
coloured-soft-scalar term in the alpha_4^-1(M_3) budget and the same term in
the two-scale input-band remark -- now carry explicit conditionality flags
pointing at rem:soft-mass-justification(i).  The remaining bare reference
(the nu-field soft-mass scale estimate) consumes only the geometric boundary
VALUES, which the scoping paragraph itself declares unconditional.

Method note (G366): line-wrapped LaTeX defeats substring probes -- all
searches below run on whitespace-normalised text.
"""
import re, io, sys

TEX = r"sm_from_lorentzian_metrics_standalone_clean.tex"

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

raw = io.open(TEX, encoding="utf-8", errors="replace").read()
flat = re.sub(r"\s+", " ", raw)

def block(label, span=3000):
    i = flat.find(r"\label{%s}" % label)
    return flat[i:i + span] if i >= 0 else ""

print("=" * 78)
print("Gate 381: SUSY scoping cluster (A21 / A24 / B19) -- text-state checks")
print("=" * 78)

# ---- S1: the offending phrase is gone everywhere ---------------------------
check("S1 zero occurrences of 'bulk emergent SUSY' in the monolith",
      "bulk emergent SUSY" not in flat)

# ---- S2: prop:S3T-killing-spinors is rescoped ------------------------------
b = block("prop:S3T-killing-spinors")
check("S2 killing-spinors statement: 'would require' + 'No supercharge is "
      "postulated on the bulk fields' + 'not an installed supersymmetry'",
      "SUSY would require" in b
      and "No supercharge is postulated on the bulk fields" in b
      and "not an installed supersymmetry algebra" in b)

# ---- S3: rem:S3T-N1-not-N2 makes the chain conditional ---------------------
b = block("rem:S3T-N1-not-N2")
check("S3 N1-not-N2: non-renormalisation theorems 'not implied by the "
      "geometry'; soft-spectrum + radiative-EWSB declared conditional",
      "non-renormalisation theorems are \\emph{not} implied by the geometry" in b
      and "conditional" in b and "MSSM-like-running assumption" in b)

# ---- S4: rem:soft-mass-justification has the assumption split --------------
b = block("rem:soft-mass-justification")
check("S4 soft-mass justification: 'two geometric facts~(ii, iii) and one "
      "assumption~(i)' with explicit conditionality",
      "one assumption~(i)" in b
      and "Assumption: the Killing-spinor data control the spectrum" in b
      and "conditional on it" in b)

# ---- S5: the EWSB apparatus is conditional ---------------------------------
i = flat.find("Radiative electroweak symmetry breaking")
seg = flat[i:i + 2500]
check("S5 pre-EWSB paragraph opens 'We now assume' and prop:radiative-ewsb "
      "carries the conditional [Rigour] tag",
      "We now assume" in seg
      and "[Rigour: conditional on the MSSM-like-running assumption" in seg)

# ---- S6: A24 residual is gone ----------------------------------------------
check("S6 app:split-susy: 'naming fossil rather than a claim of exact' "
      "present; '(exact $\\mathcal{N}=1$ SUSY)' absent",
      "naming fossil rather than a claim of exact" in flat
      and "(exact $\\mathcal{N}=1$ SUSY)" not in flat)

# ---- S7: B19 prop:str-eta-zero is rescoped + carries the retraction --------
b = block("prop:str-eta-zero", 4500)
check("S7 str-eta-zero: rep-level-only scope + the N=1-multiplet argument "
      "is recorded as unavailable (anchored on rem:susy-retraction, not on "
      "a phrasing) + 'does not vanish by any general mechanism'",
      "field-independent" in b and "rep-level" in b
      and "rem:susy-retraction" in b
      and "does not vanish by any general mechanism" in b)

# ---- S8: the two downstream consumers carry conditionality flags -----------
check("S8 alpha_4 budget: soft-scalar term flagged 'inherits the "
      "conditionality of assumption~(i)'",
      "inherits the conditionality of assumption~(i)" in flat)
check("S8 input-band remark: soft-scalar term flagged 'conditional on "
      "Remark~\\ref{rem:soft-mass-justification}(i)'",
      "conditional on Remark~\\ref{rem:soft-mass-justification}(i)" in flat)

# ---- S9: the authority remarks are intact ----------------------------------
check("S9 rem:exact-susy: 'Bose--Fermi degree-counting on-shell' title and "
      "'not a quadratic-divergence-cancelling' scope language present",
      "Bose--Fermi degree-counting on-shell" in flat
      and "not a quadratic-divergence-cancelling" in flat)
check("S9 rem:susy: 'No supercharge is postulated' present",
      "No supercharge is postulated" in flat)

# ---- S10: reference census --------------------------------------------------
nrefs = flat.count(r"\ref{prop:soft-spectrum}")
check("S10 exactly 5 references to prop:soft-spectrum (2 inside the "
      "conditional apparatus, 2 flagged consumers, 1 boundary-value use)",
      nrefs == 5)

print("\n" + "=" * 78)
npass = sum(checks)
print("Gate 381: %d/%d checks passed." % (npass, len(checks)))
print("""
VERDICT
  The 2026-07-16 ledger's largest author-judgment cluster is CLOSED:
  A21, A24 and B19 were already repaired in the current monolith by the
  rescope-as-conditional route (the audit's recommended option), and the one
  missing piece -- conditionality flags on the two downstream consumers of
  the soft spectrum -- was added and is verified here.  The Hosotani
  soft-mass/EWSB chain now consistently presents: geometric boundary values
  unconditional, MSSM-like running an explicit named assumption, no
  supercharge anywhere, and the B19 eta-cancellation claim rescoped to the
  representation-level piece with the former argument explicitly retracted.
""")
if npass != len(checks):
    sys.exit(1)
print("ALL CHECKS PASS")
