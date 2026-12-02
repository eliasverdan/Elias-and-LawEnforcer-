# Gate 761B Majorana-support separation and bare long-block charge audit

Date: 2026-09-01  
Status: **noncanonical limited charge no-go plus conditional algebraic lemma**  
Canonical/frozen files changed: none  
Decision code:
`761B-BARE-ADDITIVE-CHARGE-NO-GO__AUXILIARY-SCHUR-SCALING-CONDITIONAL`

## 1. Hard result

The current large-`W` Card cannot honestly be described as putting all
lepton-number violation on the high domain.  Its nonzero long--long block

\[
 M_{\ell\ell}\ne0
\]

stays canonically of order `1/L`.  This is not a small correction to the
story: it is an independent low-scale lepton-number-violating input.

There is also a sharp, but deliberately limited, reason why an extra ordinary
charge at the **same junction** does not repair the direct-bilinear version of
the problem.  Consider one high/long pair and assume that `hh`, `hl` and `ll`
are bare bilinears with neutral coefficients and no charged insertion.  Let
the two all-left fields have additive charges `q_h` and `q_l` in any Abelian
group.  Allowing the high self-Majorana term and its high--long bridge requires

\[
 2q_h=0,
 \qquad q_h+q_l=0.
\]

These equations immediately imply

\[
 2q_l=-2q_h=0.
\]

Thus the same symmetry also allows the corresponding long self-Majorana
bilinear.  No choice of `U(1)`, `Z_n` or product of such additive charges can
allow those two bare terms while forbidding that corresponding `ll` term at
the same point.  The accompanying certificate checks the implication for
`Z_2` through `Z_128`; the displayed identity is the general group-theoretic
proof.  In the registered Card the nonzero diagonal `h_1h_1` entry and the
rank-one `h_1l_1` bridge therefore leave at least `l_1l_1` unprotected.

This is **not** a blanket no-go for every same-site completion.  Charged
spurion insertions change the charge equations; non-Abelian representations
can change the available tensor contractions; and holomorphy or an
operator-degree rule can distinguish terms.  In many ordinary non-supersymmetric
spurion models the conjugate spurion simply permits the conjugate `ll`
operator, so an evasion is not automatic, but those enlarged operator classes
have not been classified here.  At the present Standard-Model junction both
neutral slots are gauge singlets, so no existing non-Abelian label makes the
distinction.

This converts a vague naturalness worry into a design theorem:

\[
 \boxed{\text{within the bare additive-charge class, support separation is
 the clean escape; otherwise extra operator structure is required.}}
\]

## 2. What the registered Card actually contains

The synthetic validation Card uses the junction-supported complex-symmetric
matrix

\[
 {\cal M}_6=
 \begin{pmatrix}M_{hh}&M_{h\ell}\\M_{h\ell}^{T}&M_{\ell\ell}\end{pmatrix}.
\]

The certificate reads that file rather than transcribing its entries.  It
finds a full-rank `M_hh`, a rank-one synthetic bridge witness, and a full-rank
nonzero `M_ll` with Frobenius norm about `1.39284`.  The existing
`large_W_family` keeps this `M_ll` fixed, so its canonical size remains
`O(1/L)` while `M_hh` grows as `O(W/L)`.

Compensated particle triality does not remove the long block: both neutral
slots are invariant under the compensated action at the current junction.
This is why `M_ll=0` was correctly classified by the RG audit as an allowed
but unprotected slice.  Setting it to zero in the present shared-junction
Card would be an arbitrary texture choice.  Because the required beta-function
source has not been computed, the stronger statement that it is actually
generated under RG is not yet licensed.  Full graph-level triality is itself
still conditional on the common domain and Pfaffian orientation.

## 3. The separated-support route

The minimally different proposed architecture is:

1. the common Standard-Model junction and the entire long Higgs edge conserve
   a local lepton-number grading;
2. the high--long junction bridge is Dirac/lepton-number preserving;
3. the only primitive lepton-number-violating datum lives on a genuinely
   separate high endpoint or defect; and
4. no primitive long--long Majorana contact is admitted at the junction.

At a fixed positive separation, standard ultraviolet locality would constrain
counterterms by the symmetry and support where their short-distance
singularities occur.  Under that premise a junction whose local action and
regulator conserve lepton number has no divergent primitive `M_ll`
counterterm; a distant lepton-number-violating wall can instead contribute a
finite nonlocal response after propagation and reduction.  The present
certificate does not prove this locality statement for the graph regulator.

There is an additional limit-order warning.  In the preregistered family the
short-edge length is `ell_w proportional to 1/W`, so the proposed high wall
approaches the junction as `W` grows.  The fixed-separation locality argument
is therefore not uniform in the formal `W -> infinity` collapse.  One must
construct the regulated transfer operator and prove the required uniform
bound (or specify and justify an order of limits); the current Card even has
`cutoff_times_L=1`, so it does not supply a parametrically resolved
shrinking-edge regime.

For an auxiliary zero-mode block model, omitting a primitive `M_ll` and
integrating out an invertible high block gives

\[
 M_{\ell\ell}^{\rm ind}
 =-\Lambda_{h\ell}^{T}M_{hh}^{-1}\Lambda_{h\ell}.             \tag{1}
\]

The preregistered no-fit powers are

\[
 M_{hh}^{\rm can}=O(W/L),
 \qquad \Lambda_{h\ell}^{\rm can}=O(1/L).
\]

If wall-to-junction propagation introduces no additional `W` power,
consequently

\[
 M_{\ell\ell}^{\rm ind}=O\!\left({1\over WL}\right),        \tag{2}
\]

not `O(1/L)` for this **induced algebraic term**.  The certificate verifies
the exact `1/W` matrix scaling on the stored junction-block witness without
changing any coefficient.  It does not move that witness to the far wall or
compute a propagation kernel.  Equation (2) is therefore only a
finite-dimensional power-counting lemma; the physical graph transfer,
residues, possible additional local terms and Pfaffian still have to be
constructed.

## 4. Why this is not yet a completion

The current high far endpoint preserves full Pati--Salam.  An isolated
`N^cN^c` Majorana term is not invariant there because `N^c` is part of the
complex `SU(4)` multiplet.  This non-Abelian obstruction is outside the bare
Abelian-charge lemma above.  Therefore support separation exposes, rather
than hides, the decisive missing datum and changes the current endpoint
domain unless an equivariant Real construction is supplied.  One must derive
one of:

- a gauge-compatible Real/charge-conjugating boundary condition, including
  whatever doubled representation or outer automorphism it needs;
- an actual high-defect Pati--Salam/lepton-number-breaking field and its
  activation; or
- the strictly minimal Dirac-neutrino branch with no Majorana term.

The first option is the least scalar-heavy successor, but it is not supplied
by the present metric-bundle construction, and its compatibility with the
compensated-triality closing map has not been checked.  The second reopens the
scalar activation and Higgs-overlap problems.  The third is the most
economical theory, but gives up the Majorana/seesaw target.

The current Card therefore fails the **pure high-defect LNV** criterion, while
the separated-support route remains a precise conditional target rather than
a licensed theory.

## 5. Naturalness and falsifiers

This result uses no observed neutrino mass, Higgs datum, parameter scan or new
coefficient.  It rules out the tempting **bare-bilinear** repair—adding only a
same-site `U(1)` or `Z_n`—before looking at phenomenology.  It does not rule
out a separately derived charged-spurion or non-Abelian completion.

The separated route passes the no-fit discipline only if the geometry or
microscopic action forces the new support and Real boundary datum.  Merely
moving `M_hh` to another endpoint after seeing that it improves the hierarchy
would be architectural matching.

Hard falsifiers are:

- the required Real boundary condition is incompatible with the admitted
  Pati--Salam bundles or self-adjoint fermion domain;
- it breaks compensated particle triality or has an uncancelled localized
  anomaly;
- the full high-wall response contains a surviving `O(1/L)` local long
  Majorana counterterm;
- the induced neutral spectrum has an unwanted pole, negative residue or
  insufficient rank; or
- the same completion introduces a positive-power-`w` Wilson-Higgs channel.

## 6. Scope

This audit changes no Card coefficient and does not set `M_ll=0` in the
existing model.  It proves a same-junction bare additive-charge lemma and a
conditional algebraic Schur-scaling lemma.  It does not classify spurion or
non-Abelian completions, prove regulator locality in the shrinking-edge
limit, construct the high-wall Real domain or transfer kernel, recompute the
neutral determinant, close the graph Pfaffian, derive the low scale or
license Gate 761B re-entry.

Executable check:
`GATE761B_MAJORANA_SUPPORT_SEPARATION_CERTIFICATE.py`.
