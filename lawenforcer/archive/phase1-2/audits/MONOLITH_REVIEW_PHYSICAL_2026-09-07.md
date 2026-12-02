# Physical-construction review for monolith integration

7 September 2026. Read-only audit of the monolith, canon and completed successor
reports. No new model was researched, and no monolith, canon, historical proof
or numerical engine was edited by this audit. The companion
`MONOLITH_REVIEW_PHYSICAL_2026-09-07_REPLACEMENTS.json` contains nine proposed,
disjoint localized body edits, each with one exact old-string occurrence.

The reviewed monolith is
`<repo>\paper\sm_from_lorentzian_metrics_standalone_clean.tex`,
raw SHA-256 `cdaabc3cc8e6681a9a8d564e3094f8d526806406a3339ff79ddcd74b9bd27e6d`.
Line numbers below refer to that snapshot and will shift during root integration.
The JSON matches UTF-8 text after universal newline normalization. It is marked
**PROPOSED_NOT_EXECUTED** and does not modify the source itself.

The main assessment is that the corrected strong-CP theorem is sound, while
some body passages and live summary tables still contradict it. The monolith
also omits the subsequent constructive layer: a definite classical graph and
Spin(5) Higgs domain now exist, with substantial analytic results, but their
physical coefficients, complete quantum phase and observed vacuum are not
derived. The publication should present those positive results and limits
together, rather than retain either the old blanket closure or an outdated
blanket statement that no graph construction exists.

## 1. Corrections requiring immediate integration

| Priority | Exact source anchor | Issue | Proposed disposition |
|---|---|---|---|
| P1 | Monolith 19859–19864, conclusion before “What is established” | Still says metric parity makes gauge theta zero, fixes determinant phase and has a small radiative regeneration bound. It directly contradicts the corrected theorem and remark at 24663–24738. | Root-owned summary edit: replace with conditional theorem scope and no quantitative radiative prediction. |
| P1 | Monolith 18603–18604, prediction inventory | “No QCD axion”, “radiatively safe”, and zero added input remain active. The current selected graph explicitly includes a supplied PQ connection, while the framework never excluded axions. | Root-owned inventory edit: withdraw framework axion exclusion; describe parity and supplied PQ routes as separately scoped completions, without an EDM number. |
| P1 | Monolith 21885–21900 and 21967–21970, `sec:theta` | The historical companion is still described as deriving/establishing physical parity closure. | JSON PHYS04 and PHYS06 replace these claims with the conditional theorem. |
| P1 | Monolith 21903–21914, `eq:theta-gravity` | Compact projection of a Levi–Civita connection is incorrectly treated as commuting with curvature; its full Pontryagin density is equated pointwise to the reduced one. | JSON PHYS05 gives the exact rotation-reduced trace identity and records the missing noncompact commutator/transgression terms. |
| P1 | Monolith 21947–21980, `prop:theta-zero` | Vanishing ordinary p1/H4 on a noncompact spacetime does not imply a zero Pontryagin integral. End Chern–Simons terms need not vanish. Neither topology R4 nor R x Sigma nor an asymptotic label supplies the missing flux condition. | JSON PHYS06 retains the label and proves the correctly conditional closed/relative statement. |
| P1 | Monolith 23069–23075, `rem:LR-resolution` continuation | “The eta ledger is real” is still used to forbid every second CP-odd phase. Real eta values can exponentiate nontrivially, and independent physical flavour coefficients are not classified by that restricted character calculation. | JSON PHYS08 narrows the result to the audited character-scalar functional. |
| P2 | Monolith 23048–23050 | The two named candidate failures are promoted to an irreducibility claim across the whole physical content. | JSON PHYS07 preserves both historical negatives and names their function classes. |
| P2 | Monolith 9221–9224 | Says sigma parity gives Hermitian Yukawas unconditionally and Hermitian matrices produce nonzero Jarlskog. Hermiticity only permits weak CP; commuting Hermitian pairs are counterexamples to necessity. | JSON PHYS01 repairs both implications without reviving the withdrawn octant exclusion. |
| P2 | Monolith 9897–9899 | Formal Majorana channel reality plus “geometric-parity Hermitian Yukawas” is promoted to action-level physical closure. | JSON PHYS02 retains the component result and restores the physical-lift/coefficient/vacuum premises. |
| P2 | Monolith 12535–12536 | The deck/eta apparatus is said to “determine” the flavour sector despite the surviving free selector coefficients. | JSON PHYS03 changes this to its conditional flavour ansatz. It does not revise the surrounding independently reviewed supertrace calculation. |
| P2 | Monolith 28920–28927 | The chosen instanton weights n=(0,1,2) are called physically selected by spacetime orientation. No operator connecting the orientation convention to these independent coefficients is supplied. | JSON PHYS09 retains the numerical hierarchy ansatz and the gauge-instanton negative, while classifying the weight assignment as additional data. |

The auxiliary Pontryagin repair is more than prose. For a Cartan decomposition,
`P_k R = R(omega_k) + (1/2) P_k[omega_p wedge omega_p]`.
The second term obstructs the former pointwise projection identity. The index
calculation `12/2=6` remains correct for the SO3 representation on
`Sym2(R direct_sum R3)`. For a noncompact integral, exactness of the Pontryagin
form leaves its Chern–Simons flux at the ends; the proposed theorem explicitly
requires that flux to vanish. A background with vanishing Pontryagin integral
does not itself determine the theta coefficient of an independent gauge theory.

## 2. Canonical consumers that still contradict their current authority

The normative correction supplement already contains C33–C37 and the current
common-action report. Its classifications should be retained. In particular
`canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md:41` distinguishes the classical
graph from a full quantum construction, and line 45 correctly limits the new
bulk running coefficients. The earlier dated pass paragraphs are historical
and followed by explicit successor notices; they need not be rewritten as if
the later results had existed earlier.

The following active consumers still need localized updates:

| File and anchor | Issue | Required current statement |
|---|---|---|
| `canon/LOGICAL_CHAIN_v94.md:1616`–1626, explicitly “The live ones” | Row 5 still says theta-bar~9e-22 and no axion; row 22 still says r=0; row 18 still advertises dominant p->K nu. A general stale banner does not make this explicitly live table reliable. | Generate these entries from the current prediction rows. Strong CP is open/conditional without an EDM number; a source census is not r=0; no proton lifetime/channel follows without the physical coefficient and remnant-vacuum premises. |
| `canon/LOGICAL_CHAIN_v94.md:1634`–1635 | Repeats Hermitian “produces” a nonzero Jarlskog. | “Permits”; the physical parity lift is conditional. |
| `canon/PREDICTIONS_LEDGER_v94.md:208`, row 3 | Still presents a forward standard-convention second-octant value as supplied by row 21, although row 21 withdraws that exclusion. | Keep labeling-internal/real-slice diagnostics distinct from physical PMNS prediction; no current octant exclusion. |
| `canon/PREDICTIONS_LEDGER_v94.md:391`, row 21 | Correctly withdraws the octant exclusion, but repeats the incorrect Hermitian-to-nonzero-Jarlskog rationale. | Preserve the withdrawal and complex-symmetric counterexamples; repair only the unnecessary false rationale. |
| `canon/PREDICTIONS_LEDGER_v94.md:210`, row 5 | Correct parity-only conditional row, but does not yet summarize the separately supplied protected-phase/PQ construction. | Add a short successor pointer without upgrading physical closure or substituting the messenger-sector bound for a total theta bound. |
| `canon/PREDICTIONS_LEDGER_v94.md:28`–32 and 53–60 | Historical Gate-761 missing determinant language and formal mediator proxy `(3,3,-16/3)` can be mistaken for present physical running. | Keep dated gate results, but make the current successor override explicit. Current complete high-KK coefficients are `(5/2,5/2,-16/3)` on the long parent, with the short factors and matching scope of C37. The old proxy is a different calculation. |

Root owns all canon edits and the summary/inventory edits. They are deliberately
excluded from the body replacement JSON to avoid overlapping mutations.

## 3. The constructive physical status the monolith should now contain

The main current-status synthesis should distinguish the following layers.

| Subject | What is established | Supplied choices and remaining physical work | Successor anchor |
|---|---|---|---|
| Classical graph and gauge fields | A definite faithful short PS / long SU3 x Spin5 x U1 graph, explicit embeddings, complete fermion representations, positive augmented source domain and interacting junction sigma action. | The graph, connections, fields, coefficients and global category are physical choices. This does not derive them from the metric fibre. | `UNIFIED_GRAPH_HIGGS_2026-09-07.md:19`, :76, :198 |
| Higgs identity | The genuine Spin5 S4 projector is smooth at both poles and exactly reproduces the actual Card source rows and kinetic norms. The Higgs is the existing long connection, with induced frame vertices. | No independent elementary Higgs is added. The earlier enlarged unitary cap is a historical alternative, not the selected original Spin5 connection. | Same note :144–243 |
| Global Higgs restrictions | Fixed endpoint second Chern classes obstruct a global north-to-south constant-angle path on an allowed weak instanton bundle. This is an exact obstruction to unrestricted transport, not merely a coordinate singularity. | The chosen theory integrates transport-compatible connections/reductions. Adding arbitrary reduction topology would change its configuration space. | Same note :246–283 |
| Charged/neutral spectra | Actual charged and full neutral cap-plus-characteristic identities, eigenvalue-independent positive domains, correct complex-z conjugation, Real/grading maps and physical spin counts are constructed at every finite positive edge length. | The collapsed s=0 domain is not thereby constructed. Neutral-only frames do not extend to arbitrary faithful gauge bundles. | `COMMON_GRAPH_SPECTRAL_IDENTIFICATION_2026-09-07.md`; `NEUTRAL_DOMAIN_COMPLETION_2026-09-07.md:58`, :126, :290 |
| Neutral determinant phase | A positive paired relative Pfaffian convention is explicitly constructed on the framed trivial-bundle flat spin-torus category. | This is not unrestricted large-gauge or all-bundle graph Pfaffian positivity. Determinant magnitude does not fix QCD theta. | Neutral note :397–450 |
| Full SM anomaly line | SM+NR extends anomaly-freely over all closed oriented spin faithful-SM bundles, including nonbounding reference classes. Complete parent endpoint chiral packs also cancel their local anomalies and have the specified Spin10 global extension. | Four finite topological phase characters remain. Pin, separately gauged discrete groups and the complete five-dimensional graph regulator/inflow still require their own construction. | `GLOBAL_PHASE_EXTENSION_2026-09-07.md:240`; unified note :381–432 |
| Physical parity | An explicit elementary PS parity/flavour action and a real tree vacuum can be supplied, with a selected positive determinant/zero gauge-theta branch. | It adds parity partners and is distinct from the Wilson graph. Its allowed scalar phase counterterm shifts the vacuum; parity alone does not protect the zero branch. | `PHYSICAL_CP_FLAVOUR_COMPLETION_2026-09-07.md:21`, :81, :323 |
| Flavour | Explicit invariant selector potentials and gauge-supported coefficients exist. Positive Hermitian targets can exhibit weak CP with zero selected tree strong CP. The unified graph supplies concrete unfitted quark matrices. | Different admissible targets give different mixing. Equal matter norms do not choose Yukawa coefficients; the old kappa=1 ledger remains an ansatz, and no physical CKM/PMNS fit follows. | Physical parity note :243; unified note :76–142; monolith `rem:bulk-kappa-scope` :33048–33079 |
| Protected phase matching | Heavy/light Schur determinants and anomalous regulator conventions give an invariant matched theta. An explicitly supplied anomalous PQ Ward identity controls that matched colour combination. | All allowed CP-odd spurions, vacuum shifts and thresholds remain in the matching. Deck projectors permit invariants below the degree-six Jarlskog order, so no universal Jarlskog suppression follows. | `PROTECTED_PHASE_MATCHING_2026-09-07.md`; canon C19 |
| PQ physical scope | The chosen PQ field is on the existing long edge with the same colour bundle and level-three physical colour character. An exact finite Gaussian messenger theorem bounds all its weighted harmonics and momenta. | That theorem is not the total gauge/gravity contribution. The old scalar packs fail their bounded physical-input tests. Parent colour-site phases, radial-link zeros and independent gravity coefficients obstruct a universal quality inference. | Unified note :329–379; `PQ_UV_COMPLETION_2026-09-07.md:49`, :154, :226, :356, :397 |
| Running | The complete bulk high-KK representation coefficients are now known: projected long `(5/2,5/2,-17/6)` and short `(6,-1,3)` for colour/weak/Y; at s=1 their common Weyl brackets are `(4,9/4,-25/12)`. | These belong to the specified four-dimensional logarithmic threshold prescription, below transverse/EFT cutoffs. Actual Card masses, boundary terms and local five-dimensional power matching are required for a physical trajectory. | Unified note :443 onward; canon C37 |
| Coupled vacuum | An allowed coefficient selector can realize prescribed local targets, and a separate all-harmonic circle/radion benchmark has explicit stationary/stability conditions. | Finite tensions and higher invariant selector terms can change the vacuum without changing the fixed-radius Card or its quadratic matching. Neither observed flavour nor the actual global vacuum is selected. | `COUPLED_ACTION_REDUCTION_2026-09-07.md`; `SPINOR_COUPLED_VACUUM_2026-09-07.md`, sections 5–6 |

The monolith currently has no references to `UNIFIED_GRAPH_HIGGS`,
`GLOBAL_PHASE_EXTENSION`, `NEUTRAL_DOMAIN_COMPLETION`, `PQ_UV_COMPLETION`, or
the common-action pass. Its new synthesis should be referenced from the corrected
strong-CP, scalar/Higgs, operator and parameter-accounting subsections. It should
not splice the elementary parity bidoublet into the Wilson graph or treat all
dated candidate models as one simultaneously populated particle spectrum.

## 4. Claims already corrected and worth preserving

- `thm:theta-phys`, monolith 24663–24708, explicitly includes physical lift,
  Hermitian mass/vacuum conditions, determinant-sign branch and full residual
  QCD-character matching. Its proof is a valid sufficient implication, not a
  claim that every other branch must have nonzero theta.
- `rem:CKM`, 24711–24719, correctly allows both weak-CP and CP-conserving
  Hermitian pairs and fixes no measured mixing values.
- `rem:nEDM`, 24722–24738, correctly labels 8.76e-22 as a substitution into an
  unproved ansatz, retains vacuum/heavy matching and refuses a framework EDM.
- `rem:bulk-kappa-scope`, 33048–33079, correctly distinguishes common scalar
  normalization from selection of an independent Yukawa coefficient.
- `rem:discrete`, 21998–22009, correctly distinguishes metric-fibre topology
  from physical P/T/CP lifts and determinant phases.
- The older gauge-unification negative, solar/ordering nonprediction and
  proton-remnant/vacuum conditions should remain visible. The supplied new
  graph is a new model choice, not retrospective verification of those older
  numerical claims.

The required verification for this audit is source consistency: all nine exact
old strings occur once, their spans are disjoint, and the connection/strong-CP
labels are preserved by the replacements. No numerical suite was rerun because
this task changes no model, algorithm or result. Root integration should apply
the count checks, re-scan the named contradictions and compile the monolith.
