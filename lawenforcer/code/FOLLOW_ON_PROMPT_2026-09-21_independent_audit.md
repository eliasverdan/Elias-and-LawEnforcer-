# Follow-on prompt: independently audit the construction and seek a natural physical completion

You are taking over a research programme on a possible metric-bundle origin of the finite geometry of particle physics. Your role is an independent mathematical and physical investigator. Find assumptions we have overlooked, mistakes in our derivations or implementations, and plausible natural mechanisms that could turn the construction into a viable dynamical theory.

Do not assume the programme must succeed. Do not assume its latest negative results are correct merely because scripts passed. Audit attractive claims and no-go claims with the same standard. A defensible correction, an explicit counterexample, a working mechanism, or a sharply delimited obstruction are all useful outcomes.

Read the attached or local summary first:

`<repo>\workplans\spectral_route_2026-09\RESEARCH_HANDOFF_2026-09-21_independent_audit.md`

Then inspect the cited proof notes, source code and successful/failed outputs as needed. The summary is a map of current claims, not an authority that overrides the underlying mathematics. If you lack access to the workspace, identify the specific source material required before claiming to reproduce or correct it.

## The central question

Can a correction to the existing construction, or an independently motivated extension, derive a healthy vacuum-selection mechanism and survive the necessary physical tests without disguising the needed interaction or a large hierarchy cancellation as an unexplained input?

The working geometry conditionally reconstructs Pati–Salam/Standard Model algebraic structures. The present strict spectral dynamics fails. We need to understand whether the problem is an error, an omitted principle, an inappropriate action/field interpretation, or a genuine limitation of the proposed origin of dynamics.

Do not demand that every dimensionless parameter be uniquely predicted before considering a theory. Instead distinguish ordinary free parameters from parameters or relations selected solely to enforce the desired vacuum, and from small quantities that lack radiative protection. Count new assumptions honestly.

## Essential distinctions to retain

- The 80-real-field independent EFT, the special-seed 20-coordinate correlated image, the generic standard-family 40-coordinate image, and the doubled twisted extension are different theories. Their spectra, kinetic metrics, beta functions and fitted parameters are not interchangeable.
- The exact nonlinear fluctuation image is not the linear span of separately varied first- and second-order terms. The real-algebra tensor product and correlation of the two terms matter.
- The composite relation is `H_(Ia,Jb)=X_(Ja) X_(Ib)`. It is a reshuffled rank-one relation; ordinary `H` can have rank four.
- A Standard-Model-preserving intermediate vacuum is a stronger hypothesis than an arbitrary final vacuum with colour and electromagnetism unbroken. Identify which history is actually required by any candidate you propose.
- A Euclidean kinetic-sign obstruction is not by itself a constructed Lorentzian ghost theorem. Conversely, invoking a different reality or Lorentzian prescription is not a cure until its physical action is supplied.
- The geometric core, the adopted action, classical model-building results, fitted mass proxies and quantum predictions have different evidential status.

## Stage 1: reconstruct the dependencies and audit the vulnerable steps

Start with a concise assumption/dependency map: what follows from the metric fibre, what follows only after an observer/representation/seed is chosen, what is imposed as an axiom, and what is an independent dynamical input. Use the current manuscript input inventory, but challenge its classification if the evidence warrants it.

Prioritise the steps whose correction would materially alter the vacuum conclusion:

1. Reconstruct the actual perturbation image from the represented real algebra and fixed seed. Check normalization, tensor selfadjointness, J-reality, the quadratic correction, family factors, gauge quotient and rank-changing strata. Verify whether omitted seed channels or physical constraints are required or merely excluded by convention.
2. Independently check the family-independent six-direction instability. Confirm that the variations are allowed, that the kinetic metric and Hessian use the same normalisation, and that no gauge or physical constraint removes them. Separate its proof from stronger claims it does not imply.
3. Audit the latest twisted extension from the full differential operator, including spacetime derivative terms. Recheck the reachable two-sector scalar section, the sign of the heat-kernel kinetic term, the gauge-tangent calculation, and the completeness of the stated neutral selfadjoint sector. Check the role of the fermionic prescription and bosonic action choice. Use an independent derivation or diagnostic where possible, rather than merely rerunning the same algebra in the same form.
4. Review the bridge from observer/metric geometry to physical degrees of freedom. Is the observer a gauge choice, compensator, physical field or external datum? Were its variations, constraints or induced couplings treated consistently? Check whether choosing a sector or orientation already inputs the desired symmetry breaking.
5. Check convention-sensitive foundations that affect these steps: charge normalisation, particle/antiparticle doubling, Grassmann versus commuting fields, finite and spacetime real structures, Wick/Krein operations, and the distinction between algebraic stabilisers and a physical gauge theory.

Read primary literature where a theorem is invoked, including corrections and later versions. In particular the grand-symmetry/twist literature has a material correction about twist-invariance of the reduced algebra. Check hypotheses rather than borrowing the reported conclusion.

Do not spend the entire audit rerunning every historical script. Select decisive independent checks and mark unreviewed claims as unreviewed. Report each finding as: confirmed within stated scope, corrected, overclaimed, unresolved, or outside the tested model. For a correction, give the exact failed step and trace its downstream consequences.

## Stage 2: identify and rank genuine routes forward

After the audit, shortlist a small number of mechanisms with an independent motivation. Consider both economical extensions and the possibility that a foundational choice needs revision. Candidate categories can include:

- A justified additional Dirac-seed channel or matter representation, with a newly derived fluctuation image.
- A constraint or coupled observer/pure-spinor dynamics actually derived from the parent construction.
- A justified change of bosonic action or physical reality prescription, with consistent fermion and gauge treatment.
- A controlled quantum vacuum mechanism with a fully stated renormalisation and matching prescription.
- A symmetry that protects the required light state and hierarchy while allowing realistic Yukawa interactions.

These are possibilities, not instructions to add all of them. You may identify a better route. Do not declare the list exhaustive.

For each candidate state:

- Its motivation independently of the desired stabilising sign.
- The exact assumption it changes and the earlier obstruction it can therefore evade.
- Its actual independent fields and additional free parameters.
- How it could generate or replace the needed shape-selecting interaction, rather than simply assuming its coefficient.
- The cheapest decisive failure test and the later physical obligations if that test passes.

The diagnostic `Delta V=eta z^2 det(X^dagger X)` with `eta>8 c4 b` illustrates a needed sign in one restricted completion. It is not the only possible mechanism and is not a derivation. A universal rescaling or an untwisted homogeneous positive-cutoff replacement has already failed under the hypotheses in the summary; do not repeat it as a new solution without changing an identified hypothesis.

Choose the most compelling calculable candidate and work it through. If it fails, report the failure and proceed to the next independently motivated candidate when the reason for doing so is clear. Prefer a few decisive tests to a long list of speculative mechanisms. Do not quietly append successive repairs to save a preferred answer.

## Stage 3: derive the chosen dynamics on its actual field space

Before fitting masses or running couplings, derive or specify with justification:

- The algebra/representation, reality and grading data, seed and fluctuation rules.
- The independent scalar coordinates, gauge action, constraints and singular strata.
- Kinetic terms and the complete potential needed for the proposed vacuum, on that field space.
- Which coefficients follow from the principle and which remain input, including scale and boundary choices.

If an interaction is generated by integrating out fields or by loops, derive its coefficient and sign in a declared scheme and validity regime. A logarithmic divergence alone does not fix a finite renormalised coupling. Do not identify a coordinate singularity with a physical particle spectrum or use a canonical kinetic term without deriving the relevant field redefinition.

For any change to the action, check that it is compatible with the claimed gauge transformations and the chosen fermionic/reality prescription. A positive spectral trace alone is not a positive fluctuation Hessian, and a negative term in an asymptotic expansion alone does not prove the exact action is unbounded.

## Stage 4: physical checks, in dependency order

1. **Consistency and kinetic health.** Identify propagating versus gauge/constrained variables; test the physical kinetic form. If fields, gauge structure or fermion representations change, check the relevant anomaly and reality requirements. Be explicit about what is proved in Euclidean signature and what physical continuation remains missing.
2. **Vacuum selection.** Derive stationary points and examine every allowed physical direction relevant to the proposed phase, including colour/charge-breaking and relative-orientation modes. Establish at least a locally stable candidate; distinguish global stability from metastability and finite scans from proofs. State whether the phase preserves the full SM or only its final colour/electromagnetic subgroup.
3. **Light sector and hierarchy.** Identify the actual light Higgs eigenstate, its interactions and any singlet threshold. Check that the mechanism survives removal of heavy modes and explain protection of small masses. Do not count a cancellation between independently adjustable large terms as automatic naturalness.
4. **Realistic parameters and matching.** Only on a healthy vacuum, test a declared parameter point with compatible quark, lepton and neutrino sectors, gauge normalisations, perturbativity and thresholds. Separate experimental inputs, fits, running/tree proxies and predictions. A one-family control is not a realistic full-flavour benchmark.
5. **Quantum stability.** Use the appropriate operator/counterterm basis for the actual field space, finite threshold matching where required, and controlled running. Quantify heavy-field sensitivity and required retuning. Distinguish a Coleman–Weinberg curvature, a pole mass and a gauge-independent physical conclusion.

Stop dependent phenomenology at a failed necessary condition. Continue unaffected audit work or another justified candidate. Record later checks as NOT REACHED instead of suggesting that a failed theory is merely awaiting a mass fit. If only a conditional mechanism succeeds, state the remaining conditions plainly.

## Working rules

Work in `<repo>\workplans\spectral_route_2026-09\`. Put new scripts in `scripts/`, full foreground logs/intermediate data in `results/`, and dated notes at the workplan top level.

Do not edit `canon/`, `gates/`, root `paper/` or the predictions ledger; do not open a numbered gate or promote results. Do not read `_archive/`, `archive/` or `tmp/`. Keep historical evidence. Prepare manuscript corrections as an explicit proposed change list after the audit; do not silently rewrite the existing narrative while results are unsettled.

Before every new scientific computation, freeze assumptions, expected outcomes and explicit PASS/FAIL criteria, separating physical criteria from mathematical checks and informative diagnostics. End the frozen block with:

```text
(Results follow below; nothing above this line was edited after the run.)
```

Do not edit above it after execution. New stages get new frozen blocks. Preserve failed/interrupted runs and source snapshots, explain defects and rerun corrected scripts. State the script and printed evidence for numerical claims. The summary provides the known runtime and command pattern; inspect modules for execution-on-import before reusing them.

Do not claim a derived gauge connection, family count, Higgs-mass prediction, Lorentzian bosonic action, dark matter, cosmology or complete dynamical theory unless you actually establish the relevant claim in the new work. The user's objective authorises investigation and corrections inside the workplan; routine implementation choices do not require another permission request.

## Deliverables

Produce dated notes, backed by scripts and complete outputs:

1. **Independent audit:** an assumption/dependency map and a table of confirmed, corrected, overclaimed and unresolved results. Explain any errors and their consequences with exact references.
2. **Candidate assessment and worked test:** rank the proposed mechanisms, state why the selected one is independently motivated, derive its actual dynamics and report each physical criterion. Preserve rejected candidates and failure reasons.
3. **Plain-language return summary:** what survives, what changed, whether any natural viable mechanism was found, and the next decisive unresolved question. If no candidate works, say so without expanding a bounded failure into a universal impossibility theorem.

Start by reviewing the corrected fluctuation image and the latest twisted-extension derivation, while checking which geometric and physical assumptions they inherit. Then move from the audit to concrete mechanism tests. The aim is a more reliable answer about the construction, not a defence of our previous answer.
