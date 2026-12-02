# Global K3/ALE family selection and admission gate (v94)

**Registration fixed on 2026-08-04 before the first Script-467 certificate
run.**

**Planned certificate:**
scripts/467_global_k3_ale_family_selection.py

## 1. Question

Can the committed vacuum invariants and effective action select the signed
global K3/ALE family needed to promote Script 466's local regulator block into
the physical \(C^2\) family of Gate 465?

Script 467 tests selection before attempting a numerical Ricci-flat solve. A
global solver cannot produce a physical prediction until its marked complex
K3 point, Kahler/hyperkahler direction, signed resolution chamber, family
coordinates and action provenance have been fixed.

The gate distinguishes:

1. a physical family derived as a stationary branch of the committed action;
2. an explicitly declared model family, which is admissible only as new data;
3. the canonical singular fixed-wall operator used by the compression
   theorem;
4. a cutoff-preglued auxiliary regulator; and
5. the local affine-\(E_6\) KN/ADHM family constructed by Script 466.

Only the first can close the present selection problem without adding model
data.

## 2. Existing source boundary

The period/FI dictionary canonically selects

\[
\boldsymbol\zeta=0,
\]

the singular point lying on every root wall. It does not select a nonzero
signed ray. A positive three-plane \(\Sigma\) determines the hyperkahler metric
data up to the retained equivalences, but does not choose a unit Kahler vector
inside its \(S^2\) of complex structures.

The concrete elliptic Weierstrass K3

\[
y^2=x^3+s^4z^4x+z^5(s^7+z^7)
\]

is a valid marked \(U\oplus E_8(-1)\)-polarized existence representative. The
record expressly does not derive it as the vacuum-selected point, and it
contains no numerical Ricci-flat metric.

The cutoff-preglued family and Script 466's homogeneous affine-\(E_6\) family
remain valid regulator/local constructions. Neither is a global physical
family.

Gate 416 removes the FI-ray datum only for its covariant, chamber-independent
rank-one wall-limit observable. It does not select an off-wall smooth metric
family. Script 467 must preserve that scoped result and must not reinterpret
it as a global-family selection theorem.

## 3. Exact \(E_6\) Weyl obstruction

Use the finite \(E_6\) Cartan matrix

\[
A=\begin{pmatrix}
2&-1&0&0&0&0\\
-1&2&-1&0&0&0\\
0&-1&2&-1&0&-1\\
0&0&-1&2&-1&0\\
0&0&0&-1&2&0\\
0&0&-1&0&0&2
\end{pmatrix}.
\]

In the simple-root coordinate basis, the six simple reflections are

\[
S_i=I-e_i A_{i\bullet}.
\]

Script 467 must enumerate the generated group, verify

\[
|W(E_6)|=51840,
\]

and compute its fixed spaces exactly/numerically:

\[
\operatorname{Fix}_{V_{E_6}}W(E_6)=0,
\qquad
\dim\left(\operatorname{Sym}^2V_{E_6}^*\right)^{W(E_6)}=1.
\]

The unique invariant quadratic form is proportional to \(A\). Consequently,
for a differentiable Weyl-invariant scalar \(F(\eta)\),

\[
\nabla F(0)=0,\qquad
D^2F(0)=cA.
\]

The sign of \(c\) is not fixed by symmetry. A negative \(c\) could generate a
spontaneously selected Weyl orbit only after stabilizing higher coefficients
are supplied. The present strict-minimal branch is non-activating, while the
enlarged coefficients remain unmatched.

The fundamental invariant degrees are

\[
(2,5,6,8,9,12),
\]

whose product is \(51840\). The homogeneous invariant dimensions through
degree five must be computed independently as

\[
\dim\mathbb R[V_{E_6}]^{W(E_6)}_d=(0,1,0,1,1),
\qquad d=1,\ldots,5.
\]

In particular there is no degree-one invariant, the quadratic invariant is
the root norm, and the quartic invariant is its square.

The first allowed signed scalar occurs at degree five. Choose a minuscule
fundamental weight \(\lambda\) and its 27-element Weyl orbit
\(\mathcal O_{27}\). Script 467 must construct the exact polynomial

\[
 I_5(\eta)=\sum_{w\in\mathcal O_{27}}(w^TA\eta)^5,
\]

verify that it is nonzero and Weyl invariant, and verify
\(I_5(-\eta)=-I_5(\eta)\). Its coefficient is not supplied by the committed
action. After a Kahler direction is chosen, deriving that coefficient is the
first precise chamber-sign action problem. It does not solve the independent
\(SO(3)\) frame selection.

### Equal-area candidate

Relative to a chosen positive simple-root system, the equal-simple-area
Weyl-vector candidate satisfies

\[
A\rho=\mathbf 1.
\]

It is an interior chamber vector, but every simple reflection moves it:

\[
S_i\rho=\rho-\alpha_i.
\]

Its Weyl orbit must have size \(51840\). Thus it is a clean optional model
datum after a positive chamber has been chosen; it is not a
Weyl-invariant/canonical consequence of the collapsed vacuum.

## 4. Hyperkahler-frame obstruction

Let \(J_1,J_2,J_3\) be the standard infinitesimal generators of the vector
representation of \(SO(3)\). Script 467 must verify

\[
\bigcap_a\ker J_a=0,
\qquad
\dim\{H=H^T:J_a^TH+HJ_a=0\ \forall a\}=1.
\]

The invariant quadratic form is proportional to \(I_3\). Therefore the
oriented positive three-plane alone has no invariant unit vector and cannot
choose one real Kahler form. As with the Weyl sector, an \(SO(3)\)-invariant
action can select an orbit spontaneously only after a complete nonzero
functional has been supplied.

Together,

\[
\operatorname{Fix}\bigl(W(E_6)\times SO(3)\bigr)=0
\]

on the FI triplet. Hence no covariant first derivative at the collapsed point
can be constructed solely from the retained invariant tensors.

## 5. Candidate-admission rules

Script 467 registers the following candidates.

| Candidate | Permitted grade |
|---|---|
| Committed action-selected smooth family | Physical only if a complete differentiable action, nonzero/stationary branch, scheme and error enclosure are supplied |
| Explicit polarized \(C_{\rm pol}\) family | Conditional model datum; not automatically admitted |
| Concrete marked Weierstrass K3 | Algebraic existence representative; not vacuum-selected and no metric arrays |
| Equal-area/Weyl-vector ray | Explicit chamber convention/new datum; not derived |
| Canonical orbifold fixed-wall operator | Derived for fixed-wall compression only; not a smooth physical family |
| Cutoff-preglued Kronheimer--McKay family | Auxiliary global regulator |
| Script-466 affine-\(E_6\) scaling family | Auxiliary local quiver/fiber family |
| Flat, Kummer, \(T^4/\mathbb Z_2\), or \(A_1\) surrogate | Rejected unless separately introduced; not the committed \(E_6\) geometry |

No candidate may be written into family_data/ unless it has already been
admitted by the framework with explicit provenance. Script 467 itself admits
no new model datum.

## 6. Minimal selector contract

A future physical admission must state or derive:

1. a marked base point in the retained ten-complex-dimensional polarized
   period domain, or a theorem removing that dependence;
2. a unit Kahler/hyperkahler-frame direction (an \(S^2\) choice);
3. a signed generic \(E_6\) ray after the frame is fixed (an \(S^5\) direction
   before further constraints), or chamber-independent physical observables;
4. the action/constraint that selects the base point and branch;
5. the off-wall scale/family chart and which directions are physical;
6. determinant orientation, scheme and finite matching; and
7. the two-refinement numerical metric/connection/operator package required
   by Gate 465.

These dimensions are separate lower-bound ledgers and are not to be summed
without a full quotient/constraint census. The marked \(E_6\) root system has
\(51840\) Weyl chambers before quotienting by declared equivalences.

## 7. Serialized selection package

Script 467 writes only under

family_admission_data/sc467_global_k3_ale/.

The seven common-ID artifacts are:

1. manifest.json;
2. e6_weyl_group.npz;
3. e6_invariant_ring.npz;
4. hyperkahler_frame_invariants.npz;
5. candidate_registry.json;
6. minimal_selector_contract.json; and
7. hashes.json.

The manifest must state:

\[
\texttt{physical\_family\_admitted=false},\quad
\texttt{new\_model\_datum\_admitted=false},\quad
\texttt{family\_data\_written=false}.
\]

Every group/invariant artifact must be reproducible and hashed. No empirical
target is allowed.

## 8. Certificate tiers

### S -- source and scope

Audit the collapsed wall, the ten-complex-dimensional unselected period
domain, the concrete-but-unselected Weierstrass example, Gate 416's scoped
ray independence, Gate 465's missing functional and Gate 466's auxiliary
status.

### W -- \(E_6\) Weyl group

1. Verify the Cartan matrix is positive definite with determinant three.
2. Verify the six reflections preserve \(A\), square to identity and generate
   exactly 51840 distinct matrices; also verify the Coxeter braid relations.
3. Verify the vector and dual fixed spaces are zero.
4. Verify the invariant symmetric-bilinear space is one-dimensional and
   generated by \(A\).
5. Hash the exact sorted group representation.

### I -- invariant ring through degree five

1. Compute the invariant dimensions \(0,1,0,1,1\).
2. Verify the degree-two and degree-four generators are the root norm and its
   square.
3. Construct a 27-element minuscule orbit and the exact sparse degree-five
   invariant \(I_5\).
4. Verify its nonzero, Weyl-invariant and sign-odd character.

### R -- candidate ray

Construct \(\rho=A^{-1}\mathbf1\), verify it is chamber-interior, moved by
every generator, and has a 51840-element orbit. Record it only as a rejected
automatic promotion / optional new datum.

### H -- hyperkahler frame

Verify the \(SO(3)\) vector fixed space is zero and its invariant symmetric
bilinear space is generated by \(I_3\).

### A -- admission and artifacts

Build the candidate registry and selector contract, serialize seven
deterministic common-ID artifacts, verify hashes and flags, and prove that
family_data/ is unchanged.

### P -- physical promotion

Audit the eight Gate-465 files and the action/selector provenance. The
presence of a regulator, algebraic K3 equation or existence theorem does not
count as physical admission.

### V -- verdict

State the strongest result without excluding future spontaneous selection by
a genuinely completed action.

## 9. Predeclared exits

1. **Exit 1 -- action-derived physical family admitted.** A complete
   differentiable action selects a branch and the physical package passes.
2. **Exit 2 -- explicit model family admitted conditionally.** A prior
   framework declaration supplies the marked point, frame and ray; all
   predictions inherit that model-conditional label.
3. **Exit 3 -- canonical-selection obstruction.** Fixed spaces and source
   audit prove that current invariant data select only the singular wall;
   candidate and selector ledgers are emitted, but no physical family or new
   datum is admitted.
4. **Exit 4 -- source or group inconsistency.** The committed Cartan,
   chamber, period or prior-gate statements fail to compose.
5. **Exit 5 -- external physical package present but provenance unresolved.**
   Files exist, but action selection/model admission or scheme/branch
   provenance is missing.

Exit 3 is a no-go only for canonical first-order selection from the currently
retained invariant tensors. It is not a no-go to spontaneous symmetry
breaking by a future completed functional. No measured particle, flavour,
Higgs or cosmological datum enters the gate.

## 10. Certified result (Script 467)

**93/93 checks pass. Exit 3 -- canonical-selection obstruction.** The exact
group enumeration gives

\[
 |W(E_6)|=51840,
 \qquad
 \operatorname{Fix}_{V_{E_6}}W(E_6)=0,
 \qquad
 \dim(\operatorname{Sym}^2V_{E_6}^*)^{W(E_6)}=1,
\]

with the invariant bilinear line generated by the Cartan matrix. The
independent character average gives invariant dimensions

\[
 (0,1,0,1,1)
\]

in degrees one through five. The 27-weight minuscule-orbit construction
produces a nonzero, exactly Weyl-invariant, sign-odd degree-five polynomial;
its primitive sparse form has 40 nonzero monomials out of 252. Its coefficient
is not present in the committed effective action.

The equal-simple-area vector in the Cartan ordering used here is

\[
 \rho=(8,15,21,15,8,11),
 \qquad A\rho=\mathbf1,
 \qquad \rho^TA\rho=78.
\]

Its orbit is regular, contains all 51840 Weyl images, and has exactly zero
vector sum. Thus it supplies a clean conditional path

\[
 H_\varepsilon=H_0+\varepsilon\eta_\rho,
 \qquad
 \eta_\rho=-\sum_i\rho_iC_i,
 \qquad
 \eta_\rho\cdot C_j=1,
 \qquad
 \eta_\rho^2=-78,
\]

on the explicit marked algebraic partial-\(E_6\) K3 after an effective chamber
and hyperkahler direction are supplied. This is admissible as a future model
choice, not as a derived vacuum selection.

The separate \(SO(3)\) computation gives zero vector and covector fixed spaces
and a one-dimensional invariant symmetric-bilinear space generated by
\(I_3\). Therefore, for a \(C^2\), \(W(E_6)\times SO(3)\)-invariant functional
built only from the retained wall tensors and with no symmetry-breaking
spurion,

\[
 D\Gamma(0)=0,
 \qquad
 D^2\Gamma(0)=\lambda\,(A_{E_6}\otimes I_3).
\]

Quadratic order can stabilize the wall, destabilize all FI directions
isotropically, or be flat; it cannot choose a signed ray or a unit Kahler
direction. A completed higher-order action can still select an isolated Weyl
orbit, so this is not a global no-go to spontaneous symmetry breaking.

The seven-artifact common-ID package is written under
`family_admission_data/sc467_global_k3_ale/`. It records no empirical targets,
admits no new model datum, leaves `family_data/` byte-for-byte unchanged, and
leaves the Gate-465 physical package at 0/8. The next action target is the
phase-sensitive derivation of an \(SO(3)\)-breaking frame selector together
with the degree-five and stabilizing even coefficients.
