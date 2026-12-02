> # STALE FOUNDATION — SUPERSEDED BY GATE 584 AND `FOUNDATION_CONTRACT_v94.md`

> **Whole-construction review, 7 September 2026:** [PROGRAMME_STATUS_2026-09-07.md](PROGRAMME_STATUS_2026-09-07.md) gives the current kinematics, operators, dynamics and physical-matching status through all subsequent construction passes. It distinguishes the selected common classical graph from older branches; the full quantum theory, total PQ ultraviolet quality and observed coupled vacuum remain unproved. The working monolith includes this synthesis.

> **Construction corrections, 7 September 2026:**
> [CONSTRUCTION_CORRECTIONS_2026-09-07.md](CONSTRUCTION_CORRECTIONS_2026-09-07.md)
> is the normative supplement for metric normalization, fibre/gauge actions,
> strong CP, spectral moments and cutoff admissibility, scalar protection and
> finite gravitational matching. Contrary historical closure statements below
> are superseded. This correction does not open a new numbered gate.

> The downstream gate history remains useful, but the foundation, physical
> extension, and generation-rank claims below must be read through the 2026-08-14
> contract until this whole document is regenerated.

# The full logical chain

**v94, 2026-08-09.** The complete derivation chain of
`sm_from_lorentzian_metrics_standalone_clean.tex` (446 pp), with the status of
every link. Current as of gates 522–528 (rows 545/546/548 refreshed in place;
**anomaly-sector addendum, gates 557–565, at the end**); supersedes any
earlier chain summary.

The Gates 597--605, 690--738 and 740--761 addenda are current: they sharpen the restricted
Lorentzian density, formal $a_4F^2$, BV/BRST, finite-KO-6, lambda/HDA,
benchmark-package, wall-kernel and restricted flat/off-flat functional boundaries without
reviving the historical foundation claims elsewhere in this document.

Legacy status keys: **[U]** formerly meant unconditional within the committed core · **[D]** derived
from stated inputs · **[BL]** branch-local (proved inside the
determinant-active APS/Feynman class) · **[I]** declared input · **[O]**
load-bearing and unfilled · **[REF]** refuted by measurement.

---

## The spine

```
  FOUNDATION CONTRACT
        │
  L1    ├─ Lorentz orbit Y¹⁴ → X⁴; tangent = Sym²(T*X)              [DEF]
        ├─ homogeneous DeWitt family G_{λ,q} (Schur)                [THM]
        ├─ GR/trace-reversal selector λ = −1/2                       [AX]
        ├─ signature (6,4); maximal-compact algebra type PS          [THM|AX]
        └─ half-spin 16 has one-generation algebraic slots           [THM|AX]
        │
  L2    ├─ reach no-go: the connection is NOT metric-generated      [D, negative]
  L3    ├─ compact reduction, global group, A, matter propagation    [AX-PHYS]
        ├─ operator, polarization/domain and analytic action         [AX-SA]
        │
  L4    ├─ finite action ⟹ ADE creases (Kronheimer/McKay)           [BL]
        ├─ internal scan ⟹ unique survivor E₈ with cap E₆           [D, colour-free]
        └─ link S³/T*, deck T*/Q₈ = Z₃                              [D]
        │
  L5    ├─ Z₃ Wilson  ⟹ SU(3)×SU(2)_L×U(1)_{B−L}×U(1)_{T3R}         [D]
        ├─ ⟨ν_R⟩      ⟹ SU(3)×SU(2)_L×U(1)_Y                        [D]
        └─ ⟨metric⟩   ⟹ SU(3)×U(1)_EM                               [D]
        │
  L6    ├─ weak forms: rank not fixed; primitive cover module ⟹ 3   [COND]
  L7    └─ determinant ⟹ Λ_det ⟹ every high scale                   [BL]
```

---

## Layer 0 — the reset foundation

The authoritative list is now in `FOUNDATION_CONTRACT_v94.md`.  It distinguishes
the metric-bundle definition; the explicit GR/trace-reversal selector; the
kinematic signature/algebra/representation theorems; the selected compact
reduction, global group, bundle, independent connection and propagating matter
extension `AX-PHYS`; and the operator/domain/action prescription `AX-SA`. Gate 597 adds one
strictly scoped analytic result: a scalar on-diagonal Lorentzian density on an
imposed background subclass. Gate 599 fixes the formal Wick/local $a_4F^2$
arithmetic but not its canonical direct Lorentzian extraction. Gate 600 retains
local causal/Hadamard BRST structure and a conditional paired-doublet lemma,
not a common Gaussian supertrace or gauge-fixing-independence theorem.
Gate 596 adds only a constrained carrier reuse: the induced vertical-frame
bundle can replace an independently declared principal-bundle carrier, while
all physical reduction, global/line, connection, field, operator and action
data remain inputs.

Gate 603 proves that the $(6,4)$ signature fixes only the ray
`lambda < -1/4`, not the exact point `-1/2`, and that neither a zero-order nor a
universal finite-jet Lorentz-natural observer/foliation comes from the metric.
With an observer, ADM phase space and Lorentzian HDA/HKT package declared, the
exact `-1/2` match is conditional: `AX-LAMBDA` may be replaced by the richer
`AX-HDA-BRIDGE`, but no foundational input is deleted. Gate 604 then declares
one consistent ultrastatic physical/wall benchmark. It instantiates
`AX-PHYS` and `AX-SA`; it does not derive either. Gate 605 leaves the selected
outward-APS wall branch at virtual index only, while the exact rigid-root
transmission theorem concerns a different cap-dependent operator.

Gate 690 completes one deliberately narrower analytic construction on the two
flat Gate-604 sectors over $\mathbb R\times S^3/T^*$.  At fixed $\xi=1$ it
gives a closed joint-spectral Weyl evolution, an exactly $B$-reduced quadratic
BV Gaussian, nonzero longitudinal/ghost cancellation with stabilizer zero
modes retained, and a finite Wilson-versus-trivial parity-even functional per
unit time.  It proves the Euclidean-cylinder/static-Feynman equality for that
functional.  The physical bundle, observer, connection and action remain the
declared Gate-604 data.

Gate 691 completes the corresponding compact first-order phase audit.  On
$S^1_{\beta,\mathrm{AP}}\times S^3/T^*$ the endpoint chiral operator is
invertible and the declared iterated static/Hurwitz relative determinant is
real-positive.  The principal-cut mode determinant
$1+e^{-\beta\lambda}$ differs from the paired square root
$2\cosh(\beta\lambda/2)$, but the factor cancels in the full flat-relative
product because $\eta_{\chi_q}(-1)=0$ exactly.  The full first-order symbol has
no Agmon ray, so the constructed object is the declared ordered
static/Hurwitz ratio, not a standard four-dimensional Seeley determinant.
Its relative phase is $+1$, and
$-\beta^{-1}\log|\operatorname{Det}^{\rm rel}_{\mathrm{iter,AP}}|$ is the
Gate-690 fermionic cylinder Gaussian density whose $\beta\to\infty$ limit is
the final fermion-square functional.  The independent closed-spatial eta computation
gives $\Delta\eta=-44/3$, no kernels and
$\exp(2\pi i\Delta\bar\eta)=\omega^2$.  The latter is a three-dimensional
rho/eta invariant, not the phase of the declared iterated thermal ratio.  A
vacuum determinant-line comparison needs five-dimensional Dai--Freed transport
and a declared reference/counterterm normalization; neither is supplied by the
endpoint eta number.

Gate 692 constructs that compact five-dimensional transport.  A
collar-constant affine path on Gate 604's common $P_\Delta$ defines
$Y_\gamma=[0,1]\times S^1_{\beta,\mathrm{AP}}\times S^3/T^*$ with the exact
Dai--Freed graph boundary domain.  The domain-preserving symmetry
$\mathcal J=c(d\tau)\mathcal R_\tau$ makes the five-dimensional eta vanish and
pairs kernel sectors $n\leftrightarrow-n-1$, so the kernel dimension is even
and the adiabatic tau map is $+1$.  The result is path/filling independent on
the declared component because $I_6(\mathbf{16})=0$ and the individual-$16$
faithful-quotient anomaly character is trivial.  Turning the unitary line map
into a scalar uses the explicit new normalization $\mathfrak N_0$ (independent
positive Quillen endpoint rays, zero continuous phase counterterms, inherited
$p=0$, and trivial Spin-bordism invertible character).  That choice is input,
not metric-derived.  The spatial $\omega^2$ remains separate, and no
noncompact Fock line or inter-$\beta$ line-map limit is constructed.

Gate 693 extends the same reduced calculus to the explicit Wilson-dressed
homogeneous connection $A_\sharp=A_W+\Theta_L/2$.  This is a smooth nonflat
Yang--Mills solution on the common Gate-604 bundle.  Against $A_W$, its compact
relative heat functional has $\Delta a_0=\Delta a_2=0$, and the complete
vector/complex-ghost/one-Weyl combination gives
$\Delta a_4^{\rm BV}=3\beta/(64R)$, exactly matching the local $a_4F^2$
coefficient.  The Gate-692 reflection and graph-domain proof does not use
flatness, so the fermionic Dai--Freed transport remains $+1$ and anomaly
cancellation makes it gauge/path consistent in $\mathfrak N_0$.  The affine
transport path is off shell in its interior: Yang--Mills action is constant
along any genuine critical-moduli path, so a flat solution cannot be joined to
this positive-action one by an all-on-shell family.  Moreover $A_\sharp$ is a
sphaleron with a bosonic mode $-2/R^2$; its unshifted determinant needs a
separate contour/Morse phase.

Gate 694 supplies that contour and the complete quotient-projected reduced
determinant.  The sphaleron has exactly one physical spatial negative mode; in
the Morse-one window $\beta<\sqrt2\pi R$, its outgoing half-thimble is
$[4i\sin(\beta/\sqrt2R)]^{-1}$.  The Lorentzian roll-off and descended
self-dual path are explicit, with $Q=1/24$ and
$S_I=\pi^2/(3g_L^2)$, but one-$\mathbf{16}$ spectral flow has magnitude
one, so a massless vacuum instanton amplitude vanishes without a fermion
insertion.  A matched-$B$ compact on-shell theorem makes the one-loop
functional and integrated $a_4$ coefficient independent of every $\xi>0$
once the same stabilizer-volume and negative-mode contour data are transported.
It is not the missing general Lorentzian nonminimal calculus.  Most
decisively, stability rigidity on round $S^3/T^*$ forces every stable
pure-Yang--Mills critical connection to be flat; scalar and Einstein-static
extensions tested here do not stabilize or dynamically select the sphaleron.

Gate 695 replaces the remaining compact retained-\(B\) placeholder by an
explicit coupled operator.  On the same on-shell thermal pair, Hodge
reduction gives the mixed domain
\[
(H^2\cap\ker d_A^*)\oplus U_AH^1_\perp\oplus H^1_\perp .
\]
The longitudinal--\(B\) block is a bounded perturbation of
\(\mu_BP_0^{1/2}\oplus-\mu_BP_0^{1/2}\), hence is self-adjoint with compact
resolvent.  On the full sheared auxiliary cycle, pairing each longitudinal,
\(B\), and ghost mode before analytic continuation makes the BV pushforward
independent of \(\xi\) and \(\mu_B\), equal to Gate 694's Schur result, and
leaves \(\Delta a_4^{\rm BV}=3\beta/(64R)\) unchanged.  The ordinary absolute
mixed zeta differs by a local anomaly; it is nonzero endpointwise and cancels
relatively because the scalar \(a_0,a_2\) data agree.  This is a conditional
fixed-stratum theorem.  Since \(h_W=13\) and \(h_\sharp=10\), naïve \(B_0\)
integration leaves \(\xi^{3/2}\); the exact cancellation uses a declared
complete residual normalization and does not derive an absolute orbit-volume
ratio or cross-stratum Berezinian.

Gate 696 adjudicates the natural real-time nonminimal continuation.  For each
finite \(\xi>0\), the on-shell equation has a closed fixed-\(\xi\) maximal
Fourier realization and exact advanced/retarded Green maps.  For
\(\xi\ne1\), its symbol on the light cone is a nonzero nilpotent Jordan block;
the inverse grows with the unbounded spatial eigenvalue on positive-measure
frequency neighborhoods.  Consequently the natural observer-positive
maximal operator, and its retained-\(B\) real-time multiplier, have empty
resolvent.  This proves a causal theorem and a spectral no-go on the declared
carrier.  The derived Feynman stencil remains conditional and below operator
level, so no common complex-power supertrace or absolute trace is added.

## Layer 1 — local bundle geometry and physical boundary

| step | content |
|---|---|
| L1.1 | `Y_p` is the Lorentz-signature orbit; `T_qY_p ≅ Sym²(T*_pX)` |
| L1.2 | Schur's lemma: exactly a **one-parameter** family of fibre metrics, the DeWitt family `G_λ` |
| L1.3 | Signature **(6,4)** holds on the whole ray `λ < −1/4`; explicit GR/trace-reversal input selects the exact point `λ = −1/2`. Gate 603 finds no metric-natural observer/HDA bridge, so no input is deleted. |
| L1.4 | Lorentzian chamber forced (sc.518): the soldering form `e` is primitive, `g = e*η` derived |
| L1.5 | `SO_0(6,4)` has maximal-compact type `SO(6)×SO(4)`. In the Clifford double cover the embedded maximal compact is `K_Delta=(Spin(6)×Spin(4))/<(-1,-1)>`; the product is the maximal compact of the universal cover. A physical global compact reduction and global form remain inputs. |
| L1.6 | Half-spin `Δ⁺ = 16 → (4,2,1) ⊕ (4̄,1,2)` gives algebraic slots, not field existence or multiplicity |
| L1.7 | Force localisation: `R⁶₊` carries colour, `R⁴₋` carries weak isospin as temporal–spatial mixing |
| L1.8 | Hypercharge `Y = (B−L)/2 + T₃R` — derived, machine-checked in Lean |

The signature, compact type and branching are kinematic theorems after the
selector.  A physical gauge theory and propagating generation require the
separate extension axioms.

## Layer 2 — the reach no-go **[D, negative]**

The base metric does **not** generate the Pati–Salam connection. Reach into the
39-dimensional complement is stratified by derivative order: order 3 touches
`so(4)` (chirality); order 4 first touches `su(4)` (colour), and only through
an abelian subalgebra. **Chirality precedes colour.** The Einstein equation
acts as a pivot.

The connection is therefore independent relative-vacuum EFT data. Closed
negative on **five premise-disjoint routes** (sc.506–518): composite,
naturality, Weinstein–Wilson, second-16, isometry/frame-bundle, and
emergent-from-matter — all hitting the same wall, 21 vs 10/6/5/74/0. The last
fails at the field's *existence*: a parton redundancy fixes `χ`, so the
`k`-current stays an observable in every rewriting.

**Gate 538 — this is now a general theorem, not a fact about this
construction.** A `G`-connection built locally and `Diff`-equivariantly from a
metric on `Xⁿ`, reaching a generic gauge orbit, requires

```
  dim G  ≤  n(n+1)/2 − n  =  n(n−1)/2  =  dim so(n)
```

so **the Levi-Civita connection saturates the bound in every dimension** — it
is not merely an example of a natural connection, it is the largest one any
metric admits. At `n = 4` the bound is `6`: `k_PS` (21) **and the Standard
Model algebra (12)** are both excluded, while `so(1,3)` sits exactly at it.
Kaluza–Klein is consistent (its fields are natural in the *total* metric;
extra dimensions buy `d(d+7)/2` of budget). The prior art — the natural
category (Epstein, Stredder, Kolář–Michor–Slovák) and the gauge-natural
category (Eck, Fatibene–Francaviglia) — *assumes* the principal bundle this
theorem bounds. The arithmetic is machine-checked in
`MetricOrigin/NaturalityBound.lean`; the geometric reduction is not, and
carries an explicit `sorry`.

**Gate 539 — and the layer is no longer a pure negative.** Given the
connection as **one declared field** (84 components on `X⁴`, the same price as
sc.519's non-natural-`V`), the spectral action derives its dynamics: the
kinetic term exists, sits at `a₄` via Gilkey's `30 tr(Ω²)`, has the
Yang–Mills/screening sign by two independent routes, and has the computed
coefficient `−(4π)^{−d/2}(1/3) F·F` per the **16**, uniform over all 21
directions. **Disclaimed:** the uniformity *is* row 11's `g₄ = g_L = g_R`,
refuted at ~460σ — so no unification consequence may be claimed from it.

  > *30 Nov 2026 (record annotation; whole-construction review, `spectral_route_2026-09/notes/construction_review_2026-11-30/REVIEW_L4_history.txt`): stale. Phase II found Gate 446's "no scale" used b_L − b_4 = 2/3 (that is b_R − b_L) instead of 22/3, and the ~460σ figure "not a defensible global statistical significance" (`audits/SPECTRAL_GAUGE_REASSESSMENT_2026-09-10.md` l.5, l.55, l.64–93). The N_g = 12 version stays retired; the uniformity g₄ = g_L = g_R at a finite scale is not refuted and is the setting of Test A. This file is historical; the line is annotated, not rewritten.*

So: the geometry fixes a kinematic maximal-compact algebra type and branching;
after the physical group, bundle and connection are declared, the local
Wick/elliptic calculation fixes conditional dynamics. What it provably cannot
do is generate the connection.

## Layer 2A -- restricted Lorentzian spectral density **[COND/OPEN]**

Gates 597--600 separate four levels:

1. **Published scalar theorem [COND].** On the imposed subclass
   `B_DW subset B_adm`--four-dimensional globally hyperbolic non-trapping
   Lorentzian scattering spaces, or complete ultrastatic spacetimes--the
   scalar wave/Klein--Gordon operator has the required `i epsilon` complex
   powers and a meromorphic **on-diagonal local trace density**. The cutoff
   theorem uses a restricted Schwartz class with Fourier support in the
   positive half-line.
2. **Restricted Dirac-square bridge [PREPRINT].** A generic finite-rank
   scalar-principal-symbol extension is not proved. The 2024
   Dang--Vasy--Wrochna preprint directly treats one Dirac-square operator on a
   narrower small, decaying, non-trapping scattering class; it does not cover
   the first-order Dirac operator or generic admissible backgrounds. Its proved
   coefficient is `a2/u1`.
3. **Formal Yang--Mills coefficient [COND].** Gate 599 exactly reproduces the
   full-spacetime-Dirac Wick/local coefficient
   `-(24 pi^2)^-1 tr_V F^2` and the three Pati--Salam indices `(2,2,2)`.
   This is not a canonical direct Lorentzian `h0` coefficient: `u2` is regular,
   the target remains inside `O(h0)`, contour projectors can contribute at constant
   order, and the regulator phase and cutoff-moment match remain prescribed.
4. **BV/global bridge [OPEN with a conditional side lemma].** Gate 600 retains
   a linear causal/Hadamard BRST complex and the implication that an exact-`Q`,
   `xi=1` acyclic doublet cancels locally when domains, contours, homotopy,
   resolvents and resonance projectors are paired. The actual standard blocks
   do not supply those common analytic data: `xi != 1` is nonminimal, `B` is
   mixed order, Gaussian weights differ from BRST parity, and eta remains
   separate. No common BV/BRST supertrace, gauge-fixing-independence theorem,
   global trace on noncompact `X`, or functional calculus on `Y` follows.
5. **Explicit flat-relative benchmark [COND, `S9-BVREL`].** Gate 690 realizes the reduced
   `xi=1` parity-even Gaussian on the Gate-604 Wilson/trivial flat pair.  The
   exact `B` Schur factor cancels relatively; all nonzero longitudinal modes
   cancel the complex ghost; the stabilizer residue is retained as
   `Delta Theta(infinity)=+4`; and the free-quotient image formula makes the
   relative heat functional UV finite.  The Euclidean-cylinder and static
   Feynman definitions agree modewise and yield a density per unit time.
6. **Thermal phase and eta firewall [COND, `S10-ETAPHASE`].** Gate 691
   distinguishes the positive principal-cut factor `1+exp(-beta lambda)` from
   the paired square root `2 cosh(beta lambda/2)` and proves their extra linear
   factor cancels relatively through the exact identity
   `eta_chi_q(-1)=0`.  Because the first-order symbol has no Agmon ray, this is
   an ordered static/Hurwitz determinant rather than a standard four-dimensional
   Seeley determinant.  It has phase `+1`; exactly
   `-beta^-1 log|Det_iter,AP^rel|` is Gate 690's finite
   cylinder fermionic density, with its vacuum functional recovered as
   `beta -> infinity`.  It separately computes
   the exact closed-spatial root `exp(2 pi i Delta bar-eta)=omega^2`.  The two
   statements live in different determinant-line problems: transporting the
   four-dimensional chiral line requires a five-dimensional interpolation or
   mapping torus, not the endpoint three-dimensional eta invariant.
7. **Five-dimensional static transport [COND, `S11-DFTRANSPORT`].** Gate 692
   performs that interpolation on the common Gate-604 bundle.  The precise
   Dai--Freed graph domain is preserved by thermal reflection times Clifford
   multiplication; hence `eta_5=0`, the AP kernel has even parity, and the
   adiabatic line map is `+1`.  Local/global anomaly cancellation makes the map
   path/filling independent on the declared component.  Its scalar value uses
   the chosen `N0` positive-Quillen/counterterm normalization.  The map is
   unitary and does not reproduce the Gate-690 modulus, which remains the
   separate Gate-691 factor.
8. **Explicit off-flat endpoint [COND, `S12-OFFA4DF`].** Gate 693 constructs
   $A_\sharp=A_W+\Theta_L/2$, a smooth nonflat on-shell Yang--Mills connection
   on the same bundle.  The reduced fixed-`xi=1` compact relative heat
   functional has `Delta a0=Delta a2=0` and
   `Delta a4_BV=3 beta/(64R)`, agreeing exactly with the complete local
   vector/ghost/Weyl coefficient (`b0=6`).  Flatness is unnecessary for the
   fermionic Dai--Freed pairing, hence its normalized transport is again `+1`
   and anomaly cancellation supplies gauge/path consistency.  The connecting
   interpolation is deliberately off shell, and the endpoint's bosonic mode
   `-2/R2` leaves its Morse phase separate.
9. **Sphaleron determinant, dynamics and stability [COND, `S13-SPHDYN`].**
   Gate 694 proves the quotient spatial Morse index is one, fixes the outgoing
   thimble, and expresses the stable vector/ghost/AP-Weyl determinant through
   exact \(T^*\)-character multiplicities.  It constructs the homogeneous
   real-time and self-dual paths, finds \(Q=1/24\), and proves the one-\(16\)
   instanton has one chiral zero mode.  Compact on-shell matched-\(B\)
   determinants and their integrated \(a_4\) term are \(\xi\)-independent for
   all \(\xi>0\) under the declared matched-\(B\), stratified-stabilizer and
   transported-contour hypotheses.  A global stability theorem then excludes every stable
   nonflat pure-Yang--Mills endpoint on the round quotient; the tested
    scalar/gravity completions add no dynamical selection.
10. **Retained-\(B\) mixed Berezinian [COND, `S14-BVMIX`].** Gate 695
    constructs the compact on-shell mixed \(H^2/H^1\) gauge--\(B\) operator,
    proves self-adjointness and compact resolvent, and defines the common-mode
    paired BV pushforward.  It is independent of every \(\xi>0\) and of the
    auxiliary \(B\)-scale, matches the Schur functional and preserves the
    local \(a_4F^2\) coefficient and Dai--Freed phase.  The result is
    conditional on a declared stratum-wise residual convention: the
     \(13\to10\) stabilizer jump prevents a canonical absolute cross-stratum
     Berezinian or orbit-volume ratio.
11. **Nonminimal Lorentzian null-Jordan theorem [COND, `S15-XILOR`].** Gate
    696 constructs the fixed-\(\xi\) maximal real-time operator and exact
    causal Green family on both declared on-shell endpoints.  For every
    \(\xi\ne1\), a reducing temporal/longitudinal sector has a nilpotent
    characteristic Jordan block and unbounded null-frequency inverse, forcing
    empty resolvent for the full natural \(L^2\) operator.  The
    retained-\(B\) multiplier has the same obstruction.  Only causal propagation and
    conditional distributional/per-time data survive; no operator complex
     powers are obtained.
12. **Local-causal chiral Yang--Mills QME [COND, `S16-LCQME`].** Gate 697
    proves that the fixed-metric, dimension-at-most-four Pati--Salam
    Yang--Mills--matter theory in one background Lorenz gauge admits a locally
    covariant anomaly-free renormalization scheme to all formal orders on a
    generic regular on-shell gauge stratum, with zero matter itself on shell.
    The full free current vanishes after combining the semisimple gauge--ghost--
    auxiliary theorem with the exact chiral representation traces.  The
    interacting differential is nilpotent and the local physical algebra is
    `H^0(q)`.  Gate 699 below promotes the same locally covariant scheme at the
    exact reducible endpoints.  Their cross-stratum measure, dynamical
    gravity/higher EFT and an all-`xi` construction remain outside this theorem.
13. **Reducible-endpoint audit [historical Gate-698 conditional].** Gate 698 proves
    that the compact-support stabilizer kernel vanishes at both benchmark
    endpoints, repeats the zero one-loop current test, and constructs a
    regular exterior Yang--Mills completion with the same endpoint germ by a
    disjoint Cauchy perturbation.  The all-orders naturality transfer remained
    conditional at that gate because the full-category meaning of the
    Gate-697 finite renormalization had not yet been adjudicated.  Gate 699
    closes that precise issue; the stronger cross-stratum residual measure
    remains open.
14. **Exact-endpoint local QME [COND, `S17-ENDQME`].** Gate 699 proves that a
    locally covariant renormalization scheme is one natural family on the full
    arbitrary-background category; “generic” qualifies the source theorem's
    proved anomaly-zero locus, not the scheme domain.  Its finite
    renormalization and anomaly are total-diagonal local natural maps.  Gate
    698's generic completions share the exact endpoint germs, so naturality on
    nested diamonds yields anomaly zero at both `A_W` and `A_sharp`.  Hence
    `q_W^2=q_sharp^2=0` and the endpoint physical local algebras are
    `H^0(q_W)` and `H^0(q_sharp)` in the fixed-metric, dimension-at-most-four,
    `xi=1` compact-support theory.  No endpoint-to-endpoint transport or
    residual orbit measure follows.
15. **Stratified residual BV line [COND, `S18-RESLINE`].** Gate 700 identifies
    the missing cross-stratum object exactly.  The stabilizers fit
    `1 -> H_sharp -> H_W -> SO(3)_L -> 1`, so the inverse-stabilizer component
    of `Z_sharp/Z_W` is `Dens(su(2)_L)`.  The complete ghost-containing object
    is instead the graded relative semidensity
    `Ber^(1/2)(V_sharp^res) tensor Ber^(-1/2)(V_W^res)`.  Linear `H^0/H^1`,
    the nonminimal doublet and residual gauge-parameter artifacts cancel,
    but no committed datum performs the nonlinear holonomy/orbit pushforward.
    Haar probability canonically evaluates the compact-group density to one;
    identifying that value with the physical BV measure remains a declaration.
    Hence no scalar endpoint weight or transition rate is yet derived.
16. **Finite homogeneous BV scalar [COND, `S19-HOMBV`].** Gate 701 passes to
    the exact finite action groupoid `[Mat_3(R)/SO(3)_L]` with one common
    action-weighted `L^2` density.  The critical classes are `0`, `SO(3)/2`
    and `SO(3)`; exact normal Hessians give one physical midpoint negative
    mode, three gauge zeros and five positive modes.  Compact coarea and the
    retained-`B` BV calculation agree: the Wick mixed block, its unit-Jacobian
    shear and the ghost factor produce the three-mode FP Jacobian once, and
    all local-slice, `xi`, `mu_B` and auxiliary-Haar-coordinate powers cancel.
    This yields a genuine leading scalar coefficient for the finite spatial
    homogeneous quotient, with Gate 694's outgoing `-i/2` still declared.
    It is not a factorization or evaluation of the full continuum residual
    line, a Gate-695 correction, a full Matsubara determinant, or a rate.
17. **Endpoint quadratic jump factorization [COND, `S20-BVJUMP`].**
    Gate 702 constructs the missing degreewise smoothing projector and splits
    the compact endpoint systems into a common residual `h_sharp` block, a
    finite `q=su(2)_L` jump block and a reducing paired-zeta complement in
    `0<beta<sqrt(2) pi R`.  At the sphaleron the lifted nonzero
    orbit/ghost/retained-`B` factor `(2/R^2)^(3/2)` is cancelled by
    the temporal `a_tau` determinant `(2/R^2)^(-3/2)` in the same
    product-`L^2` normalization.  At the Wilson endpoint both modes remain
    residual.  The physical homogeneous normal determinant/outgoing mode
    remains nontrivial and is already present in Gate 695.  The Polyakov
    kernel still has no derived amplitude measure, so the endpoint result is
    line-valued rather than a scalar correction.
18. **Active Wilson thermal holonomy [COND, `S21-HOLACT`].** Gate 703 retains
    the complete active `SU(2)_L` one-dimensional BV/FP complex and derives
    the class-Haar shape exactly once.  Exact `T*` projectors then give
    positive, uniformly convergent gauge and one-`16` Weyl determinant
    products for every `beta/R>0`.  Probability Haar and the `U=1` reference
    define a finite conditional Wilson active-slice integral.  The adjoint
    factor descends to `SO(3)_L`, but the center-sensitive `16` descends only
    jointly under the faithful `K_Delta` quotient: with the common
    `C4 x T_R` holonomies frozen, it is not a function of the isolated
    `H_W/H_sharp` coordinate.  Integrated Gauss law leaves no continuous
    active `SU(2)_L` holonomy at the sphaleron.  The required next object is
    therefore a joint faithful endpoint holonomy pushforward, not a correction
    of Gate 695 or a transition rate.
19. **Joint faithful compact holonomy [COND, `S22-HOLJNT`].** Gate 704
    reconstructs the full `H_W` and `H_sharp` quotient lattices and normalized
    class-Haar measures, includes the correlated `C4 x T_R` holonomies, and
    uses the corrected sharp eta/kernel data to construct the complete complex
    one-`16` determinant.  The two endpoint vacuum characters agree and the
    Bismut--Freed line is globally trivial in the Gate-692 `N0` scheme.
    Uniform convergence and explicit invariant Fock states prove
    `0<I_W,I_sharp<=1`, hence `C_hol=I_sharp/I_W>0`.  In the declared
    probability-Haar/`N0` convention the compact endpoint ratio is
    `R_joint=R_1 C_hol` in the Morse-one window.  This is a complete compact
    Euclidean scalar in one declared scheme, not a derivation of the continuum
    `L2`/BV-to-Haar measure or of residual-character scheme independence.
20. **Continuum residual measure and character classification
    [NO-GO/CLASS, `S23-RESMEAS`].** Gate 705 proves that probability Haar is
    unique inside each compact Gauss projector and that any compatible compact
    Haar-density scale cancels between stabilizer division and holonomy
    integration.  The missing datum is instead the continuum comparison
    `T_match`: the ghost and dimensionless-holonomy $L^2$ metrics have relative
    `beta^(-3)` density scaling, and no flat infinite-dimensional Lebesgue/Haar
    measure canonically induces the comparison.  Ordinary sharp twists form
    `Z^2`; the jointly extendable characters are the index-two sublattice
    `{(a,b):3a+b even}`.  The Gate-692/704 `N0` point is a consistent declared
    trivialization, but ambient semisimplicity does not classify all
    homogeneous equivariant lines or invertible phases.
21. **Homogeneous Lorentzian sphaleron-rate boundary
    [NO-GO/CLASS, `S24-SPHRATE`].** Gate 706 constructs the exact constrained
    `Mat_3(R)//SO(3)_L` Lorentzian mechanics and the scalar-axis directional
    crossing observables.  The physical local split is one reaction plus five
    shape modes, with three gauge directions removed, and the equilibrium net
    flux is zero.  The five internal oscillators couple first through `h*y^2`;
    their retarded force measure is finite pure point at
    `+/-2 sqrt(10)/R`, with a finite-temperature symmetric zero atom, not an
    absolutely continuous Ohmic component.  The Kramers spatial- and
    energy-diffusion limits are distinct.  No bath, FDT state, metastable
    preparation, recrossing plateau, dissipative determinant, continuum
    normalization or physical rate is derived.
22. **Compact nonhomogeneous force-spectrum boundary
    [NO-GO/CLASS, `S25-SPHTOWER`].** Gate 707 reconstructs the complete stable
    Gauss-reduced nonhomogeneous active-gauge one-loop tower after removing the
    reaction and five-shape system blocks.  Exact differentiated Yang--Mills
    and Clebsch blocks give all reaction-force slopes; the first new mode is
    `(5,-2)` with `Lambda=26`, multiplicity three and `kappa=-10`.  At every
    finite radius the retarded KMS measure is locally finite pure point on
    `+/-2 omega`, while symmetric thermal noise also has a conserved-number
    zero atom.  A formal vague decompactification yields
    `rho_F^+/M_h -> g_L^2 nu^2 coth(beta nu/4)/(12 pi)` and
    `gamma_formal=g_L^2/(6 pi beta)`, but the required linewidth hierarchy is
    incompatible with the Gate-694 metastable barrier.  No selected
    continuum/kinetic limit, external bath, dissipative determinant or rate is
    derived.
23. **Declared HTL/Bodeker compact sphaleron bath [COND/OPEN, `S26-HTLBATH`,
    `sc708-ebe353453e9360aad0c8`].** Gate 708 matches a declared hot weakly coupled
    pure-`SU(2)_L` trivial-hard-holonomy plasma to the compact sphaleron.
    The asymptotic window `2 pi/L << y << 1`, `y=g^2 T R`, keeps the barrier
    `beta B=pi^2/(8y)` high while the leading-log color-randomization rate
    `gamma_1=g^2 T L/(2 pi)` is local on the compact radius.  A declared smooth
    singlet `g^4 T L^q` channel cannot broaden Gate 707's `1/R` line; the
    adjoint `W` is a different representation.  Exact angular moments and the
    constrained pseudoinverse give `sigma_LL=m_D^2/(3 gamma_1)=4 pi T/(9 L)`,
    and the Gauss-horizontal projection gives `Gamma_h=sigma M_h`, FDT noise
    `2 T Gamma_h` and overdamped growth `lambda_B=2/(sigma R^2)`.  A half-open
    split at `mu_R=sqrt(gamma_1/R)` assigns every tower label once, and one
    influence functional owns the static and dissipative outputs.  No exact
    compact faithful matching, one-coordinate closure, matched static
    determinant, recrossing plateau, normalization, selected vacuum or
    physical rate is derived.
24. **Faithful hard-sector census and holonomy saddle [COND, `S27-HARDFAITH`,
    `sc709-104fc0fdfaa7abc5fecc`].** Gate 709 censuses the `K_Delta` adjoint and the
    one Weyl `16` exactly on the Gate-704 torus, proves the weight kernel is
    the faithful lattice `Lambda_W/2pi` (root kernel the index-eight centre),
    derives the hard one-loop thermal-holonomy potential from DLMF 24.8.1 and
    shows its unique minimum is the identity of `K_Delta`, the faithful `16`
    lifting the centre degeneracy of the gauge part.  The exact Hessian is
    block diagonal and scalar: `m_D^2=(5/3) g_4^2 T^2`, `g_L^2 T^2`,
    `g_R^2 T^2`.  The faithful leading-log `SU(2)_L` conductivity is
    `sigma_L=2 pi T/(3 L)` and the compact overdamped growth
    `lambda_B=3 L/(pi T R^2)`, `3/2` times Gate 708's pure values.  The deck
    and Wilson line enter the hard matching through constant-mode selection
    (`13=dim H_W`) and power-law-suppressed image terms.  No influence
    functional, static determinant, counterterms, plateau or rate is derived.
25. **Matched static sphaleron determinant [COND, `S28-STATDET`,
    `sc710-c3b340eab31bcc4ba465`].** Gate 710 reduces the compact sphaleron to its
    zero-Matsubara sector, `Det'(P_T)^(-1/2) Det'(P_0)^(+1/2)
    Det(P_0+m_D^2)^(-1/2)` with the Gate-709 Debye mass, and proves the exact
    mode bookkeeping `-4=-3-1, 0, -1, 0` of the relative zeta values.  The
    relative heat coefficients `-sqrt(pi)/96`, `7 sqrt(pi)/32`, `11 sqrt(pi)/48`
    are the Seeley--DeWitt `a_2` values of the sphaleron energy, so the ratio
    is finite and regulator independent up to `(mu R)^-4`; its finite parts
    are `-1.72319` and `-0.40963` at `mu=1/R`.  The `A_0` sector decouples as
    `-pi/(192 m_D R)` and reproduces Gate 702's cancellation at `m -> 0`.  The
    orbit normalization, prefactor, plateau and rate remain open.
26. **Conditional compact sphaleron rate [COND, `S29-SPHRATECOND`,
    `sc711-d9d29e84a9c747891809`].** Gate 711 verifies the Langer--Goldstone prefactor
    against exact mean-first-passage integrals, shows that the Faddeev--Popov
    density is the coarea orbit volume so the stratum jump enters the
    overdamped rate as the `L^2` orbit volume fixed by the friction metric,
    and assembles `Gamma_cond R = C L g_L^2 y^(-5/2) e^Delta exp(-pi^2/(8y))`,
    `C=pi^(3/2)/sqrt(24)`, `Delta -> 0.65680`, dimensionless and
    `mu`-independent, with Langer's plateau inside the window.  The bath is
    declared; the NLL constant, two-loop matching and a numerical value are
    not supplied.
27. **Programme-derived fermionic plasma term [COND, `S30-FERMPLASMA`,
    `sc712-7ea5fce91464fbe0d941`].** Gate 712 computes the one-loop KMS response of the
    reaction coordinate to the Weyl `16` exactly: pair weight
    `W_l=16l(l+1)/(2l+1)` in the `J=l` block, vanishing eigenspace tadpole,
    below-gap silence `|omega| >= 4 sqrt(2)/R` on the whole path, exact
    KMS/zero-atom structure, and a below-gap reactive constant converging to
    `pi^2 R T^2/36 = M_h m_D,f^2/3`: the fermionic reactive numerator of the
    Bodeker friction is derived from the programme's own state.  The
    dissipative bath is purely collisional (Drude); the sole declared input of
    the Gate-711 rate is now the hard collision rate `gamma_1`.
28. **Programme-derived gauge pair term [COND, `S31-GAUGEPAIR`,
    `sc713-0fbe5f0a63e45d647f5d`].** Gate 713 derives the gauge tower's pair contribution to
    the Drude numerator from Gate 707's registered slopes: the per-mode pair
    stiffening `(omega')^2 coth(beta omega/2)/(2 omega)`, the block-weight
    identity `dA = mult kappa^2/(4 Lambda R^2)` (anchors `9/2`, `75/26`), and
    a tower sum converging to `pi^2 R T^2/36`, equal to the fermionic term, so
    `omega_pl^2|derived = 2 g_L^2 T^2/9`.  The homogeneous shape flow `10+6h`
    and the `sigma=+-2` endpoint identities are exactly linear (zero seagull);
    Gate 707's formal density carries a `2 pi` measure convention; the
    `sigma=0` curvature sum is the single open datum of the plasma total.

29. **Compact leading-log collision fixed point [COND, `S32-GAMMALOG`,
    `sc714-c18a81f013cfd257d08c`].** Gate 714 derives the tower's logarithmic phase space
    (`A(K1,K2)=4R^3 sum d_T/k^3`, exact prefactor and additivity, error
    `<=0.7/(K1 R)`) and shows the self-consistency map on the sourced
    Arnold--Yaffe coefficient has a unique fixed point converging on the
    balanced witness to the declared `gamma_1 = g^2 T L/(2 pi)`
    (`u=N+ln(2 pi)-ln u`, ratios 0.95784 -> 0.99990), inside a self-consistent
    window with `gamma_1 R -> infinity` and `sigma_L -> 2 pi T/(3 L)`.  The
    kernel coefficient stays sourced; the NLL constant and the smeared-tower
    Landau density stay open.
30. **Curvature adjudication of the plasma total [COND, `S33-GAUGECURV`,
    `sc715-33ce1b2fcfbab846acbb`].** Gate 715 reconstructs Gate 707's operator family
    independently, validates it against the full eigenvalue lattice, the
    critical-point intertwining, block preservation and all three slope laws,
    and derives the projected curvatures in closed form: `0` (sigma=+-2),
    `4-16/(n^2-2)^2` (sigma=+-1), `8+4/(n^2-3)` (sigma=0).  The seagull sum is
    three times the pair term, the compact gauge total is `4 g_L^2 T^2/9`
    (twice the flat comparator) and the compact Drude numerator is
    `omega_pl^2 = 5 g_L^2 T^2/9`: neither Gate-713 scenario holds, because the
    reaction coordinate is a non-minimal probe.  The consequences
    (`sigma_L = 10 pi T/(9 L)`, `lambda_B = 9 L/(5 pi T R^2)`, a `3/5` rate
    prefactor factor) are registered, not applied.

31. **Smeared-tower Landau matching layer [COND, `S34-LANDAUFAN`,
    `sc716-04e69ba1d715a3c71c56`].** Gate 716 derives the exact support fan
    `|omega| <= (n+sigma-1)/R` from selection rules (Gate 712's silence as the
    collapsed fan, pair atoms exactly disjoint), proves the three-regime
    Lorentzian smearing theorem placing Gate 714's fixed point in the
    convergent regime, ties the sourced cut's exact KK moment `m_D^2/3` to
    Gate 712's derived fermionic realization, and recovers the Bodeker pole
    `-4ik^3/(pi m_D^2)`.  The angular vertex profile inside the fan is the
    single remaining sourced object of the bath construction.
32. **Derived-bath rate reassembly [COND, `S35-SPHRATED`,
    `sc717-73d9798da0e9cccd645c`].** Gate 717 proves `Gamma proportional to 1/sigma_L`
    exactly in Gate 711's assembly and applies Gate 715's registered
    consequences: `sigma_L = 10 pi T/(9 L)`, `lambda_B = 9 L/(5 pi T R^2)`,
    `Gamma_cond R = C' L g_L^2 y^(-5/2) e^Delta exp(-pi^2/(8y))` with
    `C' = (3/5) C = 0.68198`, powers, `Delta` and mu-cancellation unchanged,
    window preserved.  Predictions-row 23's supersession clause has fired;
    the reinstated row carries the reduced conditionality (sourced AY
    coefficient, sourced mixed profiles, leading-log accuracy, non-physical
    benchmark parameters).

33. **Exact vertex profile on the stretched towers [COND, `S36-VERTEXFAN`,
    `sc718-d64d6b2b2d2a98b64d99`].** Gate 718 derives the minimal-channel vertex weights on
    the `sigma=+-2` towers from exact Clebsch--Gordan data:
    `P(omega) = 1 - omega^2/(k^2 - sigma n)`, Landau's profile with the
    light cone shifted by Gate 707's slope and vanishing at Gate 713's flat
    endpoint eigenvalue, with exact supports `(n-3)/2` and `(n-1)/2` inside
    the light cone -- the `sigma=-2` support correcting `S34-LANDAUFAN`'s
    flat-point statement by one atom.  The flat profile follows as
    `n -> infinity`; the Gauss-mixed `sigma=0,+-1` profiles are the
    registered successor.

34. **Mixed-tower branch cones [COND, `S37-MIXEDFAN`,
    `sc719-e9811a500e559a48dde3`].** Gate 719 feeds Gate 715's transverse
    eigenvectors into Gate 718's vertex with full path interference:
    every transverse branch is a pure shifted cone; the `sigma=0`
    branches obey `omega_pm^2 = (n^2-1)/(1 -+ t_n)` with harmonic mean
    exactly `n^2-1`, so their equal-split sum is
    `1 - omega^2/((n-1)(n+1))`, the geometric bridge of Gate 718's
    stretched zeros; supports are exact and the flat shape follows as
    `n -> infinity`.  With Gate 718 the angular profile of every
    transverse family is derived at leading order: the bath's sourced
    content reduces to the collision coefficient per unit log alone.

35. **Deck-exact loop [COND, `S38-DECKEXACT`,
    `sc720-a9ca26c96063d2fdcd66`].** Gate 720 factorizes the quotient
    loop into a left `T*` character factor times the cover right-side
    sum: the whole deck dependence is one character ratio, bounded by
    `60/((2l+1)(2l-2s_v+1))` pointwise, falling as `1/l^2` on the `4x`
    lattice and decreasing thermally toward Gate 709's `(TR)^-2` scale;
    surviving soft labels are exactly the trivial isotypics.  Gates
    718--719's cover-level profiles are deck-exact at leading order
    with exact bounds.

36. **NLL band structure [COND, `S39-NLLBAND`,
    `sc721-783f6d993f461e467fa3`].** Gate 721: the collision fixed point
    exists and is unique for every `|c_1| <= 5` on the balanced
    witness, and the whole NLL dependence of the reassembled rate is
    the single factor `u_c/u_0 = 1 + c_1/L + O(c_1^2/L^2)`; the window
    survives uniformly.  `c_1`'s value stays sourced to Arnold--Yaffe
    through Gate 708's pin; its compact correction is open.

37. **Gaussian bath synthesis [COND, `S40-BATHSYNTH`,
    `sc722-a77e25cc4a973d576b2f`].** Gate 722: one Drude kernel
    `sigma(omega) = omega_pl^2/(gamma_1 - i omega)`, fully specified by
    the two derived numbers and the temperature, is causal, passive,
    obeys the classical FDT, saturates its sum rule at exactly the
    derived plasma weight, and reproduces every derived bath output of
    Gates 708--721: the bath programme closes at Gaussian order, with
    the flat Arnold--Yaffe coefficient per unit log and `c_1`'s band as
    its only sourced content.  Non-Gaussian corrections, the compact
    `c_1` correction and the cosmological embedding stay open.

38. **Sphaleron--baryon bridge [COND, `S41-SPHBRIDGE`,
    `sc724-8cb850a80d0c1bab1fea`].** Gate 724: the exact
    chemical-potential solve on the derived content gives
    `B/(B-L) = 28/79`; `B-L` is exactly anomaly-free and `B+L`
    anomalous with coefficient `2 N_f`; a full 24-fold deck orbit of
    the benchmark's `Delta CS = 1/24` transitions carries integer
    `Delta CS = 1`, `Delta B = 3`, `Delta(B-L) = 0`; with the sourced
    lattice rate and freeze-out, sphalerons are in equilibrium from
    the committed reheating window down to `T_* = 131.7` GeV.  The
    composed normalization is `eta_B/(eps kappa) = 0.01460`.

39. **Exact mixed cones [COND, `S42-CONEEXACT`,
    `sc723-251ff054eee3c71103a5`].** Gate 723: every flat-limit mixed branch
    is an exact cone; the eleven `sigma=+-1` zeros are exactly
    rational and obey `omega_0^2 = n^2+1+(n^2+-7n+2)/(n^2-+3n-2)`
    with both out-of-sample predictions confirmed live; the
    `sigma=0` zeros are bracketed with their `n`-law open.  Gate
    719's provisional constants are superseded (erratum recorded);
    its structural theorems survive.

40. **The eta_B squeeze [COND, `S43-ETABARYON`,
    `sc725-a72624eb32f7a47107b1`].** Gate 725: the committed 2+1
    texture carries exactly zero leading-order CP asymmetry in both
    heavy channels, and with the committed reheating window the
    hierarchical `M_ee` channel reaches at most 0.54 x the observed
    `eta_B` -- the monolith's "within a factor ~1" claim fails as
    stated; viability survives only on the registered corner, and
    otherwise the observed asymmetry requires the underived resonant
    pseudo-Dirac channel or non-thermal production.  The required-CP
    map is frozen; the sphaleron side of the chain is exact.

41. **The resonant window and the reheating floor [COND, `S44-ETAFLOOR`,
    `sc726-34c9e74c6ea0aa35b2c9`].** Gate 726 corrects `S43-ETABARYON`'s premise
    (its narrow reheating window was the output of the synthesis script
    486 closed negative) and derives, over the surviving committed
    `T_rh ~ 1e9-1e11 GeV` window: the hierarchical floor curve
    (viable iff `M_ee >= 4.6e9 GeV` and `T_rh >= 4.2e9 GeV`); the
    CP-triviality theorem (heavy-sector Z3 breaking alone carries no
    physical phase: leptogenesis requires Dirac-sector Z3 breaking);
    and the Dirac-side resonant ceiling calibrated to the committed
    solar lifting, which reaches the observed `eta_B` with two orders
    of margin and floor `T_rh ~ M/10`.  The baryon chain is viable
    inside the committed constraints; the breaking phases, `b/c` and
    the deck-sector origin of the breaking remain open.

42. **The committed Z3-breaking origins [COND, `S45-Z3ORIGIN`,
    `sc727-4a7ca58605c8b3efdf3d`].** Gate 727 sizes the monolith's two committed
    breaking origins (radiative at `(alpha_PS/4pi) ln(M_GUT/M_R)`,
    instanton at `e^-S_frac ~ 1e-4`), proves the two-spurion
    one-phase theorem (the committed radiative mechanism is
    CP-capable) and the resonance-CP exclusion (the tuned direction
    is exactly CP-conserving: the ceiling is intrinsic), and derives
    the lifting-constrained committed ceiling, linear in the pair
    mass.  The observed `eta_B` is reachable by the committed
    content iff the solar lifting is Dirac-dominated (correcting the
    monolith's Majorana-only attribution), the pair mass exceeds
    about `2e10 GeV`, and the phase is O(1); Majorana-dominated
    lifting, the hierarchical channel and the instanton channel are
    dead or subdominant.  The microscopic radiative Dirac-image
    coefficient is the named successor.

43. **The light-sector discriminant [COND, `S46-NUDISCRIM`,
    `sc728-206bf2d572446de22245`].** Gate 728 maps the light-neutrino response to
    the solar lifting shared at every Dirac share `x_D` (exact
    degenerate-safe Takagi; cap law `d_cap(r) = (delta_sol/2)
    sqrt(r)` reproducing Gate 727's committed cap): every committed
    share is experimentally viable, the share is unmeasurable at
    current precision (discrimination needs 7x in `theta_13` or 11x
    in `theta_23`), the angle response is one-dimensional (the
    committed correlation line `d s2_23 = 22.7 d s2_13`; any
    off-line displacement implies an e-row Dirac image), and the one
    current-data handle is the e-slot of the radiative Dirac image
    (democratic size reaches `3.6 sigma` in `theta_13` at worst
    phases).  `m_bb` and `Sigma` are dead channels; the baryon
    chain's Dirac-dominance requirement is neither testable nor
    excludable in current light-sector data.

44. **The radiative coefficients derived [COND, `S47-DIRACIMAGE`,
    `sc729-bcabb5bc18db9dc7ac61`].** Gate 729 derives every radiatively
    generated forbidden slot from the committed charge algebra and
    mediators in exact group-theory fractions (all four heavy slots
    `(13/4) u M`, shape 1, E-P mixings included; Dirac slots
    `21/16`+`21/16`+`sigma_v 15/8`), proves the derived one-phase
    structure (heavy-sector conserving locus = the Z3 orbit, level
    crossings coincident -- 727's exclusion derived) and the `b = c`
    CP-death (the committed asymmetry is the sole CP-activation
    parameter), answers the successor question (`s_D ~ 0.6`;
    the 0.7 threshold superseded by the E-P channel), closes the
    consistency loop (`rho_heavy` in the committed band), and finds
    scheme-conservative crossings at `2.92e10` and `5.91e10` GeV --
    inside the committed window for both vertex signs: the observed
    `eta_B` is reachable by the committed content with no free share
    left, conditional on the registered structural assumptions and
    the reactor carve-out.  Successor: the deck-mode spectrum and
    overlaps from the cover geometry.

45. **The deck-mode spectrum derived [COND, `S48-DECKSPECTRUM`,
    `sc730-8cd088b6ce01fc2c4e39`].** Gate 730 computes the mediator sector from
    the committed cover geometry, discharging Gate 729's assumptions
    A1 and A2: the deck charge is the abelianisation character of
    `T*/Q_8 = Z_3`; the deck-charged tower is the even sub-tower;
    charged modes come in conjugate pairs, forcing the phase
    locking; the lowest charged level carries exactly one complex
    pair, deriving the single-spurion truncation (first correction
    `0.30`); the level table is spin-independent; and the couplings
    are exactly generation-universal because the family line bundles
    are flat, robustly across the character and triplet branches.
    The mediator is the lightest massive excitation of the tower at
    `M_V = sqrt(24) M_KK`, which bounds the spurion at 6-15% of
    `M_V^2` (so Gate 729's expansion is self-consistent) and, through
    the effective-operator ordering `M_R <= M_V`, caps the pair mass
    from above for the first time: the baryon chain survives only at
    the top of its mass range, requires the orbifold `O(1)`
    coefficient near 5, and now additionally requires `b/c >~ 2` with
    `sigma_v = +1` preferred.  Successor: the direct gauge-tower
    eigenvalue computation on `S^3/T*` and the microscopic origin of
    `|Delta|`.

46. **The exact gauge tower and the Z3 reading [COND,
    `S49-TOWEREXACT`, `sc731-4c21116bb8305f403d7d`].** Gate 731 computes the
    1-form spectrum on the cover exactly (three towers: `n(n+2)`,
    `(n+2)^2`, `n^2`), retiring Gate 730's curvature band (`c = 0`,
    `M_V = sqrt(24) M_KK`), finding the true lightest deck-charged
    state at `4 M_KK` and tightening the asymmetry requirement to
    `b/c >~ 3`, and identifying the deck-charged mediators as the six
    leptoquark components of the broken SU(4) through the exact
    multiplicity `15 m0 + 6 m1`.  Its principal result is the
    perturbative-exactness theorem: every geometric vertex conserves
    the deck-Z3 grading, so no exchange of deck-charged modes can
    generate the forbidden `M_R` entries.  The monolith's
    gauge-invariance justification and its radiative-violation claim
    are therefore incompatible; the committed instanton channel is
    `127x` short of the solar splitting while the radiative channel
    (if allowed) exceeds it by `3.61x`.  The baryon chain is
    conditional on the selection-rule reading of the Z3, which the
    author must declare once.  Successor: the coefficient of the
    instanton-hierarchy suppression for the forbidden entries.

47. **The reading adjudicated, the source missing [COND,
    `S50-READINGADJ`, `sc732-12d111a55be7403f8d26`].** Gate 732 finds the deck-Z3
    reading already assigned by the monolith sector by sector -- flat
    `nu_R` profiles with no per-wavefunction suppression, the
    `epsilon^q` rule for the Dirac entries -- and the pseudo-Dirac
    lifting requires a diagonal `M_R` entry that lives in the sector
    committed to the exact reading.  Gate 731's exactness theorem
    therefore applies: the forbidden `M_R` entries vanish to all
    perturbative orders and the committed radiative estimate has no
    support.  Every surviving channel sits at or below `1e-4`, short
    of `delta_sol` by 127; the instanton rescue needs less than half
    the committed `S_frac`, and the alternative reading moves
    `X_iso` by twelve orders.  The structural results of Gates
    727-731 stand as calibrated statements, but the solar lifting has
    no committed source -- the live open item.

48. **Route 1 closed, the instanton size corrected [COND,
    `S51-SFRACCLOSED`, `sc733-63b6378ff6213e9b5377`].** Gate 733 finds `S_frac`
    derived rather than estimated -- `8 pi^2/(|T*| g^2) = 7.48` at
    the committed determinant-slaved coupling, with the derived
    prefactor reproducing the monolith's own down-type prediction --
    and identifies the `1e-4` used downstream as the value at the
    retired coupling, correcting Gate 732's shortfall from `127x` to
    `22.65x` (band `[8.85, 22.65]`).  Route 1 is closed because every
    knob is pinned: the group order, the derived prefactor `8`
    (verified by the coset census), and the coupling, which cannot
    run since `b_0 = 0`.  The decisive constraint is that the same
    exponential sets `m_b/m_t`: reaching the threshold overshoots the
    observed ratio by `10.2x`.  The residual factor of order twenty
    must come from elsewhere.

49. **The constants audit [COND, `S52-CONSTAUDIT`,
    `sc734-fb323603613feaaad9ff`].** Gate 734 traces every committed constant the
    725-733 arc rides on to its derivation and finds exactly one
    mis-sourced: the isolated light mass, which the monolith's own
    overlap scaling makes `X_iso = m_3 e^-S_frac` rather than an
    independent input.  The value in use corresponds to the `SU(2)_R`
    instanton at the `1/25` normalisation -- the wrong instanton --
    and is `26.7x` too large, a gap the declared `O(1)` freedom
    cannot absorb.  Correction moves the washout favourably and the
    `m_bb` baseline unfavourably; every other constant is sound, with
    a 14.4% inconsistency standing in the coupling normalisation.
    The arc's theorems are unaffected, its numerics from Gate 725
    onward are not.

50. **The corrected re-run [COND, `S53-RERUN`, `sc735-35336850e27e291dc95e`].**
    Gate 735 re-runs the arc at the corrected isolated light mass.
    Every theorem survives -- they are all `X_iso`-independent -- and
    the phenomenology worsens decisively: the production-limited
    regime turns the smaller washout parameter into a 123-fold
    efficiency loss, so the baryon asymmetry is missed by `~205x`
    everywhere instead of `1.85x` at a corner, and Gate 734's
    contrary direction claim is refuted by computation.  Gate 728 is
    resolution-invariant; Gate 729's verdicts hold; Gates 730/731
    tighten to `b/c >~ 3` and drop the vertex-sign preference.  The
    chain now carries two independent unclosed deficits, and the
    `26.7x` correction itself rests on a strict reading of the
    monolith's `O(1)` coefficients -- an author decision.

51. **Deck-resolved local BRST protection and demotion [COND,
    `S54-DECKBRST`, `sc736-38a2e29670d6b281ece9`].** Gate 736 keeps the finite
    deck `Z3` outside the infinitesimal Pati--Salam BRST complex and projects
    ghost-number-zero counterterms onto exact deck charge zero.  The
    continuous gauge-anomaly coefficients vanish, and all four forbidden
    Majorana entries plus all six complementary Dirac slots are absent to
    every perturbative order in a deck-covariant scheme.  But the allowed
    neutral Majorana space has dimension two: `M_taumu` and `M_ee` are
    independent counterterms.  Their equality, every allowed coefficient
    ratio/phase, diagonal family wave-function universality and the `M_R`
    scale are therefore matching data.  The scalar/Yukawa completion remains
    conditional on a missing representation-and-charge ledger, and
    finite/global deck anomalies remain outside local `H^(1,4)(s|d)`.  This
    supersedes the interpretation of Gate 732's unit ratio as an all-orders
    four-dimensional theorem: Gates 734/735 may retain it as UV/tree matching,
    but their numerical conclusions then inherit that scale-specific premise.

**The two no-row pivot records.** Gate 737 reaches `EXIT C`: its finite
Abelian causal-cylinder BFV stencil has exact `PH=Q_boundary`, nilpotence,
orientation cancellation, deck-sector diagonality and `deta=0` regression,
but the curved sharp limit, continuum BFV cohomology and renormalized mQME
are not proved by the source's explicit Minkowski/trivial-`U(1)` example.
Gate 738 reaches `EXIT I` after 86 exact-sector continuation solves: the
lightest framed charged mode rises slightly and the strongest apparent
descent is smaller than its seed envelope and same-charge degenerate.  No
closing branch or uniform gap is established.  Neither gate adds a canonical
row, and Gate 739 is forbidden by the registered stop rule.

52. **Scalar/Higgs/spurion sufficiency obstruction [NEG,
    `S55-SCALLEDGER`, `sc740-bfee18532efbe7ed3e9a`].** Gate 740 audits
    nineteen field rows and nine spurion/coupling rows against 54 pinned
    statements.  No live branch supplies a single deck-resolved,
    counterterm-closed scalar action with a fixed light-Higgs identity,
    total charge lift, VEV alignment, gauge-invariant Majorana carrier and
    physical threshold map.  In particular, the minimal $(4,1,2)$ carrier
    has no elementary $RR\Delta$ cubic; its first continuous Majorana carrier
    is $RR\Delta\Delta/\Lambda$.  This is an input-sufficiency obstruction,
    not a no-go for a completed model.

53. **Independent allowed-coefficient RG [COND,
    `S56-COEFFRG`, `sc741-c823a0e397f4548a3197`].** Gate 741 proves that
    exact deck covariance closes the forbidden Majorana, Dirac and kinetic
    masks, while the neutral coefficients $\alpha$, $\beta$, $a$, $b$, $c$
    and six diagonal kinetic directions run independently.  Coefficient
    equalities survive only when the beta vector is tangent to them and every
    threshold map preserves them.  The explicit one-Higgs SM+$3N$ equations
    are therefore a conditional descendant below Pati--Salam matching, not a
    licensed evolution from $\Lambda$ to $M_3$.

54. **Declared deck-preserving model freeze [AX,
    `S57-MODELFREEZE`, `sc742-dbc965c69c7254ec74f8`].** Gate 742 chooses one
    minimal-plus-mediator test model: the faithful Pati--Salam quotient,
    complex `Phi=(1,2,2)`, deck-neutral-VEV `Delta_0=(4,1,2)` and
    `X_R=(10,1,3)`, with all-left-Weyl `R^c=(bar4,1,2)`.  Both mediator
    vertices are gauge and deck invariant, the full deck `Z3` survives the
    declared VEV, the two neutral Majorana coefficients remain independent,
    and one normalized `Phi` combination is declared light.  This removes the
    ontology ambiguity for testing only.  It neither enumerates the complete
    scalar basis nor derives four Pati--Salam Yukawa matrices; the optional
    Delta-projector route reaches dimension eight, while coloured `X_R`
    components leave proton protection open.

55. **Conditional global tree witness [COND,
    `S58-VACWITNESS`, `sc743-270d852a60b4abb23ce2`].** Gate 743 supplies an
    explicit bounded positive-square potential whose global zero orbit is the
    desired deck-neutral rank-one `Delta_0` vacuum and whose induced `X_R`
    expectation value activates the Majorana operator when the mediator
    coupling is nonzero.  An analytic orbit/Hessian argument leaves 67
    positive physical Pati--Salam-stage modes after nine Goldstones; the
    certificate does not perform an explicit full tensor-Hessian computation.
    A parent-covariant bidoublet witness gives one exactly aligned light Higgs and a heavy
    orthogonal doublet, for 72 physical scalars after electroweak breaking.
    This proves that the branch is nonempty, not that its general dynamics is
    closed: the exhaustive invariant basis, global phase diagram, RG
    protection and numerical threshold order remain open, and
    `v^2/w^2=1.92e-15` is a boundary tuning.

56. **Phase-RG and matching obstruction [NEG,
    `S59-RGOBSTRUCT`, `sc744-189ca55ddde487f49dc1`].** Gate 744 confirms the
    legal tree matching `C_R=-y_R mu_X/M_X^2`, exact deck-mask preservation and
    the one-loop gauge sub-block above `X_R`, but returns EXIT O for the full
    coefficient flow.  The displayed phase graph is a conditional skeleton,
    not a derived threshold history.  The active scalar invariant/tensor basis, post-`X_R`
    higher-dimensional mixing basis, dimension-eight projector decision,
    unique spectrum/threshold order, finite canonical matching data and the
    baryon/proton operator audit are missing.  The controlled change of course is therefore a matched EFT:
    take canonical `M_R(M3-)` and `Y_nu(M3-)` as matching data and run only
    downward through joint pair and blockwise thresholds.

57. **No-fit naturalness and UV-safety adjudication [NEG,
    `S60-NATFAIL`, `sc745-29f6dc547b1ae4e4fc88`].** Gate 745 closes the
    renormalisable scalar-potential count at 34 real coefficients and finds
    four independent Phi--Delta portals.  The Gate-743 Higgs alignment is not
    tangent to the one-loop flow.  For
    `a_H=lambda_s-lambda_t/4`, shared `SU(2)_R` exchange gives
    `(16 pi^2) beta_aH|_(a_H=0)=(9/4)g_R^4`, while the current-portal source is
    zero.  The exact allowed positive departure,
    `a_H,crit=m_h^2/(2w^2)=2.48236e-16`, is 1.12e12--4.93e12 below the gauge
    loop unit, and the heavy-vector/scalar thresholds carry the same
    sensitivity.  The heavy rank-one vacuum remains viable, but the
    light-Higgs slice is ultra-thin.  Renormalisable baryon parity is only
    partial and dimension-five gauge-and-deck invariants leave proton safety
    UV-dependent.  The five allowed complex neutral coefficients collapse to
    two leading seesaw combinations with an exact pair degeneracy, so fitting
    them cannot supply the missing lifting.  EXIT T retains only the reusable
    scalar/Majorana carrier module as a tuned matched-EFT reference and rejects
    a natural-UV reading; the full exact-deck no-lifting descendant has EXIT R.

58. **Structural Higgs/proton fork [OPEN,
    `S61-STRUCTPROTECT`, `sc746-4b4dc0f22ea0e9ac923f`].** Gate 746 proves a
    general boundary on the failed course: every ordinary linearly realised
    symmetry leaves `(H^dagger H)(S^dagger S)` invariant, so charge changes or
    breaker swaps cannot insulate an elementary Pati--Salam Higgs.  The current
    metric flatness is not a theorem for the supplied scalar, the present
    Pati--Salam adjoint has no `(1,2,2)`, and its rigid Wilson sector has no
    continuous Higgs modulus.  The selected no-fit target is consequently an
    IR-emergent mode with an exact shift/large-gauge Ward identity and zero
    positive-power-`w` mass projector at the physical high-scale spurions.
    Separately, an independent family-blind `Z3_J` preserves the required
    Dirac/Majorana vertices and forbids the Gate-745 dimension-five classes,
    `X^4`, `L^4` and `Rc^4`; local anomaly and VEV-remnant checks pass.  The
    existing family deck and a diagonal relabelling do not suffice.  EXIT C
    identifies both theorem targets but derives neither their metric-bundle
    origin nor the full faithful/global anomaly closure.

59. **Canonical particle/CPT grading [COND,
    `S62-PAGRADING`, `sc747-bb4087dcb86758bb42be`].** Gate 747 derives
    `Q_PA=diag(+1,+1,-1,-1)` from the central support projectors of the
    recovered finite module and identifies it with the real lift of the
    central `U(1)` removed locally by unimodularity.  `J_F` compatibility and
    the neutral Dirac edge make the family-blind phase unique up to inversion.
    Arrow differences force the Gate-746 charge ledger, and cyclic spectral
    words are closed graph walks whose total charge telescopes to zero.  The
    composite `Delta^2` branch is covariant.  A fixed nonzero Majorana block,
    however, leaves only fermion parity, while the declared fundamental `X_R`
    has not been derived as the equivariant arrow.  The three-family anomaly
    modulo the gauged `SU(4)` centre gives physical baryon triality and every
    ordinary deck-product test passes; the full faithful product Dai--Freed
    audit remains open.  The result is a partial structural derivation, not an
    installed proton-lifetime theorem.

60. **Current Higgs-birth obstruction [NEG,
    `S63-HIGGSBIRTH`, same Gate-747 certificate].** The spectral branch
    contains an elementary high-scale bidoublet and its quadratic term, while
    every proved ADE/orbifold projector has fixed rank and the Wilson sector
    has no continuous modulus.  The ambient branching has no colourless weak
    four and its colour centralizer is only `so(4)`, so no internal `SO(5)`
    extends the present weak group.  `SO(6,5)` is the smallest honest
    enlargement, but requires mirror matter and completed high-scale scalar
    multiplets and supplies no automatic spurion firewall.  The first missing
    object is an `X_R`-dependent equivariant Higgs kernel-jump lemma; only
    after it exists can the separate Ward projector be tested.  The monolith's
    same-embedding MacDowell--Mansouri claim is also incompatible with its own
    exact induced-Lorentz branching and cannot provide this shortcut.

61. **Spectral Majorana branch fork [COND,
    `S64-MAJFORK`, `sc748-9322ef0990dcf09e23c1`].** Gate 748 derives the
    72-real kinematic arrow
    `Sym^2(2_R x 4)=(3_R,10)+(1_R,6)`, then distinguishes two seed classes.
    The committed pointed seed gives the constrained composite
    `H_R(Delta)=Delta Delta`, with independent `Delta` and no independent
    `X_R`.  A generic/full-orbit right-Majorana seed gives the whole
    fundamental `10+6`; the sextet is forced.  The committed Dirac seed may
    retain only `Phi`, while a generic Dirac seed also adds `(15,2,2)`.  Thus
    Gate 742's `Phi+Delta+X_10` card without the sextet is still a legitimate
    declared EFT benchmark, but it is not a branch derived by the present
    one-arrow finite calculus.  Exotic non-generic seed strata have not been
    exhaustively classified.

62. **Faithful triality anomaly closed; vacuum premise fails [COND,
    `S65-BTRIAL`, same Gate-748 certificate].** For the specified faithful
    global form, the 2-primary Witten characters and the full 3-primary
    Dai--Freed character on `Omega_5^Spin = Z9^2 + Z3^8` vanish.  On a strict
    rank-one SM-aligned composite vacuum, with no charged condensate and a
    Ward-preserving regulator, matching and RG, the compensated `Z3_PA` acts
    as `4B mod 3` and forbids every `Delta B=1,2` operator.  The composite
    sextet Pfaffian vanishes identically by decomposability.  This implication
    is not installed: Gate 410's crossed quartic favours colour-breaking rank
    two by a factor of four at fixed norm, Gate 412 finds that minimum in
    Scheme A, and committed Scheme B selects `Delta=0`.  The generic
    fundamental branch also admits charged Pfaffian and `10^4` condensates.
    A new particle-phase-invariant activation/purity selector must be derived;
    the Higgs remains neutral and unprotected.

63. **Minimal gauge-Higgs carrier and local firewall [COND,
    `S66-GHFIRE`, `sc749-ed0f4b0fe90a315c471e`].** Gate 749 places the
    minimal `Spin(5)` weak extension on a declared orbifold interval.  The
    exact parity census leaves four and only four colourless `(1,2,2)` `A5`
    zero modes, while the residual inhomogeneous gauge shift forbids local
    bulk and boundary Higgs masses.  A nonlocal Wilson potential remains,
    with generic scale `g4^2/(16 pi^2 R^2)`.  No programme theorem derives a
    low radius or warp separation from `w`, so local ultraviolet protection is
    not yet a physical hierarchy.  Independently, the exact positive spectral
    trace is Schur-convex in the crossed-composite eigenvalues and cannot
    select rank one; a new exterior-square/multi-trace channel above the exact
    threshold plus activation, or a kinematic Segre projector, is required.

64. **Shared-orbifold Segre projector; bulk spurion closes the naive union
    [NEG, `S67-ORBSEGRE`, `sc750-42444fdbf88ed05404c9`].** Gate 750 extends
    the existing colour/lepton endpoint automorphism to the `Spin(5)` branch.
    Its equivariant normalizer lift gives the correct Higgs modes and only a
    leptonic `(1,1,2_R)` `Delta` zero mode, so rank at most one and the absence
    of the composite sextet are kinematic.  The Gate-748 compensator commutes
    with the endpoints, yielding a conditional all-orders zero-mode theorem
    for every `Delta B=1,2` coefficient.  The same bulk completion nevertheless
    fails the Higgs criterion: `|D5 Delta|^2` induces a positive full-rank
    `A5` Hessian of order `g5^2 w^2`.  A single flat radius also cannot keep
    the committed high leptoquark gap and a weak Wilson scale.  The reusable
    projector must therefore be placed in a derived UV-defect/factorized
    sector; activation, KK stability, matter doubling and fixed-point
    anomaly/inflow remain open.

65. **Strict-defect local mass theorem and endpoint triality; architecture not
    derived [NEG, `S68-DEFECTAUDIT`,
    `sc751-747e8379d52ff78b89c9`].** Gate 751 proves that a declared
    delta-supported defect removes every local undifferentiated
    positive-power-`w` `A5` potential through the remnant gauge shift.  It
    does not remove allowed kinetic overlaps, finite-thickness leakage,
    primitive bilocal Wilson portals or radion scaling, so the literal
    every-overlap theorem fails.  The present metric data also derive neither
    the physical defect/factorized cycle nor the negative radial sign needed
    for nonzero `Delta`.  Separately, the frozen doubled three-family spectrum
    has vanishing localized gauged and `Z3_PA` anomaly characters at each
    endpoint; no particle-triality Chern--Simons inflow is required.  The
    continuous parent particle `U(1)` is anomalous, and full quotient-regulator
    data plus new Majorana mediators remain outside the result.

66. **Canonical parity domain conditional on an underived physical quotient
    [NEG, `S69-PARDOM`, `sc752-32a50b297c9b4cd35eae`].** Gate 752 closes the
    trace, Morse, DeWitt-cone, auxiliary-wall and tensor-factorization shortcuts:
    none supplies a physical fixed defect or separately sequestered low cycle.
    A supplied physical `S1/Z2` quotient with unitary endpoint lifts does have
    a canonical no-fit self-adjoint parity domain: odd boundary values and even
    normal derivatives vanish, so the Green form is zero and no Robin parameter
    appears.  The topology and bundle lift, rather than self-adjointness after
    their specification, remain the missing derivation.

67. **Localized activation sign remains independent [NEG, `S70-ACTSIGN`,
    `sc753-6b9a24578b7bb01edbe1`].** Gate 753 proves that nonzero `Delta` on
    the affine rank-one carrier requires a negative renormalized radial mass,
    while the neutral invariant `Delta^dagger Delta` admits an independent
    finite counterterm.  In the standard local self-adjoint boundary domain the
    candidate cutoff-squared heat-kernel trace is exactly zero and a minimal
    self-adjoint Robin square is nonnegative.  Current curvature, finite-calculus
    and homogeneous-RG sources cannot generate the required sign; a derived
    intrinsic `O(w)` threshold plus a finite matching principle is required.

68. **Positive strict-defect gap and large-`w` saturation, but no independent
    length [COND, `S71-DEFECTGAP`, `sc754-71be3c643d84ed9cd271`].** Gate 754
    proves that a positive local boundary form has compact resolvent, no
    tachyon and a uniform `O(L^-2)` gap under an explicit lower bound.  Its
    reflection operator is contractive and tends to the Dirichlet wall, so the
    finite Wilson functional saturates rather than acquiring a positive power
    of `w`.  It need not vanish.  Negative boundary poles, finite thickness and
    primitive bilocals are named exceptions.  A one-scale radion potential fixes
    only `wL`; the present action contains no second scale or stabilized `L`.

69. **Protected boundary RG ideals and incomplete equivariant eta tuple
    [COND, `S72-BDRYRG`, `sc755-042ca6650b234608c286`].** Gate 755 makes two
    conditional all-orders statements: the remnant shift preserves the zero
    ideal of local undifferentiated `A5` potentials, and exact anomaly-free
    particle triality preserves the zero ideal of charged `Delta B=1,2`
    coefficients.  Neutral masses, boundary kinetics and the Majorana tensor
    run independently and can receive additive sources.  The frozen endpoint
    spectrum has admissible quantized gauge inflow and trivial finite-triality
    characters, but the full equivariant eta phase cannot be formed without
    the physical five-manifold, nonliftable quotient bundles, automorphism
    lift, self-adjoint domain and regulator signs.

70. **Unified fixed-locus and sequestering trilemma
    [NEG, `S73-GEOMTRIAD`, `sc756-7d6e05c083b63bf19d68`].** Gate 756
    integrates tangent trace reversal to the exact global DeWitt isometry
    `C_g(q)=|det(g^-1 q)|^-1/2 q`, but its fixed set is the base times the
    nine-dimensional unimodular fibre, its quotient is a half-line and the
    present Morse operator does not descend.  Fibre geodesic inversion fixes
    the metric section but produces a codimension-ten limit-point cone with a
    fermionic order-four lift.  Suspending `T*` gives two limit-point poles, but
    the resulting `S4` is gravitational, has no internal colourless `(1,4)`,
    cannot be a round totally geodesic submanifold of the nonpositively curved
    `SL(4,R)/SO(4)` fibre, and its MM Pauli block adds a positive square.  The
    anomaly potential has the true minimum `log(L*/L0)=n+1/4`; `n=14` gives
    `3.633 TeV` and a `187.919 GeV` loop estimate only by using the monolith's
    explicitly underived global-volume ansatz, while a factorized interval has
    `n=1` and an `S4`-volume ansatz has `n=4`.  Thus the attractive hierarchy
    and the required sequestering cannot come from the same current dilation.
    Topology still does not fix the neutral finite radial counterterm or the
    new quotient eta phase.  A re-entry must derive one physical internal
    gauge carrier, its low cycle/flux data, negative matched radial Hessian and
    full equivariant anomaly class.

71. **Fluxed-cycle physical-carrier hard stop
    [NEG, `S74-FLUXCAP`, `sc757-4d9428f298e116c307f2`].** Gate 757 tests that
    re-entry directly.  The `E6` lattice really has six exceptional classes,
    determinant three and order-three coefficient-line flux, but the committed
    condition `Sigma perpendicular E6` sets all six areas to zero.  The
    noncollapsed curves and unit periods occur only in Gate 607's frozen
    resolved representative; neither its Kähler chamber/scale nor its
    promotion from auxiliary index cap to physical internal factor is derived.
    Its actual Abelian cap flux is harmonic ASD on a negative-definite
    `b2+=0` cap and therefore a fixed-class Yang--Mills minimum, not the
    negative Delta mode of a noncentral chromomagnetic saddle.  The current
    Pati--Salam adjoint contains neither Delta nor Higgs; `E6` adds a
    Delta-shaped sector but no colourless bidoublet; `E8` can house both through
    a full `27` only after a new physical bundle, action, projector and flux are
    supplied.  Even under that charitable enlargement there is no protected
    Higgs zero mode, derived Majorana tensor, stable condensed endpoint or
    finite-arrow particle-triality intertwiner, and the localized anomaly/inflow
    census must be redone.  Thus the strict dynamics derivation stops; a
    physical `E8/K3` completion is a coherent external model, not a current
    metric-bundle consequence.

72. **Two-domain boundary-breaking redirect
    [COND, `S75-TWODOM`, `sc758-434605585894b9ab55a5`].** Gate 758 declares
    a short Pati--Salam edge and a separate long
    `SU(3)c x Spin(5) x U(1)X` edge joined only by the diagonal Standard-Model
    boundary connection.  The exact spectrum has twelve Standard-Model gauge
    zero modes, nine high mixed-boundary vectors, no high scalar zero mode,
    three low mixed directions and four colourless Wilson-Higgs `A5` zero
    modes.  Removing `Delta` eliminates the shared `|D5 Delta|^2` channel.  In
    the local fixed-background category, an exact Ward identity plus positive
    uniformly gapped boundary response, nonsingular kinetic normalization,
    anomaly closure and fixed `L` excludes every positive power of `w` from
    the canonically normalized Higgs mass; the finite Wilson potential remains
    `O(L^-4)`.  The Pati--Salam-to-SM projector is an external subgroup
    boundary reduction, not involution-fixed metric data.  The compensated
    `g_B=PA h_B` operation supplies an algebraic Majorana/triality opening, but
    its fermion domain, family tensor and localized eta/inflow class are open.
    No Casimir construction derives the long length; dimensional transmutation
    remains a candidate without a forced running sector and derived
    `L^-1=c_L Lambda` map.  Gravity/radion transmission is outside the theorem,
    so this is a technically natural external EFT, not derived working
     dynamics.

73. **Fermion-domain and compensated-triality closure
    [NEG, `S76-FERMDOM`, `sc759-1e27ad324d10031f1be4`].** Gate 759 freezes
    three high-edge Pati--Salam Dirac families and three copies each of the
    long-edge `(3,4)_(1/6)` and `(1,4)_(-1/2)` Wilson mediators.  The endpoint
    projectors give exactly three chiral Standard-Model families including
    `N^c`, while opposite long-edge projectors remove every mediator zero mode
    and give first zero-mass momentum `pi/(2L)`.  With the junction mediator
    chirality opposite to the physical high zero mode, Lorentz-scalar bridge
    couplings are allowed.  The continuous endpoint anomaly polynomials,
    weak-doublet parity tests, refined three-family compensated-triality class
    and covering-group parity-anomaly half-levels all close separately; the
    localized anomaly vector is `(0,0)`, so no spectator, mirror or nonzero
    Chern--Simons inflow is anomaly-forced.  This does not derive the dynamics:
    `g_B=PA h_B` makes `N^c` neutral and therefore permits a general symmetric
    Majorana matrix, but does not make it nonzero or fix its scale, rank,
    texture or phase.  The regular family `Z3` contains an untwisted channel,
    a whole-multiplet charge-conjugating condition needs absent Real/gauge
    data, six junction flavour matrices and bulk coefficients remain free,
    and the full faithful-quotient eta class is still undefined.  Conditional
    baryon-triality zeros survive the computed sectors, not yet as a complete
    regulated quantum theorem.

74. **Forced-transmutation and Hosotani-computation licence
    [NEG, `S77-SCALECLOCK`, `sc760-c5d7fe6402600a6b7c6b`].** Gate 760 keeps
    the Gate-759 field card fixed.  The genuine low-energy theory has exact
    one-loop coefficients `(b3,b2,bY)=(7,19/6,-41/6)`, so colour and weak
    isospin can define formal transmutation scales.  Their matched couplings
    are independent inputs, however, and no equation identifies either scale
    with the long interval.  Pati--Salam is removed at the high boundary;
    full `Spin(5)` has no four-dimensional zero mode; the long mediators have
    no zero modes; and the five-dimensional coupling squared is itself a
    length.  Formal bulk proxies therefore cannot supply a four-dimensional
    ultraviolet fixed point or a parameter-free clock.  No radion minimum,
    stable `Spin(5)->Spin(4)` condensate alignment or derived
    `L^-1=c_L Lambda` map exists.  The exact coupled spectral determinant and
    finite subtracted Hosotani functional are well defined, but the
    preregistered no-fit licence is not met, so no numerical electroweak
    prediction is evaluated or promoted.

75. **Matched-EFT open-region feasibility and evaluability
    [OPEN, `S78-EFTVIAB`, `sc761-85adf8164f38c9bf68ea`].** Gate 761 accepts
    the long length, Majorana datum, flavour bridges and remaining kinetic and
    gauge coordinates as matched EFT inputs, while freezing the Gate-758--760
    field content and using no optimizer.  The reduced polynomial Wilson chart
    contains strict open rectangles above both five- and ten-TeV KK floors;
    the free opposite-projector family remains gapped on `|ML|<=1/2`; and
    direct flavour and seesaw factorizations reproduce their calibration
    targets at machine precision.  Those results have zero flavour predictive
    surplus and do not evaluate the full theory.  The exact uncoupled
    constant-diagonal continuum determinant gives
    `V(theta)-V(0)>=0`, with global minimum `theta=0`, so electroweak breaking
    would have to enter through the presently omitted junction Schur complement
    or another allowed boundary response.  The symmetry-allowed quadratic card
    is larger than the frozen input list, including cross-edge normal gauge
    kinetics and a complex symmetric neutral `6 x 6` mass form, and no full
    coupled determinant, coefficient-resolved threshold/RG evolution,
    pole/residue extraction or controlled phenomenological truncation exists.
    Therefore the immediate subfailure is
    `761-FINITE-CARD-NOT-YET-CLOSED`, the full theory is not evaluable, and
    Gate 762 is not licensed or opened.

Thus `S3-LOR` remains open and `S5-BVOPEN` remains open in its full form.  Gate
690 is the proved `S9-BVREL` fixed-gauge flat-sector exception, and Gate 691 is
the `S10-ETAPHASE` compact thermal completion and dimensional firewall.  Gate
692 is the normalized `S11-DFTRANSPORT` compact static line map.  Gate 693 is
the `S12-OFFA4DF` nonflat fixed-gauge ultraviolet/fermionic-phase benchmark,
Gate 694 is the `S13-SPHDYN` compact sphaleron/dynamics/stability theorem,
Gate 695 is the `S14-BVMIX` compact retained-\(B\) theorem in its declared
residual convention, and Gate 696 is the `S15-XILOR` causal/empty-resolvent
real-time boundary.  Gate 697 is the `S16-LCQME` fixed-metric, fixed-gauge,
generic-stratum local interacting theorem.  Gate 698 isolates the endpoint
descent step, Gate 699 closes it as the exact-endpoint `S17-ENDQME` local
theorem, Gate 700 records the residual cross-stratum output as the line-valued
`S18-RESLINE` theorem, Gate 701 evaluates only its finite spatial
homogeneous model as `S19-HOMBV`, Gate 702 records the exact compact endpoint
quadratic split as `S20-BVJUMP`, Gate 703 records the Wilson active-slice
holonomy theorem and faithful-descent obstruction as `S21-HOLACT`, and Gate
704 evaluates the complete faithful compact holonomy pushforward in declared
probability-Haar/`N0` conventions as `S22-HOLJNT`, Gate 705 records the
residual continuum normalization and character obstruction as `S23-RESMEAS`,
and Gate 706 records the exact finite homogeneous Lorentzian flow and
pure-point no-Markov boundary as `S24-SPHRATE`; Gate 707 extends that boundary
to the complete compact nonhomogeneous Gaussian force tower as
`S25-SPHTOWER`; Gate 708 records the declared, conditionally
compact-projected HTL/Bodeker color bath as `S26-HTLBATH`, with the bath
external to the programme and the rate still open; Gate 709 derives the
faithful hard-sector data and the trivial hard-holonomy saddle as
`S27-HARDFAITH`; Gate 710 records the matched static one-loop determinant
as `S28-STATDET`; Gate 711 assembles the conditional overdamped rate as
`S29-SPHRATECOND`; Gate 712 derives the fermionic plasma numerator of its
friction from the `S8-GMA` state as `S30-FERMPLASMA`; Gate 713 derives the
gauge-tower pair term of that numerator as `S31-GAUGEPAIR`; Gate 714 derives
the compact leading-log collision fixed point as `S32-GAMMALOG`; Gate 715
adjudicates the plasma total by curvature derivation as `S33-GAUGECURV`;
Gate 716 derives the smeared-tower Landau matching layer as
`S34-LANDAUFAN`; Gate 717 reassembles the conditional rate on the derived
bath as `S35-SPHRATED`; Gate 718 derives the stretched-tower vertex
profiles as `S36-VERTEXFAN`; Gate 719 derives the mixed-tower branch
cones as `S37-MIXEDFAN`; Gate 720 establishes the deck-exactness of
the hard loop as `S38-DECKEXACT`; Gate 721 structures the NLL band as
`S39-NLLBAND`; Gate 722 synthesizes the Gaussian bath influence
functional as `S40-BATHSYNTH`; Gate 724 derives the exact
sphaleron--baryon conversion as `S41-SPHBRIDGE`; Gate 723 derives
the exact mixed cones and their sigma=+-1 law as `S42-CONEEXACT`;
Gate 725 squeezes the committed leptogenesis channel as
`S43-ETABARYON`; Gate 726 corrects that premise and derives the
reheating floors and the resonant ceiling as `S44-ETAFLOOR`; Gate 727
derives the committed breaking origins and the Dirac-dominance
requirement as `S45-Z3ORIGIN`; Gate 728 maps the light-sector
discriminant as `S46-NUDISCRIM`; Gate 729 derives the radiative
coefficients as `S47-DIRACIMAGE`; Gate 730 derives the deck-mode
spectrum as `S48-DECKSPECTRUM`; Gate 731 computes the exact gauge
tower as `S49-TOWEREXACT`; Gate 732 adjudicates the Z3 reading and
prices the lifting as `S50-READINGADJ`; Gate 733 closes route 1 and
corrects the instanton size as `S51-SFRACCLOSED`; Gate 734 audits the
committed constants as `S52-CONSTAUDIT`; Gate 735 re-runs the arc at
the corrected value as `S53-RERUN`; and Gate 736 records the exact-deck
counterterm protection and coefficient demotions as `S54-DECKBRST`.  Gate
737's finite Abelian boundary pilot remains conditional at curved/renormalized
grade, while Gate 738 confirms no robust framed-wall closing branch and does
not license Gate 739.  Gate 740 records `S55-SCALLEDGER`, the absence of a
complete selected scalar/spurion action in the inherited record; Gate 741
records `S56-COEFFRG`, exact closure of the forbidden masks but independent
running of the allowed coefficients.  Gate 742 records the declared
`S57-MODELFREEZE`; Gate 743 supplies the conditional nonempty
    `S58-VACWITNESS`; Gate 744 records `S59-RGOBSTRUCT`, the valid Majorana
matching and gauge sub-block together with a conditional phase skeleton, the
failure of full phase-RG and baryon/proton-audit closure, and the safe downward
matched-EFT route; and Gate 745 records `S60-NATFAIL`, the complete
renormalisable scalar count and the no-fit failure of elementary-Higgs
naturalness, with only partial baryon protection and an exact no-lifting
neutral-sector degeneracy.  Gate 746 records `S61-STRUCTPROTECT`, the no-go for
ordinary charge protection and the still-open late-emergent-Higgs plus
independent-baryon-triality structural fork.  Gate 747 adds
`S62-PAGRADING`, deriving the central particle/CPT generator, forced charge
ledger and spectral closed-walk theorem; and `S63-HIGGSBIRTH`, proving that the
current carrier, Wilson and internal-`SO(5)` routes cannot furnish the required
late Higgs mode.  Gate 748 adds `S64-MAJFORK`, deriving the strict
composite/generic Majorana fork and excluding the Gate-742 hybrid as a spectral
branch, and `S65-BTRIAL`, closing the faithful anomaly arithmetic while proving
that current Scheme-A/Scheme-B dynamics do not realize the rank-one vacuum
needed for exact baryon protection.  Gate 749 adds `S66-GHFIRE`, the exact
minimal gauge-Higgs carrier/local Ward firewall and the physical-scale plus
 spectral-convexity obstruction.  Gate 750 adds `S67-ORBSEGRE`, the kinematic
 rank-one boundary projector and conditional zero-mode baryon theorem together
 with the decisive `O(gw)` shared-bulk spurion failure.  Gate 751 adds
 `S68-DEFECTAUDIT`: the declared strict defect passes the local Higgs-mass and
 frozen endpoint-triality tests, but the metric origin, activation and literal
 every-overlap theorem fail.  Gates 752--756 add
 `S69-PARDOM`--`S73-GEOMTRIAD`: a supplied quotient has a no-fit parity domain;
 its positive local realization has a uniform gap and large-`w` saturation;
 and the local Higgs-mass and baryon-operator zeros are conditional RG ideals.
They also close the current derivation negatively for a physical quotient,
 nonzero `Delta`, an independent stabilized `L` and a full equivariant eta
phase.  Gate 756 then finds an exact metric-fibre reflection but proves that
 none of it, geodesic inversion, the suspended MM sphere or the global anomaly
 cascade unifies the physical defect, internal Higgs, negative activation,
 independent low length and quotient eta class.  The next target is one
 physical internal gauge carrier on a derived low cycle, with a matching/flux
principle fixing the radial sign, not another scalar-coefficient or hierarchy
fit.  Gate 757 tests the most concrete such proposal and finds that the
committed `E6` cycles are collapsed, the resolved cap is auxiliary, and its
forced flux is BPS/ASD.  A physical `E8/K3` continuation would therefore be a
new model premise, with its Higgs/Delta modes, endpoint, Majorana tensor and
 particle-triality anomaly all to be derived afresh.  Gate 758 then tests the
 minimal external two-domain successor.  It closes the exact bosonic census and
 a conditional fixed-background no-positive-power-`w` Higgs theorem, and finds
 a compensated boundary-Majorana/triality opening.  It still does not derive
 the rank-reducing boundary projector, low length/compositeness scale, fermion
 bridge, localized anomaly/eta class or gravitational sequestering.  Gate 759
 now supplies an explicit three-family fermion domain and shows that its local
 continuous, weak-parity, compensated-triality and covering-group parity
 anomalies close without anomaly-forced spectators or cross-edge inflow.  It
 also proves that the same symmetry merely allows, rather than selects, the
 Majorana matrix and leaves the flavour bridge, Real domain, uniform gap and
 faithful-quotient eta phase as input.  Gate 760 computes the allowed one-loop
 coefficients but finds no physical four-dimensional running sector whose
 transmutation scale is forced to equal `L^-1`; the matched couplings,
 five-dimensional length scale and radion map remain independent.  Under the
 preregistered no-fit rule this blocks the numerical Hosotani stage.  Gate 761
 then allows those missing quantities as matched inputs and finds open reduced
 Wilson boxes, a free fermion gap and exact algebraic flavour reachability, but
 these are calibration diagnostics with zero flavour predictive surplus.  The
 exact uncoupled continuum determinant remains at `theta=0`, and the general
 coefficient card, junction-coupled determinant, threshold/RG map and
 phenomenological truncation are not closed.  The full matched EFT is therefore
 not evaluable and Gate 762 is not opened.  Thus the two-domain theory is an
 anomaly-safe, technically natural external EFT, not a derived predictive
 completion.  The
 compact group integral
itself is complete; the normalization-independent continuum BV comparison and
the irreversible bath/rate remain unconstructed.
They do not supply an absolute spacetime trace, a common Lorentzian
complex-power gauge family, noncompact determinant/Fock line, inter-beta line-map
limit, bath-derived transition rate, dynamically selected vacuum or full-`Y`
calculus.  A density is not an operator trace, and these gates remove no
programme input unconditionally.

## Layer 3 — compact reduction **[D, theorem — not an input]**

`so(6,4)` has 45 generators; Pati–Salam has 21. The restriction `A^m = 0` is
**not** assumed — it follows from unitarity of the Yang–Mills sector, because
the Ad-invariant form is proportional to the Killing form, which has opposite
signs on `k` and `m`.

### Gate 596 — vertical-frame carrier reuse **[COND, preorder only]**

For a metric section, set `V_g = s_g^*VY ≅ Sym²(T*X)`.  A future unit timelike
line gives `TX ≅ 1 ⊕ H`, with `H` oriented of rank three, and the selected
DeWitt splitting has

```
V_+ ≅ 1 ⊕ Sym²_0(H*) ,       V_- ≅ 1 ⊕ H* .
```

The splitting-principle calculation is exact:

```
w2(V_+) = w2(V_-) = w2(H) = w2(TX) = 0
```

in the live spin-spacetime class.  Hence the induced `K_Delta` bundle has no
live product-cover obstruction: a fixed spacetime spin structure induces a
compatible product lift.  For fixed quotient-bundle data the possible lifts
form an `H¹(X;Z₂)` torsor.  The generic `H²(X;Z₂)` obstruction for an
unrelated `K_Delta` bundle is not an obstruction in this induced sector.

The classification statement is deliberately weaker than a physical
selection theorem.  In the registered A1--A7 componentwise preorder and only
in the induced sector,

```
[C_VF] = [C_PB(P=P_Delta)]
```

is a least **equivalence class**.  Its sole credit is reuse of the
principal-bundle carrier, `q_P:1→0`.  The physical compact reduction and
global/line theory, arbitrary connection, propagating chiral field, operator
and action remain inputs; the direct bundle construction remains the
topology-general fallback.

## Layer 4 — the discrete sector **[BL]**

| step | content |
|---|---|
| L4.1 | Inside the stable-saddle class, the analytic conditions (Ricci-flat Kähler, ALE, crepant, finite total curvature) are supplied by theorem, not assumed ⟹ each bubble is `C²/Γ`, `Γ ⊂ SU(2)` ⟹ **ADE** by Kronheimer/McKay |
| L4.2 | **The internal scan** (`rem:internal-selection-arc`(ii), sc.230/233): under {Kronheimer ADE cap, Nikulin glue integrality, parity selector, connectedness = premise (b)} the total-singularity scan has the **unique survivor `E₈` with cap `E₆`** — `A`/`D` die by non-root rank-one leftover, `E₇` by **parity alone**, `E₆`-total by connectedness. **No colour input, no generation-count input.** |
| L4.3 | `disc(A₂) ≅ disc(E₆) ≅ Z₃` with **opposite** quadratic forms — which is *why* they glue to unimodular `E₈` (Nikulin). Verified independently at gate 526: `q_A₂ + q_E₆ = 2/3 + 4/3 = 2 ≡ 0 mod 2Z` |
| L4.4 | McKay: `E₆ ↔ T*` (binary tetrahedral) ⟹ link `S³/T*` |
| L4.5 | `[T*,T*] = Q₈` ⟹ deck `T*/Q₈ ≅ Z₃` |

**Critical scoping, and the most-corrected point in the corpus.** The carrier
`G_geom` — colour roots represented by collapsed K3 `(−2)` classes — is
**unavailable and not adopted**. Imposing `Σ⊥A₂` alongside the derived `Σ⊥E₆`
collapses **all 240** `E₈` roots (their common perp in `R⁸` is zero), giving
link `S³/2I` with `H₁ = 0` — no flat characters, no deck `Z₃`, no η-ledger,
destroying all 244 uses of `S³/T*`.

Consequently **there is no colour-placement input.** The colour `A₂` classes
remain present and algebraic, merely *not collapsed*; colour is realised in the
**fibre/Wilson sector**. The lattice fact `A₂^⊥ = E₆` is a theorem about `E₈`
(gate 502 CTRL-1 = **T**). The residual colour clause in
`thm:finite-action-crepant-ade-closure` was audited at gate 528 and found
**redundant** — L4.2 reaches the same conclusion without it.

## Layer 5 — the breaking chain **[D]**

```
   SU(4) × SU(2)_L × SU(2)_R                     geometry (DeWitt)
        │  Z₃ Wilson line                        topology — NO dynamics
   SU(3)_C × SU(2)_L × U(1)_{B−L} × U(1)_{T₃R}   rank 5
        │  ⟨ν_R⟩ ~ v_R                           ν-field VEV, v_R ~ 1/R₃
   SU(3)_C × SU(2)_L × U(1)_Y                    rank 4
        │  ⟨metric section σ_g⟩                  the metric IS the order parameter
   SU(3)_C × U(1)_EM
```

`W = (diag(ω,ω,ω,1), I, diag(ω,ω²))`. `Z₂` was checked and **fails**. Step 1 is
topological and free of dynamical input — which is also why row 19 predicts no
cosmic defects. Step 2 costs no new parameter. The *propagating* 125 GeV scalar
is the ν-doublet, not the metric mode.

## Layer 6 — three generations **[COND, two independent premises]**

- **Rank-free result:** Gate 584 proves that the stated Majorana/Dirac forms do
  not fix rank; rank two and every higher rank occur.
- **Multiplicity premise (`GEN3-COV`):** identifying the physical family fibre
  as a nonzero simple module for
  `A_cov = C(Z₃) ⋊ Z₃ ≅ M₃(C)` removes amplification.  It selects `m=1` and
  hence three regular **deck modes**.
- **Full-`T*` premise (`GEN3-FAC`):** identifying those modes with
  `K_reg = χ₀ ⊕ χ₁ ⊕ χ₂` additionally requires the physical `T*` action to
  factor through `T*/Q₈ ≅ Z₃`, equivalently the declared canonical
  cover-pushforward/operator identification.  This is separate from
  no amplification.
- **Gate 592 no-shortcut result:** graded locality, cover and `T*` covariance,
  a pure invariant Fock vacuum, irreducibility of the CAR GNS representation,
  and connectedness of the cover groupoid all survive
  `C³ ⊗ C^m`.  They do not derive `GEN3-COV`.  Full-`T*` irreducibility instead
  selects the triplet `τ`, while quotient factorisation selects `K_reg` but
  leaves `m` arbitrary.
- **Gate 595 no-global-symmetry stop:** for realised interaction algebra
  `B_int ⊆ M_m(C)`, the residual family commutant is `1 ⊗ B_int'`. Generic
  connected mixing makes it scalar (or a Majorana sign) for every `m`; the
  charge rules permit such coefficients but do not produce them. Thus
  no-global-symmetry constrains interactions and does not derive `GEN3-COV` or
  distinguish `K_reg` from `τ`.
- **Gate 602 bounded KO-6 repair stop:** the exhaustive 54-case
  one-central-vertex search has ordinary rational-PD repairs, but none is a
  zero-cost strict repair. Added-point branches retain or add orientability,
  gauge, exotic, mass/one-form, coupling or vacuum costs; the zero-new-particle
  unimodular repair is chain-relative, not an ordinary Krajewski pairing. The
  generated-family-algebra trilemma does not select `m=1`.
- **Gates 604--605 benchmark/wall audit:** Gate 604 declares a coherent
  physical Weyl Hamiltonian and a separate outward-APS wall problem, thereby
  instantiating rather than deriving `AX-PHYS` and `AX-SA`. Gate 605 proves that
  the selected wall operator is Fredholm with three index-one sectors but no
  determined actual kernel: `(dim ker,dim coker)=(1+r_a,r_a)`. The exact `(1,0)`
  rigid-root result belongs to a different cap-transmission operator; common
  symbol or index data do not identify it with APS. Finite amplification
  preserves the analytic hypotheses, and Gate 604's character lines choose the
  `K_reg` extension as input rather than deriving it over `τ`. Hence neither
  `GEN3-COV` nor `GEN3-FAC` is removed.
- **Check route:** the K3/APS layer gives three auxiliary index-one sectors.
  `G_ind` is a **compatibility check, not an input or a family selector**.

Thus `disc(E₆)=|T*/Q₈|=3` is group/index arithmetic.  It becomes three physical
deck modes only under `GEN3-COV`, and the full-`T*` regular character module
only under `GEN3-COV + GEN3-FAC`.

## Layer 7 — scales **[BL]**

| quantity | relation | value |
|---|---|---|
| `Λ_det` | causal relative determinant | `7.46×10¹⁴ GeV` |
| `M₃` | `√135 · e^{−57/4} · Λ` | `5.61×10⁹ GeV` |
| `M_X` | `√189 · Λ` (Morse–Witten gap) | `1.03×10¹⁶ GeV` |
| `m_ρ₃` | | `1.96×10¹⁰ GeV` |

Local heat-kernel geometry fixes only *ratios*; the non-local causal
determinant fixes the absolute normalisation. `ρ = 0.717` is an independent
consistency check, explicitly not used to set the cutoff.

---

## The input ledger — complete as of gate 522, audited complete at gate 528

| category | entries |
|---|---|
| **Postulates** | metric-bundle ontology; spectral-action principle |
| **Global/analytic** | spacetime orientation; compact K3 spin^c index theorem (imported); branch-local restriction of the APS/Feynman stack; cutoff-function moments |
| **Discrete sector** | premise (b); ≥1 chiral generation; stationary-phase stability principle; **non-trivial Z₃ holonomy sector [A4]**; **L↔R assignment [A5]** |
| **Family sector** | family label not gauged continuous; **`P^mat_ADE` on the local branch [E3]** |
| **Interface** | `{κ_Δ, δ_EW, ℓ_cc, m₁₂²}` — proved irreducible; this sub-ledger *is* the boundary counterterm basis |
| **Phenomenological** | flavour microphysics; cosmological state selection; observed dark-energy density |

Bold entries were added by the gate-522 repair. The abstract's completeness
claim is scoped to the **interface** sub-ledger only.

**Not inputs, though they look like it:** `A^m = 0` (theorem); `H_full`
(theorem on the homogeneous branch); `G_bdry` (theorem); the `A₂^⊥ = E₆`
lattice fact (theorem); the colour clause of
`thm:finite-action-crepant-ade-closure` (redundant, gate 528).

## Status of the two most-worked entries

**A4 — the holonomy sector [I].** A topological superselection rule. The
trivial vacuum is *energetically preferred* at the derived `r = 25/106`, so no
energetic argument can select it. The η-obstruction route was tested and
**closed negatively and structurally** (gate 523): `η₀ − η₁ = 4/3`, and
`3 | (n₁+n₂)` for both the **16** and the **45** (counts 36, 60, 96), so the
trivial/SM phase difference is an integer (48, 80, 128) and the exponentiated
phases coincide. Sharp, not vacuous — a content with `n₁+n₂ = 1` *would*
obstruct.

**A5 — the L↔R assignment [O].** Historical candidate chain, with its
physical symmetry and phase implications corrected on 2026-09-07:

1. The degeneracy is **accidental, not symmetry-protected** — `PC` fixes the
   **16** but maps the SM to `B̄-ω-I`, not to the physical mirror (gate 524).
2. **Conditional operator-parity classification (gate 525):** if a supplied
   physical σ combines spacetime orientation reversal with the internal
   L↔R exchange, the relative Pontryagin density is σ-even and the sum is
   σ-odd. This does not derive that physical lift, select the zero branch of
   a periodic theta term, or establish strong-CP immunity. The selected
   vacuum, symmetry breaking and complete QCD-relative phase matching remain
   required; zero strong CP does not force every CP-odd flavour kernel to vanish.
3. In the supplied orientation convention, `σ(SM,+) = (mirror,−)`, not
   `(mirror,+)`. This relates two vacua, rather than proving that the selected
   vacuum preserves σ or that orientation dynamically selects a chirality.
   Gate 543 subsequently closes the orientation-only selection route.
4. `c = CS_{S³/T*}(ρ_R) = 1/3 ≠ 0`, anchored on `A₂/L(3,1)` (gate 526), is
   invariant/phase data. It does not itself establish an energy splitting or
   vacuum selection; gate 532 corrects the former energy interpretation.

**Still required:** a physical symmetry lift and compatible domains, the
bulk-to-boundary phase matching on the actual gauge bundles, the selected
vacuum and an energy-valued selection mechanism. These are separate from
computing a boundary CS invariant. The entry remains open; no vanishing or
strong-CP protection theorem follows from this historical candidate chain.

## Five closed routes to forcing discrete data

Not five failures — a result. Every route to deriving the discrete inputs is
now closed, by different mechanisms:

| route | verdict |
|---|---|
| static energetics (sc.101) | enhanced point is a local maximum |
| dynamical energetics (sc.149) | full determinant does not reverse it |
| measure / decoration (gate 454) | provably blind |
| minimality (sc.520 K7) | cuts the wrong way |
| **obstruction / bordism (gate 523)** | **η-ledger blind by exact divisibility** |

## What is refuted, open, or parked

- **[REF] Row 11** — the derived gauge-coupling unification, refuted at ~460σ
  (`α_s(M_t)`: 0.0240 predicted, 0.1083 measured). `N_g = 12` retired as
  physics, retained as bookkeeping. All three escape doors closed.

  > *30 Nov 2026 (record annotation; whole-construction review, `spectral_route_2026-09/notes/construction_review_2026-11-30/REVIEW_L4_history.txt`): stale. Phase II found Gate 446's "no scale" used b_L − b_4 = 2/3 (that is b_R − b_L) instead of 22/3, and the ~460σ figure "not a defensible global statistical significance" (`audits/SPECTRAL_GAUGE_REASSESSMENT_2026-09-10.md` l.5, l.55, l.64–93). The N_g = 12 version stays retired; the uniformity g₄ = g_L = g_R at a finite scale is not refuted and is the setting of Test A. This file is historical; the line is annotated, not rewritten.*
- **[O] The connection** — closed negative on five routes (Layer 2).
- **[O] EW hierarchy**; **[O] `n_s`/`A_s`** — row 22's published debt.
- **[PARKED] Solar flavour and ordering (rows 2, 10)** — blocked on the
  Gate-465 package, 0/8 for eleven consecutive gates. Gate 462's two
  admissible completions (phases `0` and `1.1 rad`) indicate the *specification*
  may be underdetermined, not merely the compute inadequate. Park recorded with
  cost estimate in `NUMERICAL_STACK_SETUP_v94.md`.

## Falsifiable output

The following historical test list is superseded where indicated by the current prediction ledger and whole-construction status. It is not a list of unconditional live predictions:

| row | statement | killed by |
|---|---|---|
| ~~21~~ | ~~`sin²θ₂₃ ∈ [0.5168, 0.5723]`, entire first octant excluded~~ — **WITHDRAWN, gate 540** | — |
| 22 | No tensor source identified in the specified committed mechanism census; no universal r value | A physical inflationary completion and its evolution are needed before a tensor prediction |
| 8 | `Σm_ν ∈ [0.0632, 0.0661]`, `m_ββ ∈ [0.0038, 0.0051]` eV — **exposed to the same restriction, not yet re-derived** | `Σ ≳ 0.10 eV`; `m_ββ` well above 0.01 eV |
| 15 | Higgs couplings SM to `2×10⁻¹⁵` | any confirmed deviation |
| 17 | `BR(μ→eγ) ≲ 10⁻⁴⁰` | any confirmed charged LFV |
| 5 | Strong CP remains physically open; conditional parity and selected interval-PQ routes are available | Total ultraviolet quality and full threshold/phase matching precede an EDM prediction |
| 18 | Proton decay is conditional on the specified baryon-violating completion | No universal rate or dominant channel is inherited by the common graph |
| 4 | `sin²θ₁₃ = 1/(2(1+m_s/m_d))` → 0.02199 vs 0.0220 ± 0.0007 | reactor angle moving >3σ |

Rows 21 and 8 both come from the **rank-3 surplus**, with no numerical package
in either derivation — and **gate 540 (2026-08-10) found that both also rest on
an undeclared restriction.** The committed cap map is *real* symmetric, whereas
a Majorana mass matrix is naturally *complex* symmetric; sc.472's 16 sign
patterns are entry phases restricted to `{0, π}`. Nothing forces this:
`σ`-parity gives **Hermitian**, and `rem:CKM` says outright that Hermitian
*produces* a non-zero Jarlskog (as row 13's quark value confirms). Relaxing to
continuous phases reaches the first octant — `s₂₃ ∈ [0.4759, 0.5647]`, 18
first-octant hits, 15 clear of the boundary — so **row 21's octant exclusion is
withdrawn**; 83.9% of hits remain second-octant, which is a preference, not the
support statement row 21 was promoted as. Row 8 carries the same exposure and
**has not been re-derived**; that is the named successor.

The leptonic Dirac phase is **unconstrained** by the committed framework and
appears nowhere in the manuscript — it must not be quoted in either direction.

---

---

# WHERE THE CONDITIONALITY LIVES

*(Section added 2026-08-10 after gates 529–537, which materially changed this
map. Conditionality moved in both directions: the branch scope **shrank** to one
step, and A4 **grew** to cover both readings.)*

## Tier 0 — kinematic theorems under the reset contract

The first two rows are definitional/classificatory.  Signature and spin
branching additionally depend on the explicit selector; physical gauge and
matter claims additionally depend on the physical-extension axiom.

| result | why it is unconditional |
|---|---|
| $Y^{14}\to X^4$, tangent module $\cong\R^{10}$ | definition |
| DeWitt family $G_\lambda$ is the **unique** one-parameter family | Schur |
| signature $(6,4)$ on $\lambda<-1/4$; exact $\lambda=-1/2$ | open-ray sign theorem plus explicit GR/trace-reversal selector; a conditional HDA bridge needs extra canonical data |
| Lorentzian chamber; $e$ primitive, $g=e^*\eta$ derived | sc.518, 7 kills none fired |
| maximal-compact algebra type is **Pati–Salam** | exceptional isomorphisms; global reduction remains input |
| $\Delta^+=\mathbf{16}$ has one-generation algebraic slots | branching; propagation/multiplicity remain input |
| force localisation; $Y=(B{-}L)/2+T_{3R}$ | derived, Lean-checked |
| compact reduction $A^{\mathfrak m}=0$ | **theorem** from Yang–Mills unitarity, not an input |

This is a kinematic core, not an unconditional physical gauge/matter theory.

## Tier 1 — unconditional *negatives*

| result | strength |
|---|---|
| the metric does **not** generate the PS connection | five premise-disjoint routes, same wall (21 vs 10/6/5/74/0) — and now a **general theorem** (g.538): $\dim G\le\dim\mathfrak{so}(n)$, Levi-Civita saturating |
| the metric supplies no Lorentz-natural observer/foliation for HDA | Gate 603: zero-order isotropy fixed spaces vanish, and every universal finite-jet rule fails already on the flat germ; the exact HDA match is conditional and deletes no input |
| no boundary state gives a near-scale-invariant spectrum | **state-independent** — Hadamard universality (g.535) |
| Gauss–Bonnet cannot restore coercivity | exhaustive in $\lambda$; obstruction localised to traceless-Ricci (g.529) |
| Nikulin glue does not exclude $A_2{+}A_2$ | exhaustive over $\Z_3^3$ (g.536) |

These are conclusions, not gaps. They constrain what any future extension can do.

## Tier 2 — the conditionality, in four kinds

### Kind 1 — ONE analytic step, and it is tradeable

> "the boundary bubbles are crepant ADE"

- **Forced, not chosen** (g.529): coercivity fails, and the only
  dynamics-preserving freedom in 4d cannot repair it.
- **One step wide** (g.531): 5 of 7 chain objects carry no analytic content in
  their proofs. `thm:k3-ade-wilson-link` assumes ADE in its *hypothesis* and
  proves its conclusion by lattice + finite-group theory alone.
- **TRADE TAKEN 2026-08-17** (`rem:ade-input-trade`, author decision): the
  analytic derivation is declined as the primary reading and "the bubbles are
  crepant ADE" is adopted as a **declared input** (`D1-ADE`). Downstream, the
  lattice/group arithmetic — $E_6$ cap, $S^3/T^*$ link, deck $\Z_3$, the
  $\eta$-ledger, $c=1/3$ — is **theorem-level given that premise**.
- **TWO BOUNDARIES, both firm.** (i) **The family count is NOT included** —
  three deck modes still require `GEN3-COV`, and the full $T^*$
  character/pushforward reading additionally requires `GEN3-FAC`. *An earlier
  version of this bullet listed $n_{\rm gen}=3$ among the promoted items; that
  was an over-statement, corrected here against the monolith's own
  `rem:ade-input-trade`, which always excluded it.* (ii) "Theorem-level" means
  **inside the declared branch**, not unconditional simpliciter: every
  downstream statement still carries `D1-ADE` as a dependency.
- **Why declaring is accurate rather than a retreat:** g.529 showed the
  analytic route is obstructed, not merely unfinished — coercivity fails in the
  traceless-Ricci direction, Gauss–Bonnet (the unique dynamics-preserving
  freedom in 4d) cannot move it, and the Ricci-flat rescue is circular against
  `thm:action-to-ade`'s ordering (pre-registered as K4, and it fired).
- **Reversible upward:** the analytic derivation is not withdrawn. If the
  compactness step later closes, the declared premise becomes a theorem and
  nothing downstream changes — which is why taking the trade now costs the
  argument nothing.

This is the single most important structural fact about the chain: the analytic
layer is one replaceable premise, not a pervasive dependency.

### Kind 2 — declared inputs that each do identifiable work

| input | what stands or falls on it |
|---|---|
| **premise (b)** (connectedness) | **a WELL-FORMEDNESS condition: it guarantees a single deck group** — *corrected by g.546*. The parity selector misses $A_2{+}A_2$ ($\operatorname{disc}=9$ is odd) and Nikulin glue passes (g.536), so it is the only condition excluding that configuration; but the earlier headline "sole barrier between 3 and 9 generations" is **withdrawn**. g.546: $\Z_3\!\times\!\Z_3$ is the discriminant group of **no single ADE cap**, and sc.230 PART D derives $n_{\rm char}$ *through the deck group* ($n_{\rm char}=|{\rm Ab}(\Gamma)|=|\operatorname{disc}|$, McKay, single $\Gamma$) — so a two-block cap has no single deck group and the chain assigns it **no count**; the two defensible readings disagree (9 lattice-multiplicative vs 6 index-additive). g.548 closes the reformulation question: *the discriminant group is cyclic* is **not independently motivated** — sc.221's certificate is about the REALITY of deck characters, and $\Z_3\!\times\!\Z_3$ (odd order, all 8 non-trivial characters complex) **passes it**; meanwhile for every finite $\Gamma\subset SU(2)$, $|\Gamma^{\rm ab}|$ odd $\Rightarrow$ cyclic (the only non-cyclic case $\Z_2\!\times\!\Z_2$ is even and dies on parity), so on connected caps cyclicity adds nothing. It bites only where premise (b) already acts $\Rightarrow$ **equivalent in force**. But dropping premise (b) costs **three** further inputs — a 1-of-4 identification for the I3 bridge, a 1-of-8 choice without which sc.221's $v{+}c$ confinement theorem cannot even be *stated*, and an ill-posed $n_{\rm char}$ — so premise (b) is a **bookkeeping economy, not a hidden assumption**. g.545: no additive invariant can see connectedness, and both minimality and **action** ($2\times A_2 = 128/3\,\pi^2 < E_6 = 167/3\,\pi^2$) cut the wrong way |
| **A4** (non-trivial $\Z_3$ holonomy sector) | *everything* downstream of the breaking; without it the group is unbroken Pati–Salam. Energetics **prefer** the trivial vacuum, so no dynamical argument reaches it. **g.537: an input on BOTH readings** — the orbifold escape breaks $\SU(4)$ *at the fixed point*, structure the Morse reading lacks |
| **$\ge1$ chiral generation** | the weakest observational atom |
| **A5** ($L\!\leftrightarrow\!R$) | SM versus mirror. **[COND] obstruction for the boundary content and candidate functionals audited at g.532/543/544**, historically classified as irreducible relative to that content. g.532 identifies $\mathrm{Im}\chi_{\mathbf{16}}$ as a discriminating phase invariant without a demonstrated energy-valued mechanism; g.543 closes the orientation-only selection route. g.544's swap $n_1\!\leftrightarrow\!n_2$ and identical coset trace multisets constrain the specified real trace functionals. This finite-content result does not prove that every physical eta/CS phase, determinant-line holonomy or CP-odd flavour operator vanishes. A full phase claim requires the physical bundles, symmetry lifts, domains, multiplicity weights and regulator; an energy-selection claim requires the corresponding effective action and vacuum. The later anomaly/inflow tests below retain their specified scope and do not supply these missing premises. |
| **E3** ($P^{\rm mat}_{\rm ADE}$) | the family count, on the local branch; certified irreducible (sc.441) |
| **family label not gauged** | replaces four premises a weaker architecture needs |
| stationary-phase stability | forces the orientation bit, hence $D_{\rm CW}<1$ |

### Kind 3 — proved-irreducible boundary data

$\{\kappa_\Delta,\ \delta_{\rm EW},\ \ell_{\rm cc},\ m_{12}^2\}$, plus the CC
magnitude and the EW hierarchy. **Proved** irreducible by a completeness and
minimality theorem showing this sub-ledger *is* the boundary counterterm basis.
Not open questions — closed as inputs. (The abstract is scoped to exactly this
set; g.522 corrected an over-claim that read it as the whole ledger.)

### Kind 4 — imports and scheme declarations

| item | note |
|---|---|
| compact K3 spin$^c$ index theorem | imported, not proved here |
| spacetime orientation | declared |
| cutoff-function moments | Minimal-principal inverse moments are computed sector diagnostics in specified units. They are not physical cutoff moments; heat coefficients require fhat_k=f_k/Gamma(k). The admissible profile and full-carrier trace remain inputs/open (construction corrections C4-C6). |
| **clause (D5)** and finite local counterterms | D5 supplies sameness across representatives, not a numerical c_R. A fixed finite R2 term can be added uniformly. A named renormalization/matching value defines a conditional model; computed Plancherel moments do not determine this coefficient. C10-COUNTERTERM supersedes the former fixed-ledger closure. Prediction row 22 remains an open physical source/completion problem; D5 establishes neither r=0 nor a nonzero tensor value. Historical negative tests retain only their named fixed-model scope. |

## What is *not* a conditionality, though it looks like one

- **Colour placement.** Not an input at all — $G_{\rm geom}$ is unavailable and
  not adopted; the residual clause in
  `thm:finite-action-crepant-ade-closure` was audited **redundant** (g.528).
- $A_2^\perp=E_6$ in $E_8$ — a **theorem** about $E_8$.
- $A^{\mathfrak m}=0$, $H_{\rm full}$, $G_{\rm bdry}$ — theorems.
- $\gamma=0$ — **automatic** (Wess–Zumino consistency), not a special feature.

## The map in one line

**Metric-bundle definition + explicit selector → a $(6,4)$ kinematic
Pati–Salam-type spin module.  Vertical-frame reuse can remove only the
independently declared bundle carrier in its induced sector; A1--A7 make its
output-equivalence class least only in their registered preorder.  Physical
extension data → gauge/matter EFT.
Cover-primitivity → three regular deck modes.  Quotient factorisation/canonical
pushforward → the full-`T*` module $K_{\rm reg}$ rather than $\tau$.**  The ADE
and analytic layers retain their named branch inputs. Gate 597 adds a
restricted scalar local Lorentzian density; Gate 599 adds an exact formal
Wick/local Yang--Mills coefficient but not its direct Lorentzian extraction;
Gate 600 adds only a conditional paired-doublet lemma and local causal BRST
structure. No global trace, common Gaussian BV supertrace or full-$Y$ theorem
follows in general. Gate 690 nevertheless supplies one reduced $\xi=1$
parity-even Gaussian and finite flat-relative functional per unit time on the
Gate-604 benchmark, with exact zero-mode bookkeeping and Wick/Feynman equality.
Gate 691 proves that its compact antiperiodic first-order lift has phase $+1$
and records the separate closed-spatial eta root $\omega^2$. Gate 692 then
constructs the normalized compact five-dimensional static transport, also
$+1$ in the declared $\mathfrak N_0$ scheme; it does not create a noncompact
Fock/determinant line or turn $\omega^2$ into that transport. Gate 693 then
constructs one explicit nonflat on-shell Yang--Mills endpoint, proves its
relative constant $3\beta/(64R)$ and keeps its fermionic transport at $+1$;
the interpolation is off shell. Gate 694 fixes that endpoint's exact
Morse-one contour and quotient-projected determinant, constructs its
Lorentzian/self-dual transition paths, and proves compact on-shell
$\xi$-independence with matched $B$, stratified stabilizers and a transported
negative-mode contour. It simultaneously proves that stable
nonflat pure-Yang--Mills endpoints do not exist on the round quotient and that
the tested scalar/Einstein-static extensions do not select the sphaleron.
Gate 602 adds no zero-cost strict KO-6 repair. Gate 603 leaves the
exact lambda point behind `AX-LAMBDA` or the richer conditional
`AX-HDA-BRIDGE`. Gate 604 is a declared `AX-PHYS`/`AX-SA` benchmark, and Gate
605 leaves its selected APS branch index-only; its exact transmission
alternative is a different operator and no family selector.

---

## One-paragraph summary

The metric bundle classifies a DeWitt family; $(6,4)$ fixes only
`lambda < -1/4`, while an explicit selector chooses `lambda=-1/2` and gives the
corresponding kinematic Pati–Salam-type half-spin module. Gate 603 supplies no
metric-natural observer/HDA bridge; the exact HDA match requires richer inputs
and deletes none. A physical global group,
bundle, connection and propagating multiplet are separate extension data, and
the connection is not metric-generated. Gate 596 shows that the pulled-back
vertical frame can reuse the principal-bundle carrier in the induced sector:
`w2(V_+)=w2(V_-)=w2(TX)=0`, and a fixed spacetime spin structure supplies a
compatible product lift.  This changes only `q_P`; the statement
`[C_VF]=[C_PB(P=P_Delta)]` is least only under the registered A1--A7 preorder,
not by a physical simplicity principle. Within the determinant-active class,
the ADE branch gives `E₈`/`E₆`, link `S³/T*` and deck `Z₃`. Gate 584 proves
that the stated forms do not determine generation rank; `disc(E₆)=3` becomes a
physical deck count only under `GEN3-COV`.  Gate 592 proves that standard
CAR/AQFT irreducibility and connectedness conditions do not derive that
premise; Gate 595 proves that generic interacting commutant breaking does not
derive it either. Gate 602 finds no zero-cost strict KO-6 repair and no bounded
family-algebra multiplicity selector. Identifying the full `T*` carrier with
`K_reg = χ₀ ⊕ χ₁ ⊕ χ₂` additionally requires `GEN3-FAC`, supplied here only by
the declared quotient-factorisation/canonical-pushforward identification. The
determinant fixes the absolute scale in its restricted class. Gate 597 proves
an on-diagonal scalar density only on the extra class `B_DW`; the published
theorem is scalar and the Dirac-square result is a 2024 preprint. Gate 599 fixes
the formal full-Dirac `a4 F2` arithmetic but leaves the regular constant-order
Lorentzian extraction contour- and regulator-sensitive. Gate 600 retains local
causal BRST structure and a conditional `xi=1` doublet lemma, while the common
Gaussian supertrace and gauge-parameter independence stay open. The global
trace and full-`Y` calculus also stay open. Gate 604's benchmark declares
`AX-PHYS` and `AX-SA` data rather than deriving them; Gate 605 leaves its
selected outward-APS problem at virtual index, with an exact kernel only for a
different cap-transmission operator and no physical family selector. Gate 690
constructs the reduced `xi=1` parity-even flat-relative Dirac--BV functional on
that benchmark and proves its cylinder/Feynman equivalence. Gates 691--692 add
the compact thermal and normalized Dai--Freed phases. Gate 693 adds one exact
 off-flat compact `a4 F2` endpoint. Gate 694 adds its exact quotient-projected
 sphaleron determinant, compact on-shell `xi` theorem and transition dynamics,
 and proves the stable-nonflat pure-Yang--Mills no-go. Gate 695 adds a
 self-adjoint compact-resolvent retained-\(B\) mixed operator and paired
 Berezinian on that same on-shell benchmark, while exposing the unresolved
  cross-stratum orbit measure. Gate 696 adds exact all-\(\xi\) causal Green
  maps but proves that the natural \(\xi\ne1\) real-time multiplier has empty
  resolvent, so the desired operator complex powers do not exist on that
  carrier. Gate 697 then supplies an all-orders interacting local QME and
  physical algebra for the fixed-metric renormalizable Pati--Salam
  gauge--matter sector on generic regular on-shell backgrounds.  Gate 698
  proves the compact-support, one-loop and local generic-completion
  prerequisites at the reducible endpoints.  Gate 699 proves the
  full-category local-natural descent and obtains nilpotent endpoint quantum
  BV differentials and `H^0(q_*)` local algebras.  Gate 700 then proves that
  the remaining cross-stratum one-loop object is a graded residual
  Berezinian semidensity with an exact `SO(3)_L` stabilizer-density subfactor,
  but no canonically derived continuum scalar evaluation. Gate 701 evaluates
  the corresponding finite spatial homogeneous action groupoid with one
  common `L^2` density, while explicitly withholding any factorization into
  the full thermal BV system.  Gate 702 then splits the endpoint quadratic
  system and isolates its Polyakov semidensity; Gate 703 evaluates the exact
  Wilson active-`SU(2)_L` slice but proves that the one-`16` determinant needs
  correlated faithful spectator holonomies for a full pushforward.  Gate 704
  performs that joint compact pushforward and obtains a positive scalar in
  endpoint probability-Haar and Gate-692 `N0` conventions.  Gate 705 then
  proves that compatible compact Haar scales cancel, classifies the surviving
  index-two ordinary character lattice, and isolates the unconstructed
  continuum comparison ray `R_{>0}^match`.  Gate 706 then constructs the exact
  constrained finite homogeneous Lorentzian mechanics and scalar-axis flux,
  but proves that its quadratic internal response is finite pure point rather
  than an Ohmic bath.  None of
  these theorems
  extends to dynamical gravity/higher EFT or all gauges.  These
  gates still supply no absolute
  trace, full metric-bundle QME, bath-derived physical
transition rate, selected vacuum, noncompact Fock line or full-`Y` operator. What
remains input is a short,
named, audited list; the connection is supplied by `AX-PHYS` after its metric
origin closed negative. What remains open includes the electroweak
hierarchy, the primordial spectrum, and a solar sector parked behind a
numerical package that eleven gates could not build.

---

## Addendum — the 5d anomaly sector (gates 557–569, 2026-08-11)

```
  A-1  Ω̃^spin_5(BZ₃) exhibited: order 9, pieces (5,0)+(1,4)      [D, g.553]
       └─ EXTENSION EXHIBITED: Z/9 (lens rho = ±1/9; the spin
          lift derived from defect-sum periodicity)               [D, g.565]
  A-2  every (Spin×Z₃)-content functional on S¹_{Z₃}×K3:
       C = −Σ q·m_q·I_q mod 3 (φ-odd; extension-independent)      [D, g.557]
  A-3  EVERY committed reading computes C ≡ 0: regular family,
       inert branch, completed index line (ind 3 at one
       character), full-W census — multiplicity ≡ 0 mod 3 (the
       generation count) + conjugation-evenness                   [D, g.560;
                                                                   retracts g.558]
  A-4  ⟹ the inflow/matching route does NOT close {I3, A4, A5}
       from committed structure; closure = ONE new mod-3
       declaration + a matching postulate, under which the
       three inputs close up to one conjugation bit               [D, g.559
                                                                   rescoped]
  A-5  full-W holonomy phase ΔΦ = 292/3 ≡ 1/3 (discriminating
       invariant, not a selection; W₄-scope integers regress)     [D, g.555]
  A-6  the physical content's total Z₃ anomaly functional is
       ZERO on both graded pieces                                 [D, g.560+565]
  A-7  fermionic Λ²|H|² coefficient ≡ 0 as a field-identity,
       tower-level (KO-6 pairing); the EW tuning is purely
       bosonic (δ_EW sharpened, not weakened)                     [D, g.427+562]
  A-8  η is irreducibly a 5-parameter direction (no apex
       collapse; apex limit = large-radius tail, 0/0); the
       naive uniform-measure HH reading is refuted at 5.6σ        [D, g.561+564]
  A-9  Ω̃^spin_≤5(BT*) EXHIBITED: Z/3, 0, Z/24, Z/2,
       Z/9⊕(order-4 2-part) — resolution SNF-verified; AHSS
       collapses in range (zero groups / 2-vs-3 coprimality);
       [S³/T*] GENERATES the Z/24 (7-irrep ρ_ξ-battery, order
       exactly 24; ξ-pairing derived via the APS index
       identity); degree-5 3-part = Z/9 via the computed
       Z/3-retract + A-1's extension                              [D, g.566+567]
  A-10 THE ADJUDICATION — the monolith's open mod-2 item
       RESOLVES: the committed content's Dai–Freed phase is
       trivial on EVERY degree-5 class of B(T*×G_SM).  The
       2-torsion layer empties STRUCTURALLY: abelian Wilson ⟹
       content Q8-blind ⟹ pairing factors through T*→Z/3
       (naturality), gcd(2^k, 9) = 1 — both candidate
       extensions at once.  3-part: generator census
       Σ N_q ρ₅ = 3 ∈ Z.  Mixed sector exhibited
       (Z/3)³ ⊕ Z/24 (incl. the NEW deck×hypercharge-flux
       class); all four censuses ≡ 0, both Wilson
       orientations.  [One quarantined import: pure-gauge
       Ω^spin_5 = 0, GEM/Wan–Wang.]  MW clause VACUOUS at
       this level (its work stays perturbative Tr γ₁₅)            [D, g.568]
  A-11 the (7,7) MW descent CANNOT derive the D-block's mod-3
       declaration — TWO premise-disjoint walls: reality
       forces self-conjugate carriers, which the φ-odd 3-part
       functionals annihilate EXACTLY (FS = (1,0,0,−1,0,0,1)
       computed); the 2-part responds (ρ_ξ(2) = 1/24) but
       admits NO hom to Z/3 (gcd(4,3) = 1).  Sharp: a
       non-real probe evaluates 1/9 ≠ 0                           [D, g.569]
  A-12 ⟹ A-4's declaration is irreducible against the LAST
       sanctioned derivation route; speculation 7 closed
       negative; the D-block bit remains exactly ONE author
       declaration (+ the named inflow postulate)                 [D, g.560+569]
```

Monolith carriers: the Anomalies remark (rewritten 2026-08-11,
author-authorized: the mod-2 classification is now the computed statement,
scripts 566–568), `rem:fullW-A4-inflow`, `rem:hierarchy-status`
(sharpened), `rem:LR-resolution` block (g.553, already in). The D-block
inputs {I3, A4, A5} remain inputs; their irreducibility now extends to the
matching class as committed AND to the MW-descent route (A-11/A-12).
