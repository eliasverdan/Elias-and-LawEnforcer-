# Gate 736: deck-Z3-resolved local BRST cohomology and counterterm stability (v94)

**Date:** 2026-08-27  
**Class:** fixed-background local-cohomology / counterterm gate  
**Workplan:** `workplans/TWO_TRACK_DYNAMICS_PIVOT_WORKPLAN.md`, Track A  
**Certificate:** `scripts/736_deck_z3_local_brst_cohomology.py`  
**Proposed restricted row:** `S54-DECKBRST [COND]`

---

## 1. Question and answer

For the Gate-697/699 four-dimensional, fixed-metric, dimension-at-most-four
Pati--Salam theory, resolve the local BRST groups at ghost numbers zero and
one by the committed deck `Z3` grading, and decide which texture statements
are stable under symmetry-preserving renormalisation.

The answer is split but sharp.

1. The continuous Pati--Salam gauge-anomaly coefficients vanish.  The
   Gate-697 Adler--Bardeen scheme therefore exists, and the deck resolution
   creates no new infinitesimal anomaly class.
2. If the deck grading is exact and the renormalisation prescription is deck
   covariant, every perturbative counterterm has total deck charge zero.
   The registered forbidden entries of the Majorana and Dirac textures are
   therefore absent to every perturbative order unless a charged spurion or
   an explicitly/nonperturbatively deck-breaking insertion is supplied.
3. The grading constrains support, not coefficients.  The two allowed
   symmetric Majorana structures, `M_taumu` and `M_ee`, are independent
   elements of the deck-neutral local operator space.  Thus
   `M_ee=M_taumu` is a tree/UV matching relation, not a Ward identity of the
   four-dimensional BRST-plus-deck theory.

Because the Track-A workplan declares that one independent
symmetry-allowed counterterm demotes a claimed relation, the registered
outcome is

> **EXIT D -- DEMOTION, WITH PROTECTED ZEROS: the exact deck grading protects
> the texture zeros and the continuous gauge anomaly vanishes, but it does
> not protect the equality or ratio of the allowed entries.**

This is not a failure of the local QME.  It is the precise separation between
cohomological protection and matching data that Gate 697 left open.

## 2. Frozen scope and assumptions

### 2.1 Certified minimal local theory

The exact operator census first uses the Gate-699 endpoint subsystem:

- fixed external oriented spin metric on a four-dimensional globally
  hyperbolic spacetime;
- faithful connected gauge group
  `K_Delta=[SU(4) x SU(2)_L x SU(2)_R]/Z2`;
- gauge fluctuation `a_mu`, ghost `c`, antighost `bar c`, retained auxiliary
  `B`, and their antifields;
- one left Weyl
  `16=(4,2,1)+(bar4,1,2)`, with zero background matter;
- background Lorenz gauge `xi=1`, compact support/algebraic adiabatic limit;
- local functionals and counterterms of engineering dimension at most four.

For the deck-resolved family statement, take the Gate-697 allowed direct sum
of three identical `16`s and assign the regular character charges
`q=(0,1,2)`.  This direct-sum classification is valid on the Gate-697 fixed
background category.  Gate 736 does **not** silently rewrite Gate 699's
frozen one-`16` endpoint payload as a three-family endpoint theorem.

### 2.2 Dimensions and gradings

Use the algebraic-renormalisation dimensions

| object | `a_mu` | `F` | `Psi` | `c` | `bar c` | `B` | `D` | curvature |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| engineering dimension | 1 | 2 | 3/2 | 0 | 2 | 2 | 1 | 2 |
| ghost number | 0 | 0 | 0 | 1 | -1 | 0 | 0 | 0 |

Antifields have `gh(Phi^ddagger)=-1-gh(Phi)` and complementary engineering
dimension so that `int Phi^ddagger sPhi` has dimension four.  Gauge, ghost,
antighost and auxiliary fields have deck charge zero.  A family field
`Psi_q` has deck charge `q`; its conjugate and antifield carry `-q`.

The BRST differential is exactly Gate 697's

```text
s a = bar-nabla c + [a,c],   s c = -[c,c]/2,
s bar-c = B,                 s B = 0,
s Psi_q = -rho(c) Psi_q.
```

It is deck neutral, so `[s,Q_deck]=0`.  The nonminimal pair `(bar c,B)` is a
contractible doublet and contributes no local cohomology.

### 2.3 Equivalence relation and theorem ceiling

The classification is for integrated local functionals modulo equations of
motion, BRST-exact terms and total derivatives, with the gauge algebra and
matter representation held fixed.  Antifield-dependent source terms that
implement field/coupling redefinitions and gauge-fixing changes are thereby
quotiented; no deformation of the gauge algebra or representation is being
introduced.

The result is complete for the Gate-699 minimal field content at the
resolution relevant to gauge anomalies and fermion textures.  Gate 697 also
permits anomaly-inert scalars and an optional vectorlike Dirac `45`, but does
not specify their representations and deck charges.  Their complete scalar,
Yukawa and potential basis cannot be enumerated without that ledger.  For
such an extension the exact rule proved here is only:

```text
continuous Pati--Salam singlet, Lorentz scalar, dimension <= 4,
and total deck charge 0.
```

No missing scalar representation is guessed.

## 3. Continuous BRST versus finite deck grading

There is **no deck ghost** in this BV complex.  The only ghost-number-one
field is the infinitesimal continuous Pati--Salam ghost `c`.  The finite deck
operator is an external/geometric or global symmetry action commuting with
`s`, not another term in `s`.  Consequently

```text
C^{g,p}_loc = C^{g,p}_0 + C^{g,p}_1 + C^{g,p}_2,
H^{g,p}_loc(s|d) = H^{g,p}_0 + H^{g,p}_1 + H^{g,p}_2,
```

where the subscripts are deck charges modulo three.  An exact deck-invariant
action and a deck-covariant finite renormalisation use only the neutral
summand.

The projector is

```text
P_0 O_q = (1/3) sum_{r=0}^2 omega^{-rq} O_q
        = delta_{q,0} O_q.
```

At a Feynman vertex the incident charges sum to zero.  Every internal
contraction pairs `q` with `-q`, hence the external charge of any graph is the
sum of neutral vertex charges and is zero.  This is the local-counterterm
form of Gate 731's all-orders vertex theorem.  Averaging a continuous-BRST
counterterm over the finite group preserves BRST closure because `[s,Q]=0`.

This statement assumes an exact deck grading and a symmetry-preserving
scheme.  It does not claim that instantons, explicit charged spurions, or a
different declared low-energy symmetry-breaking action preserve the zeros.

## 4. Ghost number zero: `H^{0,4}_loc(s|d)`

### 4.1 Minimal unbroken Pati--Salam basis

Up to the equivalences in Section 2.3, a convenient covariant generating
set is:

| sector | representatives of engineering dimension `<=4` | deck |
|---|---|---:|
| external background | `1`, `R`, curvature-squared densities; characteristic/total-derivative densities retained only according to the chosen global functional convention | 0 |
| gauge | `tr F_4^2`, `tr F_L^2`, `tr F_R^2`; the three theta/characteristic densities as separate global matching data | 0 |
| chiral matter | `bar L_a i slash-D L_b`, `bar R_a i slash-D R_b` with `q_b-q_a=0` | 0 |
| gauge fixing/nonminimal | gauge-fixing, ghost and `B` counterterms occur in BRST-exact pairs or field/gauge-fermion redefinitions | 0 |

Here `L=(4,2,1)` and `R=(bar4,1,2)` are the two irreducible Pati--Salam
pieces of the left Weyl `16`.  For the regular charges `(0,1,2)`, each
matter kinetic matrix is diagonal in the character basis, but its three
diagonal coefficients are independent.  Deck `Z3` alone does not make them
equal.

There is no gauge-invariant fermion mass in the minimal unbroken theory:

- `L L` fails because `4 x 4` has no `SU(4)` singlet;
- `R R` fails because `bar4 x bar4` has no `SU(4)` singlet;
- `L R` contains an `SU(4)` singlet but transforms as `(2,2)` under
  `SU(2)_L x SU(2)_R`.

Thus the monolith's `M_R` and `m_D` matrices are broken/descended-theory
operators requiring Higgs/VEV or spurion data; they are not bare mass
representatives of the minimal Gate-699 complex.  The deck selection below
is a conditional descent statement using the committed broken-phase charges.

### 4.2 General scalar/Yukawa extension rule

For a specified scalar `phi_r` of deck charge `r`, the additional possible
classes are the usual gauge-singlet kinetic, mass, cubic, quartic,
`R phi^dagger phi`, and Yukawa monomials, subject to total charge zero.  In
particular,

```text
bar Psi_a phi_r Psi_b :  -a + r + b = 0 mod 3,
Psi_a Psi_b phi_r     :   a + b + r = 0 mod 3,
phi_{r1} ... phi_{rk} :   sum r_i = 0 mod 3.
```

A charged VEV/spurion can therefore populate a previously forbidden slot,
but it does so by changing the premises; it is not radiative violation by
neutral vertices.

### 4.3 Committed Majorana texture

In the basis `(tau,mu,e)`, the committed right-handed charges are
`c_R=(1,2,0)`.  A symmetric bilinear is neutral iff
`c_i+c_j=0 mod 3`.  The exact invariant space is

```text
M_R = alpha * [[0,1,0], [1,0,0], [0,0,0]]
    + beta  * [[0,0,0], [0,0,0], [0,0,1]].
```

Hence the four entries

```text
M_tautau, M_mumu, M_taue=M_etau, M_mue=M_emu
```

are absent from the neutral local cohomology and are perturbatively stable
under the exact reading.  The two coefficients
`alpha=M_taumu` and `beta=M_ee` are independent.  The equality
`M_ee=M_taumu` is therefore not protected by continuous BRST, deck `Z3`, or
their combination.

The pointwise character identity used by the monolith remains a possible
tree-level matching condition in a more restrictive higher-dimensional
flat-profile construction.  Gate 697 explicitly omits the KK tower and the
higher-dimensional EFT counterterm theorem, so that identity cannot be
promoted here to an all-orders four-dimensional Ward identity.

### 4.4 Committed Dirac texture

With generation labels `q=(0,1,2)` in the same `(tau,mu,e)` order, the
committed Higgs/Wilson charge rule is `q_i+q_j=2 mod 3`.  It permits exactly

```text
m_D = [[0,0,a], [0,b,0], [c,0,0]].
```

The six complementary slots are absent from the exact neutral perturbative
operator space.  The allowed `a,b,c` are three independent couplings.  Their
relative magnitudes, phases, instanton hierarchy and any identification with
up-quark eigenvalues are matching/dynamical data, not consequences of this
cohomology calculation.  Gate 732's sector assignment permits explicitly
nonperturbative `epsilon^q` effects in this sector; Gate 736 makes no
nonperturbative zero claim.

## 5. Ghost number one: `H^{1,4}_loc(s|d)`

Within the fixed internal-gauge BV problem, the possible nontrivial
consistent gauge-anomaly representatives are the descents of invariant
degree-three polynomials.  In practical terms:

| candidate | status for the committed `16` |
|---|---|
| `SU(4)^3`, represented by the consistent descent of `tr F_4^3` | coefficient `2 A(4)+2 A(bar4)=2-2=0` |
| `SU(2)_L^3`, `SU(2)_R^3` | no perturbative cubic invariant |
| mixed simple-factor triangles | zero: a single-generator trace occurs on another simple factor |
| mixed gauge--gravity descent | zero: every generator of the semisimple algebra is traceless |
| gauge/ghost/auxiliary contribution | no admissible covariant Lie-algebra-valued dimension-four divergence |

All these local candidates have deck charge zero because `c` and `F` are
deck neutral.  Multiplying the zero matter coefficient by three regular
families preserves zero.  Thus the QME-relevant continuous gauge-anomaly
coefficient vanishes, and Gate 697's all-orders anomaly-removal theorem
applies in its stated scheme and background scope.

This does **not** classify a Weyl/trace anomaly (there is no Weyl ghost), a
diffeomorphism anomaly (the metric is external and no diffeomorphism ghost is
present), the global `SU(2)` parity, or any finite-deck Dai--Freed/inflow
class.  Those are different complexes/questions.

## 6. Finite/global anomaly firewall

The deck resolution in Sections 3--4 is a symmetry restriction on
ghost-number-zero counterterms.  It is not a claim that a finite `Z3` ghost
occurs in `H^{1,4}_loc(s|d)`.

- If deck `Z3` is geometric/background data, Gate 593 says there is no
  four-dimensional internal discrete-gauge anomaly character.
- If it is a global internal symmetry, a possible 't Hooft anomaly is a
  global Ward/inflow datum, not a local gauge inconsistency.
- If it is gauged internally, the regular triple `(0,1,2)` passes Gate 593's
  pure and mixed discrete-anomaly arithmetic, whereas a uniformly charged
  single `16` does not.
- Gate 685's nontrivial `H^3(Z3,U(1))` boundary class and Gate 688's
  gauged-versus-global fork remain separate.  Gate 688 only armed a Gate-689
  test; no completed Gate-689 artifact is present.  Gate 736 neither erases
  the boundary class nor promotes it into the infinitesimal BRST complex.

## 7. Protection, demotion and kill table

| statement | result | reason |
|---|---|---|
| perturbative generation of `M_tautau` or `M_mumu` by massive deck-charged exchange | **KILL** | nonzero deck charge; neutral vertices and contractions conserve total charge |
| perturbative generation of `M_taue` or `M_mue` in the exact Majorana sector | **KILL** | same neutral-cohomology obstruction |
| perturbative population of the six forbidden Dirac slots under an exact deck-covariant action | **KILL** | committed Dirac charge mask has only three neutral slots |
| continuous Pati--Salam gauge anomaly obstructs the local QME | **KILL** | every relevant local coefficient vanishes; Gate 697 supplies the all-orders scheme |
| `M_ee=M_taumu` is exact to all perturbative orders | **DEMOTE** | the neutral symmetric-bilinear space has dimension two |
| allowed `a,b,c` or allowed Majorana coefficients have fixed ratios/phases | **DEMOTE** | independent neutral counterterms exist |
| diagonal family wave-function counterterms are universal | **DEMOTE** | `Z3` permits three independent diagonal coefficients per irreducible PS component |
| `M_R` scale is fixed by BRST/deck cohomology | **DEMOTE** | coefficients of allowed classes are matching data |
| a finite deck anomaly is absent because local `H^{1,4}` vanishes | **KILL THE INFERENCE** | finite/global Dai--Freed/inflow data are not in the infinitesimal complex |
| nonperturbative instantons or an explicit charged spurion can populate a forbidden slot | **NOT KILLED** | this changes/breaks the exact-deck premise and lies outside perturbative protection |

## 8. Exit logic and successor

The continuous anomaly check and every registered forbidden-operator check
pass.  Had the workplan asked only for zero protection, that would be its
`EXIT P` condition.  But the independent neutral counterterm

```text
delta alpha * (nu_tau nu_mu + nu_mu nu_tau)
+ delta beta * nu_e nu_e
```

exists with arbitrary `delta alpha` and `delta beta`.  Under the workplan's
precedence rule this forces **EXIT D**.

The highest-value successor is not another loop estimate.  It is one of:

1. supply a complete Higgs/scalar/spurion representation and deck-charge
   ledger and enumerate its neutral renormalisable operators;
2. prove an enlarged Ward identity or a higher-dimensional local
   renormalisation theorem that genuinely identifies the two allowed
   Majorana coefficients; or
3. accept their ratio as matching data and refit downstream statements
   without calling the equality radiatively exact.

No canon, status, prediction ledger or monolith file is edited by this gate.
`S3-LOR` and the full `S5-BVOPEN` remain open.

## 9. Source map

- Gate 697, lines 91--124: fixed external metric and renormalisable
  `S_<=4`; lines 126--166: BV fields, ghost numbers, BRST differential and
  contractible doublet; lines 194--230: anomaly map and local quantum BV
  algebra; lines 236--299 and 543--615: anomaly arithmetic, all-orders scheme
  and finite-counterterm freedom.
- Gate 698: the one-or-three-`16` reducible-endpoint setup and local anomaly
  transfer prerequisites.
- Gate 699, lines 52--72: exact minimal endpoint field content; lines
  90--146: full-category local finite renormalisations and the stabilizer
  firewall; lines 209--229 and 436--467: endpoint QME and scope.
- Gate 731, lines 111--121: the 1089-vertex perturbative-exactness theorem.
- Gate 732, lines 57--80: exact `nu_R` sector assignment and all-orders
  perturbative zeros.
- Gate 593, lines 49--76 and 346--393: geometric/global/gauged deck cases,
  continuous anomaly calculation, and regular-triple discrete anomaly.
- Gates 685 and 688: the separate boundary `H^3(Z3,U(1))` class and its
  gauged-versus-global scoping fork.
- Monolith, lines 32558--32632: committed Majorana and Dirac charge masks;
  lines 33019--33031: flat-profile equality claim.

## 10. Evaluation record

The certificate independently checks the field/charge ledger, the absence of
an unbroken Pati--Salam fermion mass, the exact cyclotomic projector over all
1089 vertices, internal-line charge cancellation, the three texture masks,
the two-dimensional allowed Majorana space, continuous and finite anomaly
arithmetic, dependency hashes, exit branching and the unique canonical
payload.  It does not claim to computer-prove the general local-cohomology
theorems cited by Gates 697/699.

### 10.1 Verdict

**EXIT D -- DEMOTION, WITH PROTECTED ZEROS.**  The exact deck-neutral
cohomology contains none of the registered forbidden texture operators and
the continuous Pati--Salam anomaly coefficient is zero.  It nevertheless
contains two independent allowed Majorana structures, so the claimed exact
equality of their coefficients is matching data, not radiative protection.

### 10.2 Canonical payload

```json
{"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"anomaly_coefficients":{"SU2L_cubic":0,"SU2R_cubic":0,"SU4_cubic":0,"mixed_gauge_gravity":0,"mixed_simple":0},"continuous_BRST":"Pati-Salam infinitesimal gauge BRST only","deck_ghost_present":false,"deck_role":"exact finite symmetry restriction on ghost-number-zero counterterms","demoted_relations":["M_ee=M_taumu","allowed Majorana coefficient ratios/phases","allowed Dirac a:b:c ratios/phases","family-diagonal wave-function universality","M_R scale from BRST/deck"],"dirac_allowed_mask":["001","010","100"],"dynamical_gravity_QME":false,"endpoint_three_family_extension_claimed":false,"exit":"D","exit_reason":"the forbidden operators are protected and the continuous anomaly vanishes, but the deck-neutral symmetric Majorana space has dimension two, so an independent symmetry-allowed finite counterterm demotes M_ee=M_taumu","finite_deck_anomaly_in_local_H1":false,"formal_all_orders":true,"gate":736,"h0_minimal":["background curvature/vacuum terms","three independent Yang-Mills kinetic classes","three gauge characteristic/theta classes as global matching data","deck-diagonal L and R Weyl kinetic classes"],"h1_gauge_candidates":["SU4 consistent cubic descent","SU2L/SU2R cubic candidates","mixed-simple triangles","mixed gauge-gravity descent"],"kinetic_allowed_mask":["100","010","001"],"majorana_allowed_mask":["010","100","001"],"majorana_neutral_basis_dimension":2,"minimal_unbroken_PS_mass_bilinear":false,"monolith_edited":false,"new_row":"S54-DECKBRST [COND]","nonperturbative_zero_claim":false,"optional_scalar_basis_complete":false,"protected_zeros":["M_tautau","M_mumu","M_taue=M_etau","M_mue=M_emu","six complementary Dirac slots under exact deck"],"scope":"fixed external metric; dim<=4 local Pati-Salam BV theory; compact support; xi=1; exact deck-covariant perturbation theory","successor":"supply the scalar/spurion ledger or a genuine enlarged/higher-dimensional Ward theorem tying the two allowed Majorana coefficients; otherwise treat their ratio as matching data"}
```

### 10.3 Certificate record

- registration-prefix SHA-256: `2c2391240484b5b986bac63b41c6c167a9b484f1b113a40d80e41d9a0234ca45`;
- evaluation-proof SHA-256: `103507ff9d5a56a8e68e5b2186fda4161845cc4156fe1488ebacffde2807e516`;
- script SHA-256: `4f98ff376a7b771dac802b2533aeb9b1a7eaa84a6efdb50a3ddee2e03588a3bf`;
- payload SHA-256: `38a2e29670d6b281ece958ad7c519d55cb56b34b9dc7d3dbc1cc37e4ff5b7a16`;
- common semantic ID: `sc736-38a2e29670d6b281ece9`;
- certificate totals: **15/15 computed/static + 8/8 sourced/written assertions**;
- final registered verdict: **EXIT D -- DEMOTION, WITH PROTECTED ZEROS**.
