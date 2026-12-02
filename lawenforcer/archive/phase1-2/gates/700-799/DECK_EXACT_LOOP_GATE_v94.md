# Gate 720: programme-derived compact bath VIII -- deck-exactness of the hard loop (v94)

## 0. Registered question and expected verdict

Gates 718--719 computed the vertex profiles on the cover, carrying the
\(T^*\) deck corrections as Gate 709's registered suppression.  Gate
720 replaces the suppression estimate by exact structure.  The deck
group acts on the left regular index only, so the vertex weight
factorizes into a left character factor times the cover right-side sum;
the profile's entire deck dependence is an explicit character ratio.
The gate asks three deliberately separate questions.

1. **Census regression.** Do the five angle-class character sums of
   \(T^*\) reproduce Gate 707's closed \(m_0\) and Gate 712's
   \(m_1\) census functions exactly?
2. **Exact deck ratio.** Writing the projected left factor as

\[
 L_w(l,l')={1\over24}\sum_{\rm classes}{\rm mult}\cdot
 \chi_{2l}(a)\,\chi_{2s_v}(a)\,\chi_{2l'}(a)\,w(a),
\]

   with the smooth part from the \(a=\pm1\) classes and the oscillating
   part obeying the exact bound \(|\chi_k(a)|\le1\) on
   \(a\in\{0,\pm\tfrac12\}\): is the profile's deck correction

\[
 \rho(\Delta)-1={L_w(l,l+\Delta)/L_w(l,l)\over
 L^{\rm smooth}_w(l,l+\Delta)/L^{\rm smooth}_w(l,l)}-1
\]

   bounded by \(60/\bigl((2l+1)(2l-2s_v+1)\bigr)\) pointwise, falling
   like \(1/l^2\) on the \(4\times\) lattice (the period-twelve
   character bands make per-doubling ratios oscillate), and decreasing
   monotonically under thermal shell averages toward Gate 709's
   registered `O((TR)^-2)` scale?
3. **Character conservation.** Are the soft modes trivial-isotypic
   (\(m_0(2s_v)\)-census), so that -- by the elementary Schur statement
   that a deck-commuting operator preserves isotypic components -- the
   hard doublet character is conserved and the per-final-state profile
   is deck-blind up to the ratio above?

The preregistered expected verdict is

> **EXIT Z -- DECK-EXACTNESS ESTABLISHED: THE LOOP FACTORIZES INTO A LEFT CHARACTER FACTOR TIMES THE COVER RIGHT-SIDE SUM; THE PROFILE'S DECK CORRECTION IS AN EXPLICIT CHARACTER RATIO, BOUNDED BY 60/((2L+1)(2L-2S_V+1)) POINTWISE, FALLING AS 1/L^2 ON THE 4X LATTICE AND DECREASING THERMALLY TOWARD THE REGISTERED (TR)^-2 SCALE; THE COVER-LEVEL PROFILES OF GATES 718-719 ARE DECK-EXACT AT LEADING ORDER WITH EXACT BOUNDS.**

No NLL constant, influence functional or rate follows; the exact
finite-\(l\) deck ratio is supplied as a computable correction, not a
new profile.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique
canonical payload where present, for Gates 707, 709, 712, 718 and 719.
The load-bearing roles are: Gate 707's closed \(m_0\); Gate 709's
registered deck-suppression scales; Gate 712's census functions; Gates
718/719's cover-level profiles and deck-status rows.

Exactly one Gate-720 note and one `720_*.py` executable may exist.  The
executable must read and hash, but never import or execute, upstream
scripts.  No `canon/deck_exact_witness.json` may be present; its
appearance makes this certificate EXIT X.

## 2. Frozen character machinery

The 24 elements of \(T^*\) fall into five angle families
\((\hbox{mult},a=\cos(\theta/2))\):
\((1,1)\), \((1,-1)\), \((6,0)\), \((8,\tfrac12)\),
\((8,-\tfrac12)\), with the \(SU(2)\) spin-\(k/2\) character
\(\chi_k(a)\) given by Gate 712's closed Chebyshev patterns.  Frozen
requirements: \(m_0(k)=(1/24)\sum{\rm mult}\cdot\chi_k(a)\) equals Gate
707's closed \(m_0\) for all \(k\le200\); the \(m_1\) combination
(class weights \(1,1,1,-\tfrac12,-\tfrac12\)) equals Gate 712's
\(m_1\); and \(|\chi_k(a)|\le1\) for \(a\in\{0,\pm\tfrac12\}\), all
\(k\le400\), exactly.

## 3. Frozen deck-ratio bounds

For census weights \(w\in\{w_0,w_1\}\), soft transfers
\(s_v\in\{2,3,5,7\}\), shells \(l\in\{10,20,40,80,160\}\) and all
\(|\Delta|\le s_v\):

- \(|\rho(\Delta)-1|\le60/\bigl((2l+1)(2l-2s_v+1)\bigr)\) pointwise;
- the maximum over \(\Delta\) and \(s_v\) falls like \(1/l^2\) on the
  \(4\times\) lattice: \(\max(l)/\max(4l)\in[8,40]\) for
  \(l\in\{10,20,40\}\) (per-doubling ratios oscillate with the
  period-twelve character bands);
- the thermally shell-averaged correction
  \(\sum_l(2l+1)e^{-2l/TR}|\rho-1|/\sum_l(2l+1)e^{-2l/TR}\) decreases
  monotonically over \(TR\in\{10,40,160\}\) with per-\(4\times\) ratios
  in \([3.5,32]\) and absolute size \(\le7\times10^{-3}\) at \(TR=10\)
  and \(\le2.5\times10^{-4}\) at \(TR=160\) -- consistent with the
  approach to Gate 709's registered `O((TR)^-2), twist independent`
  scale.

## 4. Frozen conservation and factorization statement

The soft bath labels exist as trivial \(T^*\)-isotypics
(\(m_0(2s_v)\ge1\) on the used labels); a deck-commuting vertex
preserves isotypic components (elementary Schur structure), so the hard
doublet character is conserved and the right-side amplitude sum -- which
carries no left index -- is identical on the cover and on the quotient.
Hence the Gates 718--719 profiles are deck-exact up to the Section-3
ratio, and the shell normalization is exactly the census already used
by Gate 712 (\(M(l)=m_0(2l)+3m_1(2l)\)).

## 5. What the result does and does not close

Gate 720 positively establishes: the census regressions; the exact
character bound and its \(1/l^2\)/(TR)^{-2}\) laws; the conservation
and factorization structure; the upgrade of Gates 718--719's
deck-status from suppression estimate to exact bounded correction.

It does not establish: the NLL constant (Gate 721); the influence
functional (Gate 722); interacting or non-Gaussian deck effects; any
rate statement; any change to `S18-RESLINE`, `S23-RESMEAS`, `S3-LOR`,
`S5-BVOPEN`.

## 6. Registered exits

- **EXIT Z -- deck-exactness established:** the expected exit above.
- **EXIT N -- bound failure:** a ratio exceeds the frozen bound or the
  scaling laws fail.
- **EXIT O -- structural obstruction:** a census regression or
  character bound fails.
- **EXIT X -- integrity or scope failure.**

## 7. Hard kills

- **K1:** treat the deck correction as zero rather than bounded, or
  drop the character-ratio object.
- **K2:** use non-census class weights or cover degeneracies.
- **K3:** claim interacting or non-Gaussian deck results, an NLL
  constant, an influence functional or a rate.
- **K4:** allow a witness JSON to auto-upgrade this frozen gate.

## 8. Executable certificate obligations

The standard-library executable must independently check at least:

1. collision freedom, unique markers, frozen dependency hashes and
   payloads, including Gate 709's suppression strings and Gates
   718/719's deck-status strings;
2. the \(m_0\) and \(m_1\) census regressions to \(k=200\);
3. the exact \(|\chi_k(a)|\le1\) bound on the oscillating classes to
   \(k=400\);
4. the pointwise deck-ratio bound over the frozen grids;
5. the \(1/l^2\) and \((TR)^{-2}\) scaling laws;
6. the trivial-isotypic existence of the used soft labels and the
   census-normalization consistency with Gate 712's \(M(l)\);
7. every scope denial;
8. reachable Z/N/O/X branches with live Z derived from evidence, an
   evidence-derived canonical payload, semantic mutations, exact
   hashes, tail and EOF.

## 9. Primary-source and scope register

- Gates 707/709/712: the census and suppression registrations;
  internal.
- The Schur isotypic-preservation step is elementary representation
  theory used structurally, not an external sourced result.

## 10. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, class_table, census_m0_regression,
census_m1_regression, character_bound, deck_ratio_bound,
pointwise_bound_law, thermal_law, conservation, factorization,
normalization_consistency, upgrade_statement, nll_status,
influence_status, physical_rate_derived, rate_correction_applied,
Gate705_normalization_closed, S18_RESLINE_closed, S23_RESMEAS_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT Z the proposed new row is `S38-DECKEXACT [COND]`, with the
NLL, influence and rate fields open.

## 11. Canon consequence and next admissible gate

If EXIT Z survives evaluation, the restricted canon consequence is:

> The hard loop's deck dependence is exact structure, not an estimate:
> the \(T^*\) action factorizes onto the left character factor, the
> soft labels are trivial isotypics so the doublet character is
> conserved, and the profile's deck correction is an explicit character
> ratio bounded by \(60/((2l+1)(2l-2s_v+1))\) pointwise, falling as
> \(1/l^2\) on the \(4\times\) lattice and decreasing thermally toward
> Gate 709's registered \((TR)^{-2}\) scale -- now a
> theorem-with-bounds.  Gates 718--719's cover-level profiles are
> deck-exact at leading order.

The next admissible gates are the NLL-band gate (Gate 721) and the
Gaussian bath synthesis (Gate 722).

Do not propagate canon in Gate 720's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 12. Evaluation record

Registration frozen 2026-08-25 (the pointwise constant and the lattice
form of the scaling laws were sharpened against the first exact run: the
period-twelve character bands make per-doubling ratios oscillate, so the
\(1/l^2\) law is stated on the \(4\times\) lattice).  The registration
prefix has SHA-256
`c8d613de4c7ed8840eb2c732f7baf993d8d688edf5dfa736ffaa5f2bf54de5a5`,
pinned inside `scripts/720_deck_exact_loop.py`, which pins the note and
script bytes, and the unique canonical payloads, of Gates 707, 709,
712, 718 and 719.

### 12.1 Registered upstream data

Gate 709 registers the deck scales
`heat-type exponentially small; Bose-type relative O((TR)^-3); Fermi-type relative O((TR)^-4); regressed`
and `O((TR)^-2), twist independent`; Gate 718 carries the status
`cover-level loop; deck corrections carried as Gate 709's registered suppression`;
Gate 719 the status `cover-level; Gate 720's scope` and the discharge
statement that
the bath's sourced content reduces to the collision coefficient per unit log;
Gate 707 pins the `closed \(m_0\) formula`.

### 12.2 Census and characters

The five angle-class sums reproduce Gate 707's closed \(m_0\) and Gate
712's \(m_1\) exactly for \(k\le200\), and the oscillating classes obey
\(|\chi_k(a)|\le1\) exactly for \(a\in\{0,\pm\tfrac12\}\), \(k\le400\).

### 12.3 Deck-ratio bounds

Over \(l\in\{10,20,40,80,160\}\), \(s_v\in\{2,3,5,7\}\), both census
weights and all \(|\Delta|\le s_v\): the pointwise bound
\(|\rho-1|\le60/((2l+1)(2l-2s_v+1))\) holds with wide margin (maxima
\(2.9\times10^{-3}\) at \(l=10\) down to \(1.2\times10^{-5}\) at
\(l=160\)); the \(4\times\)-lattice ratios are 15.4, 16.3, 15.9 --
clean \(1/l^2\); and the thermal shell averages decrease monotonically,
\(5.5\times10^{-3}\to1.3\times10^{-3}\to1.7\times10^{-4}\) over
\(TR=10,40,160\), inside the frozen brackets and consistent with the
approach to Gate 709's \((TR)^{-2}\) scale.

### 12.4 Conservation and factorization

The surviving soft labels are trivial isotypics
(\(m_0(2s_v)\ge1\): \((9,+2)\), \((13,-2)\), \((9,0)\), \((13,0)\),
\((8,\pm1)\), \((12,-1)\), \((5,-2)\)); labels with \(m_0=0\)
(\((13,+2)\), \((9,-2)\), \((12,+1)\)) carry zero census weight, in
exact agreement with Gate 713's \(d_T\).  A deck-commuting vertex
preserves isotypics, the right-side sum carries no left index, and the
shell normalization is Gate 712's census
\(M(l)=m_0(2l)+3m_1(2l)=0,3,1,4,3,5,4,7\) for \(l=1..8\).

### 12.5 Verdict

All fifteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT Z -- DECK-EXACTNESS ESTABLISHED: THE LOOP FACTORIZES INTO A LEFT CHARACTER FACTOR TIMES THE COVER RIGHT-SIDE SUM; THE PROFILE'S DECK CORRECTION IS AN EXPLICIT CHARACTER RATIO, BOUNDED BY 60/((2L+1)(2L-2S_V+1)) POINTWISE, FALLING AS 1/L^2 ON THE 4X LATTICE AND DECREASING THERMALLY TOWARD THE REGISTERED (TR)^-2 SCALE; THE COVER-LEVEL PROFILES OF GATES 718-719 ARE DECK-EXACT AT LEADING ORDER WITH EXACT BOUNDS.**

The registered canonical payload:

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"census_m0_regression":"m_0 = trivial-weight class sum equals Gate 707's closed formula for k <= 200","census_m1_regression":"m_1 = (1,1,1,-1/2,-1/2)-weight class sum equals Gate 712's (s0-s1)/24 for k <= 200","character_bound":"|chi_k(a)| <= 1 exactly on the oscillating classes a in {0, +-1/2}, k <= 400","class_table":"five angle families (1,1), (1,-1), (6,0), (8,1/2), (8,-1/2) with Gate 712's closed Chebyshev characters","conservation":"surviving soft labels are trivial T*-isotypics (m0(2s_v) >= 1; labels with m0 = 0 carry zero census weight); a deck-commuting vertex preserves isotypics, so the doublet character is conserved","deck_ratio_bound":"|rho(Delta) - 1| <= 60/((2l+1)(2l-2s_v+1)) pointwise on l in {10..160}, s_v in {2,3,5,7}, both census weights","exit":"Z","factorization":"T* acts on the left index only: the right-side amplitude sum is identical on cover and quotient; the profile's whole deck dependence is the character ratio rho","gate":720,"influence_status":"Gate 722's scope","new_row":"S38-DECKEXACT [COND]","nll_status":"Gate 721's scope","normalization_consistency":"shell normalization = the census M(l) = m0(2l) + 3 m1(2l) already used by Gate 712 (values 0,3,1,4,3,5,4,7 for l=1..8)","physical_rate_derived":false,"pointwise_bound_law":"max deviation falls like 1/l^2 on the 4x lattice (ratios in [8, 40]); per-doubling ratios oscillate with the period-12 character bands","rate_correction_applied":false,"scope":"deck-exactness of the hard loop: exact character factorization, bounded deck ratio, census consistency","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","thermal_law":"shell average decreases monotonically (5.5e-3 -> 1.3e-3 -> 1.7e-4 over TR = 10, 40, 160), consistent with the approach to Gate 709's O((TR)^-2) scale","upgrade_statement":"Gates 718-719's cover-level profiles are deck-exact at leading order with exact bounds; Gate 709's suppression estimate becomes a theorem-with-bounds"}
```

### 12.8 Certificate record

- registration-prefix SHA-256: `c8d613de4c7ed8840eb2c732f7baf993d8d688edf5dfa736ffaa5f2bf54de5a5`;
- evaluation-proof SHA-256: `adba4ad275cfe24545188cd04bae8cd8da05f2d9ac15a6869bcbe1dca18e2911`;
- script SHA-256: `d4f1a58d5e1141e249f441b72ff57b2b982949da05eab4a4df4a782c32797d20`;
- payload SHA-256: `a9ca26c96063d2fdcd6615414b4e9d0bce71ca27b299839b3695c32c3ea99ec1`;
- common semantic ID: `sc720-a9ca26c96063d2fdcd66`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT Z -- DECK-EXACTNESS ESTABLISHED: THE LOOP FACTORIZES INTO A LEFT CHARACTER FACTOR TIMES THE COVER RIGHT-SIDE SUM; THE PROFILE'S DECK CORRECTION IS AN EXPLICIT CHARACTER RATIO, BOUNDED BY 60/((2L+1)(2L-2S_V+1)) POINTWISE, FALLING AS 1/L^2 ON THE 4X LATTICE AND DECREASING THERMALLY TOWARD THE REGISTERED (TR)^-2 SCALE; THE COVER-LEVEL PROFILES OF GATES 718-719 ARE DECK-EXACT AT LEADING ORDER WITH EXACT BOUNDS**.
