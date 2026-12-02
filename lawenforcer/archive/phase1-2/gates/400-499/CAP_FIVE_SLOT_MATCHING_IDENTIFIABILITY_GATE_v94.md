# The normalized five-slot cap-matching identifiability gate (v94) — REGISTRATION WRITTEN BEFORE THE CERTIFIED RUN

**Gate 458 — 2026-08-04 (post-panel priority 1)**  
**Certificate:** `scripts/458_cap_five_slot_identifiability.py`  
**Consumes:** gates 448–453, the canonical completed-wall construction, and
the explicit-kernel status ledger.

## 1. Question and success criterion

Gate 453 predicts that the five cap-flux-sourced slots

\[
 c_{\rm cap}=(m_{12}^2,d_1,d_2,b_1,b_2)
\]

should reduce to one normalization times a geometric pattern.  This gate asks
whether the **current committed record** actually identifies that normalized
five-vector.  A positive exit requires all of the following, without inserting
measured solar or Higgs values:

1. a declared map from cap observables to all five operator coefficients;
2. rank five after the common overall normalization is separated;
3. relative signs/phases, not only non-negative magnitudes;
4. a quantitative scalar-sector row for \(m_{12}^2\);
5. normalized completed-wall kernel representatives and the corresponding
   operator vertices/Clebsches.

Failure of identifiability is not failure of the cap source.  Gates 447–452
already establish that the source exists, that every charged channel is live,
and that the localization-respecting aggregate magnitude is
\(0.51\pm0.03\).  The question here is only whether that information fixes a
five-component physical vector.

## 2. Frozen best-case incidence map

The existing cap quadratures return three non-negative unordered arm-pair
magnitudes \((p_{AB},p_{BC},p_{CA})\).  To give the conjecture its strongest
possible reading, use the charge-conjugation-compatible lift

\[
 |d_1|=|d_2|\leftarrow p_{BC},\qquad
 |b_1|\leftarrow p_{AB},\qquad
 |b_2|\leftarrow p_{CA}.
\]

At the linearized real level, with target ordering
\((m_{12}^2,d_1,d_2,b_1,b_2)\), its observation matrix is

\[
 O=\begin{pmatrix}
 0&0&0&1&0\\
 0&\tfrac12&\tfrac12&0&0\\
 0&0&0&0&1
 \end{pmatrix}.
\]

This is explicitly a **best-case diagnostic**, not a newly postulated
microscopic matching law.  The certified run will compute its rank and null
space and audit whether any independent committed observable fills the missing
directions.

## 3. Predeclared exits

1. **Identified:** the record supplies the missing scalar row, diagonal
   discriminator, relative phases, and explicit normalized operator kernels;
   publish the five-vector and execute the \(8\to4\) ledger reduction.
2. **Partially identified:** a unique four-entry Majorana pattern exists but
   the scalar row or one common normalization remains open; propagate only the
   certified subvector.
3. **Not identified:** rank or phase information is missing; retain the
   \(0.51\pm0.03\) magnitude theorem and the BC/Gram fingerprint, but do not
   call either a normalized five-slot prediction.  State the minimal new data
   needed for a future positive gate.

Everything above this line was fixed before the certified script run.

---

## 4. Results

**Certified run: 20/20 PASS.  Exit 3 — NOT IDENTIFIED.**

The strongest charge-compatible real observation matrix is

\[
 O=\begin{pmatrix}
 0&0&0&1&0\\
 0&\tfrac12&\tfrac12&0&0\\
 0&0&0&0&1
 \end{pmatrix},
 \qquad \operatorname{rank}O=3,
 \qquad \dim\ker O=2.
\]

Two exact null directions remain even in this deliberately favorable reading:

\[
 (1,0,0,0,0) \quad (m_{12}^2),
 \qquad
 (0,1,-1,0,0) \quad (d_1-d_2).
\]

The first is the scalar-sector obstruction already stated by gate 448: none
of the cap arm quadratures quantitatively probes \(m_{12}^2\), and the
connected lepton–character W-block vanishes.  The second is the inability of
the unordered BC magnitude to distinguish the two conjugate diagonal
coefficients.  The torsion equality supplies no new row; it is precisely
conjugation-blind.

This rank count is still optimistic.  All three measured inputs are
non-negative magnitudes.  They leave 16 raw real sign assignments for the
four Majorana entries, including the relative-sign structure used by gate
445.  For complex coefficients the undetermined phase space is larger.
Multiplying the map by the derived overall magnitude cannot change its rank.

## 5. Verdict and revised relation grade

The cap source theorem and aggregate magnitude theorem survive unchanged:

\[
 A_{\rm cap}=0.51\pm0.03,
\]

and the independent torsion calculation still favors the BC/Gram qualitative
fingerprint.  What does **not** survive is the claim that these data already
constitute a normalized five-slot prediction.  The Gate-C relation remains a
well-posed conjectural reduction; the continuous ledger has **not** undergone
the proposed \(8\to4\) compression.

A future positive gate minimally requires:

1. normalized representatives \(\psi_a\in\ker A_a\) of the completed-wall
   kernels with controlled cap traces;
2. the normalized scalar/\(\Delta\)/Higgs modes entering the
   \(10\cdot16\cdot16\) vertex;
3. the actual operator vertices and Clebsch maps from those modes to all five
   slots;
4. a relative phase convention or a phase-sensitive functional.

This is the explicit-kernel Gate C2 already named in the compression ledger,
not another reweighting of the three arm-pair magnitudes.
