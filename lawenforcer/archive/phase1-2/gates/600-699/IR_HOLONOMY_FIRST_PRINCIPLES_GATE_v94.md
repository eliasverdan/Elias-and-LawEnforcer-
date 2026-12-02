# Gate 650: the IR-controlled first-principles evaluation — can any treatment of the infrared region return a Λ-independent matching correction? (v94)

**Planned certificate:** `scripts/650_ir_holonomy_first_principles.py`

**Registration frozen on 2026-08-19 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Script
198, Gates 633--638, their notes, the monolith and the predictions ledger are
read-only inputs.

**A hand scout preceded this registration and is disclosed in full in §2 —
including the expected structural mechanism and the expected exit.**  What is
registered blind: every numerical value the certificate computes (regulator
constants and their spread, the exact correction coefficients, the fitted
suppression exponents, remainder magnitudes), and whether the registered
identities in fact hold at the stated tolerances.

## 1. Question

Predictions row 7 was discharged to `[NEG]` by Gates 633--638 with an
infrared caveat travelling in the row, written into Gate 638's own record:

> it argues from the **structure** of the trace and the locality of
> heat-kernel coefficients; it is **not** a first-principles evaluation of
> `Tr f(D/Lambda)` on the actual geometry with its Wilson line [...]
> Poisson resummation would suppress the holonomy-charged sectors
> exponentially for a *smooth* summand.  What defeats that suppression here
> is the logarithm's own singularity — an infrared sensitivity of exactly
> the kind flagged in the literature at Wilson-line points where massless
> Kaluza--Klein states appear.  A sharper treatment of that infrared region
> could change the coefficient.

and the row carries the matching reinstatement condition:

> an IR-controlled evaluation of the holonomy sector that returns a
> `Lambda`-independent matching correction.

This gate performs that evaluation on the committed tower — the spectrum,
deck charges and colour weights of Script 198, which are exactly the objects
row 7's chain consumes — **with no asymptotic step anywhere**, and asks the
registered question:

> **Can any IR-controlled treatment of the committed tower return a
> `Lambda`-independent matching correction?**

## 2. Disclosed scout — the mechanism, worked out by hand before registration

The value of the certificate is machine verification of the following
analysis, every piece of which was derived by hand first.  Nothing below is
blind; §3 states what is.

**(a) Exact proper-time form.**  For a regulator profile `H` with
`H(0+) = 0`, `H(inf) = 1`, and both approaches fast enough that
`int (du/u) |H(u) - theta(u-1)|` and `int du |H(u) - theta(u-1)|` converge
(the *admissible class*), define the per-state weight
`L_H(x) = (1/2) int_0^inf (du/u) H(u) exp(-x^2 u)`.  Gate 637's proper-time,
Pauli--Villars and double-PV shapes are the members `H = theta(u-1)`,
`1 - e^{-u}`, `(1-e^{-u})^2`; the sharp shape is a per-`x` cutoff and is
anchored separately.  Then **exactly**, with `a = 3/2` and `N = Lambda/M_3`:

```text
S_H(N) = (1/2pi) sum_{l>=0} c_l L_H((l+a)/N)
       = (1/4pi) int_0^inf (dv/v) H(v N^2) D(v),
D(v)  := sum_{l>=0} c_l exp(-v (l+a)^2)
```

`D(v)` is the deviation heat trace — the holonomy sector of the proper-time
trace evaluated on the committed spectrum.  The identity is a substitution,
not an expansion.

**(b) The expected structure, to be certified.**

1. **The edge value.**  `D(0+) = A* := -(sum_j j c_j)/12`, and per holonomy
   sector this is the Lerch value `Phi(omega^k, 0, a) = 1/(1-omega^k)`:
   `A* = sum_{k != 0} chat_k / (1 - omega^k)`.  The small-`v` corrections
   carry `Phi(omega^k, -2m, a)`, exact rationals in the cyclotomic field
   `Q(zeta_12)` via Apostol--Bernoulli polynomials.  Expected:
   `A*_ferm = +50/27`, `A*_vec = -110/27`, `A*_total = -20/9` — Gate 633's
   coefficients with `A* = -A`.
2. **The slope identity.**  `dS_H/d ln N = A* (H(inf) - H(0)) / (2pi)
   + O(N^-2)` for **every** admissible `H`.  Gate 637's four-regulator
   universality becomes an identity, and the pinning is exposed:
   `H(inf) - H(0) = 1` is the regulator's *infrared correctness* — that it
   reproduces each state's standard one-loop logarithm well below the cutoff
   — not an ultraviolet choice.  The profile shape enters only the constant.
3. **The Poisson/edge dichotomy.**  Let
   `HALF_k(u) = sum_{l>=0} omega^{kl} exp(-u(l+a)^2)` and `FULL_k(u)` its
   `l in Z` extension.  Poisson resummation makes `FULL_k(u) -> 0`
   **exponentially** as `u -> 0` for every charged sector — the literature's
   suppression, confirmed exactly.  Hence `D(0+)`, and with it the entire
   logarithm, is carried by the **spectral edge** — the half-line boundary of
   the `|D|`-tower (`l >= 0`) — not by any bulk-tower or massless-point
   effect.  A `Z`-tower control (the same charge pattern on `l in Z`) must
   give slope `0` and a `Lambda`-independent Wilson-line threshold — the
   circle-compactification result the literature intuition is drawn from.
   The dichotomy locates exactly why the committed model differs: a
   sphere-orbifold tower has a bottom; a circle tower does not.
4. **No massless point.**  Every level's mass `(l+3/2) M_3` is
   deck-charge-independent: the discrete `Z_3` holonomy redistributes
   multiplicities and never moves an eigenvalue.  The minimum mass on the
   deviation support is `(3/2) M_3`.  The Ghilencea massless-KK scenario —
   a continuous Wilson modulus sliding a state through zero — is structurally
   absent from the committed tower.

**(c) The collapse of the reinstatement question.**  Given (1)--(4), the
matching correction is `Lambda`-independent **iff `A* = 0`**, i.e. iff the
first moment `sum_j j c_j` vanishes — an exact rational computed from the
committed character sums, with no regulator or IR freedom in it.  The scout
expects `A* != 0` in all three channel bookkeepings, hence **EXIT E**.

**Registered blind:** every number above the certificate must produce —
the exact `Q(zeta_12)` correction values, the mpmath cross-checks, the
suppression exponents and their fits, the bulk-flatness residuals, the
battery slopes and constants, the endpoint values — and whether the
identities hold at tolerance.

## 3. Obligations

**O1 — anchors.**  Rebuild `c^ferm` and `c^vec` from Script 198's machinery
(`T*`, `coset`, `chiV`, `N_q`, `level_deviation`; the vector assignment of
Gate 633 §7).  Reproduce: the first-appearance table; exact proportionality
`c^vec = -(11/5) c^ferm`; Gate 633's `A_ferm = -50/27`, `A_vec = +110/27`;
Script 198's published `delta_zeta = +0.0174` by its own Hurwitz route;
Gate 637's proper-time slope `+0.294731` and constant `-0.0676`; Gate 633's
period-aligned sharp value `+3.4941` at `N = 132708`.  Failure is `EXIT C`.

**O2 — the exact identity.**  Verify `S_heat(N)` computed per-state equals
the proper-time integral form at three or more `N` values to `1e-6`.
Asserting the identity without numerical verification is `EXIT H`.

**O3 — the Poisson layer.**  Verify `FULL_k = POISSON_k` on a `u`-grid to
`1e-10`; fit the small-`u` suppression exponent per charged sector and match
`pi^2 theta_k^2`, `theta_k = min_m |m + k/12|`, to 2%; verify the bulk
integral `int_{1/N^2} (du/u) FULL_k` is flat in `N` to `1e-10` across four
decades.

**O4 — the exact edge values.**  Compute `Phi(omega^k, 0, a)` and
`Phi(omega^k, -2m, a)`, `m = 1, 2`, exactly in `Q(zeta_12)` by the
Apostol--Bernoulli recursion; verify the field identity
`sum_k chat_k Phi(omega^k, 0, a) = A*` **as exact rationals**; cross-check
against `mpmath.lerchphi` to `1e-18`; verify the `D(v)` small-`v` expansion
numerically with the correct `v^3` residual scaling.

**O5 — the decisive split.**  Edge slope `= A*/2pi` to `1e-4`; bulk slope
`0` to `1e-8`; `Z`-tower control slope `0` to `1e-6` with a
`Lambda`-independent value; the per-state sum, edge + bulk decomposition and
proper-time integral must all agree.

**O6 — the regulator battery.**  At least six admissible members including
one oscillating/non-monotone profile and one shifted step; slopes must agree
to `2e-4`; constants must differ (report the spread).  One **inadmissible**
slow-approach control (`1 - H ~ 1/ln u`, divergent moment) must show slope
drift — demonstrating the admissibility condition is load-bearing rather
than decorative.

**O7 — mass gap.**  Certify from the `N_q` construction that masses are
`q`-independent and the deviation support begins at `l = 0`, mass
`(3/2) M_3`; state the structural absence of the massless-KK scenario.

**O8 — endpoint and verdict discipline.**  Report `S_heat` at the committed
`N* = 132709`, the per-scheme constants and their spread, and the
fermion-channel cross-check `0.0173 + (A*/2pi) ln N* = +3.494`.  Evaluate the
`Lambda`-independence criterion **as exact rationals** in all three channel
bookkeepings (fermion, vector, total).  State the limits: this gate
evaluates the committed tower — the object row 7's chain consumes; it does
not adjudicate the fermion-only versus fermion+vector bookkeeping fork
(Gate 633 §10.6); it does not touch the `V_CW` model-conditionality; it
edits no predictions-ledger row and no monolith text.  Acting on the verdict
is an author decision.

## 4. Registered exits

1. **EXIT E — EDGE-CARRIED; THE REINSTATEMENT CONDITION CANNOT BE MET WITHIN
   COMMITTED CONTENT:** the identities hold; the bulk is Poisson-suppressed
   exactly as the literature intuition says; the entire logarithm is the
   spectral-edge value times the IR normalization `H(inf) - H(0) = 1`; and
   `A* != 0` as an exact rational in every committed channel.  Hence no
   admissible IR treatment returns a `Lambda`-independent correction: the
   soft spot Gate 638 recorded is closed in the direction of the discharge.
2. **EXIT R — REINSTATED:** the exact evaluation returns `Lambda`-independence
   (`A* = 0`, or the measured edge slope is consistent with zero).  The
   `+0.3%` rung's reinstatement condition is met; propagation is an author
   decision.
3. **EXIT M — COEFFICIENT MOVED:** the evaluation converges but the slope
   differs from `A*/2pi` beyond `1e-3` relative; Gates 633/637/638 would
   need rescoping.
4. **EXIT H — NOT ESTABLISHED:** an identity, convergence or fit obligation
   fails at tolerance.
5. **EXIT C — ANCHOR FAILURE.**
6. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 5. Audited evaluation record (2026-08-19)

```text
39/39 checks passed
EXIT E -- EDGE-CARRIED; THE REINSTATEMENT CONDITION CANNOT BE MET WITHIN COMMITTED CONTENT
COMMON_ID=sc650-0f6bb6349776f0eed6c6
PAYLOAD_SHA256=0f6bb6349776f0eed6c69388b6176a56c3538b914409049e6478e477f1239080
```

**Reproducibility caveat (as Gate 633 disclosed):** the payload embeds this
note's own hash, so appending this record necessarily changes the common ID a
reader reproduces.  Every physics quantity is bit-identical on re-run; only
the note's hash moves.

### 5.1 The evaluation — exact, with no asymptotic step

The identity `S_H(N) = (1/4pi) int (dv/v) H(vN^2) D(v)` is verified against
per-state summation to `1.95e-12`.  The deviation heat trace obeys, with
**exact** small-`v` moments computed in `Q(zeta_12)` and independently
confirmed by `mpmath.lerchphi` to `2.3e-29`:

```text
D(v) = 2/3 - (17/18) v + (233/48) v^2 + O(v^3)        [pattern normalization]
D(0+) = 2/3 = -(sum_j j p_j)/12 = sum_k chat_k/(1-omega^k)   FIELD IDENTITY, exact
residual scaling r(2e-3)/r(1e-3) = 8.106 (v^3 confirmed); crossover 1e-12
```

### 5.2 The Poisson/edge dichotomy — the IR worry answered

```text
Poisson identity FULL_k = POISSON_k        max err 8.0e-16
suppression exponents (fitted vs pi^2(k/12)^2):
   k=2: -0.2742 vs -0.2742     k=4: -1.0966 vs -1.0966
bulk (full-line) integral flatness in N     1.4e-17   (analytic sliver bound 1.2e-117)
edge slope                                  +0.294731 = A*/2pi exactly
Z-TOWER CONTROL (same charges, l in Z):     slope +6.7e-18 -- Lambda-INDEPENDENT
                                            threshold value -0.444331
```

**The literature's intuition is confirmed exactly and shown to be about the
wrong spectrum.**  Poisson resummation does suppress every holonomy-charged
full-line sum exponentially — and the committed tower is not a full-line
(circle) tower but a half-line (`|D|` on `S^3/T^*`) tower with a bottom.  The
entire logarithm is the **spectral-edge** contribution.  The `Z`-tower control
reproduces the circle-compactification result (`Lambda`-independent Wilson
threshold) with the same charges, locating exactly why the committed model
differs: sphere-orbifold towers have an edge; circle towers do not.

### 5.3 No massless point

Masses `(l+3/2)M_3` are deck-charge-independent by construction — the
discrete `Z_3` holonomy redistributes multiplicities and never moves an
eigenvalue.  Minimum mass on the deviation support: `(3/2)M_3` at `l=0`.  The
Ghilencea massless-KK scenario (a continuous Wilson modulus sliding a state
through zero) is structurally absent from the committed tower.  The infrared
region contains no singularity at all: the only non-smoothness anywhere is
the regulator's universal `-ln x` at the origin of its argument, whose
strength is pinned to `H(inf)-H(0)=1` by infrared correctness — reproducing
each state's standard one-loop running below the cutoff.

### 5.4 The regulator battery

```text
six admissible profiles (step, step@4, PV, dPV, rational, oscillating):
   slopes in [+0.294603, +0.294731]   spread 1.3e-04  = A*/2pi
   constants spread 0.2942            (the scheme freedom, quantified)
Gate 637 anchors reproduced: heat const -0.0676; PV +0.0171; dPV -0.0847
INADMISSIBLE control (1-H ~ 1/ln u):  slope drifts 5.8e-03 -- the
   admissibility moment condition is load-bearing, not decorative
```

### 5.5 The collapse, and the verdict

`Lambda`-independence of the matching correction is **equivalent to
`A* = 0`, an exact rational carrying no regulator or IR freedom**:

```text
A*_fermion = +50/27      A*_vector = -110/27      A*_total = -20/9
```

All nonzero.  **Hence no admissible IR treatment of the committed tower can
return a `Lambda`-independent matching correction: row 7's reinstatement
condition cannot be met within committed content, and Gate 638's recorded
soft spot is closed in the direction of the discharge.**  Endpoint:
`S_heat(N*) = +3.4090` (proper-time constant); the mandated fermion-channel
`+3.494` reproduces as the sharp-scheme constant plus the certified slope.

### 5.6 Disclosed run history

The first run passed **38/39 with EXIT H**: the `mpmath` cross-check compared
the exact values through a **float64 embedding**, whose `2.2e-16` noise floor
made the registered `1e-18` tolerance unreachable by the comparison's own
construction — a check-design defect, not a value discrepancy.  The embedding
was repaired to full `mpmath` precision (the comparison then agrees to
`2.3e-29`) and the run repeated: **39/39, EXIT E**.  No tolerance, claim or
exit was altered; the registered tolerance was kept and the evaluator was
fixed to honour it.

### 5.7 Scope

This gate evaluates the committed tower — Script 198's spectrum, deck charges
and colour weights, the object row 7's chain consumes.  It does **not**
adjudicate the fermion-only versus fermion+vector bookkeeping fork (Gate 633
§10.6), does not touch the `V_CW` model-conditionality, and edits no
predictions-ledger row and no monolith text.  **Acting on this verdict —
including discharging row 7's IR caveat — is an author decision.**
