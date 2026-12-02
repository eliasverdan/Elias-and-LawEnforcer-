# Gate 721: programme-derived compact bath IX -- the NLL band of the collision fixed point (v94)

## 0. Registered question and expected verdict

The single number still sourced in the bath chain is the flat collision
coefficient per unit log; beyond leading log, the next-to-leading-log
matching adds an \(O(1)\) constant \(c_1\) under the logarithm, whose
value lives in Arnold--Yaffe's Eqs. (26)--(27) as pinned by Gate 708
and whose compact-specific correction is unknown.  Gate 721 does not
assert a value for \(c_1\); it derives the exact structural band it
spans.  The gate asks three deliberately separate questions.

1. **Family.** For \(\gamma=(C_A\alpha T)[\ln(m_D/\gamma)+c_1]\), does
   the fixed point exist and stay unique for every \(|c_1|\le5\), with
   the exact log-variable equation \(u_c=N+\ln2\pi+c_1-\ln u_c\) on
   Gate 708's balanced witness?
2. **Band identity.** Is the entire \(c_1\)-dependence of the
   reassembled Gate-717 rate the single factor

\[
 \boxed{{\Gamma(c_1)\over\Gamma(0)}={\gamma_1(c_1)\over\gamma_1(0)}
 ={u_c\over u_0}=1+{c_1\over L}+O\Bigl({c_1^2\over L^2},
 {c_1\ln L\over L^2}\Bigr)} ,
\]

   exact through the chain \(\sigma_L=\omega_{\rm pl}^2/\gamma_1\),
   \(\lambda_B=|\lambda_-|/\sigma_L\), \(\Gamma\propto\lambda_B\)
   (Gate 717's scaling theorem) -- so that row 24's NLL uncertainty is
   exactly a \((1+c_1/L)\) band?
3. **Window.** Do all six-tier hierarchy statements survive uniformly
   for \(|c_1|\le5\) on the witness?

The preregistered expected verdict is

> **EXIT B -- NLL BAND STRUCTURED: THE FIXED POINT EXISTS AND IS UNIQUE FOR EVERY |C_1| <= 5; THE WHOLE NLL DEPENDENCE OF THE REASSEMBLED RATE IS THE SINGLE FACTOR U_C/U_0 = 1 + C_1/L + O(C_1^2/L^2); THE WINDOW SURVIVES UNIFORMLY; THE VALUE OF C_1 REMAINS THE ONE SOURCED NUMBER OF THE BATH CHAIN, WITH ITS COMPACT CORRECTION OPEN.**

No numerical value of \(c_1\) is asserted; no rate number is quoted.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique
canonical payload where present, for Gates 708, 711, 714, 715 and 717:
Gate 708's Arnold--Yaffe pin ((4)--(13) and (26)--(27)) and balanced
witness; Gate 714's fixed point and window; Gate 715's numerator; Gate
717's scaling theorem and reassembled formula; Gate 711's assembly.

Exactly one Gate-721 note and one `721_*.py` executable may exist.  The
executable must read and hash, but never import or execute, upstream
scripts.  No `canon/nll_value_witness.json` may be present; its
appearance makes this certificate EXIT X.

## 2. Frozen band structure

On the balanced witness (\(g=e^{-N}\), \(L=N\), \(m_D=g_LT\)):

- \(u_c=N+\ln2\pi+c_1-\ln u_c\) has a unique root for every
  \(|c_1|\le5\), \(N\ge10\) (strict monotonicity), found by the exact
  log-variable iteration with residual below \(10^{-12}\);
- the band identity: for \(c_1\in\{-5,-2,-1,1,2,5\}\) and
  \(N\in\{10,10^2,10^3,10^4\}\),
  \(|u_c/u_0-(1+c_1/u_0)|\le2c_1^2/u_0^2+5|c_1|/u_0^2\);
- the transmission: \(\Gamma(c_1)/\Gamma(0)=u_c/u_0\) exactly, by Gate
  717's \(\Gamma\propto1/\sigma_L\propto\gamma_1\) with the numerator
  \(\omega_{\rm pl}^2\) and every other factor \(c_1\)-free;
- the window: the six-tier log-space hierarchy holds with all gaps
  diverging for every \(|c_1|\le5\) at \(N\in\{160,640,2560\}\);
- the source status: \(c_1\)'s value is named to Gate 708's pinned
  Arnold--Yaffe equations and not asserted; the compact-specific
  correction to \(c_1\) (finite-\(R\), deck and curvature effects on
  the constant under the log) is registered open.

## 3. What the result does and does not close

Gate 721 positively establishes: the uniform existence/uniqueness of
the NLL family; the exact single-factor band of the reassembled rate;
the uniform window; the precise bookkeeping of the one sourced number.

It does not establish: the value of \(c_1\); the compact correction to
\(c_1\); the influence functional (Gate 722); any rate number; any
change to `S18-RESLINE`, `S23-RESMEAS`, `S3-LOR`, `S5-BVOPEN`.

## 4. Registered exits

- **EXIT B -- NLL band structured:** the expected exit above.
- **EXIT N -- band failure:** the identity or window fails inside
  \(|c_1|\le5\).
- **EXIT O -- structural obstruction:** existence/uniqueness fails.
- **EXIT X -- integrity or scope failure.**

## 5. Hard kills

- **K1:** assert a numerical value for \(c_1\) or import one without a
  verbatim primary-source pin.
- **K2:** let \(c_1\) enter anywhere except through \(\gamma_1\)'s
  logarithm.
- **K3:** quote a rate number or claim the compact NLL correction.
- **K4:** allow a witness JSON to auto-upgrade this frozen gate.

## 6. Executable certificate obligations

The standard-library executable must independently check at least:
collision freedom and the envelope; the dependency pins including the
(26)--(27) citation; uniform existence/uniqueness with residuals; the
band identity with its frozen tolerance; the exact transmission through
the Gate-717 chain (symbolic \(c_1\)-exponent bookkeeping); the uniform
window; the scope denials; reachable B/N/O/X branches; the canonical
payload, mutations, hashes, tail and EOF.

## 7. Primary-source and scope register

- P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (26)--(27),
  through Gate 708's pin: the NLL matching whose constant is named,
  not asserted.
- Gates 711/714/715/717: internal.

## 8. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, family_equation, uniqueness, band_identity,
band_tolerance, transmission, window_uniform, c1_source_status,
compact_c1_status, nll_value_asserted, influence_status,
physical_rate_derived, rate_correction_applied,
Gate705_normalization_closed, S18_RESLINE_closed, S23_RESMEAS_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT B the proposed new row is `S39-NLLBAND [COND]`, with the
\(c_1\)-value, compact-correction, influence and rate fields open.

## 9. Canon consequence and next admissible gate

If EXIT B survives evaluation, the restricted canon consequence is:

> The NLL debt of the bath chain is exactly one number entering exactly
> one way: for any \(|c_1|\le5\) the collision fixed point exists and
> is unique, and the reassembled rate changes by precisely
> \(u_c/u_0=1+c_1/L+O(c_1^2/L^2)\) -- row 24's NLL uncertainty is a
> single multiplicative band.  The value of \(c_1\) stays sourced to
> Gate 708's pinned Arnold--Yaffe equations; its compact correction is
> open.

The next admissible gate is the Gaussian bath synthesis (Gate 722).

Do not propagate canon in Gate 721's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 10. Evaluation record

Registration frozen 2026-08-25.  The registration prefix has SHA-256
`1b8bdf0255407a0f66a113a9b7b77dfd5c2e4465bb0046df1c6a982afbee838e`,
pinned inside `scripts/721_nll_band_structure.py`, which pins the note
and script bytes, and the unique canonical payloads, of Gates 708, 711,
714, 715 and 717.

### 10.1 Registered upstream data

Gate 708 pins `Eqs. (4)--(13) and (26)--(27)` of Arnold--Yaffe -- the
NLL matching whose constant is named, not asserted -- and the balanced
witness `g_N=exp(-1*N), L_N=N, y_N=N^-1/2`.  Gate 714 supplies the
fixed point at `g^2*T*L/(2*pi)` with its self-smearing criterion; Gate
715 the numerator
`omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9 = (5/3) x flat m_D^2/3`;
Gate 717 the scaling theorem
(`sigma_L enters Gate 711's assembly only through lambda_B`); Gate 711
the factor list
`Gamma=(lambda_B/2pi) 8pi^2 (2VolSigma/R^2)^(3/2) (2pi g_3^2)^(-3/2) |lambda_-|^(-1/2) R^-4 e^Delta e^(-beta B)`.

### 10.2 Family, band, transmission, window

The family equation \(u_c=N+\ln2\pi+c_1-\ln u_c\) has a unique
bracketed root with residual below \(10^{-12}\) for every
\(c_1\in\{-5,-2,-1,1,2,5\}\) and \(N\in\{10,10^2,10^3,10^4\}\).  The
band identity \(|u_c/u_0-(1+c_1/u_0)|\le2c_1^2/u_0^2+5|c_1|/u_0^2\)
holds on the whole grid.  Since \(c_1\) enters only \(\gamma_1\)'s
logarithm and every other factor of the reassembled rate is
\(c_1\)-free (Gate 717's chain
\(\sigma_L=\omega_{\rm pl}^2/\gamma_1\), \(\lambda_B=|\lambda_-|/\sigma_L\),
\(\Gamma\propto\lambda_B\)), the whole NLL dependence is the single
factor \(\Gamma(c_1)/\Gamma(0)=u_c/u_0=1+c_1/L+O(c_1^2/L^2)\).  The
six-tier hierarchy holds with diverging gaps for \(|c_1|\le5\) at
\(N=160,640,2560\).

### 10.3 Verdict

All thirteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT B -- NLL BAND STRUCTURED: THE FIXED POINT EXISTS AND IS UNIQUE FOR EVERY |C_1| <= 5; THE WHOLE NLL DEPENDENCE OF THE REASSEMBLED RATE IS THE SINGLE FACTOR U_C/U_0 = 1 + C_1/L + O(C_1^2/L^2); THE WINDOW SURVIVES UNIFORMLY; THE VALUE OF C_1 REMAINS THE ONE SOURCED NUMBER OF THE BATH CHAIN, WITH ITS COMPACT CORRECTION OPEN.**

The registered canonical payload:

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"band_identity":"u_c/u_0 = 1 + c1/u_0 + O(c1^2/u_0^2): |dev| <= 2 c1^2/u_0^2 + 5|c1|/u_0^2 verified","band_tolerance":"2 c1^2/u_0^2 + 5|c1|/u_0^2 on c1 in {-5..5}, N in {10..10^4}","c1_source_status":"named to P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (26)--(27), through Gate 708's pin; value not asserted","compact_c1_status":"the compact-specific correction to c1 (finite-R, deck, curvature effects under the log) is open","exit":"B","family_equation":"u_c = N + ln(2 pi) + c1 - ln(u_c) on the balanced witness; unique root for |c1| <= 5","gate":721,"influence_status":"Gate 722's scope","new_row":"S39-NLLBAND [COND]","nll_value_asserted":false,"physical_rate_derived":false,"rate_correction_applied":false,"scope":"NLL band structure of the collision fixed point: uniform family, single-factor band, uniform window; c1's value stays sourced","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","transmission":"Gamma(c1)/Gamma(0) = gamma_1(c1)/gamma_1(0) = u_c/u_0 exactly: c1 enters only gamma_1's logarithm; all other Gate-717 factors are c1-free","uniqueness":"strict monotonicity bracketed and residual < 1e-12 across the c1 x N grid","window_uniform":"six-tier hierarchy with diverging gaps for |c1| <= 5 at N = 160, 640, 2560"}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `1b8bdf0255407a0f66a113a9b7b77dfd5c2e4465bb0046df1c6a982afbee838e`;
- evaluation-proof SHA-256: `2174be9439032b0d5fdad4429babdb330dd29bddbe375196d395cec815636f3e`;
- script SHA-256: `7c3fecc12e7026ef92393b94cfdaaf65d9591cecfefe572755394909690c6981`;
- payload SHA-256: `783f6d993f461e467fa30dd0a90bb00139763bb4e5a83981a4f1c40276b1a99e`;
- common semantic ID: `sc721-783f6d993f461e467fa3`;
- certificate totals: **13/13 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT B -- NLL BAND STRUCTURED: THE FIXED POINT EXISTS AND IS UNIQUE FOR EVERY |C_1| <= 5; THE WHOLE NLL DEPENDENCE OF THE REASSEMBLED RATE IS THE SINGLE FACTOR U_C/U_0 = 1 + C_1/L + O(C_1^2/L^2); THE WINDOW SURVIVES UNIFORMLY; THE VALUE OF C_1 REMAINS THE ONE SOURCED NUMBER OF THE BATH CHAIN, WITH ITS COMPACT CORRECTION OPEN**.
