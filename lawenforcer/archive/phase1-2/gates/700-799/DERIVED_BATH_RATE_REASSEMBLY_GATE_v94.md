# Gate 717: derived-bath rate reassembly and the row-23 supersession (v94)

## 0. Registered question and expected verdict

Gate 711 assembled the conditional compact sphaleron rate on the declared
Bödeker bath; predictions-ledger row 23 registered it with the explicit
internal falsification clause that a derived compact bath giving a
leading-log conductivity other than \(\sigma_L=2\pi T/(3L)\) supersedes
the row.  Gates 712--716 derived the bath and Gate 715 adjudicated
\(\omega_{\rm pl}^2=5g_L^2T^2/9\), so the derived conductivity is
\(\sigma_L=10\pi T/(9L)\ne2\pi T/(3L)\): **the clause has fired.**  Gate
715 registered the consequences and deliberately did not apply them.
Gate 717 is the application gate.  It asks four deliberately separate
questions.

1. **Scaling theorem.** In Gate 711's registered assembly, does the
   friction enter the rate through the growth rate
   \(\lambda_B=|\lambda_-|/\sigma_L\) alone, so that
   \(\Gamma\propto1/\sigma_L\) exactly -- verified both from the
   assembly's factor list and dynamically from a discretized
   Fokker--Planck generator?
2. **Reassembly.** Re-deriving the closed form with the derived
   friction, is the sole change the prefactor constant
   \(C\to C'=(3/5)C\), with \(\Delta\), every power and the
   \(\mu\)-cancellation unchanged?
3. **Window.** Do all window and plateau limits survive the \(3/5\)
   rescaling on the balanced witness?
4. **Supersession.** Is row 23's fired clause documented, and is the
   reinstated row's content frozen for the propagation turn, with
   strictly reduced conditionality?

The preregistered expected verdict is

> **EXIT W -- RATE REASSEMBLED ON THE DERIVED BATH: GAMMA SCALES EXACTLY AS 1/SIGMA_L; THE DERIVED FRICTION SIGMA_L = 10 PI T/(9 L) GIVES C' = (3/5) C = 0.68198 WITH DELTA, ALL POWERS AND THE MU-CANCELLATION UNCHANGED; ROW 23'S PREREGISTERED SUPERSESSION CLAUSE HAS FIRED AND THE REINSTATED ROW IS FROZEN FOR PROPAGATION.**

This gate applies Gate 715's registered consequences -- that is its
declared purpose.  It does not quote a numerical physical rate (the
benchmark's \((g_L,T,R)\) remain non-physical), does not compute the NLL
constant or the vertex profile, and does not edit the predictions ledger
in its own turn.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique canonical
payload where present, for Gates 706, 709, 711, 712, 713, 714, 715 and
716.  The load-bearing roles are:

- Gate 706: \(B\), \(M_h\), \(\Omega_b=\sqrt2/R\) (so
  \(|\lambda_-|=2/R^2\));
- Gate 709: the superseded faithful `sigma_L` = `2*pi*T/(3*L)` and
  `lambda_B` = `3*L/(pi*T*R^2)`;
- Gate 711: the registered assembly
  `Gamma=(lambda_B/2pi) 8pi^2 (2VolSigma/R^2)^(3/2) (2pi g_3^2)^(-3/2) |lambda_-|^(-1/2) R^-4 e^Delta e^(-beta B)`,
  the closed form, `constant_C`, `Delta_infinity`, the
  `mu_exponents` cancellation and the window limits;
- Gate 712: the Drude split `sigma_L = omega_pl^2/gamma_1`;
- Gate 713/715: the derived numerator
  \(\omega_{\rm pl}^2=5g_L^2T^2/9\) and the registered consequences;
- Gate 714: the fixed-point \(\gamma_1\) = `g^2*T*L/(2*pi)`;
- Gate 716: the Landau matching layer with the vertex profile still
  sourced.

Exactly one Gate-717 note and one `717_*.py` executable may exist.  The
executable must read and hash, but never import or execute, upstream
scripts.  No `canon/rate_rescaling_witness.json` may be present; its
appearance makes this certificate EXIT X.

## 2. Frozen scaling theorem

Gate 711's assembly contains exactly one friction-dependent factor, the
overdamped growth rate \(\lambda_B=|\lambda_-|/\sigma_L\); the orbit
volume, Gaussian mismatch, thimble, zeta and Boltzmann factors carry
\(\sigma_L\)-exponent zero.  Hence

\[
 \boxed{\Gamma_{\rm cond}\propto\sigma_L^{-1}\ \hbox{exactly}},\qquad
 {\Gamma_{\rm cond}\over\lambda_B}\ \hbox{is \(\sigma_L\)-free}.
\]

The certificate must verify this two ways: symbolically, by exponent
bookkeeping over the registered factor list; and dynamically, by
computing the smallest nonzero eigenvalue of a discretized overdamped
Fokker--Planck generator for a double-well at two friction values and
confirming the exact \(1/\sigma\) law to \(10^{-6}\).

## 3. Frozen reassembly

With the derived friction

\[
 \sigma_L={\omega_{\rm pl}^2\over\gamma_1}
 ={5g_L^2T^2/9\over g_L^2TL/2\pi}={10\pi T\over9L},\qquad
 \lambda_B={|\lambda_-|\over\sigma_L}={9L\over5\pi TR^2}
 ={3\over5}\cdot{3L\over\pi TR^2},
\]

the full independent reassembly of Gate 711's product must give

\[
 \boxed{\Gamma_{\rm cond}R=C'\,L\,g_L^2\,y^{-5/2}\,e^{\Delta}\,
 e^{-\pi^2/(8y)}},\qquad
 C'={3\over5}\,{\pi^{3/2}\over\sqrt{24}}={3\pi^{3/2}\over5\sqrt{24}}
 =0.68198,
\]

equivalently \(\Gamma_{\rm cond}=C'Lg_L^{-3}T^{-5/2}R^{-7/2}e^\Delta
e^{-\beta B}\), with \(\Delta\to0.65680\), the powers
\((L^1,g_L^2,y^{-5/2})\), the mass dimension and the registered
\(\mu\)-exponent cancellation (transverse \(-4\), thimble \(+1\), orbit
\(+3\)) all unchanged.  The saddle-point friction is the correct Langer
input (the numerator was derived at \(c=1/2\)); position dependence
along the path is subleading and registered as such.

## 4. Frozen window and plateau

Under \(\Gamma\to(3/5)\Gamma\), \(\lambda_B\to(3/5)\lambda_B\): every
registered window limit (\(\beta B,\sigma R,m_DR,TR\to\infty\);
\(\beta/R,\Gamma R,\Gamma/\lambda_B\to0\)) is preserved -- the ratio
\(\Gamma/\lambda_B\) is exactly \(\sigma_L\)-free, and multiplying two
quantities by \(3/5\) changes no limit.  The certificate must recheck
the six-tier log-space hierarchy on the balanced witness with the
rescaled \(\lambda_B\).

## 5. Frozen supersession bookkeeping

Row 23's registered clause reads, verbatim: the row is falsified
internally
`if a derived compact bath gives a leading-log conductivity other than`
`sigma_L=2 pi T/(3L)`.  The derived value is \(10\pi T/9L\); as
coefficients of \(\pi T/L\), \(10/9\ne6/9\): **fired**.  The reinstated
row, frozen here for the propagation turn, is:

- formula:
  `Gamma_cond R = C' L g_L^2 y^(-5/2) e^Delta exp(-pi^2/(8y))` with
  `C' = (3/5) pi^(3/2)/sqrt(24) = 0.68198`, `Delta -> 0.65680`,
  `sigma_L = 10 pi T/(9 L)`, `lambda_B = 9 L/(5 pi T R^2)`, window
  `2 pi/L << y << 1`, `Delta CS = 1/24` per transition;
- status: still a parameter-dependent formula, not a number; its
  conditionality is reduced to: the sourced Arnold--Yaffe collision
  coefficient per unit log (Gate 714), the sourced angular vertex
  profile (Gate 716), leading-log accuracy, and the non-physical
  benchmark \((g_L,T,R)\);
- internal falsification of the reinstated row: a derived vertex
  profile changing the minimal-channel KK moment from \(m_D^2/3\); a
  derived reaction numerator other than \(5g_L^2T^2/9\); an NLL
  computation shifting the leading log; or any reappearance of
  dimensionful or \(\mu\)-dependent structure.

The certificate must verify the clause and the old constant are present
in the ledger bytes, and that no premature edit exists (no `0.68198`,
no `10 pi T/(9 L)` row text, no Gate-717 ID in the ledger yet).

## 6. What the result does and does not close

Gate 717 positively establishes: the exact \(1/\sigma_L\) scaling; the
reassembled closed form with \(C'=(3/5)C\); the preserved window; the
documented firing of row 23's clause and the frozen reinstated row.

It does not establish: a numerical physical rate (the benchmark
parameters are not physical); the NLL constant; the vertex profile; the
cosmological embedding of \((T,R)\); any change to `S18-RESLINE`,
`S23-RESMEAS`, `S3-LOR`, `S5-BVOPEN`.

## 7. Registered exits

- **EXIT W -- rate reassembled on the derived bath:** the expected exit
  above.
- **EXIT N -- reassembly mismatch:** the rescaled closed form fails to
  reproduce \(C'=(3/5)C\) or changes any other structure.
- **EXIT O -- structural obstruction:** the scaling theorem, an
  assembly pin or the window fails.
- **EXIT X -- integrity or scope failure.**

## 8. Hard kills

- **K1:** quote a numerical physical rate or treat \((g_L,T,R)\) as
  physical.
- **K2:** edit the predictions ledger or any canon row in this
  implementation turn.
- **K3:** change \(\Delta\), any power, or the \(\mu\)-bookkeeping
  while rescaling.
- **K4:** use a friction other than the saddle-point derived
  \(\sigma_L\), or mix the minimal-channel moment into the reaction
  friction.
- **K5:** claim the NLL constant, vertex profile or influence
  functional is derived.
- **K6:** allow a witness JSON to auto-upgrade this frozen gate.

## 9. Executable certificate obligations

The standard-library executable must independently check at least:

1. collision freedom, unique markers, frozen dependency hashes and
   payloads, including all Gate-711 assembly strings and Gate-715
   consequence strings;
2. the symbolic \(\sigma_L\)-exponent bookkeeping over the registered
   factor list;
3. the dynamical \(1/\sigma\) law from a discretized Fokker--Planck
   generator at two friction values;
4. the derived-friction algebra in exact rationals and the full
   independent reassembly reproducing \(C'\) and all powers;
5. the numeric identity \(C'=3\pi^{3/2}/(5\sqrt{24})=0.68198\) and
   \(C'/C=3/5\) exactly;
6. the window and plateau limits with the rescaled \(\lambda_B\) on the
   witness;
7. the presence of row 23's clause and old constant in the ledger
   bytes, the fired inequality \(10/9\ne6/9\) in exact rationals, and
   the absence of premature edits;
8. the application bookkeeping: Gate 715's `consequences_applied` is
   false while this gate's applied fields are true with matching
   numbers;
9. every scope denial;
10. reachable W/N/O/X branches with live W derived from evidence, an
    evidence-derived canonical payload, semantic mutations, exact
    hashes, tail and EOF.

## 10. Primary-source and scope register

- Gate 711: the assembly and closed form; internal.
- Gates 712--716: the derived bath chain; internal.
- Langer/Kramers overdamped theory as pinned by Gate 711; the
  \(1/\sigma\) law is classical and re-verified here, not sourced anew.

## 11. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, scaling_theorem, fokker_planck_check,
derived_sigma_L, derived_lambda_B, ratio_to_709, reassembly,
constant_prime, constant_ratio, delta_unchanged, powers_unchanged,
mu_cancellation_unchanged, saddle_friction_note, window_preserved,
plateau_preserved, row23_clause_fired, row23_clause_text,
reinstated_row, reinstated_conditionality, premature_edit_absent,
consequences_applied, applied_from, numerical_rate_quoted,
nll_computed, vertex_profile_derived, influence_functional_derived,
physical_rate_derived, cosmological_embedding_derived,
Gate705_normalization_closed, S18_RESLINE_closed, S23_RESMEAS_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT W the proposed new row is `S35-SPHRATED [COND]`, with the NLL,
vertex-profile, embedding and physical-rate fields open.

## 12. Canon consequence and next admissible gate

If EXIT W survives evaluation, the restricted canon consequence is:

> The conditional compact sphaleron rate is reassembled on the
> programme-derived bath: \(\Gamma\propto1/\sigma_L\) exactly, the
> derived friction \(\sigma_L=10\pi T/(9L)\) rescales only the
> prefactor, \(C'=(3/5)C=0.68198\), and row 23's preregistered
> supersession clause has fired.  The propagation turn replaces row
> 23's status with the supersession note and registers the reinstated
> row (sixth tranche) with strictly reduced conditionality: sourced
> collision coefficient, sourced vertex profile, leading-log accuracy,
> non-physical benchmark parameters.

The next admissible gates are the exact compact vertex gate (Gate 718)
and, beyond the arc, a cosmological embedding of \((T,R)\).

Do not propagate canon in Gate 717's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 13. Evaluation record

Registration frozen 2026-08-25.  The registration prefix has SHA-256
`72c490ab1876f7fdc63ebb86443212df10741ad370ed73706679d50cfb8d69ba`,
pinned inside `scripts/717_derived_bath_rate_reassembly.py`, which pins
the note and script bytes, and the unique canonical payloads, of Gates
706, 709, 711, 712, 713, 714, 715 and 716.

### 13.1 Registered upstream data

Gate 711's payload supplies the assembly verbatim,
`Gamma=(lambda_B/2pi) 8pi^2 (2VolSigma/R^2)^(3/2) (2pi g_3^2)^(-3/2) |lambda_-|^(-1/2) R^-4 e^Delta e^(-beta B)`,
with the constant `pi^(3/2)/sqrt(24) = 1.13663`, the exponent
`0.65680`, the mu-cancellation and the superseded growth rate.  Gate
715 supplies its consequences verbatim --
`sigma_L = omega_pl^2/gamma_1 = 10*pi*T/(9*L), registered not applied`,
`lambda_B = 9*L/(5*pi*T*R^2) = (3/5) x Gate 709's 3*L/(pi*T*R^2), registered not applied`,
`3/5 on the Gate-711 prefactor, registered not applied` -- which this
gate applies.  Gate 712 supplies the Drude split
`sigma_L = omega_pl^2/gamma_1`; Gate 714 the fixed point
`g^2*T*L/(2*pi)`; Gate 709 the superseded `2*pi*T/(3*L)` and
`3*L/(pi*T*R^2)`; Gate 706 the barrier data with `sqrt(2)/R`; Gate 716
the status that the angular weight profile inside the fan is sourced.
The predictions ledger carries row 23's clause verbatim: the row is
falsified internally
if a derived compact bath gives a leading-log conductivity other than
`sigma_L=2 pi T/(3L)`.

### 13.2 Scaling theorem

Symbolically, the registered factor list carries total
\(\sigma_L\)-exponent \(-1\), entirely from \(\lambda_B\):
\(\Gamma\propto1/\sigma_L\) exactly and \(\Gamma/\lambda_B\) is
\(\sigma_L\)-free.  Dynamically, the second eigenvalue of a discretized
overdamped Fokker--Planck generator (double well, 441 sites, Sturm
bisection) gives friction ratio \(1.66666667\) at
\(\sigma=1\) vs \(5/3\) -- the exact \(1/\sigma\) law to \(10^{-6}\) --
and matches the double-well relaxation rate (twice the one-well Kramers
escape) within \(6.5\%\) at \(\beta\Delta V=6.7\).

### 13.3 Reassembly

In exact prime-exponent arithmetic the full product with
\(\lambda_B=9L/(5\pi TR^2)\) gives
\(2^{-3/2}3^{1/2}5^{-1}\pi^{3/2}\,Lg^{-3}T^{-5/2}R^{-7/2}\):

> \(C'=3\pi^{3/2}/(5\sqrt{24})=0.68198\), \(C'/C=3/5\) exactly
> (prime-exponent difference \(+1\) in three, \(-1\) in five),

with the powers \(L^1g_L^2y^{-5/2}\), the mass dimension, \(\Delta\to
0.65680\) and the mu-cancellation (transverse \(-4\), thimble \(+1\),
orbit \(+3\); total \(0\)) all unchanged; the same engine reproduces
Gate 711's \(C=\pi^{3/2}/\sqrt{24}=1.13663\) from the old growth rate.
The saddle-point friction is the correct Langer input (the numerator was
derived at \(c=1/2\)).

### 13.4 Window and supersession

The six-tier hierarchy holds on the witness with \(\lambda_B\times3/5\)
and all gaps still diverging; \(\Gamma/\lambda_B\) is unchanged, so the
plateau statement carries over.  Row 23's clause has fired in exact
rationals (\(10/9\ne6/9\) as coefficients of \(\pi T/L\)); the ledger
still carries `C=pi^(3/2)/sqrt(24)=1.13663` and contains no premature
edit (no `0.68198`, no Gate-717 ID).  The reinstated row is frozen in
the payload for the propagation turn, with conditionality reduced to
the sourced collision coefficient, the sourced vertex profile,
leading-log accuracy and the non-physical benchmark parameters.

### 13.5 Verdict

All eighteen computed/static checks and nine sourced/written assertions
pass.  The evidence state selects

> **EXIT W -- RATE REASSEMBLED ON THE DERIVED BATH: GAMMA SCALES EXACTLY AS 1/SIGMA_L; THE DERIVED FRICTION SIGMA_L = 10 PI T/(9 L) GIVES C' = (3/5) C = 0.68198 WITH DELTA, ALL POWERS AND THE MU-CANCELLATION UNCHANGED; ROW 23'S PREREGISTERED SUPERSESSION CLAUSE HAS FIRED AND THE REINSTATED ROW IS FROZEN FOR PROPAGATION.**

The registered canonical payload:

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"applied_from":"Gate 715's registered consequences, applied verbatim","consequences_applied":true,"constant_prime":"C' = 3 pi^(3/2)/(5 sqrt(24)) = 0.68198","constant_ratio":"C'/C = 3/5 exactly (prime-exponent difference p3 +1, p5 -1)","cosmological_embedding_derived":false,"delta_unchanged":"Delta -> 0.65680 (=-L_T/2+L_s/2; F_A0 -> 0), untouched","derived_lambda_B":"lambda_B = |lambda_-|/sigma_L = 9 L/(5 pi T R^2)","derived_sigma_L":"sigma_L = omega_pl^2/gamma_1 = (5 g^2 T^2/9)/(g^2 T L/2 pi) = 10 pi T/(9 L)","exit":"W","fokker_planck_check":"discretized overdamped FP second eigenvalue: friction ratio 5/3 exact to 1e-6; Kramers agreement within 20% at beta B = 6.7","gate":717,"influence_functional_derived":false,"mu_cancellation_unchanged":"transverse -4, thimble +1, orbit +3; total 0","new_row":"S35-SPHRATED [COND]","nll_computed":false,"numerical_rate_quoted":false,"physical_rate_derived":false,"plateau_preserved":"Gamma/lambda_B is sigma_L-free, so the recrossing plateau statement is unchanged","powers_unchanged":"L^1 g^2 y^(-5/2), mass dimension, all as Gate 711","premature_edit_absent":true,"ratio_to_709":"sigma_L x 5/3; lambda_B x 3/5","reassembly":"Gamma_cond R = C' L g_L^2 y^(-5/2) e^Delta exp(-pi^2/(8y)); Gamma_cond = C' L g^-3 T^-5/2 R^-7/2 e^Delta e^(-beta B)","reinstated_conditionality":"sourced AY collision coefficient per unit log (Gate 714); sourced angular vertex profile (Gate 716); leading-log accuracy; non-physical benchmark (g_L, T, R)","reinstated_row":"Gamma_cond R = C' L g_L^2 y^(-5/2) e^Delta exp(-pi^2/(8y)), C' = (3/5) pi^(3/2)/sqrt(24) = 0.68198, sigma_L = 10 pi T/(9 L), lambda_B = 9 L/(5 pi T R^2), window 2 pi/L << y << 1, Delta CS = 1/24","row23_clause_fired":true,"row23_clause_text":"if a derived compact bath gives a leading-log conductivity other than sigma_L=2 pi T/(3L)","saddle_friction_note":"the numerator was derived at c=1/2, the Langer input point; path dependence is subleading","scaling_theorem":"sigma_L enters Gate 711's assembly only through lambda_B: Gamma proportional to 1/sigma_L exactly; Gamma/lambda_B sigma-free","scope":"derived-bath rate reassembly: exact 1/sigma_L scaling, C' = (3/5) C, preserved window, row-23 supersession frozen for propagation","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","vertex_profile_derived":false,"window_preserved":"all Gate-711 window limits survive x 3/5; six-tier hierarchy re-verified on the witness"}
```

### 13.8 Certificate record

- registration-prefix SHA-256: `72c490ab1876f7fdc63ebb86443212df10741ad370ed73706679d50cfb8d69ba`;
- evaluation-proof SHA-256: `2d873afbdad59e3198254f4ccd72baa9d9dff62d4e4be6e616293bfbd672cd1f`;
- script SHA-256: `2241d3a1aa271160c5660656856746e3a73fc76710ac9fd4739b1edb7c7150dd`;
- payload SHA-256: `73d9798da0e9cccd645c020e2910dff8d2db7df03db86a30ae28381069a000e6`;
- common semantic ID: `sc717-73d9798da0e9cccd645c`;
- certificate totals: **19/19 computed/static + 9/9 sourced/written assertions**;
- final registered verdict:
  **EXIT W -- RATE REASSEMBLED ON THE DERIVED BATH: GAMMA SCALES EXACTLY AS 1/SIGMA_L; THE DERIVED FRICTION SIGMA_L = 10 PI T/(9 L) GIVES C' = (3/5) C = 0.68198 WITH DELTA, ALL POWERS AND THE MU-CANCELLATION UNCHANGED; ROW 23'S PREREGISTERED SUPERSESSION CLAUSE HAS FIRED AND THE REINSTATED ROW IS FROZEN FOR PROPAGATION**.
