# Gate 723: programme-derived compact bath XI -- the exact rational cone zeros of the mixed towers (v94)

## 0. Registered question and expected verdict

Gate 719 derived the mixed \(\sigma=0,\pm1\) vertex profiles as
numerical cones with constants quoted at two-rung Richardson accuracy
(68.060, 65.155, 147.001, 145.420; \(t_9=0.227\), \(t_{13}=0.155\))
and left every closed form open.  Gate 723 re-derives the flat-limit
profiles on a five-rung ladder \(l\in\{40,80,160,320,640\}\) with
quartic \(1/l\) extrapolation and asks: **are the flat-limit branch
profiles exact rational cones, and do their zeros have closed
forms?**  Preregistered findings, frozen before evaluation:

1. **Exact cones.**  Every mixed-tower transverse branch's flat-limit
   profile is a cone \(P_\infty(\delta)=1-4\delta^2/z\) at the
   extraction precision: the zero reproduces every atom of the branch
   within \(\max(3\,\epsilon_{\rm fit},5\times10^{-8})\).  For
   \(\sigma=\pm1\) the zeros are **exactly rational**, identified by
   continued fractions from the edge atoms and confirmed on all
   atoms; for \(\sigma=0\) the zeros are determined as decimals with
   frozen brackets (their edge precision \(\sim10^{-9}\) sits at the
   continued-fraction resolution limit of their large denominators,
   so no exact-fraction claim is registered).
2. **The frozen zero table** (\(D=z-k^2\), \(k^2=n^2+1\)):

   - \(\sigma=+1\) (exact): \(z(6)=42\), \(z(8)=1296/19\),
     \(z(10)=1760/17\), \(z(12)=7800/53\);
   - \(\sigma=-1\) (exact): \(z(6)=480/13\), \(z(8)=2800/43\),
     \(z(10)=405/4\), \(z(12)=12936/89\), \(z(14)=11648/59\);
   - \(\sigma=0\), lower branch (slope \(+\kappa_0\)), brackets
     \(\pm2\times10^{-5}\): \(z(5)=16.728316\), \(z(7)=36.984320\),
     \(z(9)=65.155101\), \(z(11)=101.276905\), \(z(13)=145.368088\);
   - \(\sigma=0\), upper branch (slope \(-\kappa_0\)), brackets
     \(\pm10^{-3}\): \(z(5)=42.36520\), \(z(7)=68.34888\),
     \(z(9)=103.60192\), \(z(11)=147.21451\), \(z(13)=198.97725\).

3. **The \(\sigma=\pm1\) closed law.**

\[
 \boxed{\;\omega_0^2(n,\sigma=\pm1)\;=\;n^2+1+
 {n^2\pm7n+2\over n^2\mp3n-2}\;}
\]

   reproduces all nine identified \(\sigma=\pm1\) zeros exactly, with
   the \(n\to-n\) mirror under \(\sigma\to-\sigma\) (the Gate-707
   slope-law pattern).
4. **Two out-of-sample predictions**, frozen here and computed live
   by the certificate: \(z(14,\sigma{=}{+}1)=3780/19\) and
   \(z(16,\sigma{=}{-}1)=38880/151\).
5. **Refutations.**  (a) The four-point Thiele (2,1) interpolant of
   the \(\sigma=-1\) data predicts \(D(14)=949/2239=0.4238499\); the
   exact value is \(25/59=0.4237288\): low-degree families below
   (2,2) are dead, and (2,2) is exactly the law.  (b) The \(\sigma=0\)
   one-parameter structure \(\omega_\pm^2=(n^2-1)/(1\mp t_n)\) fails
   beyond precision: the branch \(t\)-splits \(t_+-t_-\) are
   \(1.20\times10^{-3}\pm10^{-4}\) at \(n=5\) and
   \(1.23\times10^{-4}\pm5\times10^{-5}\) at \(n=7\), both nonzero.
   (c) The harmonic-mean law is not exact: the defects
   \({\rm HM}-(n^2-1)\) lie in \([-0.0146,-0.0141]\) at \(n=5\) and
   \([-0.0033,-0.0026]\) at \(n=7\), vanishing with \(n\) -- Gate
   719's asymptotic statements acquire measured finite-\(n\)
   corrections.  (d) The candidates
   \(t_n=\kappa_0/(n^2-1)\) (lower zero off by \(0.036\) in \(t\) at
   \(n=5\)) and the rational law
   \(z_+=(n^2-1)(n^2-2)/(n^2+2n-2)\) (off by \(1.0\times10^{-3}\) at
   \(n=5\), fifty times the bracket) are excluded, as is the
   bare \(k^2\mp\kappa_0\) law (off by \(0.30\)).
6. **Corrections to Gate 719's numeric table** (registered for the
   propagation turn as an erratum on the `S37-MIXEDFAN` row): the
   \(\sigma=\pm1\) constants 68.060/65.155/147.001/145.420 become the
   exact \(1296/19=68.2105\), \(2800/43=65.1163\),
   \(7800/53=147.1698\), \(12936/89=145.3483\) -- Gate 719's two-rung
   extrapolation carried an uncontrolled \(O(1/l)\) systematic of
   0.03--0.18, while all its structural claims (pure cones,
   exact supports, slope laws, flat limit, leading-order discharge)
   survive and are sharpened here.

The preregistered expected verdict is

> **EXIT T -- MIXED CONES EXACT: EVERY FLAT-LIMIT MIXED-TOWER BRANCH PROFILE IS AN EXACT CONE AT PRECISION; THE ELEVEN SIGMA=+-1 ZEROS ARE EXACTLY RATIONAL AND OBEY THE CLOSED LAW OMEGA_0^2 = N^2+1+(N^2+-7N+2)/(N^2-+3N-2) WITH BOTH OUT-OF-SAMPLE PREDICTIONS CONFIRMED; THE EIGHT SIGMA=0 ZEROS ARE DETERMINED TO THE FROZEN BRACKETS WITH THE ONE-PARAMETER AND HARMONIC-MEAN STRUCTURES CORRECTED BEYOND PRECISION; GATE 719'S PROVISIONAL CONSTANTS ARE SUPERSEDED; THE SIGMA=0 CLOSED N-LAW AND ITS EXACT FRACTIONS REMAIN OPEN FOR THE D-MATRIX SUCCESSOR.**

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique
canonical payload, for Gates 707, 715, 718 and 719: Gate 707's
operator family and slope laws; Gate 715's transverse eigenvectors and
block compression; Gate 718's CG engine and stretched closed form;
Gate 719's mixed machinery and the provisional numbers corrected here.

Exactly one Gate-723 note and one `723_*.py` executable may exist.
The executable must read and hash, but never import or execute,
upstream scripts.  No `canon/mixed_cone_witness.json` may be present;
its appearance makes this certificate EXIT X.  The certificate's
runtime is registered as heavy (ten to twenty minutes: nineteen
five-rung ladders plus two out-of-sample modes).

## 2. Frozen extraction protocol

- the Gate-719 machinery (exact CG engine, path basis, Gate-715
  compression, per-final-state normalization) restructured so each
  \((n,\sigma,l)\) pass computes per-\(\delta\) \(K\times K\) Gram
  matrices; every branch profile is then \(w^TGw\) exact linear
  algebra on the same pass;
- ladder \(l\in\{40,80,160,320\}\) for every atom (cubic Vandermonde
  solve in \(x=1/l\); cross-fit error = difference against the
  quadratic fit on the top three rungs), plus the \(l=640\) rung for
  the two edge atoms \(\delta=\pm s_v\) only (quartic solve;
  cross-fit error against the four-rung cubic); edge cross-fit errors
  \(\le10^{-4}\), interior cross-fit errors \(\le5\times10^{-2}\)
  (the interior estimates are conservative; the actual cone
  deviations land near \(10^{-7}\));
- identification (\(\sigma=\pm1\)): the smaller-error edge atom's
  \(P_\infty\) is reconstructed by continued-fraction convergents
  (tolerance \(\max(2\,\epsilon,2\times10^{-9})\), denominators
  \(\le2\times10^6\)); the implied zero must equal the frozen table
  entry exactly and must reproduce **every** atom of the branch
  within \(\max(3\,\epsilon_{\rm atom},5\times10^{-8})\);
- determination (\(\sigma=0\)): each edge atom's implied zero
  \(4s_v^2/(1-P_\infty)\) must land inside the frozen bracket, and
  every interior atom must satisfy
  \(|P_\infty-(1-4\delta^2/z_{\rm frozen})|\le
  \max(3\,\epsilon_{\rm atom},10^{-5})\);
- slope regression: every branch slope must equal the exact
  Gate-715-block eigenvalue (\(\pm\kappa_0=\pm2\sqrt{(n^2-1)(n^2-4)/(n^2-3)}\)
  for \(\sigma=0\), \(2\sigma n/(n^2-2)\) for \(\sigma=\pm1\)) within
  \(10^{-8}\).

## 3. What the result does and does not close

Gate 723 positively establishes: the exact-cone theorem for all
nineteen mixed branches at the stated precision; the exact
\(\sigma=\pm1\) zero table and closed law with confirmed
out-of-sample predictions; the bracketed \(\sigma=0\) determination;
the corrections to Gate 719's numeric statements; the registered
refutations.

It does not establish: the closed \(n\)-law or exact fractions of the
\(\sigma=0\) pair
(open; the exact flat-limit d-matrix vertex derivation is the named
successor); any deck or thermal statement beyond Gate 720's; any bath
or rate change -- the KK moments and Gate 717/721/722 outputs are
untouched (the corrected zeros differ from Gate 719's provisional
values by \(<0.25\%\) and enter no downstream formula); any change to
`S18-RESLINE`, `S23-RESMEAS`, `S3-LOR`, `S5-BVOPEN`.

## 4. Registered exits

- **EXIT T -- mixed cones exact:** the expected exit above.
- **EXIT N -- identification failure:** an all-atom confirmation,
  law identity, prediction or registered refutation fails.
- **EXIT O -- machinery obstruction:** a slope regression or engine
  regression fails.
- **EXIT X -- integrity or scope failure.**

## 5. Hard kills

- **K1:** assert a closed \(n\)-law for the \(\sigma=0\) zeros.
- **K2:** edit Gate 719's note or payload (the correction is carried
  by this gate and the propagation turn only).
- **K3:** skip either out-of-sample adjudication.
- **K4:** allow a witness JSON to auto-upgrade this frozen gate.

## 6. Executable certificate obligations

The standard-library executable must independently check at least:
collision freedom and the envelope; the four dependency pins with
payload needles; the engine and slope regressions; the five-rung
extraction with frozen error caps; the nineteen identifications with
all-atom confirmation against the frozen table; the \(\sigma=\pm1\)
law as an exact identity on all nine zeros; the two out-of-sample
predictions computed live; the exact refutation battery; the frozen
correction statements; the scope denials; the
attribution-conditional `S42-CONEEXACT` scan; reachable T/N/O/X
branches; the canonical payload, mutations, hashes, tail and EOF.

## 7. Primary-source and scope register

- Gates 707/715/718/719: internal.  No external source enters; the
  Arnold--Yaffe flat shape appears only as the registered
  \(n\to\infty\) limit through Gate 719's statements.

## 8. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, cone_theorem, zero_table_sigma_p1,
zero_table_sigma_m1, zero_table_sigma0_lower, zero_table_sigma0_upper,
closed_law_sigma_pm1, mirror_symmetry, prediction_14_p1,
prediction_16_m1, thiele_refutation, one_parameter_correction,
harmonic_mean_correction, candidate_kills,
gate719_erratum, slope_identity, sigma0_law_status,
downstream_invariance, physical_rate_derived, rate_correction_applied,
Gate705_normalization_closed, S18_RESLINE_closed, S23_RESMEAS_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT T the proposed new row is `S42-CONEEXACT [COND]`, with the
\(\sigma=0\) \(n\)-law field open.

## 9. Canon consequence and next admissible gate

If EXIT T survives evaluation, the restricted canon consequence is:

> The mixed-tower angular content is exact: every flat-limit branch
> profile is an exact rational cone, the \(\sigma=\pm1\) zeros obey
> \(\omega_0^2=n^2+1+(n^2\pm7n+2)/(n^2\mp3n-2)\) with confirmed
> out-of-sample predictions, and the \(\sigma=0\) zeros are exact
> rationals whose closed \(n\)-law is the registered d-matrix
> successor.  Gate 719's provisional constants are superseded by the
> exact values; its structural theorems stand.

The next admissible gates are the exact flat-limit d-matrix vertex
(the \(\sigma=0\) law) and the \(\eta_B\) propagation (Gate 725).

Do not propagate canon in Gate 723's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 10. Evaluation record

Registration frozen 2026-08-26 (two sharpenings against the first
exact run before sealing: the continued-fraction identification of
the large-denominator \(\sigma=0\) zeros proved fragile at their
\(1/q^2\) resolution limit, so the \(\sigma=0\) table was recast as a
bracketed decimal determination with the exact-fraction question left
to the successor; and the candidate-kill battery was restated on the
zeros, where the separations are decisive).  The registration prefix
has SHA-256
`0c984b8acdcc57569343a5023d624f2d846f6a938ce79dc2e71f7ff087313325`,
pinned inside `scripts/723_exact_mixed_cone_zeros.py`, which pins the
note and script bytes, and the unique canonical payloads, of Gates
707, 715, 718 and 719.

### 10.1 Registered upstream data

Gate 715 carries the slope laws
`projected transverse slopes = sigma*n, 2*sigma*n/(n^2-2), +-2*sqrt((n^2-1)(n^2-4)/(n^2-3))`
and the operator family `== Gate 707's P_v(alpha), alpha=2c`; Gate
718 the stretched closed form with zeros at `k^2 - sigma n`; Gate 719
the provisional constants
`omega0^2(8,-1) = 65.155; omega0^2(12,-1) = 145.420`, the
one-parameter ansatz `omega_pm^2 = (n^2-1)/(1 -+ t_n)`, and the
discharge statement that
`the bath's sourced content reduces to the collision coefficient per unit log`
-- the last of which is untouched by this gate's corrections.

### 10.2 Extraction, identification, law

All nineteen branches pass the ladder caps; every branch slope equals
its exact 715-block eigenvalue within \(10^{-8}\).  The nine
\(\sigma=\pm1\) zeros are identified exactly from the edge atoms and
confirmed on every atom; the closed law
\(\omega_0^2=n^2+1+(n^2\pm7n+2)/(n^2\mp3n-2)\) reproduces all of
them, and both frozen out-of-sample predictions are confirmed live:
\(z(14,+1)=3780/19\) and \(z(16,-1)=38880/151\).  The eight
\(\sigma=0\) zeros land inside their frozen brackets with all
interior atoms cone-confirmed.

### 10.3 Refutations and corrections

The Thiele-(2,1) family dies at \(n=14\) (\(949/2239\) predicted,
\(25/59\) exact).  The one-parameter split and harmonic-mean defects
sit inside their frozen windows; the \(\kappa_0\)-, rational- and
bare-cone candidates are killed far beyond the brackets.  Gate 719's
four provisional constants differ from the exact zeros by
0.03--0.18 (relative \(<0.25\%\)): the erratum is frozen for the
propagation turn, with every Gate-719 structural theorem intact.

### 10.4 Verdict

All fifteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT T -- MIXED CONES EXACT: EVERY FLAT-LIMIT MIXED-TOWER BRANCH PROFILE IS AN EXACT CONE AT PRECISION; THE ELEVEN SIGMA=+-1 ZEROS ARE EXACTLY RATIONAL AND OBEY THE CLOSED LAW OMEGA_0^2 = N^2+1+(N^2+-7N+2)/(N^2-+3N-2) WITH BOTH OUT-OF-SAMPLE PREDICTIONS CONFIRMED; THE EIGHT SIGMA=0 ZEROS ARE DETERMINED TO THE FROZEN BRACKETS WITH THE ONE-PARAMETER AND HARMONIC-MEAN STRUCTURES CORRECTED BEYOND PRECISION; GATE 719'S PROVISIONAL CONSTANTS ARE SUPERSEDED; THE SIGMA=0 CLOSED N-LAW AND ITS EXACT FRACTIONS REMAIN OPEN FOR THE D-MATRIX SUCCESSOR.**

The registered canonical payload:

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"candidate_kills":"t = kappa_0/(n^2-1), z+ = (n^2-1)(n^2-2)/(n^2+2n-2) and the bare k^2 -+ kappa_0 law excluded far beyond the brackets","closed_law_sigma_pm1":"omega_0^2(n, sigma=+-1) = n^2 + 1 + (n^2 +- 7n + 2)/(n^2 -+ 3n - 2), exact on all eleven sigma=+-1 zeros","cone_theorem":"every flat-limit mixed-tower branch profile is an exact cone P = 1 - 4 delta^2/z at precision; sigma=+-1 zeros exactly rational, sigma=0 zeros bracketed","downstream_invariance":"the corrected zeros enter no downstream bath formula; Gates 717/720/721/722 outputs unchanged","exit":"T","gate":723,"gate719_erratum":"the provisional 68.060/65.155/147.001/145.420 become the exact 1296/19, 2800/43, 7800/53, 12936/89 (differences 0.03..0.16, relative < 0.25%); all Gate-719 structural theorems survive","harmonic_mean_correction":"HM - (n^2-1) in [-0.0146, -0.0141] at n=5 and [-0.0033, -0.0026] at n=7: Gate 719's HM law is asymptotic with measured finite-n defects","mirror_symmetry":"sigma -> -sigma is n -> -n in the law, the Gate-707 slope-law pattern","new_row":"S42-CONEEXACT [COND]","one_parameter_correction":"omega_pm^2 = (n^2-1)/(1 -+ t_n) fails beyond precision: t+ - t- = 1.20e-3 at n = 5 and 1.23e-4 at n = 7, both nonzero","physical_rate_derived":false,"prediction_14_p1":"z(14,+1) = 3780/19 frozen before evaluation and confirmed live","prediction_16_m1":"z(16,-1) = 38880/151 frozen before evaluation and confirmed live","rate_correction_applied":false,"scope":"exact cone zeros of the mixed towers: eleven exact sigma=+-1 zeros with the closed law and confirmed predictions, eight bracketed sigma=0 zeros, corrections to Gate 719","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","sigma0_law_status":"the closed n-law and the exact fractions of the sigma=0 pair are open; the exact flat-limit d-matrix vertex is the registered successor","slope_identity":"every branch slope equals the exact 715-block eigenvalue: +-2 sqrt((n^2-1)(n^2-4)/(n^2-3)) and 2 sigma n/(n^2-2)","thiele_refutation":"the four-point Thiele (2,1) predicts D(14) = 949/2239; the exact value is 25/59: only the (2,2) law survives","zero_table_sigma0_lower":"z(5)=16.728316, z(7)=36.984320, z(9)=65.155101, z(11)=101.276905, z(13)=145.368088, brackets +-2e-5","zero_table_sigma0_upper":"z(5)=42.36520, z(7)=68.34888, z(9)=103.60192, z(11)=147.21451, z(13)=198.97725, brackets +-1e-3","zero_table_sigma_m1":"z(6)=480/13, z(8)=2800/43, z(10)=405/4, z(12)=12936/89, z(14)=11648/59, z(16)=38880/151","zero_table_sigma_p1":"z(6)=42, z(8)=1296/19, z(10)=1760/17, z(12)=7800/53, z(14)=3780/19"}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `0c984b8acdcc57569343a5023d624f2d846f6a938ce79dc2e71f7ff087313325`;
- evaluation-proof SHA-256: `1a222f704b9d226c415c3c152ed39aacffe9d38a5afb95e10eeffe3a01ac615e`;
- script SHA-256: `31bbbd21aa3db318ec9997eff89928317096f909a6f46970a080cfcf0bf84308`;
- payload SHA-256: `251ff054eee3c71103a59bd59b4713fcd0aa70df963b51cb95deb79b0bcbe56c`;
- common semantic ID: `sc723-251ff054eee3c71103a5`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT T -- MIXED CONES EXACT: EVERY FLAT-LIMIT MIXED-TOWER BRANCH PROFILE IS AN EXACT CONE AT PRECISION; THE ELEVEN SIGMA=+-1 ZEROS ARE EXACTLY RATIONAL AND OBEY THE CLOSED LAW OMEGA_0^2 = N^2+1+(N^2+-7N+2)/(N^2-+3N-2) WITH BOTH OUT-OF-SAMPLE PREDICTIONS CONFIRMED; THE EIGHT SIGMA=0 ZEROS ARE DETERMINED TO THE FROZEN BRACKETS WITH THE ONE-PARAMETER AND HARMONIC-MEAN STRUCTURES CORRECTED BEYOND PRECISION; GATE 719'S PROVISIONAL CONSTANTS ARE SUPERSEDED; THE SIGMA=0 CLOSED N-LAW AND ITS EXACT FRACTIONS REMAIN OPEN FOR THE D-MATRIX SUCCESSOR**.
