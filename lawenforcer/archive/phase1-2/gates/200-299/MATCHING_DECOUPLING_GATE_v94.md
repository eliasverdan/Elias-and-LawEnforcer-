> # PARTLY STALE — the quartic target is obsolete (SC261–SC262)
> **Withdrawn:** the `0.0286` target, which used the superseded
> `M_KK = 10^13` threshold; the constrained MM trace has no radial
> determinant. See the recovery update below. **Stands:** the verdict — Gate 6
> does not close the advertised coefficient predictions, and the fallback EFT
> reading in which unmatched Wilson coefficients are treated as inputs.

# Matching and decoupling gate (SC260)

## Verdict

Gate 6 does **not** close the programme's advertised coefficient predictions.
It does produce a consistent fallback EFT interpretation:

1. the reduced Lorentzian theory of Gates 1--5 remains a valid perturbative
   EFT if every unmatched real Wilson coefficient is treated as an input; but
2. the present metric-bundle spectral calculations do not supply a complete,
   scheme-independent matching map from a unitary microscopic theory to those
   coefficients.

The main numerical casualty is the Morse-trace Higgs threshold.  The spectral
gap \(189\) is a valid property of the auxiliary Morse operator, but the claimed

\[
\Delta\lambda_{\rm tr}
=\frac{31}{36}\frac{\log 189}{16\pi^2}
\]

is not currently a Wilson coefficient of the physical EFT.  The wrong-sign
trace mode was removed at Gate 5, no positive or constrained microscopic
replacement has been constructed, and the required heavy--light Hessian is not
derived.  Consequently the Higgs-mass closure and every downstream result
using this threshold are conditional matching hypotheses.

## 1. Gate-6 acceptance test

At a declared loop order \(L\), operator dimension \(D\), and matching scale
\(\mu_m\), a coefficient counts as matched only if all of the following are
given:

1. a nonredundant basis of \(H^0_{\rm loc}(s\mid d)\), including normalization
   conventions and the active fields on each side of every threshold;
2. a unitary microscopic or higher-energy theory with a common domain and
   ordinary physical involution;
3. its complete heavy/light quadratic operator and interaction vertices;
4. equality of a sufficient set of renormalized amplitudes, background
   vertices, or observables in one stated scheme at \(\mu_m\);
5. finite counterterm conditions fixing the scheme-dependent local pieces;
6. cancellation of gauge-parameter, regulator, and matching-scale dependence
   in observables through the claimed order;
7. a decoupling remainder in powers of \(E/M_{\rm omitted}\), not merely
   \(E/\Lambda\); and
8. Hermitian coefficients for self-adjoint operators.

This is the standard logic of one-loop EFT matching: the heavy-field Hessian
and its mixed heavy/light blocks generate a local effective action, which is
then reduced to an operator basis and run below the threshold.  A spectrum or
determinant without the interaction blocks does not determine the Wilson
coefficients.

## 2. The operator basis is not yet a numerical Wilson ledger

SC256 proves that the counterterm space is finite at every fixed order, but it
does not choose a complete basis or fix its coefficients.  SC254 is even more
explicit: its master action permits *any* even local invariant action on the
field complex.  In particular, the following independent data remain
unmatched in the reduced theory:

- the renormalized Einstein, compact Yang--Mills and coset normalizations;
- the full \(\nu\) mass and quartic tensors and scalar curvature couplings;
- the matter and adjoint Yukawa tensors;
- the repaired Shiab and \(T\)-tensor interaction coefficients;
- the cosmological/vacuum coefficient;
- every higher-dimensional representative retained at the chosen \(D\).

The monolith itself states that \(y_1,y_2\) and the regulated fibre
normalization are not computed.  The spectral-action ratios are conditional on
an absolute fibre integral and cutoff-function moments, precisely the global
objects the selected relative-vacuum branch no longer claims.  They may be
used as matching ansatzes, not as already fixed physical coefficients.

## 3. Trace spectrum versus physical matching

SC106 establishes a useful spectral fact:

\[
E_1=p(2q-p)=189
\]

for the auxiliary Morse/Witten operator.  It also defines the normalized
spectral factor \(D_{\rm tr}=189^{-1/11}\).  Neither statement by itself fixes
a local EFT coefficient.

The relevant one-loop object would have to start from a healthy microscopic
quadratic form

\[
\Gamma^{(2)}_{\rm UV}=
\begin{pmatrix}
P_{\rm light} & B\\
B^* & P_{\rm heavy}
\end{pmatrix},
\]

with the induced light action obtained from the Schur complement and the
heavy determinant.  The blocks \(B\), their normalization, and the physical
meaning of \(P_{\rm heavy}\) determine the answer.  Gate 5 showed that the
literal trace block has the wrong Lorentzian residue, so it cannot be used as
that microscopic heavy sector.  Merely deleting it is consistent, but then
its threshold coefficients are free until a unitary parent or constrained
elimination supplies them.

Thus:

- \(189\) remains a derived auxiliary spectral gap;
- \(D_{\rm tr}\) remains a conditional spectral normalization;
- neither is presently a matched physical threshold or absolute-scale input.

## 4. Why the Higgs threshold fails

There are four independent defects.

### 4.1 The heavy--light coupling is absent

The monolith writes

\[
\mathcal L_{\rm tr}(H)
=-\partial^2+\Lambda^2\Delta_W+\mathcal V_4(H).
\]

An operator has mass dimension two whereas \(|H|^4\) has dimension four, so an
additional coefficient of dimension \(-2\) is required.  Its value and sign
are not derived.  More generally a threshold from
\(M^2(H)=M^2+\kappa |H|^2+\cdots\) is proportional to \(\kappa^2\); the mass
ratio \(M^2/\Lambda^2=189\) cannot fix it.

### 4.2 The verifier computes a different interaction

SC136 evaluates the logarithmic slope of a scalar bubble after assuming
\(M^2\mapsto M^2+\kappa|H|^2\).  The monolith instead inserts a quartic
\(\mathcal V_4(H)\) directly into the trace operator.  The former contributes
through the quadratic term in the log-determinant expansion; the latter
contributes through the linear term.  They are not the same matching problem,
and neither calculation derives the missing coupling.

### 4.3 Weyl weight does not determine the coupling

For a canonical four-dimensional scalar, under the combined Weyl
transformation \(g_{\mu\nu}\mapsto e^{2\sigma}g_{\mu\nu}\),
\(H\mapsto e^{-\sigma}H\), the density \(\sqrt{|g|}|H|^4\) has net weight
zero.  This covariance statement constrains possible terms; it does not fix a
numerical vertex between an independent fibre trace coordinate and \(H\).
Whether \(H\) is held fixed, canonically rescaled, or mixed with the fibre
coordinate must be read from the actual normalized Hessian.

The formula

\[
C(w)=1-\frac{|\rho|^2}{wd}
\]

is inserted in SC136.  The script verifies the arithmetic
\(C(4)=31/36\), but does not derive this map from a heat coefficient with a
specified heavy--light operator.  The fact that the singlet transform has gap
\(|\rho|^2=5\) therefore does not establish the factor \(31/36\).

### 4.4 The finite quartic counterterm is unfixed

The logarithmic UV slope can be universal while the renormalized quartic at a
matching scale is shifted by an allowed finite local counterterm
\(\delta\lambda |H|^4\).  No physical matching observable or normalization
condition fixes that finite part.  Selecting the Witten gap and \(31/36\)
because their sum reaches the pre-existing target \(0.0176\) is a closure
test against the target, not a target-independent derivation.

Accordingly, \(m_H\simeq125\)--126 GeV is not forward-derived by this chain.
It is conditional on adopting \(\Delta\lambda_{\rm tr}\) as a matching input
and on the independently open electroweak scale.

## 5. Wilson/Casimir determinant and the absolute scale

The relative Wilson-line calculation contains genuine conditional
information: after a fixed subtraction, a holonomy-dependent energy
difference and its sign can be computed within the committed shifted-tower
model.  But:

- the model-to-actual-quotient identification is explicitly still a Layer-B
  assumption;
- local vacuum and gauge counterterms must be fixed in one scheme;
- the absolute normalization used to turn \(D_{\rm CW}D_{\rm tr}\) into
  \(\Lambda_{\det}\) is not supplied by the local relative EFT; and
- SC104 already shows that earlier central values were back-solved or
  calibrated, while later values are exact only inside the committed tower
  model.

Therefore the holonomy-dependent sign/rational within that model is
**conditional model data**.  The four-digit absolute cutoff and quantities
slaved to it are not parameter-free EFT predictions.

## 6. Pati--Salam matching is not closed

SC198 computes a zeta-regularized oscillatory fermion-tower sum, but also
records that:

1. the physical vector-tower reading diverges;
2. setting its contribution to zero is a definitional \(b_0=0\) bookkeeping
   commitment;
3. the gluino exclusion is a spectrum decision; and
4. the instanton term is imported rather than obtained in the same matching
   calculation.

There is also an unresolved sign inconsistency in the monolith: the displayed
instanton shift is labelled \(+0.018\) and said to increase the matching
quantity, while the following proof says the shift is negative; SC198 uses
\(-0.017\).  Until the matched observable, active spectrum, counterterm
scheme, and sign are fixed together, the reported
\(\delta\alpha_4^{-1}(M_3)=0.00\pm0.05\) is a conditional prescription, not a
closed physical threshold.

Downstream sub-percent claims such as the \(m_\mu/m_e\) concordance inherit
this conditionality as well as their already named empirical anchors.

## 7. Correct decoupling domain

The first omitted threshold, not the formal cutoff, controls a fixed-field
EFT.  The finite SC254 complex omits the \(S^3/T^*\) KK tower, while the
programme gives

\[
M_3=5.61\times10^9\ {\rm GeV},\qquad
\Lambda=7.46\times10^{14}\ {\rm GeV},\qquad
\frac{M_3}{\Lambda}=7.52\times10^{-6}.
\]

Hence the Gates 1--5 local theory with that field list is a single EFT only
for \(E\ll M_3\).  At \(E\sim M_3\) the first tower modes become active; above
it one needs a new field complex and threshold matching.  The statement
\(E/\Lambda<1\) is necessary but not sufficient.

For the excluded trace scale \(M_X=\sqrt{189}\Lambda\), a healthy UV parent
would generate an analytic derivative expansion with a first kinematic
remainder of order

\[
\frac{E^2}{M_X^2}=\frac1{189}\frac{E^2}{\Lambda^2},
\]

but its unsuppressed relevant and marginal threshold shifts still require
matching.  No decoupling theorem determines those constants without the
microscopic interactions.

## 8. Adjudicated coefficient ledger

| Claim | Gate-6 status | What actually survives |
|---|---|---|
| Morse gap \(189\) | derived spectral datum | auxiliary operator spectrum |
| \(D_{\rm tr}=189^{-1/11}\) | conditional | chosen spectral normalization, not a Wilson coefficient |
| \(\Delta\lambda_{\rm tr}\) | unsupported as matching | free real quartic threshold until a healthy parent is matched |
| \(m_H\simeq125\)--126 GeV | conditional/retrodictive | follows after inserting the threshold and measured \(v\) |
| shifted-tower \(V_{\rm CW}=977/1944\) | conditional model-exact | valid inside the committed tower ansatz |
| absolute \(\Lambda_{\det}\) | calibrated/conditional | EFT scale input, not fixed by local relative matching |
| \(M_3/\Lambda\), \(M_X/\Lambda\) | conditional ratios | follow once the spectral model and \(\Lambda\) are adopted |
| PS \(0.00\pm0.05\) | unresolved prescription | requires active-spectrum and sign closure |
| \(g,f,\kappa,y_1,y_2\), scalar tensors | unmatched | ordinary real EFT parameters |
| discrete representation/anomaly facts | unaffected | not Wilson-coefficient claims |

## 9. Minimal route to close Gate 6

Gate 6 can be closed in either of two honest ways.

### Predictive route

1. Freeze a truncation, for example one loop and a nonredundant basis through
   dimension six, separately below and above \(M_3\).
2. Supply a positive-metric or constrained microscopic trace sector; do not
   restore the wrong-sign scalar as a particle.
3. Derive the complete normalized heavy/light Hessian, including mixed
   blocks, ghosts and Jacobians.
4. Match a sufficient set of renormalized light 1PI vertices in one declared
   scheme at each threshold.
5. Run the coefficients and verify matching-scale, gauge-parameter and
   regulator independence of named observables.
6. Resolve the PS vector spectrum and instanton sign in the same convention.
7. State errors in \(E/M_3\), \(E/M_X\), loop order and operator dimension.

### Nonpredictive but consistent route

Declare every unmatched coefficient to be a measured EFT parameter and remove
the associated forward-prediction language.  This preserves the local,
anomaly-free, unitary EFT of Gates 1--5 below its first omitted threshold, but
it does not preserve the determinant-derived Higgs, absolute-scale, or
sub-percent matching claims.

## Final status

**Gate 6 is open.**  The obstruction is not a failure of EFT existence; it is
the absence of a complete physical matching map.  The present scripts contain
valuable spectral and consistency calculations, but a matching formula cannot
be made physical by arithmetic closure against a desired low-energy target.

> **Recovery update (SC261--SC262):** the constrained MM trace has no radial
> determinant, and the old \(0.0286\) target used the obsolete
> \(M_{\rm KK}=10^{13}\) threshold.  At the actual \(M_3\), the provisional
> requirement is \(0.0156\)--\(0.0169\), which the old trace number overshoots.
> The exact positive-norm broken-\(SU(4)\) relative KK block gives only
> \(|\Delta\lambda|=5.25\times10^{-4}\) and has \(Z_\Delta(0)=-4\), so it
> cannot close the gap or remove the finite matching condition.  The
> predictive Higgs route is therefore exhausted within the retained field
> content.

> **Pati--Salam recovery update (SC263):** physical matching requires two
> threshold coordinates,
> \(\Delta_L=\alpha_{2L}^{-1}-\alpha_4^{-1}\) and
> \(\Delta_R=\alpha_{2R}^{-1}-\alpha_4^{-1}\), because the selected Wilson
> background has \(W_L=I\) but \(W_R\ne I\).  The claimed Q8-supported
> SU(2) correction conflicts with the selected representation, which factors
> through \(T^*/Q_8\).  Propagating the paper's own SU(4) instanton ansatz from
> its retired action \(S=9.63\) to the active \(g(M_3)=0.663\) changes the
> magnitude from \(0.0188\) to \(0.0970\), destroying the SC198 cancellation.
> More basically, the inserted \(D=e^{-V_{\rm CW}}\) is a Casimir
> vacuum-energy proxy, not a derived instanton fluctuation determinant or
> background-\(F^2\) coefficient.  The PS route therefore also closes
> negative with the retained data.

> **Final adjudication (SC264):** Gate 6 separates into two propositions.
> **G6-C is conditionally closed:** the reduced relative-vacuum Lorentzian EFT
> is a consistent theory for \(E\ll M_3\) if every unmatched Wilson
> coefficient is declared to be a real renormalized input.  **G6-P remains
> open:** those coefficients are not forward-derived from the metric-bundle
> stack.  No complete above-\(M_3\) field complex and matching functional is
> presently supplied.  This split prevents EFT existence from being mistaken
> for determinant predictivity.

Primary references:

- [Henning--Lu--Murayama, *How to use the Standard Model effective field
  theory*](https://arxiv.org/abs/1412.1837)
- [Henning--Lu--Murayama, *One-loop Matching and Running with Covariant
  Derivative Expansion*](https://arxiv.org/abs/1604.01019)
- [Ferreiro--Nadal-Gisbert--Navarro-Salas, decoupling in curved
  spacetime](https://arxiv.org/abs/2104.14318)
- [Aebischer--Kumar--Straub, Wilson-coefficient matching and
  running](https://arxiv.org/abs/1804.05033)
- [Donoghue, EFT treatment of quantum gravity](https://arxiv.org/abs/1209.3511)

## Reproduction

```powershell
python scripts/260_matching_decoupling_gate.py
```
