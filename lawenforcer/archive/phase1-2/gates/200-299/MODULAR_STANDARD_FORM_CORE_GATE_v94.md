# Derived modular standard form and continuous-core gate (SC271)

## Outcome

The recommended modular research sequence has a sharp split result.

1. The physical four-channel Plancherel weight uniquely determines its
   Tomita--Takesaki modular data. No twist has to be postulated.
2. The continuous-core representation makes every real-modular-time channel
   transition bounded, so the SC270 Weyl-wall domain obstruction disappears
   **at the level of bounded perturbations in the core representation**.
3. The unchanged vacuum operator is constant in the new modular direction.
   Its nonzero spectral projections therefore have infinite trace for the
   canonical dual-covariant core trace. It is not Breuer--Fredholm there.
4. Adding the modular translation generator can remove that infinite
   degeneracy, but adds a new spectral direction and changes the operator and
   heat coefficients. Weighting or compactifying that direction instead
   reintroduces a nontracial functional or an arbitrary scale.
5. The standard-form modular conjugation is not the previously derived GHP
   charge conjugation. It exchanges the left spectral-channel algebra with
   its right opposite action; the GHP conjugation acts on the Clifford spinor
   module and fixes the four real SC226 channel labels.

Thus the continuous core resolves exactly one half of the problem--bounded
wall mixing--but not the simultaneous physical Breuer--Fredholm and spectral
action requirements:

\[
 \boxed{
 \text{bounded 21-mode core family}
 \quad\not\Longrightarrow\quad
 \text{physical Breuer--Fredholm spectral family}.}
\]

This is a derived obstruction, not a decision to reject modular methods in
advance.

## 1. Fixed input

Use the common Lebesgue realization of the four SC226 channels. Suppressing
the finite multiplicity factor, put

\[
 \mathcal M=L^\infty(\mathfrak a^*,d^3\lambda)
 \bar\otimes M_4(\mathbb C)_{\rm ch},
 \qquad
 H(\lambda)=\operatorname{diag}(\rho_1,\rho_2,\rho_3,\rho_4).
\]

Let \(\tau_0\) be the ordinary Lebesgue--matrix trace. The physical
functional is the faithful normal semifinite weight

\[
 \Phi_H(x)=\tau_0(H^{1/2}xH^{1/2})=\tau_0(Hx),
 \qquad x\ge0.
\]

The Weyl walls have Lebesgue measure zero, so the pointwise zeros of some
\(\rho_a\) do not destroy faithfulness. They do make \(H^{-1}\) and its
imaginary modular powers unbounded.

The vacuum oriented multiplier is

\[
 B_{\mathcal J}=\mathcal J\sqrt{1+Q},
 \qquad Q=|\lambda|^2+\frac12,
 \qquad B_{\mathcal J}^2=|\lambda|^2+\frac32.
\]

It commutes with \(H\). This fact is essential: the vacuum is fixed by the
modular flow, while the local weak transitions are not.

## 2. Stage A: the modular data are forced

On the local Tomita core, identify the weighted GNS vector by

\[
 \Lambda_H(x)=xH^{1/2}\in L^2(\mathcal M,\tau_0).
\]

The Tomita operator is

\[
 S_H\Lambda_H(x)=\Lambda_H(x^*).
\]

Its polar decomposition is

\[
 \boxed{S_H=J_{\rm mod}\Delta_H^{1/2}},
 \qquad
 \boxed{J_{\rm mod}\xi=\xi^*},
 \qquad
 \boxed{\Delta_H=L_HR_{H^{-1}}}.
\]

Consequently

\[
 \boxed{\sigma_t^H(x)=H^{it}xH^{-it}}.
\]

For a channel matrix unit,

\[
 \Delta_H(E_{ab})=\frac{\rho_a}{\rho_b}E_{ab},
 \qquad
 \sigma_t^H(E_{ab})
 =\left(\frac{\rho_a}{\rho_b}\right)^{it}E_{ab}.
\]

There is no freedom in these formulas once the physical weight is fixed.
This closes the first part of Stage A positively.

### 2.1 Comparison with the existing real structure

The modular conjugation satisfies

\[
 J_{\rm mod}L_xJ_{\rm mod}=R_{x^*}.
\]

In particular, for a channel projection \(p_a\),

\[
 J_{\rm mod}L_{p_a}J_{\rm mod}=R_{p_a}.
\]

The post-GHP conjugation of SC223 acts on the fourteen-dimensional Clifford
spinor construction and transports the five geometric Dirac channels. SC226
finds that charge conjugation fixes each of the four real, self-inverse
\(M\)-characters. It therefore does not exchange the left spectral-channel
algebra with a right regular copy.

The two antiunitaries solve different problems:

| antiunitary | algebra acted on | defining action |
|---|---|---|
| \(J_+\) | Clifford spinor/particle--conjugate module | geometric charge conjugation |
| \(J_{\rm mod}\) | standard form of the channel von Neumann algebra | left/right Tomita exchange |

One may form a tensor-product real structure after passing to the standard
form, but that adds the right channel representation. No theorem in the
current metric-bundle data identifies it with \(J_+\) alone. Moreover, the
nontrivial modular operator \(\Delta_H\), not just \(J_{\rm mod}\), carries
the singular density ratios. A constant Clifford antiunitary cannot absorb
that \(\lambda\)-dependence.

Stage A therefore closes as:

\[
 \boxed{(J_{\rm mod},\Delta_H,\sigma^H)\text{ are derived uniquely},}
\]

but

\[
 \boxed{J_{\rm mod}\ne J_+\text{ on the existing physical module}.}
\]

## 3. The exact wall analytic domain

Near an incident/nonincident wall coordinate \(u=0\), SC226 gives

\[
 \frac{\rho_a}{\rho_b}\sim\frac{C}{u^2}.
\]

For real modular time,

\[
 \left|\left(\frac{\rho_a}{\rho_b}\right)^{it}\right|=1.
\]

For imaginary time,

\[
 \sigma_{-i\theta}^H(E_{ab})
 =\left(\frac{\rho_a}{\rho_b}\right)^\theta E_{ab}
 \sim |u|^{-2\theta}E_{ab}.
\]

Thus every positive \(\theta\) is unbounded in the incident direction; the
KMS half-translation has the SC270 singularity

\[
 \sigma_{-i/2}^H(E_{ab})\sim |u|^{-1}E_{ab}.
\]

The bounded Tomita algebra contains wall-vanishing combinations such as
\(f_{ab}E_{ab}\) only if the coefficient supplies enough zeros to bound both
the required positive and negative imaginary translates. A constant local
weak generator is not in that algebra. Hence the derived modular data do not
repair ordinary KMS reality on the original weighted Hilbert space.

## 4. Stage B: the continuous core

Form the continuous core

\[
 \mathcal C_H=\mathcal M\rtimes_{\sigma^H}\mathbb R.
\]

In its regular representation on
\(L^2(\mathbb R_s,\mathcal H_{\rm std})\), one may use

\[
 (\pi_H(x)\xi)(s)=\sigma_{-s}^H(x)\xi(s),
 \qquad
 (\lambda(t)\xi)(s)=\xi(s-t).
\]

For every matrix unit,

\[
 \|\pi_H(E_{ab})\|
 =\operatorname*{ess\,sup}_{s,\lambda}
 \left|\left(\frac{\rho_a}{\rho_b}\right)^{-is}\right|=1.
\]

This is the positive core result. The six weak channel transitions and the
fifteen channel-diagonal colour directions are bounded in the regular core
representation. Since \(B_{\mathcal J}\) commutes with \(H\), its lift is
constant in \(s\). Smooth compactly supported base connections therefore
give bounded order-zero perturbations, and Kato--Rellich supplies the formal
common domain

\[
 \operatorname{Dom}\mathscr D_A^{\rm core}
 =\operatorname{Dom}\mathscr D_0^{\rm core}.
\]

So the wall-domain lemma itself is positive **in the continuous-core
representation**.

## 5. The continuous-core Breuer--Fredholm obstruction

The modular action is inner because it is implemented by \(H^{it}\) affiliated
with the original semifinite algebra. It is exterior-equivalent to the
trivial action, so abstractly the crossed product contains a full dual
\(\mathbb R\)-spectral factor. The lifted vacuum operator acts as

\[
 \widetilde B_{\mathcal J}=B_{\mathcal J}\otimes1.
\]

Let

\[
 e_R=\mathbf1_{[0,R]}(B_{\mathcal J}^2)\ne0.
\]

Its lifted spectral projection is \(e_R\otimes1\) in the dual direction.
The canonical dual-covariant trace assigns infinite measure to that full
direction. Hence

\[
 \boxed{\operatorname{Tr}_{\rm core}(e_R\otimes1)=\infty}
\]

for every nonzero window, and

\[
 \boxed{\widetilde B_{\mathcal J}\text{ does not have
 core-trace-compact resolvent}.}
\]

This failure is independent of the Weyl wall. It is the infinite degeneracy
introduced by representing the full continuous modular flow.

### 5.1 Why the standard repairs change the theory

There are four immediate modifications.

1. **Add the dual generator.** With
   \(P_s=-i\partial_s\), an operator such as
   \(\widehat B=B_{\mathcal J}\widehat\otimes1+\Gamma\widehat\otimes P_s\)
   resolves the constant dual degeneracy under an appropriate core trace.
   It introduces a new unbounded direction. For the translation-invariant
   product trace its heat factor is
   \((4\pi t)^{-1/2}\), so the spectral order increases by one. No existing
   metric-bundle principal symbol supplies \(P_s\).
2. **Insert the Haagerup density.** The original weight can be recovered
   from the core trace by inserting its Radon--Nikodym density. The resulting
   functional restricts to \(\Phi_H\), not to a trace on the channel-mixing
   algebra, so the SC236/SC251 reality and gauge-variation problem returns.
3. **Compactify or discretize modular time.** This makes the dual volume
   finite only after choosing a period or modular-time lattice. The physical
   weight supplies no such scale, and a discrete subgroup is not the full
   Tomita--Takesaki flow.
4. **Divide by dual volume.** This defines a density, not an absolute
   Breuer--Fredholm trace. It is the modular analogue of the relative-EFT
   normalization already selected in SC253.

Therefore the core presents a trilemma:

\[
 \boxed{
 \begin{array}{c}
 \text{bounded local channel mixing}\\
 \text{unchanged physical vacuum spectrum}\\
 \text{finite tracial spectral windows}
 \end{array}
 \quad\text{cannot all be retained without a new modular input}.}
\]

## 6. Stage C: the differentiable module and 21 connections

SC269 already derives the minimal real compact-Clifford algebra

\[
 \mathcal A_K^{\min}
 =M_4(\mathbb C)\oplus\mathbb H_L\oplus\mathbb H_R,
\]

with

\[
 \operatorname{Der}_*(\mathcal A_K^{\min})
 =\mathfrak{su}(4)\oplus\mathfrak{su}(2)_L
  \oplus\mathfrak{su}(2)_R.
\]

Accordingly, the derived Clifford module has an affine connection space

\[
 \nabla^A=\nabla^0+A,
 \qquad
 A\in\Omega^1(X,\operatorname{Der}_*\mathcal A_K^{\min}),
\]

with exactly \(15+3+3=21\) independent one-form species. The SC268
spin-trace form is positive. In the regular continuous-core representation
these connection endomorphisms are bounded, so the conditional common-domain
statement extends to the complete derived module.

What does **not** follow is the requested physical spectral module:

\[
 \text{derived 21-connection module}
 +\text{core common domain}
 \quad\not\Rightarrow\quad
 \text{core Breuer--Fredholm family}.
\]

The module/connection part of Stage C is therefore algebraically complete and
analytically conditional, but the trace-compactness failure prevents its
relative spectral action from being the physical exact action.

## 7. Status of the recommended sequence

| stage | result |
|---|---|
| Derive modular data from \(H\) | **Closed positive:** \(J_{\rm mod},\Delta_H,\sigma^H\) are unique |
| Identify modular and GHP reality | **Closed negative on the existing module:** they act on different algebraic factors |
| Wall-domain lemma in original physical representation | **Negative:** imaginary modular powers reproduce \(|u|^{-1}\) |
| Wall-domain lemma in continuous core | **Positive:** real modular phases make all channel matrices bounded |
| Breuer--Fredholmness of unchanged vacuum in the core | **Negative:** infinite dual-flow degeneracy |
| Derived 21-mode differentiable module | **Positive algebraically; conditional analytically** |
| Exact physical Yang--Mills spectral action | **Not obtained** |

## 8. Exact next theoretical input

The remaining possible theorem is now narrower than before. One would have
to derive from existing metric-bundle geometry an unbounded modular-direction
operator \(P_{\rm geom}\) satisfying all of:

1. it is not an independently postulated fifth/internal coordinate;
2. it makes the core family Breuer--Fredholm on one domain;
3. its spectral measure reproduces the SC226 density rather than changing the
   physical spectral order;
4. its real structure combines canonically with \(J_+\) and
   \(J_{\rm mod}\);
5. the core trace of the quadratic fluctuation equals

\[
 \frac{\mathcal M_\chi(\Lambda)}{24\pi^2}
 \int_X-\operatorname{Tr}_{S^+}F_{\mu\nu}F^{\mu\nu};
\]

6. the resulting twisted BV complex has positive unitary cohomology.

No such operator is present in the current metric-bundle data or in the
external literature reviewed in
EXTERNAL_LITERATURE_MECHANISM_REVIEW_v94.md.

Absent that derivation, the core is valuable as a canonical representation
for modular covariance and relative calculations, but it does not replace the
SC253/SC270 relative-vacuum EFT as the physical theory.

## Reproduction

Run: python scripts/271_modular_standard_form_core_gate.py
