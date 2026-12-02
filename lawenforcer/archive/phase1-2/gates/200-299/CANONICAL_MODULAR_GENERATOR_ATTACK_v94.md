# Canonical modular-generator attack (SC272)

## Outcome

SC271 left one derived possibility unexplored: the continuous core itself has
a canonical dual translation generator. Coupling that generator to the vacuum
operator produces a genuine fixed-domain Breuer--Fredholm family and recovers
the physical Plancherel density from the core trace.

This is the strongest positive analytic result obtained so far. It still does
not close the physical theorem:

1. the relative coefficient of the modular generator is not fixed;
2. weak gauge unitaries do not preserve its domain and have unbounded
   commutators with it;
3. the core spectral counting is exponential rather than polynomial, so the
   ordinary finite-dimensional spectral-action expansion is lost;
4. the Yang--Mills Hessian is positive and unified, but its moment is a new
   modularly transformed cutoff moment rather than the SC270 moment.

The result is therefore:

\[
 \boxed{\text{fixed-domain physical-weight core BF family: constructed}}
\]

but

\[
 \boxed{\text{gauge-covariant physical spectral triple/action: not closed}.}
\]

## 1. The generator is derived, not inserted

In the regular continuous-core representation let

\[
 P=-i\partial_s
\]

generate translations of modular time. Trivialize the inner modular action by
the unitary field \(W(s)=H^{is}\). The channel algebra then acts constantly,
while the translated generator becomes, up to the common sign convention,

\[
 \boxed{K_H=P+L_{\log H}.}
\]

This combination is forced by covariance of the crossed-product
representation. It is not an independently chosen fifth coordinate.

The only remaining freedom in using it as a Dirac component is its positive
relative coefficient \(\mu\):

\[
 \widehat{\mathscr D}_{\mu,A}
 =\mathscr D_A\widehat\otimes1
  +\Gamma_{\rm mod}\widehat\otimes\mu K_H,
 \qquad \mu>0,
\]

where \(\Gamma_{\rm mod}\) anticommutes with the pre-existing Dirac
Clifford symbol. At the vacuum,

\[
 \widehat{\mathscr D}_{\mu,0}^{\,2}
 =\mathscr D_0^2+\mu^2K_H^2.
\]

The modular flow fixes the normalization of its parameter as a group
parameter, but it does not fix the relative metric coefficient \(\mu\) in a
Dirac square. No current metric-bundle length or principal symbol supplies
that coefficient.

## 2. Exact recovery of the physical weight

Use the standard dual-covariant trace convention in which the Fourier
variable \(p\) of modular time carries density \(e^{-p}dp\). On channel \(a\),
\(K_H\) has eigenvalue

\[
 q=p+\log\rho_a(\lambda).
\]

Changing variables gives the identity

\[
 e^{-p}dp=\rho_a(\lambda)e^{-q}dq.
\]

This is the key positive mechanism: the unequal SC226 Plancherel density is
not manually inserted into a matrix trace. It is produced by translating the
canonical core trace with the modular Hamiltonian.

For a vacuum spectral window with

\[
 L_R(\lambda)
 =\frac{\sqrt{R-B_{\mathcal J}^2(\lambda)}}{\mu},
\]

the dual integral is

\[
 \int_{-\log\rho_a-L_R}^{-\log\rho_a+L_R}e^{-p}dp
 =2\rho_a(\lambda)\sinh L_R.
\]

It is finite for every finite \(R\), and the remaining \(\lambda\)-integral
is over a bounded ball. Therefore every bounded spectral window has finite
core trace:

\[
 \boxed{\widehat{\mathscr D}_{\mu,0}
 \text{ has core-trace-compact resolvent}.}
\]

All 21 derived compact-Clifford connection fields are bounded order-zero
perturbations in the trivialized core representation. Kato--Rellich and the
resolvent identity then give

\[
 \boxed{\operatorname{Dom}\widehat{\mathscr D}_{\mu,A}
 =\operatorname{Dom}\widehat{\mathscr D}_{\mu,0}}
\]

and preserve Breuer--Fredholmness for every smooth compactly supported
connection \(A\).

This closes the bare fixed-domain off-vacuum analytic-family problem.

## 3. The family is not gauge covariant on that domain

For a constant channel transition \(E_{ab}\),

\[
 [K_H,E_{ab}]
 =(\log\rho_a-\log\rho_b)E_{ab}
 =\delta_{ab}(\lambda)E_{ab}.
\]

At an incident/nonincident wall,

\[
 \delta_{ab}(\lambda)
 =-2\log|u|+O(1).
\]

This is unbounded. More strongly, \(E_{ab}\) does not preserve
\(\operatorname{Dom}K_H\). To see this, use

\[
 q_b=p+\log\rho_b
\]

and take a vector supported where \(q_b\) is bounded and

\[
 g(u)=\frac{|u|^{-1/2}}{\log(1/|u|)}.
\]

Then

\[
 \int_0^\epsilon |g(u)|^2du
 =\int^{\infty}\frac{dt}{t^2}<\infty,
\]

where \(t=\log(1/u)\), but

\[
 \int_0^\epsilon|\delta_{ab}(u)g(u)|^2du
 \asymp\int_0^\epsilon\frac{du}{u}=\infty.
\]

The input lies in the vacuum domain because \(q_b\) and the original
\(B_{\mathcal J}\) are bounded on its support. Its channel-transformed output
does not lie in the \(a\)-channel domain.

There is no contradiction with the fixed-domain perturbation theorem:
\(\widehat{\mathscr D}_{\mu,0}+A\) is well defined for bounded \(A\) on the
vacuum domain even when \(A\) does not map that domain into itself. What
fails is the gauge relation

\[
 u\widehat{\mathscr D}_{\mu,A}u^*
 =\widehat{\mathscr D}_{\mu,A^u}
\]

on one invariant domain, and the bounded-commutator derivation of \(A\) from
the spectral data.

Thus the 21 fields can be appended as the already-derived module
connections, but they are not fluctuations generated by the modular Dirac
operator itself. Ordinary gauge/BRST closure is not obtained.

## 4. Spectral growth

The exact modular heat integral is

\[
 \begin{aligned}
 \int_{\mathbb R}e^{-p}
 e^{-t\mu^2(p+\log\rho_a)^2}dp
 &=
 \rho_a\int_{\mathbb R}e^{-q-t\mu^2q^2}dq\\
 &=\rho_a\sqrt{\frac{\pi}{t\mu^2}}
   \exp\left(\frac{1}{4t\mu^2}\right).
 \end{aligned}
\]

Hence the construction is theta-summable for every \(t>0\), but it is not
finitely summable. The counting function grows exponentially in
\(\sqrt R/\mu\), rather than as a power:

\[
 N_{\rm core}(R)
 \sim e^{\sqrt R/\mu}\times
 \text{a physical Plancherel integral}.
\]

The usual heat-kernel spectral dimension and finite Seeley--DeWitt expansion
therefore do not survive. Adding \(K_H\) is not an invisible technical
completion of the order-13 theory.

## 5. Exact modular Yang--Mills Hessian

For a compactly supported cutoff profile, or a profile with enough
exponential decay for the following integral to converge, define

\[
 \Psi_{\chi,\mu,\Lambda}(z)
 =\int_{\mathbb R}e^{-q}
 \chi\left(\frac{z+\mu^2q^2}{\Lambda^2}\right)dq.
\]

The core fibre moment is

\[
 \boxed{
 \mathcal M_{\chi,\mu}^{\rm core}(\Lambda)
 =\frac1{(2\pi)^3|W|}
 \int_{\mathfrak a^*}
 \rho_a(\lambda)
 \Psi_{\chi,\mu,\Lambda}
 \left(|\lambda|^2+\frac32\right)d^3\lambda.}
\]

Weyl symmetry again makes this independent of \(a\), and positivity of
\(\chi\) makes it positive. The four-dimensional Dirac Hessian consequently
has the same compact spin-trace structure:

\[
 \boxed{
 S_{\chi,\mu}^{\rm YM}
 =\frac{\mathcal M_{\chi,\mu}^{\rm core}}{24\pi^2}
 \int_X-\operatorname{Tr}_{S^+}
 F_{\alpha\beta}F^{\alpha\beta},}
\]

and

\[
 \boxed{
 g_4^{-2}=g_L^{-2}=g_R^{-2}
 =\frac{\mathcal M_{\chi,\mu}^{\rm core}}{3\pi^2}.}
\]

Thus positivity and Pati--Salam coupling equality survive. The absolute
coefficient does not. In general

\[
 \mathcal M_{\chi,\mu}^{\rm core}\ne\mathcal M_\chi
\]

from SC270. Equality would require choosing and normalizing the modular
profile by hand. Moreover, ordinary Schwartz decay is not automatically
enough because the dual trace contains \(e^{-q}\); compact support or
sufficient exponential decay must be stated.

## 6. Closure status

| requirement | SC272 result |
|---|---|
| modular generator derived from the weight | **yes** |
| physical unequal density recovered from a trace | **yes** |
| fixed self-adjoint domain for directly added 21 fields | **yes** |
| core Breuer--Fredholmness | **yes** |
| positive 21-mode quadratic form | **yes** |
| equal Pati--Salam gauge couplings | **yes** |
| coefficient equals the SC270 physical moment | **no** |
| finite spectral dimension/order 13 | **no** |
| weak gauge unitaries preserve the domain | **no** |
| bounded commutators / inner fluctuations | **no** |
| ordinary or twisted BRST/unitarity theorem | **no** |
| relative coefficient \(\mu\) derived | **no** |

## 7. Exact remaining derivation problem

The modular route is no longer blocked merely by the absence of an analytic
family. Such a family now exists. The exact new theorem would have to derive
a compensating modular connection from existing geometry so that

\[
 \nabla_{\rm mod}=K_H+\mathcal A_{\rm mod}
\]

transforms covariantly and cancels the wall-divergent
\(\delta_{ab}\), while simultaneously:

1. introducing no new independent scalar or vector field;
2. fixing \(\mu\);
3. restoring polynomial order-13 spectral asymptotics;
4. reducing the modular moment exactly to the SC270 moment;
5. preserving the positive core trace and all 21 independent vector modes.

The obvious compensator is \(-\log H\), but it cancels the same modular
Hamiltonian that generated the physical density and Breuer--Fredholmness.
Making \(H\) transform dynamically restores covariance only by adding the
dynamical-weight theory rejected as unforced in SC251.

The canonical generator therefore advances the programme substantially but
does not yet produce the requested physical gauge theory.

## Reproduction

Run: python scripts/272_canonical_modular_generator_attack.py
