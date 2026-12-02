> # PARTLY STALE — scope restricted twice, by SC259 and SC260
> **Withdrawn:** nothing is refuted, but the theorem's reach is narrower than
> stated. The trace variable `u` is not in the physical below-cutoff complex
> (SC259), and the displayed finite-rank complex omits the KK tower from `M_3`
> (SC260). **Stands:** the domain, wavefront-set and causal-propagator results,
> for the retained fields and below the first omitted threshold only. A
> physical EFT at `E ≳ M_3` must enlarge the field bundle and rematch.

# Lorentzian domains and Hadamard gate (SC255)

> **Status refinement (SC259):** the trace variable \(u\) is not part of the
> physical below-cutoff free or asymptotic complex: its geometric kinetic
> direction is wrong-sign and \(M_u/\Lambda=\sqrt{189}>1\).  The domain and
> Hadamard construction below is used after restricting to the complementary
> BRST-stable Green-hyperbolic subcomplex.  This removal preserves all stated
> domain, wavefront-set and causal-propagator results for the retained fields.

> **Energy refinement (SC260):** because the displayed finite-rank complex also
> omits the KK tower beginning at \(M_3\), it is the correct free complex only
> below that first omitted threshold.  The local domain/Hadamard theorem remains
> valid as an analytic statement, but a physical EFT for \(E\gtrsim M_3\) must
> enlarge the active field bundle and be rematched.

## Result

The domain/microlocal gate closes on a precise **admissible EFT background
class**, provided higher-derivative operators are treated as perturbative EFT
vertices and not resummed into the free propagator.

This restriction is physical, not cosmetic.  Treating the curvature-squared
terms as an exact kinetic operator adds fourth-order characteristic roots and
the already-identified Stelle pole.  It would define a different free theory
and invalidate the normally hyperbolic construction used below.

## Admissible background class

An EFT background \(\mathcal B=(X,g,A,\phi,\nu,\chi,\psi)\) is admissible
when:

1. \((X,g)\) is oriented, time-oriented, spin and globally hyperbolic, without
   timelike boundary;
2. the background fields are smooth, real with respect to the ordinary
   physical involution, and space-compact relative to the SC247 diagonal
   vacuum;
3. \(\mathcal B\) solves the repaired classical equations formally to the EFT
   order being used, so the linearized BV Ward identities hold to that order;
4. de Donder gauge is used for the tetrad/metric sector and Lorenz-type gauges
   for local Lorentz and compact \(K\);
5. the two-derivative part of the repaired action defines the free Hessian;
   every higher-derivative operator is a perturbative insertion;
6. the ADE cap and Wilson data are matching/background labels, not timelike
   boundaries of the Lorentzian initial-value problem.

Global hyperbolicity is an acceptance condition, not inferred from an
arbitrary fluctuation.  One may use a sufficiently small neighbourhood of the
SC247 background in a topology for which causal stability holds, but every
background used must be checked to remain in this class.

## Common operator domains

Let \(E_{\rm BV}\to X\) be the finite-rank graded bundle containing the fields,
ghosts and nonminimal pairs fixed by SC254.  All differential operators begin
on the common invariant test space

\[
\mathcal D_0=\Gamma_c^\infty(X,E_{\rm BV}).
\]

After gauge fixing, each bosonic and ghost Hessian block has principal symbol

\[
\sigma_2(P_b)(x,k)
=g^{\mu\nu}(x)k_\mu k_\nu\,\mathbf 1_{E_b}.
\]

The mass matrices, curvature, Wilson background, coset connection and repaired
Shiab/T-tensor terms are at most first or zeroth order and do not change this
symbol.  Hence these blocks are normally hyperbolic.  The matter and adjoint
fermion blocks are Dirac type and satisfy

\[
\sigma_1(D)(x,k)^2
=g^{\mu\nu}k_\mu k_\nu\,\mathbf1,
\]

so they are prenormally/Green hyperbolic.  Finite direct sums preserve this
property.

On a globally hyperbolic spacetime these operators have unique retarded and
advanced Green maps

\[
G_\pm:\Gamma_c^\infty(E)\longrightarrow
\Gamma^\infty(E),
\qquad
\operatorname{supp}G_\pm f\subset J^\pm(\operatorname{supp}f).
\]

The causal propagator is \(G=G_- -G_+\).  Sobolev extensions use the standard
local energy spaces \(H^s_{\rm loc}\) with space-compact Cauchy data; no
integration over the noncompact metric fibre occurs in defining these maps.
For stationary backgrounds, this agrees with the SC247 operator/Feynman
boundary-value construction on its vacuum sector.

## Hadamard condition

For each physical bosonic block choose a two-point bisolution \(\omega_2\)
whose wavefront set is

\[
\mathrm{WF}(\omega_2)=
\{(x,k_x;y,-k_y): (x,k_x)\sim(y,k_y),\ k_x\in\overline V_+\},
\]

with the corresponding Dirac condition obtained by applying the first-order
operator to a normally hyperbolic parametrix.  Gauge two-point functions and
ghost propagators are chosen compatibly with the linearized BRST differential;
the physical positive form is imposed only on BRST cohomology.  Existence for
linearized Yang--Mills on globally hyperbolic backgrounds is known under
space-compact/compact-Cauchy hypotheses, matching the admissible class here.

The Hadamard singularity is local.  The Plancherel data may enter smooth local
Wilson coefficients and finite-rank mass matrices, but no absolute fibre heat
trace is required.

## Higher-derivative rule

If a quadratic EFT term schematically contributes

\[
P=P_2+\Lambda^{-2}P_4,
\]

then the propagator used in causal perturbation theory is \(P_2^{-1}\), and
\(P_4\) is inserted as an interaction vertex order by order.  The expression

\[
(P_2+\Lambda^{-2}P_4)^{-1}
\]

must not be treated as the exact free propagator.  Resumming it creates the
additional cutoff-scale pole and leaves the selected EFT branch.

## What this gate does not prove

- It does not prove positivity or interacting unitarity; those belong to gate
  5.
- It does not extend the original generic non-affiliated five-term fibre
  operator.  That operator is absent from the local free field bundle; its
  effects enter only through matched local coefficients.
- It does not supply time-ordered products or renormalization.  It supplies
  precisely the wavefront and causal-propagator input needed for gate 3.
- Backgrounds with timelike boundaries, rank-changing composite-\(\psi\)
  constraints, loss of global hyperbolicity, or exact higher-derivative
  propagation are outside the proved class.

## Verdict

**Gate 2 is closed on the admissible relative-vacuum EFT background class.**
The free BV complex is Green hyperbolic on a common test domain and admits
Hadamard parametrices/two-point functions.  This result depends on the
finite-rank local EFT and cannot be promoted back into an absolute
noncompact-fibre operator statement.

Primary analytic references:

- [Bär, *Green-hyperbolic operators on globally hyperbolic spacetimes*](https://arxiv.org/abs/1310.0738)
- [Gérard–Wrochna, *Hadamard states for the linearized Yang–Mills equation*](https://arxiv.org/abs/1403.7153)
- [Lewandowski, *Hadamard states for bosonic QFT on globally hyperbolic spacetimes*](https://arxiv.org/abs/2008.13156)

## Reproduction

```powershell
python scripts/255_lorentzian_domain_hadamard_gate.py
```
