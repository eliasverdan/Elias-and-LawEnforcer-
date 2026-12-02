# Gate-6 recovery II: healthy compact-vector KK quartic (SC262)

## Result

The first genuine physical replacement for the discarded trace determinant
can be computed, but it does not close the Higgs match.

Using the exact \(T^*\) character multiplicities and the six positive-norm
compact vectors in

\[
SU(4)/[SU(3)\times U(1)],
\]

the Wilson-minus-trivial relative tower gives

\[
Z_\Delta(0)=-4,
\qquad
-2Z_\Delta'(0)=0.473490098284\ldots .
\]

In the standard \(\operatorname{tr}(T_aT_b)=\delta_{ab}/2\)
normalization, a \(\nu\)-Higgs background in the leptonic fourth component
changes every broken-vector mass by

\[
\delta m_V^2=\frac{g^2}{2}H^\dagger H.
\]

The net vector/Goldstone/ghost one-loop block, represented by three physical
massive-vector polarizations, then produces in the committed subtraction
orientation

\[
\Delta\lambda_{V,{\rm rel}}
=-5.2475\times10^{-4}
\qquad(g=0.67).
\]

Reversing the relative determinant convention reverses this sign but leaves
the magnitude unchanged.  Either orientation is roughly thirty times smaller
than the provisional corrected requirement
\(0.0156\)--\(0.0169\).

## 1. Why this block is physical

Unlike the Morse trace mode, these are compact-gauge excitations with positive
BRST cohomology.  Their Higgs coupling is not an invented portal: it follows
from \(|D\nu|^2\) and the normalized broken \(SU(4)\) generators.  The three
polarizations are the gauge-independent net of vector, Goldstone and ghost
fluctuations in the one-loop effective potential.

The quotient multiplicities are also not fitted.  For deck charge \(q\),

\[
N_q(l)=\frac1{24}\sum_{g\in T^*}
\chi_{V_l}(g)\overline{\chi_q(g)},
\]

and the six-vector difference is

\[
\delta_l=3\bigl[N_1(l)+N_2(l)-2N_0(l)\bigr].
\]

SC262 proves that each residue class modulo 12 is an exact quadratic
quasi-polynomial and uses its Hurwitz-zeta continuation, rather than fitting a
finite KK cutoff.

## 2. What \(Z_\Delta(0)=-4\) means

The relative vector block is finite after continuation but is not by itself
matching-scale independent.  For a massive vector,

\[
V_1=\frac3{64\pi^2}m^4
\left(\log\frac{m^2}{\mu^2}-\frac56\right),
\]

so the \((H^\dagger H)^2\) coefficient contains the scale/scheme constant
multiplied by \(Z_\Delta(0)\).  Because that number is \(-4\), the block
renormalizes the ordinary local quartic rather than defining an absolute,
scheme-free threshold.  Its \(\mu\)-dependence must cancel against the running
quartic after a matching condition is supplied.

This is normal EFT behavior, but it means the spectral tower cannot fix the
finite quartic by itself.

## 3. Exhaustion within the retained action

No other currently retained heavy block can supply the missing order of
magnitude without new data:

- the coset scalars have no derived \(|\nu|^2|\phi|^2\) portal;
- the independent adjoint \(45\) has no Higgs Yukawa;
- the constrained trace radial mode is absent;
- light-field loops are RG running, not a threshold from omitted physics; and
- higher KK partners repeat the same zeta-continued block already summed in
  SC262.

Thus the positive-norm field content actually specified by the selected
theory does not reproduce the corrected quartic requirement.  A full
background-field calculation may shift the convention-dependent finite part,
but that shift is exactly the unmatched local \(\lambda(\mu_m)\) condition;
it is not a parameter-free prediction.

## Consequence for Gate 6

The Higgs part of the predictive recovery is now exhausted within the existing
ontology:

1. propagating trace: fails unitarity;
2. constrained trace: healthy but no determinant;
3. healthy compact-vector tower: derived but too small and not independently
   finite-normalized;
4. scalar/fermion alternatives: require new portals or Yukawas.

Gate 6 can therefore close only by either supplying new microscopic
interaction data or treating the renormalized Higgs quartic as a measured EFT
parameter.  The latter is the physically conservative completion and removes
the forward Higgs-mass claim.

Primary background for extracting scalar vertices from one-loop effective
potentials: [Camargo-Molina et al.](https://arxiv.org/abs/1606.07069).

## Reproduction

```powershell
python scripts/262_healthy_vector_kk_quartic.py
```
