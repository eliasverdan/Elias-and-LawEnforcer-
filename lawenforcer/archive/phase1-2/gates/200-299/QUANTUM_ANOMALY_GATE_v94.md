# Quantum BRST and global anomaly gate (SC257)

> **Status update (SC258):** the global determinant-line residual identified
> below is now closed for the selected fixed-sector relative-vacuum EFT by the
> faithful Pati-Salam quotient and its Spin(10) extension.  See
> `GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md`.  The text below is retained as the
> SC257 local-gate record.

## Result

The anomaly gate splits cleanly:

- **local four-dimensional gauge/BRST anomalies cancel;**
- **the standard SU(2) mod-two anomalies cancel;**
- **global triviality of the relative fermion determinant line is not yet
  proved.**

Thus the perturbative quantum master equation has no representation-theoretic
local obstruction, but full nonperturbative/global BRST closure remains open.

## Compact Pati-Salam anomaly polynomial

The gauged group is

\[
K=\mathrm{Spin}(6)\times\mathrm{Spin}(4)
\simeq SU(4)\times SU(2)_L\times SU(2)_R.
\]

One left-handed matter generation is

\[
(\mathbf4,\mathbf2,\mathbf1)
\oplus(\bar{\mathbf4},\mathbf1,\mathbf2).
\]

For the \(SU(4)^3\) anomaly, the two \(SU(2)_L\) components contribute
\(+2A(\mathbf4)\), while the two \(SU(2)_R\) components contribute
\(-2A(\mathbf4)\).  The sum vanishes generation by generation.  The SU(2)
fundamental is pseudoreal and has no perturbative cubic anomaly.  Mixed
nonabelian-gravitational and \(SU(4)-SU(2)^2\) terms vanish because the single
nonabelian generator is traceless.

The two adjoint Weyl \(\mathbf{45}\) fields form one vectorlike Dirac field,
so their local anomaly cancels.  The \(\nu\) and coset fields are bosons and do
not contribute.

After Pati-Salam breaking, SC257 independently checks the familiar one-family
relations

\[
\sum Y=0,\qquad \sum Y^3=0,
\qquad SU(3)^2Y=0,\qquad SU(2)^2Y=0,
\]

including the right-handed-neutrino singlet.  Therefore the local anomaly
class in \(H^1_{\rm loc}(s|d)\) has zero coefficient for the retained chiral
matter content.

There is no pure local gravitational anomaly in four spacetime dimensions.
The trace/Weyl anomaly is a renormalization identity, not a gauge-BRST anomaly,
because local Weyl transformations are not part of the SC254 gauge algebra.

## Standard global SU(2) anomaly

Each generation contains four \(SU(2)_L\) doublets and four \(SU(2)_R\)
doublets, counting the SU(4) multiplicity.  Three generations therefore give

\[
N_L=N_R=12=0\pmod2.
\]

The Witten mod-two anomaly cancels on both factors.  The vectorlike adjoint
sector cannot change this parity conclusion.

## Relative eta/determinant-line residual

The global question is stronger than the preceding anomaly-polynomial tests.
For the family of chiral Dirac operators over the admissible background/gauge
space \(\mathfrak B\), the relative determinant is a section of a line bundle

\[
\mathcal L_{\rm det}\longrightarrow\mathfrak B/\mathcal G.
\]

Full quantum BRST closure requires a flat trivialization compatible with the
ordinary involution.  Equivalently, the exponentiated relative eta invariant
must have unit holonomy around **every** closed loop in
\(\mathfrak B/\mathcal G\), including large gauge transformations and changes
of the Wilson/ADE background.

The existing primitive-\(E_6\) calculation proves paired spectral flow along
the particular Feynman-to-APS contour used for the vacuum determinant.  That
is necessary but not sufficient: one path cannot determine the holonomy of a
line bundle around every loop.  Assigning the residual phase to a
Chern-Simons term also requires its level to obey the relevant large-gauge
quantization for the actual global form of \(K\).

The missing theorem is therefore:

1. fix the global gauge group, including any central quotient;
2. compute the relevant five-dimensional spin-bordism/mapping-torus invariant
   for the complete fermion representation;
3. include the \(T^*\) Wilson character and primitive ADE boundary condition;
4. prove the exponentiated relative eta invariant is one on every bordism
   generator, or identify a nontrivial obstruction;
5. prove any compensating Chern-Simons term has a properly quantized level and
   preserves the ordinary physical involution.

## Consequence for the quantum master equation

Locally and perturbatively, the SC256 time-ordered products can be normalized
so that the quantum master equation holds: the possible conventional gauge
anomaly coefficients vanish.  Globally, the physical S-matrix and determinant
remain conditional on trivialization of \(\mathcal L_{\rm det}\).

**Gate 4 is therefore closed locally but open globally.**  Gate 5 can test
perturbative causal unitarity in the identity component, but a claim of full
nonperturbative unitarity must wait for the mapping-torus calculation above.

## Reproduction

```powershell
python scripts/257_quantum_anomaly_gate.py
```
