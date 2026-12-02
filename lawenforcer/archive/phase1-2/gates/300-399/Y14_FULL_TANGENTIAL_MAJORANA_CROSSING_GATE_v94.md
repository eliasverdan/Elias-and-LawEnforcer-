# The full \(Y^{14}\) tangential Majorana-crossing gate

## 1. Result

The proposed activation theorem does **not** hold for the present bare
\(Y^{14}\) geometry.  The actual post-GHP tangential operator can be written
explicitly, but it has the opposite spectral properties from those required
by the proposal:

1. at the Pati--Salam vacuum and at \(m_R=0\), it has the strict normalized
   gap
   \[
   \Delta^2=\frac94+\frac12=\frac{11}{4};
   \]
2. the unquotiented \(SL(4,\mathbb R)/SO(4)\) factor produces continuous
   Plancherel bands, not an isolated finite-rank Majorana packet;
3. a bounded Majorana perturbation has an open invertible neighbourhood of
   \(m_R=0\), while a Clifford-odd mass opens rather than closes the gap;
4. on the canonical real packet \(L\oplus JL\), charge conjugation gives
   equal positive and negative crossing multiplicities, hence crossing-form
   signature and signed spectral flow zero;
5. the \(m_R=0\) endpoint is already invertible and is therefore admissible
   under the operator-theoretic, APS and determinant criteria available in
   the current framework.

Thus the construction requested in the title is obstructed under the
current hypotheses.  An isolated protected crossing would require additional
geometric data: for example a selected compact quotient, a localising defect,
or an explicit symmetry-breaking boundary field.  None is supplied by the
bare homogeneous \(Y^{14}\) operator.

This negative theorem is useful: it closes the last proposed
non-tautological mechanism for deriving \(m_R\ne0\) from the existing
geometry.  It does not weaken the conditional algebra theorem: the unique
closed Majorana orbit and its Standard Model equalizer remain valid whenever
the channel is activated.

## 2. The actual thirteen-dimensional operator

After the GHP split, the relevant spatial/time-collar tangential geometry is

\[
 N^{13}=\Sigma^3_{\rm GUT}\times F_0^9\times I_{\rm conf},
 \qquad
 \Sigma^3_{\rm GUT}=S^3/T^*,
 \quad F_0=SL(4,\mathbb R)/SO(4),
 \quad I_{\rm conf}=S^1/\mathbb Z_2.
\]

The conformal orbifold parity fixes the local self-adjoint realization in
the trace direction.  It is important that this compactifies only the trace
line: the nine-dimensional traceless symmetric-space fibre remains
noncompact.

An explicit complex Clifford representation is obtained as follows.  Let
\(\gamma_i^{(3)}\) act on \(\mathbb C^2\), let
\(\gamma_a^{(9)}\) act on \(\mathbb C^{16}\), and use one final Pauli
factor.  On

\[
 S_{13}=\mathbb C^2\otimes\mathbb C^{16}\otimes\mathbb C^2
 \cong\mathbb C^{64},
\]

put

\[
 \begin{aligned}
 G_{\Sigma,i}&=\gamma_i^{(3)}\otimes 1\otimes\sigma_1,
   &&i=1,2,3,\\
 G_{F,a}&=1\otimes\gamma_a^{(9)}\otimes\sigma_2,
   &&a=1,\ldots,9,\\
 G_c&=1\otimes1\otimes\sigma_3.
 \end{aligned}
\]

These thirteen matrices satisfy

\[
 \{G_A,G_B\}=2\delta_{AB}.
\]

In the normalized Pati--Salam product vacuum the tangential operator is

\[
 B_0=
 D_\Sigma\otimes1\otimes\sigma_1
 +1\otimes D_{F_0}\otimes\sigma_2
 +D_{\rm conf}\otimes\sigma_3.
\]

The three summands anticommute, so

\[
 B_0^2=D_\Sigma^2+D_{F_0}^2+D_{\rm conf}^2.
\]

Scale factors merely multiply the three nonnegative terms by positive
inverse-radius squares.  They do not create a zero mode at any nondegenerate
finite-radius vacuum.

## 3. Spectrum and the missing isolated packet

The already established spectral inputs are

\[
 |D_\Sigma|\ge \frac32,
 \qquad
 D_{F_0}^2\big|_{\pi_{\chi_a,\lambda}}
 =|\lambda|^2+\frac12,
 \quad \lambda\in\mathbb R^3.
\]

The most favourable even conformal parity permits
\(D_{\rm conf}=0\).  Even in that channel,

\[
 B_0^2\ge \frac94+\frac12=\frac{11}{4},
 \qquad
 \operatorname{spec}(B_0)\cap(-\Delta,\Delta)=\varnothing,
 \quad \Delta=\sqrt{11/4}.
\]

Consequently

\[
 \ker B_0=0.
\]

This is not a threshold eigenvalue hidden in the fibre.  The physical
spinor Plancherel decomposition of \(F_0\) is continuous.  The general point
spectrum theorem for Dirac operators on irreducible noncompact symmetric
spaces also excludes \(SL(4,\mathbb R)/SO(4)\) from the exceptional Hermitian
families having point spectrum.  Hence the full unquotiented tangential
operator has no ordinary compact resolvent and no isolated fibre-supported
eigenpacket.

In the vacuum semifinite algebra, bounded Plancherel regions can have finite
trace.  This makes a band \(\tau\)-finite in the Breuer sense, but it does not
turn that continuum into a canonical isolated eigenpacket.  A homogeneous
finite internal Majorana block is tensored with the identity over the fibre,
so its ordinary rank grows without bound over mutually orthogonal
Plancherel cells.

## 4. Majorana perturbations

Let

\[
 B(m)=B_0+mM
\]

with \(M=M^*\) bounded on the tangential Hilbert space.  The elementary gap
estimate gives

\[
 \operatorname{dist}(0,\operatorname{spec}B(m))
 \ge \Delta-|m|\,\|M\|.
\]

Therefore every

\[
 |m|\,\|M\|<\Delta
\]

lies in the same open invertible component as \(m=0\).  In particular there
is no crossing form at \(m=0\), because its kernel is the zero space.

If the mass is inserted in the standard Clifford-odd way and anticommutes
with the unperturbed summand, the local spectral branches are

\[
 E_\pm(m,\lambda)
 =\pm\sqrt{E_0(\lambda)^2+|m|^2}.
\]

Such a mass opens the gap for every \(m\); it never generates a crossing.
If instead a sufficiently large commuting branch shift reaches zero, the
equation cuts a shell in the continuous \(\lambda\)-spectrum.  That is a
continuous band crossing, not a canonically isolated finite packet.

There is also a representation-theoretic obstruction to interpreting a
bare homogeneous term as the desired Majorana channel:

\[
 \operatorname{Hom}_{K_{\rm PS}}
 \big((\bar4,1,2),(4,1,2)\big)=0.
\]

The central element \(i1_4\in SU(4)\) acts by opposite characters on the two
modules.  A nonzero map between them therefore already carries
Pati--Salam-breaking information.

## 5. Crossing form and charge-conjugate cancellation

For completeness, suppose one artificially aligns a zero crossing on a
chosen complex line \(L\) and its conjugate \(JL\).  On \(L\oplus JL\), the
derivative of the canonical self-adjoint Majorana family is represented by

\[
 Q=\sigma_1.
\]

The post-GHP real structure has quaternionic doubling, \(J^2=-1\).  On the
resulting real packet,

\[
 Q_{\mathbb H}=\sigma_1\otimes1_2,
 \qquad
 JQ_{\mathbb H}J^{-1}=Q_{\mathbb H}.
\]

Its eigenvalue multiplicities are

\[
 n_+(Q_{\mathbb H})=2,
 \qquad
 n_-(Q_{\mathbb H})=2,
\]

and hence

\[
 \operatorname{sign}Q_{\mathbb H}=0.
\]

Thus even the artificially aligned particle/charge-conjugate packet has zero
signed spectral flow and trivial even parity.  On the actual \(Y^{14}\)
family the conclusion is stronger: there is no kernel at \(m=0\), so the
crossing form is the zero form on the zero-dimensional space.

## 6. Why the zero-Majorana endpoint is admissible

The endpoint \(m_R=0\) cannot be ruled out by any independent criterion now
present in the framework:

- \(B_0\) is invertible and has a bounded inverse;
- its sign projection \(1_{[0,\infty)}(B_0)\) has no zero-eigenspace
  ambiguity;
- every Plancherel spectral block has nonzero determinant and finite
  logarithmic determinant;
- its Breuer-Fredholm class is regular at zero;
- the ordinary index, anomaly, finite-triple and Hodge/Morita tests already
  audited in SC301 do not exclude it.

There is no claim here of a global ordinary Fredholm determinant on the
noncompact fibre.  The determinant statement is deliberately blockwise (or
at the level of determinant density).  Likewise, classical compact-boundary
APS theory would require a further compact quotient; the present statement
uses the unambiguous sign projection and its semifinite analogue.

Declaring the endpoint inadmissible because the Majorana block itself is
singular would simply assume \(m_R\ne0\) in the definition of admissibility.
That is the tautology this gate was designed to avoid.

## 7. The MacDowell--Mansouri instanton does not evade the theorem

The pre-existing MacDowell--Mansouri calculation contains a normalizable
profile on a selected instanton background and is therefore the most natural
candidate for localisation.  Its actual algebra is nevertheless of the
wrong kind.  The orientation block is an \(SU(2)_+\) Pauli channel

\[
 M=n_a\sigma_a,
\]

and the Weitzenböck identity used in that construction is

\[
 (D+\Gamma M)^\dagger(D+\Gamma M)
 =D^\dagger D+M^\dagger M.
\]

Equivalently, the Schur block satisfies

\[
 D_k^2=(\lambda_k^2+c_k^2)1.
\]

It therefore shifts the square positively and opens a gap.  It neither
supplies a crossing nor defines an intertwiner
\((\bar4,1,2)\to(4,1,2)\).  Moreover, the instanton background is itself
additional topological data.  The MM sector remains relevant to the existing
determinant/orientation analysis, but not to Majorana activation.

## 8. Exact scope and possible evasions

The no-go assumes:

1. the current post-GHP product vacuum;
2. the unquotiented fibre \(F_0=SL(4,\mathbb R)/SO(4)\);
3. the current trace-orbifold parity realization;
4. the present five-term operator, which contains no fibre-confining
   potential;
5. no externally selected Pati--Salam-breaking boundary field.

There are three clear ways to change the result, each adding new input:

- a cocompact quotient \(\Gamma\backslash F_0\), which discretizes the
  spectrum but requires an unselected lattice \(\Gamma\) and introduces
  spectrum/covolume dependence;
- a decaying defect or confining potential, which could create a localized
  bound state but is absent from the current operator;
- a boundary/defect field in the Majorana representation, which explicitly
  supplies the symmetry-breaking datum one hoped to derive.

The degenerate-metric cone boundary does not provide a fourth intrinsic
option: it lies at infinite geodesic distance in the current metric, so it is
not a canonical finite APS boundary.

## 9. Consequence for the Standard Model algebra claim

The strongest proved statement is now sharply separated into two parts:

> The ordered \(Y^{14}\) representation canonically determines the
> Pati--Salam parent algebra and the unique decomposable closed Majorana orbit.
> Conditional on any nonzero activation of that orbit, the largest
> first-order equalizer is the Standard Model algebra
> \(\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C)\).

But:

> The current bare \(Y^{14}\) tangential geometry does not force the
> Majorana coefficient to be nonzero.  Its explicit spectrum instead makes
> \(m_R=0\) an open, gapped and admissible endpoint.

Accordingly, the complete finite spectral triple is not yet uniquely
predicted without additional activation input.  The algebra-emergence result
remains substantive, but it must be stated conditionally.

## 10. Verification and primary references

Run

```powershell
python scripts/302_full_tangential_majorana_crossing_gate.py
```

The audit returns **55 PASS, 0 FAIL**.  It constructs all thirteen Clifford
generators explicitly, verifies the product square and spectral gap, tests
bounded and Clifford-odd perturbations, computes the quaternionic crossing
form, checks endpoint admissibility, and audits the existing MM channel.

Primary references for the analytic framework are:

- S. Goette and U. Semmelmann,
  [The point spectrum of the Dirac operator on noncompact symmetric spaces](https://arxiv.org/abs/math/9903177).
- A. L. Carey, D. Potapov and F. A. Sukochev,
  [Spectral flow is the integral of one forms on the Banach manifold of self adjoint Fredholm operators](https://arxiv.org/abs/0807.2129).
- K. van den Dungen and L. Ronge,
  [The APS-index and the spectral flow](https://arxiv.org/abs/2004.01085).
