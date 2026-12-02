# Physical unitarity gate (SC259)

> **Domain refinement (SC260):** the finite field complex used here omits the
> \(S^3/T^*\) KK tower whose first threshold is
> \(M_3/\Lambda=7.52\times10^{-6}\).  Its fixed-field physical \(S\)-matrix is
> therefore asserted for \(E\ll M_3\), not for the whole interval
> \(E<\Lambda\).  A unitary description above \(M_3\) requires a new active-field
> EFT and threshold matching.  This narrows the domain but does not change the
> positivity or BRST-unitarity proof below the first omitted threshold.

## Result

Gate 5 has a necessary split verdict.

1. **The field complex written literally in SC254 fails physical positivity.**
   It retained the fibre trace/conformal variable \(u\) as an independent
   propagating scalar even though its geometric kinetic direction is
   wrong-sign and its kinetic prefactor is explicitly unresolved.
2. **The actual below-cutoff relative-vacuum EFT closes perturbatively after a
   forced EFT reclassification.**  Since
   \(M_u=M_X=\sqrt{189}\,\Lambda>\Lambda\), \(u\) is not a low-energy
   asymptotic field.  It is integrated out and may enter only through local
   coefficients to be adjudicated by Gate 6 matching.

On this reduced complex, the causal relative \(S\)-matrix is unitary order by
order, preserves the interacting BRST cohomology, and satisfies the first
nontrivial optical-theorem identity with only positive-norm physical states in
the cut.  This is perturbative EFT unitarity for \(E/\Lambda<1\), not an
above-cutoff or nonperturbative completion.

## 1. Why the literal complex fails

SC254 listed a heavy trace/conformal scalar \(u\) among the local dynamical
fields and made it a BRST singlet,

\[
su=\mathcal L_\xi u.
\]

The metric-bundle geometry gives the trace direction negative DeWitt norm.  A
BRST-singlet wrong-sign scalar is neither gauge nor ghost: its one-particle
state survives in BRST cohomology with negative norm.  A Morse potential or a
large positive mass changes the pole position but not the sign of its residue.
The Gibbons--Hawking--Perry contour can define a Euclidean saddle integral; it
does not turn that degree of freedom into a positive-norm Lorentzian particle.

The programme itself supplies the correct EFT resolution:

\[
\frac{M_u}{\Lambda}=\sqrt{189}=13.747\ldots>1.
\]

The selected theory of SC253 is defined only for \(E/\Lambda<1\).  A state
heavier than the cutoff cannot belong to its asymptotic Hilbert space.  The
low-energy field complex is therefore

\[
\Phi_{<\Lambda}
=(e,A_K,\phi,\nu_i,\chi_i,\psi;
  \text{ghosts, antighosts and auxiliaries}),
\]

with \(u\) absent.  Removing a BRST-inert direct summand preserves the SC254
master equation and the SC255 Green-hyperbolic subcomplex.  Its virtual effects
are encoded, if justified, by Hermitian local Wilson coefficients.

This has a real downstream consequence: the trace determinant
\(D_{\rm tr}=189^{-1/11}\), the trace threshold, and any identification of its
pole with a physical leptoquark are not inputs to the unitary low-energy
theory.  They become Gate 6 matching claims and require a unitary constrained
or UV description.  They cannot be justified by propagating the wrong-sign
\(u\) field inside the EFT.

## 2. Positive free BRST cohomology

On the reduced two-derivative complex:

- The compact gauge algebra \(\mathfrak k\) has
  \(B|_{\mathfrak k}<0\), so the Yang--Mills energy form
  \(-B|_{\mathfrak k}\) is positive.  The noncompact
  \(\mathfrak m\)-valued gauge vectors are absent.
- The coset fields take values in the Riemannian symmetric space
  \(SO(6,4)/K\), with positive Cartan metric
  \(\langle X,Y\rangle_\theta=-B(X,\theta Y)\).
- The \(\nu_i\) scalars use the ordinary positive kinetic pairing.
- The three Weyl \(\mathbf{16}\)s and Dirac \(\mathbf{45}\) use the standard
  positive CAR representation.
- The Einstein--Hilbert sign fixed in the selected branch gives positive energy
  to transverse-traceless helicity-two gravitons.

De Donder/Lorenz gauge introduces an indefinite auxiliary Fock space, but its
negative-metric components are not physical.  Longitudinal and timelike gauge
polarizations, diffeomorphism and local-Lorentz gauge components, ghosts,
antighosts and Nakanishi--Lautrup auxiliaries form BRST doublets/quartets.
The local Lorentz complex removes the antisymmetric tetrad components, and the
diffeomorphism constraint removes the non-TT graviton components.  Consequently

\[
H^0(Q_0)\simeq
\mathcal H_{\rm grav}^{\rm TT}
\oplus\mathcal H_{K}^{\rm transverse}
\oplus\mathcal H_{\phi,\nu}
\oplus\mathcal H_{\chi,\psi}
\]

has a positive inner product on the stable SC247 vacuum component.

This statement is scoped to backgrounds for which that physical Hessian has no
below-cutoff tachyonic instability.  The Wilson-stable stationary vacuum used by
SC247 is in this class.  An arbitrary solution with an unstable physical Hessian
would not define the scattering sector used below.

## 3. Causal perturbative unitarity

For a compactly supported, self-adjoint interaction \(V=V^*\), define the
Bogoliubov relative matrix

\[
S(V)=\mathcal T\exp(iV/\hbar).
\]

The unitarity normalization of the SC256 Epstein--Glaser products is

\[
S(V)^*=S(V)^{-1}.
\]

It is compatible with locality, covariance, causal factorization and the
microlocal spectrum condition.  Gate 4 removes the local and global anomaly
obstructions, so the time-ordered products may simultaneously satisfy the
quantum BRST Ward identity.  Equivalently, with \(Q\) the interacting BRST
charge,

\[
[Q,S(V)]=0
\]

to every declared perturbative order.  Hence \(S(V)\) maps closed states to
closed states and exact states to exact states.  It descends to

\[
S_{\rm phys}:H^0(Q)\longrightarrow H^0(Q).
\]

Because the auxiliary-space \(S\)-matrix is star-unitary and the induced form
on \(H^0(Q)\) is positive, \(S_{\rm phys}\) is unitary.  Gauge-fixing changes
are BRST-exact canonical transformations and act trivially on this cohomology.
This is the causal/BRST mechanism proved for Yang--Mills in the
Epstein--Glaser framework and implemented on curved globally hyperbolic
spacetimes by the interacting BRST construction of Hollands.  The BV/QME
formulation used here is the perturbative algebraic construction of
Fredenhagen and Rejzner.

At finite loop and EFT order, the precise statement is

\[
S_{\le L,\le D}^{*}S_{\le L,\le D}
=1+O(\hbar^{L+1})+O((E/\Lambda)^{D+1}),
\]

with the second remainder understood in the declared EFT power counting.

## 4. Higher derivatives do not add asymptotic ghosts

SC255 fixed the free propagator from the two-derivative Hessian \(P_2\).  A term
\(P_4/\Lambda^2\) is an interaction insertion.  At finite order one uses

\[
P_2^{-1}
-P_2^{-1}\frac{P_4}{\Lambda^2}P_2^{-1}+\cdots,
\]

so no new denominator zero is introduced.  Resumming instead would give

\[
\frac1{p^2+a p^4/\Lambda^2}
=\frac1{p^2(1+a p^2/\Lambda^2)},
\]

and create a cutoff-scale extra pole.  That resummed theory is explicitly not
the selected EFT.  SC249 independently removed the purported \(R^2\)
scalaron at \(a_4\), so no such particle is present in the retained free
spectrum.

## 5. First nontrivial optical theorem

Write \(S=1+iT\).  Star unitarity gives

\[
i(T^*-T)=T^*T.
\]

Between physical states, at the first order with an absorptive loop,

\[
2\,\mathrm{Im}\,langle f|T^{(2)}|i\rangle
=\sum_{n\in H^0(Q)}
\langle f|T^{(1)*}|n\rangle
\langle n|T^{(1)}|i\rangle,
\]

including the appropriate on-shell phase-space integration.  The BRST Ward
identity pairs every unphysical gauge/gravity polarization with its ghost
partner.  Those quartet contributions cancel in the discontinuity, leaving
only transverse compact-gauge modes, TT gravitons, physical scalars and
fermions.  The right-hand side is therefore a sum over positive-norm states.

This is the Cutkosky statement Gate 5 needs.  It is structural and does not
depend on the numerical values of unmatched Wilson coefficients, only on their
Hermiticity and the EFT power counting.  If Gate 6 were to return a complex
coefficient for a self-adjoint operator, that matching prescription would be
rejected as incompatible with this gate.

## 6. Scope boundary

The result does not assert more than the selected theory supplies.

- On every SC255 background there is a compactly supported **local causal
  relative \(S\)-matrix** satisfying star unitarity.
- A conventional in/out scattering matrix and phase-space optical theorem are
  asserted only on the stationary/asymptotically stationary SC247 vacuum
  subclass.  There is no claim of a global de Sitter \(S\)-matrix.
- The result is formal perturbative unitarity at fixed loop/EFT order.  It does
  not establish convergence, nonperturbative unitarity, black-hole sectors, or
  physics at \(E\ge\Lambda\).
- Reintroducing \(u\) as a propagating wrong-sign state, or resumming the
  higher-derivative free operator, reopens and fails Gate 5.

## Verdict

**Gate 5 is closed for the correctly reduced below-cutoff relative-vacuum EFT,
and fails for the literal SC254 complex with propagating \(u\).**  The closure
is the physically relevant one because \(M_u/\Lambda=\sqrt{189}>1\): the
selected EFT has no authority to include that state.  The remaining fields
have positive BRST cohomology, the anomaly-free causal \(S\)-matrix is unitary
on it, and the first absorptive identity cuts only through physical states.

Primary references:

- [Hurth, *Nonabelian Gauge Theories: The Causal Approach*](https://arxiv.org/abs/hep-th/9411080)
- [Hollands, *Renormalized Quantum Yang--Mills Fields in Curved
  Spacetime*](https://arxiv.org/abs/0705.3340)
- [Fredenhagen--Rejzner, *Batalin--Vilkovisky formalism in perturbative
  algebraic quantum field theory*](https://arxiv.org/abs/1110.5232)
- [Grillo, *Causal Quantum Gravity*](https://arxiv.org/abs/hep-th/9910060)
- [Donoghue, *The effective field theory treatment of quantum
  gravity*](https://arxiv.org/abs/1209.3511)

## Reproduction

```powershell
python scripts/259_physical_unitarity_gate.py
```
