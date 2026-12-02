# Phase-sensitive completed-wall vacuum-functional gate (v94)

**Registration written before the certificate run.**  
**Planned certificate:** `scripts/463_phase_sensitive_wall_vacuum_functional.py`  
**Scope:** the committed local boundary/ALE/spectral functional through
dimension four, the retained polarized-K3 period domain, and the four charged
Majorana overlaps constructed in scripts 458--462.

## 1. Question

Can the presently committed effective functional select an isolated physical
vacuum on the completed-wall K3/ALE moduli and thereby determine the complex
five-vector

\[
 (m_{12}^2,d_1,d_2,b_1,b_2)
\]

without choosing a numerical K3 representative or inserting a new
phase-sensitive coefficient?

The physical selection space tested here is

\[
 \mathcal M_{\rm phys}
 =\Omega_S^\circ/\Gamma_S
  \times S^1_{\Phi}
  \times \mathcal A,
 \qquad
 \dim_{\mathbb C}\Omega_S=10,
\]

where \(\mathcal A\) denotes amplitude/profile directions and

\[
 \Phi=\arg\!\left(\frac{d_2b_1^2}{d_1b_2^2}\right)
\]

is the rephasing-invariant Majorana phase.  The three family rephasings have
already been quotiented; a flat \(\Phi\) direction is physical, not gauge.

## 2. Functional class frozen before evaluation

The committed local functional is tested in the form

\[
 \Gamma_{\rm comm}^{(\le4)}
 =\Gamma_{\rm grav}^{(\le4)}[g]
  +\Gamma_{\rm ASD}^{(\le4)}[g,A_a]
  +V_{\rm int}^{(\le4)}[d_i,b_i,m_{12}^2]
  +\Gamma_{\partial,\eta,T}^{(\le4)}.
\]

This notation does not identify independent counterterms.  It collects the
already-censused local terms: fixed-volume and Einstein terms,
curvature-squared/Euler/signature terms, harmonic line-connection energies,
the dimension-at-most-four interface polynomial, and the fixed-link
APS/eta/torsion data.  No unregistered nonlocal determinant, \(a_6\) term, or
chosen numerical representative is admitted into the primary test.

The charged Majorana variables are ordered as

\[
 z=(d_1,d_2,b_1,b_2),
\]

with family-rephasing charge matrix

\[
 Q=
 \begin{pmatrix}
  0&0&1&1\\
  2&0&1&0\\
  0&2&0&1
 \end{pmatrix}.
\]

A monomial \(z^\alpha\bar z^\beta\) is physical only if
\(Q(\alpha-\beta)=0\).  The certificate will enumerate this invariant ring by
total degree rather than assuming that a phase term is present.

## 3. Preregistered tests

### A -- committed-source audit

1. Confirm the ten-complex-dimensional retained period domain.
2. Confirm that the counterterm census stops at dimension four.
3. Confirm the rank-three phase-charge matrix and the single invariant phase.
4. Confirm that the selected spatial package remains absent and that no
   arbitrary Weierstrass representative may be promoted to the vacuum.

### P -- phase-invariant degree

1. Compute \(\operatorname{rank}Q\) and its primitive integer kernel.
2. Exhaust all invariant monomials through total degree four.
3. Find the least total degree of a phase-sensitive invariant.
4. Verify directly that the primitive candidate is family-rephasing invariant
   and carries phase \(\Phi\).

### G -- geometric-moduli dependence

On a fixed-volume Ricci-flat hyperkahler four-fold with the selected root
classes orthogonal to the positive three-plane, test the local identities

\[
 R=\operatorname{Ric}=0,
 \qquad
 \int |\operatorname{Riem}|^2=\hbox{topological},
 \qquad
 \int F_a\wedge *F_b=\hbox{intersection-form data}.
\]

The fixed boundary link, eta invariants, torsions and the resolved
negative-\(E_6\) curvature energy are then tested for period-point
independence.  A chamber choice is not counted as a point selection.

### H -- quotient-Hessian isolation

Give all amplitude/profile directions the strongest favorable positive
Hessian allowed by the test.  Compute the rank and nullity of the full Hessian
on the physical quotient.  Isolated selection requires zero nullity after
removing only genuine gauge/diffeomorphism directions.

### E -- minimal extension

If the first phase-sensitive invariant occurs above degree four, add only its
real Wilson term and determine what it can and cannot select.  Then state the
additional geometric condition a nonlocal determinant would have to satisfy:
full rank on the twenty real period directions.  This extension is a
sufficiency witness, not a committed derivation.

## 4. Predeclared exits

1. **Exit 1 -- isolated selection:** a committed phase-sensitive term is
   present and the quotient Hessian is nondegenerate on every physical
   period/phase/profile direction.  Publish the selected five-vector and rerun
   the solar gate.
2. **Exit 2 -- partial phase selection:** the committed functional fixes
   \(\Phi\) but retains geometric flat directions.  The phase result may be
   recorded, but the five-vector and ordering remain open.
3. **Exit 3 -- resolved local-functional no-go:** the dimension-four
   invariant ring is phase-blind and the local geometric functional is
   constant on the retained period domain.  Isolated selection is impossible
   at the committed truncation.  Identify the first missing invariant and the
   exact nonlocal Hessian target.
4. **Exit 4 -- inconsistent record:** a source anchor, charge law, or local
   geometric identity fails.  Stop without a selection claim.

No empirical oscillation target enters any test.  A positive result must be a
source-level selection theorem, not a fit to \(\theta_{12}\) or to an ordering.

---

## 5. Result: the registration itself fires Exit 4

**Script 463 passes 35/35 checks as a source-completeness audit and resolves
the preregistered inconsistent-record exit.**  The four-variable calculation
was correct in its stated subspace, but that subspace was not the full
committed Majorana texture.  Gate 453 states that the two deck-invariant slots

\[
 A=M_{00},\qquad P=M_{12}
\]

are the committed derived texture.  Omitting them from a gate about the full
effective vacuum functional invalidates the proposed Exit-3 inference.

For the restricted vector \((d_1,d_2,b_1,b_2)\), the first phase-sensitive
polynomial is indeed

\[
 I_6=d_2b_1^2\bar d_1\bar b_2^2,
\]

at degree six.  This is retained as a charged-only invariant-ring theorem.
It is not a theorem about the full committed sector.

For

\[
 M=\begin{pmatrix}
 A&b_1&b_2\\
 b_1&d_1&P\\
 b_2&P&d_2
 \end{pmatrix},
\]

the full family-rephasing charge matrix is

\[
 Q_6=
 \begin{pmatrix}
 2&0&0&0&1&1\\
 0&1&2&0&1&0\\
 0&1&0&2&0&1
 \end{pmatrix},
\qquad
 \operatorname{rank}Q_6=3.
\]

Thus the full six-entry texture has three physical phase directions.  Exact
enumeration gives six primitive phase-sensitive quartics, up to conjugation:

\[
\begin{aligned}
J_1&=A d_1\bar b_1^2,&
J_2&=A d_2\bar b_2^2,&
J_3&=d_1d_2\bar P^2,\\
J_4&=AP\bar b_1\bar b_2,&
J_5&=d_2b_1\bar P\bar b_2,&
J_6&=d_1b_2\bar P\bar b_1.
\end{aligned}
\]

In particular,

\[
 \Phi=\arg J_2-\arg J_1
 =\arg\!\left(\frac{d_2b_1^2}{d_1b_2^2}\right).
\]

The certificate also expands the transferred finite spectral quartic exactly:

\[
 \left.\operatorname{tr}(M^\dagger M)^2\right|_{\rm phase}
 =4\operatorname{Re}(J_1+J_2+J_3)
  +8\operatorname{Re}(J_4+J_5+J_6).
\]

So a dimension-four phase-sensitive candidate already exists.  The original
claim that the first selector must be degree six is false for the full
committed texture.

## 6. Scope of the correction

This result does **not** prove isolated selection.  The transferred finite
spectral potential is not automatically the commutative fourteen-dimensional
spectral action used by the main construction, and its finite quartic matching
is explicitly not fixed by the Hom-line topology.  The selected relative EFT
also requires every symmetry-allowed local counterterm at the declared order.
Most importantly, the numerical K3 metric, harmonic connections, normalized
profiles, spatial eigensections and boundary matrices remain 0/5 present.

The geometric calculation in the first draft is retained only as a conditional
lemma: on a strengthened fixed-volume/full-E8-compatible complex-period slice,
with primitive ASD root-line curvatures and in Gate 456's shrinking-cap limit,
the pure bulk/topological background block is constant.  Full-E8 compatibility
is extra in the current record, and this slice is not the full K3/ALE metric or
finite-pregluing moduli space.  It does not follow that the complete
profile-dependent matter functional has rank-zero period Hessian.  If
\(V=V(q,Z)\) and \(Z(q)=(A,P,d_1,d_2,b_1,b_2)\), its pullback contains

\[
 V_{qq}+V_{qZ}DZ+(DZ)^TV_{Zq}
 +(DZ)^T V_{ZZ}(DZ)+\sum_i V_{Z_i}D^2Z_i,
\]

as well as determinant contributions.  None of these derivatives is present
in the current record.

**Gate-463 verdict: Exit 4 -- original registration incomplete.**  No
five-vector, ordering, phase-blindness theorem, or full Hessian-rank claim is
promoted.  A clean full-six-slot functional-definability adjudication follows
as script 464.
