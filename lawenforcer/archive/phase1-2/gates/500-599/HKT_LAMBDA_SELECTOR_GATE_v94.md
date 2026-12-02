# HKT lambda-selector gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 588 — 2026-08-14**  
**Certificate:** `scripts/588_hkt_lambda_selector.py`  
**Registered before the certificate was written or run.**  
**Consumes:** the programme DeWitt convention in `FOUNDATION_CONTRACT_v94.md`
and the primary ADM/Hojman--Kuchař--Teitelboim literature.  
**Does not edit:** the monolith, foundation contract, shared ledgers, or gates
586/587/589/590.

## 1. Question

Does hypersurface-deformation/path independence actually derive the
programme's

\[
 G^{(4)}_\lambda(h,k)
 =q^{\mu\rho}q^{\nu\sigma}h_{\mu\nu}k_{\rho\sigma}
  +\lambda\,\operatorname{tr}_q(h)\operatorname{tr}_q(k),
 \qquad \lambda=-\frac12,
\]

or does it determine a different object and require a new bridge input?

Three spaces must not be conflated:

1. the finite-dimensional programme fibre
   \(T_q\operatorname{Lor}^+(T_x^*X)\cong\operatorname{Sym}^2T_x^*X\),
   where \(q\) is a four-dimensional Lorentzian metric;
2. the tangent space to the ADM configuration space of positive spatial
   three-metrics, containing the velocity/extrinsic-curvature variable
   \(K_{ij}\);
3. its cotangent space, containing the contravariant momentum density
   \(\pi^{ij}\), on which the ADM Hamiltonian supermetric acts.

## 2. Frozen conventions and computations

For a positive metric \(\gamma\) in dimension \(d\), strip the inessential
positive density factor and write

\[
 B^{(d)}_\lambda(s,t)
 =\operatorname{tr}(\gamma^{-1}s\gamma^{-1}t)
  +\lambda\,\operatorname{tr}(\gamma^{-1}s)
             \operatorname{tr}(\gamma^{-1}t).
\]

Relative to the trace/traceless splitting, its associated operator has
eigenvalues

\[
 1\quad\left(\frac{d(d+1)}2-1\text{ times}\right),
 \qquad 1+d\lambda\quad(1\text{ time}).
\]

The coefficient of the inverse form is to be computed, not assumed:

\[
 I_d(\lambda)=-\frac{\lambda}{1+d\lambda}.
\]

The certificate will perform the following exact checks.

- **T1 — inverse/direct map.** Prove symbolically that \(I_d\) is an
  involution, that the trace eigenvalues are reciprocal, and that density or
  overall normalization does not alter the trace/traceless coefficient ratio.
- **T2 — ADM/HKT coefficient.** In \(d=3\), require the Hamiltonian form on
  momenta to be

  \[
   \frac1{\sqrt\gamma}
   \left(\pi^{ij}\pi_{ij}-\frac12\pi^2\right),
  \]

  hence \(\lambda_{\rm Ham}=-1/2\), with eigenvalues \(+1\) on the five
  traceless modes and \(-1/2\) on the trace line.  Invert it and require the
  direct velocity form to have \(\lambda_{\rm vel}=-1\), trace eigenvalue
  \(-2\), as in \(K_{ij}K^{ij}-K^2\).
- **T3 — programme restriction.** Embed a spatial variation by
  \(q=dt^2-\gamma\) and \(h=0\oplus(-s)\).  Require the restriction of
  \(G^{(4)}_{-1/2}\) to equal \(B^{(3)}_{-1/2}\) exactly.  Check its spatial
  inertia \((5,1)\), the full Lorentzian-fibre inertia \((6,4)\), and the
  four-dimensional trace eigenvalue \(-1\).
- **T4 — bundle bridge.** With

  \[
   s_{ij}=\gamma^{-1/2}\gamma_{ik}\gamma_{jl}\pi^{kl},
  \]

  require the ADM Hamiltonian bilinear to equal
  \(\sqrt\gamma\,B^{(3)}_{-1/2}(s,t)\).  This musical/dedensitizing map is
  the exact bridge by which the HKT momentum co-metric can be compared with
  the programme's spatial tangent form.
- **T5 — dimensional coincidence.** Compare the HKT momentum coefficient
  \(-1/(d-1)\) with the nontrivial self-inverse DeWitt coefficient
  \(-2/n\) in spacetime dimension \(n=d+1\).  Determine in which spatial
  dimension they coincide.
- **T6 — dependency status.** Check that the maintained foundation contract
  still labels `F1-L`/`AX-LAMBDA` as an axiom.  Record, as sourced assertions
  rather than computed facts, the domain and assumptions of the HKT and
  path-independence theorems.

## 3. Pre-registered kills

- **K1 — coefficient mismatch.** Fires if the normalized HKT Hamiltonian
  coefficient in three spatial dimensions is not exactly \(-1/2\).
- **K2 — restriction mismatch.** Fires if the programme's spatial restriction
  at \(\lambda=-1/2\) is not the transported HKT momentum form.
- **K3 — direct/inverse conflation.** Fires if inversion in \(d=3\) leaves
  \(-1/2\) unchanged instead of producing \(-1\).
- **K4 — dimension-generic match.** Fires against any claim that the numerical
  HKT/programme equality is dimension-independent.
- **K5 — ontology-only selection.** Fires against deleting `AX-LAMBDA` if HKT
  requires a spatial canonical phase space, Lorentzian embeddability/path
  independence, time reversibility, and the cotangent-to-tangent bridge not
  supplied by the metric-bundle ontology.

## 4. Pre-registered exits

- **EXIT HKT CONDITIONAL MATCH — NO LEDGER REDUCTION:** K1 and K2 do not fire;
  K3--K5 establish that HKT fixes \(-1/2\) only for the ADM momentum
  co-metric and reaches the programme form through an additional bridge.  The
  bare numerical axiom can be replaced by an `AX-HDA-BRIDGE`, but no
  foundational input is deleted.
- **EXIT CONVENTION MISMATCH:** K1 or K2 fires.  HKT does not select the
  programme coefficient even conditionally.
- **EXIT AX-LAMBDA DELETED:** admissible only if the HDA assumptions and the
  bundle bridge are independently derived from `F0-Y`/`F1-G`.  A numerical
  match alone cannot trigger this exit.

Rails: an overall positive factor, Newton's constant, cosmological constant,
and density weight do not count as changes of \(\lambda\).  A form acting on
velocities is not to be renamed a form acting on momenta.  HKT's result on
spatial superspace is not to be advertised as a theorem directly about the
four-dimensional Lorentzian metric fibre.

## 5. Primary references fixed before evaluation

1. S. A. Hojman, K. Kuchař and C. Teitelboim,
   [*Geometrodynamics regained*](https://doi.org/10.1016/0003-4916(76)90112-3),
   *Annals of Physics* **96** (1976), 88--135.  Its theorem concerns the
   time-reversible canonical representation of hypersurface deformations when
   the intrinsic spatial metric and its conjugate momentum are the sole
   canonical variables.
2. C. Teitelboim,
   [*How commutators of constraints reflect the spacetime
   structure*](https://doi.org/10.1016/0003-4916(73)90096-1),
   *Annals of Physics* **79** (1973), 542--557.  This is the primary
   path-independence/embeddability source and makes the spacetime-signature
   dependence of the normal-normal bracket explicit.
3. B. S. DeWitt,
   [*Quantum Theory of Gravity. I. The Canonical
   Theory*](https://doi.org/10.1103/PhysRev.160.1113),
   *Physical Review* **160** (1967), 1113--1148.  The canonical supermetric is
   introduced as the coefficient of the momenta in the Hamiltonian
   constraint.

*(Everything above this line was written before script 588 was written or
run.)*

---

## 6. Results

First execution of `python scripts/588_hkt_lambda_selector.py`:

```text
COMPUTED: 29/29 passed, 0 failed
ASSERTED: 3 (each with a named source)

K1 coefficient mismatch: did NOT fire
K2 restriction/bridge mismatch: did NOT fire
K3 direct/inverse conflation: did NOT fire
K4 dimension-generic match overclaim: FIRED
K5 ontology-only selector/deletion overclaim: FIRED

EXIT HKT CONDITIONAL MATCH -- NO LEDGER REDUCTION
```

**Clean-room reproducibility rerun.**  The first implementation used SymPy and
passed under the development interpreter, but the bundled clean-room Python
does not provide that third-party package.  The certificate was therefore
rewritten without changing the 29 registered checks, kills, or exit logic.  It
now uses only `fractions.Fraction`, a small exact polynomial/rational-function
ring, and exact Gaussian, Schur-complement and inertia helpers.  The command

```powershell
& '<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' scripts/588_hkt_lambda_selector.py
```

reproduced `29/29 passed, 0 failed`, the three separately sourced assertions,
and the same conditional-match/no-ledger-reduction exit.  Thus the dependency
failure was removed rather than waived; no numerical or floating-point
substitute was introduced.

The non-firing of K3 is the successful outcome of that kill: exact inversion
gives (I_3(-1/2)=-1), so the Hamiltonian and velocity coefficients were not
conflated.  K4 and K5 fire *against the corresponding overclaims*.

### Exact convention map

| object | space and variable | density-stripped coefficient | trace eigenvalue |
|---|---|---:|---:|
| ADM/HKT Hamiltonian co-metric | (T^*_gamma\operatorname{Riem}(\Sigma)), (pi^{ij}) | (-1/2) | (-1/2) |
| inverse/direct ADM metric | (T_gamma\operatorname{Riem}(\Sigma)), (K_{ij}) | (-1) | (-2) |
| programme metric | (T_q\operatorname{Lor}^+(T_x^*X)), (h_{\mu\nu}) | (-1/2) | (-1) in four dimensions |
| programme spatial restriction | (h=0\oplus(-s)) | (-1/2) | (-1/2) in three dimensions |

Thus HKT fixes the first row, not the third.  The first row is isometric, up
to the displayed positive density factor, to the fourth row under

\[
 \pi^{ij}\longmapsto
 s_{ij}=\gamma^{-1/2}\gamma_{ik}\gamma_{jl}\pi^{kl}.
\]

The exact identities certified are

\[
 \frac{1}{\sqrt\gamma}
 \left(\pi^{ij}\rho_{ij}-\frac12\pi\rho\right)
 =\sqrt\gamma\,B^{(3)}_{-1/2}(s,t),
 \qquad
 G^{(4)}_{-1/2}(0\oplus-s,0\oplus-t)
 =B^{(3)}_{-1/2}(s,t).
\]

This is a genuine numerical and bilinear-form match, but it is conditional on
the bridge.  It is not the claim that the ADM velocity supermetric itself has
coefficient (-1/2); exact inversion gives (-1).

### Dependency verdict

The gate does **not** delete `AX-LAMBDA`.  It permits a transparent exchange:

\[
 \texttt{AX-LAMBDA}
 \quad\rightsquigarrow\quad
 \texttt{AX-HDA-BRIDGE},
\]

where the replacement input includes a spatial canonical phase space,
Lorentzian hypersurface-deformation/path-independence structure, the HKT
regularity and time-reversal scope, and the explicit momentum-density to
four-fibre spatial-tangent bridge.  None of those inputs follows from
`F0-Y`/`F1-G` alone.  The replacement is therefore useful as an independent
GR-dynamical characterization and convention check, but it is not a reduction
of the foundation ledger.

Finally, the equality is dimension-specific.  Algebraically continuing the
ADM inverse coefficient to spatial dimension (d) and comparing it with the
nontrivial self-inverse programme coefficient in spacetime dimension
(n=d+1) gives

\[
 -\frac1{d-1}+\frac2{d+1}
 =\frac{d-3}{(d-1)(d+1)},
\]

so the match occurs only at (d=3).  This comparison is an algebraic
dimensional continuation; the cited 1976 HKT theorem itself is the (3+1)
case.
