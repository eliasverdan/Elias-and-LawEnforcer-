# A minimal finite communication channel for a second mass

9 September 2026. Constructive successor-action test using existing metric-bundle fields. No empirical mass or mixing angle is fitted. The previous action, Card and papers are preserved; graph locality of the flavour interactions is an explicitly new restriction.

**Finding:** three flavour-bearing matrix blocks at two existing vertices support a nonzero, ultraviolet-finite one-loop contribution to a second charged mass. The complete graph still uses both original edges and all three vertices. Minimality is proved within the stated charged, single-rank-one-seed, fixed-source, mixed-scalar class. This is a finite mass-generation channel at an admissible relative orientation, not a dynamically selected physical vacuum.

**Remaining obstruction:** the local scalar potentials select ranks, but not the required relative orientations. In the generic leading weak-seed orientation potential, the minimum occurs at an aligned or orthogonal configuration that kills this channel. A successful flavour theory must overcome that selection problem; the nonzero example alone does not do so.

## 1. The actual minimal layout

The inventory has two edges, I_s and I_l, with one junction J, one short far end F_s and one long far end F_l. Both short multiplets are on the same short edge. Their far coefficient fields are at the same vertex, not two separate scalar locations.

| Existing support | Active family information | Role |
|---|---|---|
| Junction J | One existing right bridge Y, e.g. lambda_e, of rank one | Supplies the occupied massive-family direction; other right bridges remain aligned |
| Short far end F_s | Existing Hermitian H_F,Psi_L | Supplies a second direction on the A family space |
| Short far end F_s | Existing Hermitian H_F,Psi_R | Supplies a second direction on the B family space |
| Long far end F_l | Existing endpoint reduction and Wilson transport | Completes the chirality-changing propagation path; no new flavour field |

The universal left bridge, original bulk fermions and all other fields remain part of the construction. The count is three **flavour-bearing matrix blocks**, not three fields in the entire theory. The two new active far backgrounds act on complete Pati-Salam multiplets; they are not separately assigned to charged-lepton components.

```mermaid
flowchart LR
  F["Short far end F_s: H_L, H_R; local L/R mass forbidden"]
  J["Junction J: universal left bridge and rank-one Y"]
  W["Long far end F_l: existing Wilson reduction"]
  F ---|"I_s, length L0/4"| J
  J ---|"I_l, length L0"| W
```

The relevant fermion line travels F_s -> J -> F_l -> J -> F_s. A mixed scalar propagator joins the two kinetic vertices at F_s. No elementary Higgs, extra interval, new family gauge connection or new scalar species is introduced.

## 2. Why the contribution is forbidden locally

The newly imposed global family assignment is A={Psi_L,Psi_q,Psi_l}, B={Psi_R}. This is a global symmetry of a specified successor action, not a local family gauge symmetry.

At F_s, the full gauge group is Pati-Salam. The short multiplets transform as (4,2,1) and (4,1,2). Their cross mass requires a weak (2,2) intertwiner. The SU(2)_L centre changes the sign of the proposed cross bilinear while leaving the existing far kinetic fields and other local bosonic insertions even. No local cross mass can be formed from these fields. Replacing F_s by an SM-only boundary would lose this argument.

At J, only the aligned rank-one bridge carries chirality-changing family information. Analytic local covariants formed from it preserve its two kernels. A mass coefficient containing both far matrices and Y would need fields from different vertices. The new graph-local flavour prescription forbids that as an independent bare/local counterterm.

Together these restrictions permit a finite effective mass produced by propagation while forbidding a local operator with the same family data at either support. They do not forbid the resulting effective nonlocal interaction after the graph is integrated out.

This restriction is substantive. The old product-of-distances coefficient potential couples all 312 coordinates, and the old EFT permits functions that are local on the four-dimensional base but nonlocal on the internal graph. Those prescriptions do not supply the locality needed here. The new candidate replaces the flavour potential and excludes an independent flavour-sensitive nonlocal matching coefficient. Fixed g and b are used; no all-sector gravity/radion locality or UV completion is inferred.

## 3. Local potentials and an explicit two-family configuration

Retain the previously constructed rank-one potential for Y at J. At F_s use the existing canonical Hermitian fields Phi_a=M_F H_a, a=A,B, choose h_A,h_B>0, and set

    p_a = Tr(Phi_a^2)-h_a^2,
    V_F = sum_a {lambda_a Tr[(Phi_a^2-h_a Phi_a)^2]+eta_a p_a^2}
          + kappa p_A p_B,
    lambda_a,eta_a>0, kappa^2<4 eta_A eta_B.

This is a bounded renormalizable local scalar potential. Every minimum has Phi_a=h_a C_a, with C_a a rank-one orthogonal projector. It contains no measured eigenvalue list. The radial fields phi_a C_a have squared masses

    m_a^2=2(lambda_a+4 eta_a)h_a^2,
    mu_AB^2=4 kappa h_A h_B.

The remaining Hermitian scalar directions have four positive transverse eigenvalues and four physical orbit zeros per matrix. All those fields remain present. The mixed radial covariance, to first order in kappa, is

    D_AB^(1)(p) = -4 kappa h_A h_B / [(p^2+m_A^2)(p^2+m_B^2)].

Choose the occupied family as e3, Y proportional to P3. For the existence witness choose C_A=C_B=uu† with u=(e2+e3)/sqrt(2). This orientation is declared, not dynamically selected. Projection onto the initially massless e2 states gives

    e2† C_A P3 C_B e2 = 1/4,
    det[(P3+t C_A P3 C_B) restricted to (e2,e3)] = t/4.

Thus a nonzero coefficient of this tensor increases the active rank from one to two. In contrast, projection of A Y+Y B onto both tree null spaces vanishes. Positive kinetic normalization or factorized running alone cannot give this result. The e1 family remains a spectator.

## 4. Actual quantum vertex, graph kernel and nonzero result

The actual symmetrized boundary action produces a scalar vertex K'_a (slash p+slash q)/2. At zero external momentum it still contains slash q/2. Keeping the derivative of K in the natural source equation is essential. A purely kinetic seagull vanishes at zero external momentum. At the order linear in kappa, the diagonal scalar covariances do not change; the mixed scalar line isolates the relevant ordered LR insertion.

Work to leading order M_F^-2 with fixed canonical scalar scales. Then K'_a=L0 C_a/M_F and the internal graph and external norm can be evaluated at universal K=L0. The nonzero background exp(h_a C_a/M_F) contributes higher terms; it has not been falsely identified with the identity.

For the [fixed candidate inputs](FLAVOUR_LOCALITY_CANDIDATE_2026-09-09.json), L0=1 units give ell_s=1/4, ell_l=1, theta=1, zero bulk masses, bridge strengths g_L=g_R=0.1, h_A=h_B=1, lambda_a=eta_a=0.1, kappa=0.01 and M_F=100. The radial squared masses are one and the mixed squared mass is 0.04.

The exact far-source chirality Green function is

    G_LR(p) = -g^2 v csch^2(p/4) / [r^2 v^2+(r t+a g^2)^2],
    a=coth(p/4)+p, r=1+2p coth(p/4)+p^2,
    A=cosh(p)+p sinh(p), B=p cosh(p)+sinh(p),
    c=cos(1/2), s=sin(1/2), D=c^2 B^2+s^2 A^2,
    v=cs(1-p^2)/D, t=p+AB/D.

It agrees with direct forcing of the unreduced eight-dimensional source matrix, which retains the entire graph tower. The actual Robin reflection makes G_LR change sign at p=1. An assumed positive propagator would therefore have been incorrect.

The radial loop coefficient is

    I = integral_0^infinity dp p^5 D_AB^(1)(p) G_LR(p)/(32 pi^2).

The factor follows from the four-dimensional radial measure and the two symmetrized derivative vertices. There is no closed spin trace, colour factor, extra family factor or duplicate mixed-scalar factor of two for this fixed external charged state.

| Quantity | Result |
|---|---:|
| Numerical loop coefficient I | 7.105506305 x 10^-10 |
| Directed lower bound on I | Greater than 5.14085 x 10^-10 |
| Actual left external augmented norm Z_L | 2.2789533923122857 |
| Actual right external augmented norm Z_R | 2.25 |
| Leading projected mass coefficient I/[4 M_F^2 sqrt(Z_L Z_R)] | 7.844694894 x 10^-15 / L0 |

The long component of the left zero mode matters: its norm is Z_L=9/4+g_L^2(s^2+2)/c^2. An independent solve using the original endpoint polarizations reproduces the bulk, junction and far terms separately. Independent tanh-sinh integration agrees with the graph author's Gauss-Legendre calculation. These decimal estimates are diagnostics; the separate directed lower bound establishes nonvanishing.

For p>=4 the exact kernel obeys |G_LR(p)| <= 0.195868 exp(-2.5p)/p^6. The complete round-trip length is 2 ell_s+2 ell_l=2.5 L0. The absolute integral tail above 16 is less than 4.02025 x 10^-29. The infrared integrand is O(p^5). This particular diagram requires no UV or IR subtraction. Other local subdivergences and matching coefficients still need the ordinary consistent renormalization treatment.

The displayed value is a coefficient linear in kappa and leading in M_F^-2, not the complete mass at M_F=100. Keeping the exact mixed scalar covariance changes this channel by about 0.1202%; that diagnostic does not bound all higher scalar, graph, gauge or vacuum effects. The large M_F and other numbers are illustrative inputs, not calibrated predictions.

## 5. In what sense this is minimal

Within the charged, one-seed, family-universal-bulk, existing-fixed-source class used here:

1. A rank-one seed alone preserves both unoccupied chiral family spaces.
2. One additional far Hermitian matrix acts on only one family space. The opposite kernel remains protected, so it cannot create a second Dirac singular value.
3. Two appropriately oriented far matrices can reach both kernels; the nonzero loop above proves sufficiency for this channel.
4. Putting all three flavour tensors at J permits a local composite bridge correction and loses the intended separation. Placing the pair at F_s uses its stronger gauge symmetry to forbid the direct mass.

The minimum is therefore three active flavour-bearing blocks on two flavour supports in this class. All three original geometric vertices remain in the propagation problem. This is not a global minimum over arbitrary neutral-sector condensates, new symmetries, composite interactions or changed source maps.

## 6. The orientation obstruction remains substantive

The far potentials select projector ranks; they do not select the angle between their occupied directions and Y. In the convention where Y maps B to A, write Y=y a b† and define x=a† C_A a and z=b† C_B b, both in [0,1]. At leading order |y|^2, a closed fermion loop with the other backgrounds family-universal has orientation dependence

    V_2(x,z)=A+B x+C z+D x z.

A bilinear function on this square has a minimum at a corner; unless parameters make a flat or tied direction, its minimum selects alignment or orthogonality. Set P_A=I-aa† and P_B=I-bb† for unit a,b. At every corner the doubly projected tensor P_A C_A Y C_B P_B vanishes. The unprojected tensor can remain nonzero on the already occupied family. Thus generic leading weak-seed alignment can eliminate the very mass contribution demonstrated at the chosen interior orientation.

This is a scoped leading-order obstruction, not a solution of the full determinant vacuum at the finite witness inputs. Higher-order terms, additional independently selected orientations or a protected competition could change it, but that must be calculated. We have found a finite communication mechanism; we have not established that the quantum vacuum chooses to use it.

The scalar portal kappa, singlet scalar scales and local higher operators are still action inputs. The finite primitive loop does not determine them or establish protection of a scalar scale against a large cutoff. The original full interacting regulator and UV questions also remain open.

## 7. Evidence and reproduction

The complete derivations are the [minimality and counterterm audit](FLAVOUR_LOCALITY_MINIMALITY_2026-09-09.md), [scalar and vertex calculation](FLAVOUR_LOCALITY_RADIATIVE_MASS_2026-09-09.md), and [exact graph kernel and interval certificate](FLAVOUR_LOCALITY_GRAPH_KERNEL_2026-09-09.md). The [independent check](FLAVOUR_LOCALITY_INDEPENDENT_REVIEW_2026-09-09.py) verifies normalization directly from the original source polarizations and uses a different quadrature rule.

Run `python audits/FLAVOUR_LOCALITY_VALIDATION_2026-09-09.py` to reproduce this pass and its preservation checks. A passing audit verifies the stated finite mechanism and its limitations; it does not promote an observed mass prediction or a selected quantum vacuum. No numbered gate is opened, and the old Card, manuscripts and numerical results remain unchanged.
