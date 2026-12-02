# Branched far cap: registration before vacuum evaluation

Date: 2026-09-09. Exploratory construction, not a numbered framework gate.

## Question and proposed restriction

Can an actual tree of terminal intervals determine a far chiral response strong enough to change reflection sign while also determining a correlated tree-level gauge response? The declared new boundary-domain axiom is a G-invariant, selected-source Kirchhoff vertex at the physical long-far G boundary. It is not claimed to follow from a smooth single H interval. Independent domain and determinant audits are pending.

Use a massless transparent H core of length T=1.25 and the existing short-far Gs and long-far G reductions. Attach N identical G-only terminal intervals of length delta at long far. All edges use the same common-trace positive gauge density and canonical Dirac normalization. P+ left sources and P- right sources are continuous across the vertex, with summed complementary flux; each leaf has vanishing complementary chirality. Allowed G gauge values are continuous, fluxes sum, and leaves are Neumann. Forbidden core H/G values remain Dirichlet at the vertex.

Proposed exact responses, to be independently checked:

    z(p)=p K_F(p)=N tanh(p delta)
    F_W(p)=1/[2 sinh^2(p T) (1+z(p)coth(p T))]
    F_Z(p)=(8/5) F_W(p)
    q(p)=(1-z(p)^2)/[sinh(p T)+z(p)cosh(p T)]^2

The existing 24 core angular pairs give V_F=-(6/pi^2) integral p^3 log(1+x q) dp. The gauge contribution is V_G=(3/(16pi^2)) integral p^3 [2log(1+4x(1-x)F_W)+log(1+4x(1-x)F_Z)] dp. Here x=sin^2(theta/2), and V(0)=0. Additional branch modes must be retained in full determinants; their angle independence is a hypothesis to verify.

## Fixed evaluations and diagnostics

Before any vacuum scan, register N in {1,2,3,4,8,16,64} and delta/T in {1/64,1/16,1/4,1,4}: 35 cases. Classify endpoints and stationary points using 257 uniform x values supplemented by powers of ten near both endpoints, and bracket every detected derivative sign change. This finite search cannot exclude undetected stationary points.

For every N>1, separately locate the unique delta with equal endpoint energies if the proposed formula implies the expected monotonic crossing. This is a mechanism diagnostic, explicitly not a physical determination of delta or a fit to any observed angle. Search delta/T from 1e-6 to 100, extending only with a recorded reason if necessary. Evaluate the full potential there and at 0.9 and 1.1 times that diagnostic delta (18 additional cases).

Use Gauss-Legendre quadrature of order 64 on momentum panels [1e-6,.01,.05,.2,.5,1,2,4,8,16,32], including p^3 in the weights. Repeat candidate lowest minima and endpoint-balance points with order 128. Independently check selected values with adaptive integration, and exact finite-dimensional gauge and fermion determinants including branch caps. Record failures instead of silently changing the original results. Register additional validation before running it.

## Claim limits and free inputs

N is discrete topology, delta/T is a geometric modulus, and a common gauge density remains a normalization. Identical branch lengths/normalizations and the vertex domain are restrictions, not consequences established here. No branch length stabilization, scalar/radion vacuum, anomaly completion at defects, radiative closure, or observed coupling/mass prediction is assumed. Any angular minimum is conditional on fixed geometry. Angle-independent cap determinants cancel from the angular comparison but cannot be discarded in a later joint geometric vacuum calculation.

A successful construction must establish a consistent positive domain and correlated responses before its angular numerical result is promoted. A stable broken angular vacuum in a chosen parameter region does not make breaking unavoidable throughout the restricted family.
