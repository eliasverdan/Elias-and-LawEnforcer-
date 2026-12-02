# Gate 761B exact lattice quadratic action for the gauge sector

**Date:** 2026-09-04  
**Scope:** replace the assembled gauge Hessian of the derivative-background pilot by the
exact quadratic form of one gauge-invariant lattice action; verify the lattice Ward
identity in its correct off-shell form; re-extract the Wilson kinetic residue `zeta_1`  
**Canonical effect:** none; frozen lattice, Card and package loaded by hash; noncanonical successor  
**Decision code:**
`761B-EXACT-LATTICE-QUADRATIC-ACTION-DERIVED__POSITION-SPACE-GAUGE-INVARIANCE-EXACT-AT-FINITE-AMPLITUDE__OFF-SHELL-WARD-IDENTITY-IS-S2-D-PLUS-S1-DELTA2__T1-GAMMA2-AT-K0-EQUALS-VPP-OVER-4-AND-XI-INDEPENDENT__ZETA1-IS-XI-DEPENDENT-BY-NIELSEN-AND-ENTERS-THE-HIGGS-MASS-ONLY-AT-RELATIVE-ONE-LOOP-ORDER`

## 1. What was wrong

The derivative-background pilot built its Hessian sector by sector and added a
`-2 ad F` curvature term by hand. Testing the lattice Ward identity order by order
in `eps` showed it exact at `eps^0` and `eps^2` but violated at `eps^1`, with a
relative residual of `2.5e-2, 5.0e-2, 1.0e-1, 2.0e-1` at `k = 0.05, 0.1, 0.2, 0.4`:
**linear in `k`**. Since `zeta_1` is the `O(k^2)` coefficient of the `O(eps^2)`
effective action, an `O(k)` error at `O(eps)` contaminates it directly. The cause was
that the pilot coupled the modes `p` and `p +- k` through polarization-diagonal blocks
in a per-mode polarization basis, neglecting the `O(k)` rotation between the two bases,
and discretised the curvature term by averaging.

## 2. The exact action

Five-dimensional Yang-Mills on the frozen two-edge graph, linear finite elements, with
the exactly covariant lattice mixed field strength. The link group element is
`V = exp(h a5) Vbar`, the fluctuation attached at the **left** end, which is what the
frozen covariant derivative (`-I/h` left, `+U/h` right) implies:

    h F_{mu 5}(link) = (d_mu V) V^{-1} + Ad(V) a_mu^R - a_mu^L

Expanding with `Vbar = exp(h Abar_5)`, `Abar_5 = (theta(x)/L) M45`:

| order | expression |
|---|---|
| `F^bg_{mu 5}` | `(d_mu theta / L) M45` -- exact on the lattice, no correction, because `[M45, M45] = 0` |
| `F^(1)_{mu 5}` | `d_mu a5 + h [a5, F^bg_{mu 5}] + P a_mu`, `P = (U R - L)/h` |
| `F^(2)_{mu 5}` | `(h/2)[a5, d_mu a5] + (h^2/2)[a5,[a5,F^bg]] + [a5, U a_mu^R]` |

so the quadratic action is

    S_2 = sum_{mu<nu} 1/2 |d_mu a_nu - d_nu a_mu|^2_{Mcov}
        + sum_mu 1/2 |F^(1)_{mu 5}|^2_{m1} + <F^bg_{mu 5}, F^(2)_{mu 5}>_{m1}
        + junction penalty (1/2) s^T z^{-1} s, one copy per polarization.

Four terms a naive assembly misses, all of them `O(eps)` or `O(eps^2)`:

1. `h [a5, F^bg]` **inside** `F^(1)`. Without it `F^(1)` does not transform in the
   adjoint at the left node: the transporter is `x`-dependent, and
   `d_mu(P phi) = P d_mu phi + [F^bg, U phi_R]` leaves exactly this remainder.
2. `(h/2) <F^bg, [a5, d_x a5]>` -- an `a5`-`a5` term linear in `eps` and in `k`.
3. `-(h^2/2) |[a5, F^bg]|^2` -- an `eps^2` mass for `a5`.
4. `<F^bg, [a5, U a_x^R]>` -- the exact lattice curvature coupling, i.e. the correct
   discretisation of `-2 ad F`, with the transporter in the right place.

All four polarizations `a_mu` carry the junction boundary states and the penalty, and
`a5` carries **no** junction term (`F_55 = 0`): both facts follow from the junction
boundary derivation, and the frozen coexact Wentzell mass `p^2 C` is absent because it
is a gauge-fixing artefact. Every contraction needed reduces to `ad(M45)` by invariance
of the trace form, which the frozen data satisfies exactly (`ad(M45)` is antisymmetric
under both the link and node mass metrics, `U` is orthogonal, `U M45 = M45`,
`ad(M45) M45 = 0`, and the long-edge density is uniform across the eleven generators).

## 3. The Ward identity in its correct form

Once `theta` depends on `x` the background is **not** a solution of the lattice field
equation, so `S'' D = 0` is false. The correct statement, obtained by expanding the
invariance of `S` in powers of the fluctuation, is

    order a^0 :  S^(1)(delta_1 phi) = 0
    order a^1 :  S^(2)(a, delta_1 phi) + S^(1)(delta_2(a, phi)) = 0

with the variations, including the BCH correction forced by the left-attached link
parametrisation,

    delta_1 a_mu = d_mu phi        delta_1 a5 = -P phi
    delta_2 a_mu = [phi, a_mu]     delta_2 a5 = (1/2)[phi_L + U phi_R, a5]

## 4. Verification

**Exact gauge invariance at finite amplitude.** The action is built in position space on
an `x`-circle of period `2 pi / k` (carrying the background) times a `y`-circle
(carrying a perpendicular momentum), with spectral derivatives and band-limited random
configurations, so no Fourier or conjugation convention enters and the fields stay real.

| test | result |
|---|---|
| `S^(1)(delta_1 phi) = 0` | `1.2e-16` relative |
| `S^(2)(a, delta_1 phi) + S^(1)(delta_2(a, phi)) = 0`, `eps = 0.05, 0.23, 0.6` | `2.3e-9, 8.1e-10, 1.4e-10` relative |
| same, `k = 0.1, 0.37, 1.0` and perpendicular momentum `0, 0.8, 2.5` | `2.4e-9` worst over the whole sweep |
| at `eps = 0` both sides vanish identically | `2.5e-28` |

**Mode-space blocks.** At `eps = 0` the functional reproduces the derived consistent
quartet of the junction-boundary certificate to `1.9e-12` at every angle and momentum,
and is exactly gauge-parameter independent (spread `1.5e-12`).

**T1, the decisive test.** At `k = 0` the background is constant, hence a solution, so
the `O(eps^2)` coefficient must equal `V''/4` *pointwise in the momentum* and must be
exactly `xi`-independent. Both hold:

| quantity | result |
|---|---|
| `xi`-spread of `gamma_2(0)`, `xi in {1, 3, 1/2}` | `2.0e-13` worst |
| `gamma_2(0)` against `V''/4` | `8.1e-7` worst, consistent with the `O(d^2)` error of the finite difference used for `V''` |
| large-momentum behaviour | `gamma_2(0)` decays with `V''`, as it must |

T1 caught two real errors in the first implementation, both of which had left the
`eps = 0` checks passing: a double-counted neighbour link in the second-order trace, and
a gauge-fixing function assembled without its mode coupling. Before the fixes
`gamma_2(0)` was `xi`-dependent at order one and did not decay at large momentum.

## 5. What is and is not gauge independent

The Wilson direction is classically flat (`V_classical == 0` identically), so at one
loop the Nielsen identity `xi dV/dxi = -X_0 dV/dtheta` gives `xi d_xi V_1 = 0` **at every
`theta`**, not merely at extrema. That is why the constant-angle potential, and with it
`gamma_2(0) = V''/4`, is exactly `xi`-independent, and it is why T1 is a Ward test rather
than a physics question.

The kinetic residue is different. For the `O(d^2)` term the identity reads

    xi dZ/dxi = -2 Z X_0' - Z' X_0 + 2 V'' X_1 + 2 V' (X_1' - X_2)

and at one loop on a classically flat direction only the first term survives:

    xi d(zeta_1)/dxi = -2 zeta_tree dX_0/dtheta.

So `zeta_1` **is** gauge-parameter dependent at one loop; there is no mechanism here that
makes it otherwise, because splitting the `p^2` coefficient between the Higgs kinetic
term and the gauge sector is exactly what the gauge condition fixes. Two consequences
worth recording:

* The `xi`-dependence is a total `theta`-derivative, so the circle average of the
  renormalised `zeta_1` over `theta` is `xi`-independent at one loop, and the `xi`-shift
  must change sign somewhere on the circle. This is a sharp falsifiable prediction that
  the present certificate does **not** yet test.
* Most of the apparent factor of two between `xi = 1` and `xi = 3` in the earlier
  naive-routing record was not the Nielsen effect at all but the ordinary gauge
  dependence of a divergent coefficient: the ultraviolet tail `c` changed from `-1.53`
  to `-2.55`, and after the declared subtraction at `mu* = 1/L` the residual spread
  collapsed by more than an order of magnitude.

**The physical Higgs mass.** With `V_classical == 0` the whole potential is one loop, and

    m_H^2 = L^2 V''(theta*) / (zeta_tree + zeta_1(theta*)),   zeta_tree = 2.

Since `V''` is itself `O(hbar)`, `zeta_1` shifts `m_H^2` only at **relative one-loop
order** -- the same order as the uncomputed two-loop potential. The leading-order
prediction `m_H^2 = L^2 V_1''(theta*)/2` is therefore exactly gauge-parameter
independent, and quoting an `m_H` "improved" by `zeta_1` alone would be an uncontrolled
partial next-to-leading-order step. Hypothesis H6 (a uniform positive lower bound on
`zeta_H` along the `W` family) is well posed only in a declared gauge; the `xi`-spread
reported by the certificate is the measure of that ambiguity.

## 6. Results

[GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_RESULT.json](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_RESULT.json),
meshes `nl in {6, 12}`, momentum quadrature `5 x 2` Gauss nodes to `|p| <= 10.7/L`,
`k in {0.1, 0.2}`, connected shift-invariant form, continuum-first:

| quantity | `0.71`, `xi=1` | `0.71`, `xi=3` | `1.37`, `xi=1` | `1.37`, `xi=3` |
|---|---|---|---|---|
| raw `zeta_1` at the grid cutoff | `0.7569` | `2.1522` | `0.7397` | `2.1190` |
| naive routing, same run | `0.4904` | `1.8834` | `0.4726` | `1.8509` |
| tail coefficient `c` (`p >= 8`) | `1.5115` | `4.4664` | `1.5115` | `4.4665` |
| `a_lin` per unit cutoff | `0.0766` | `0.2263` | `0.0766` | `0.2263` |
| **`zeta_1` subtracted at `mu* = 1/L`** | **`+0.0143`** | **`-0.0423`** | **`-0.0030`** | **`-0.0756`** |
| `zeta_H = 2 + zeta_1^G + zeta_1^F` | `2.0002` | `1.9436` | `1.9875` | `1.9149` |

Family point `W = 4 W_0` (`theta_0 = 0.71`, `xi = 1`, raw): `0.7615` against `0.7569`,
i.e. `W`-independent to `0.6%`.

Readings.

* **The divergent part is `theta`-blind and gauge dependent, the finite part is neither.**
  The tail coefficient agrees to five digits between the two angles (`1.5115` vs
  `1.5115`; `4.4664` vs `4.4665`) and changes by a factor `2.95` between `xi = 1` and
  `xi = 3`. That is the signature of the gauge dependence of a *local* counterterm --
  the five-dimensional renormalisation of the bulk `F_mu5^2` coupling -- which cannot
  know about the holonomy. It is not the Nielsen effect.
* **After the declared subtraction the residue is small**, but see the convergence
  note below: the quoted values use the two-mesh Richardson tail, and on the mesh-`12`
  tail alone they would be `+0.18` to `+0.21`. The defensible statement is that the
  residue is a few percent to `10%` of the tree value `zeta_tree = 2`, not that it is
  `-0.076 <= zeta_1 <= +0.014`.
* **This supersedes the earlier gauge numbers.** The derivative-background pilot gave
  `zeta_1^G = -0.265, -0.230` at `mu*` and `zeta_H = 1.72, 1.76`. Those came from a
  Hessian whose lattice Ward identity was violated at `O(eps k)`, precisely the order
  that feeds the `O(k^2)` coefficient; with the exact action the raw residue even
  changes sign (`+0.76` against `-0.81`). The earlier values should not be quoted.
* **The gauge ambiguity is the same size as the answer.** The `xi`-spread of the
  subtracted residue is `0.057` (`theta_0 = 0.71`) and `0.073` (`1.37`), comparable to
  the residue itself, so `zeta_1` is consistent with zero within its own Nielsen
  ambiguity. Both sampled angles give a negative `xi`-difference; since the one-loop
  sum rule forces the circle average to vanish, a compensating positive region must
  exist elsewhere on the Wilson circle, which this run does not sample.

**Convergence: the subtracted residue is NOT yet converged, and the table above states
it more precisely than the data support.** Two facts, both measured:

| tail estimate used for `a_lin` | `zeta_1` sub, `0.71`/`xi=1` | `0.71`/`xi=3` | `1.37`/`xi=1` | `1.37`/`xi=3` |
|---|---|---|---|---|
| mesh `6` only | `+0.78` | `+0.97` | `+0.76` | `+0.94` |
| mesh `12` only | `+0.20` | `+0.21` | `+0.19` | `+0.18` |
| Richardson over `{6, 12}` | `+0.014` | `-0.042` | `-0.003` | `-0.076` |

and the raw residue itself moves `0.31 -> 0.65 -> 0.76` (mesh `6`, mesh `12`,
extrapolated). Two consequences:

* The subtraction removes about `98%` of the raw value, so `zeta_1` is a small
  difference of two large, slowly converging numbers. With only two meshes the `h^2`
  scaling cannot be verified, and the Richardson step from mesh `12` to the
  extrapolation is itself larger than the answer.
* The honest range from the two finest determinations is
  `zeta_1^G ~ 0 to +0.2`, hence `zeta_H ~ 2.0 to 2.2`.

The tail is measured at `p >= 8` where `h p` is `1.3` to `2.2` at mesh `6` and `0.65`
to `1.1` at mesh `12`, i.e. at or beyond the momentum where the lattice resolves the
fifth direction; that is why it drifts so strongly with the mesh. A third mesh, and a
tail window at smaller `h p`, are needed before any digit of `zeta_1` is quotable.

What survives regardless of this: the validation checks, which are exact at fixed mesh
and independent of the extrapolation; the sign and rough size of the residue (small and
positive on the two finest tail estimates, so `zeta_H` near or slightly above the tree
value `2`); and the conclusion that the pilot's `zeta_H = 1.72, 1.76` is wrong, since
that came from a Hessian violating the Ward identity, not from a convergence question.
The angular quadrature was also reduced to two nodes to fit an eleven-hour budget.

## 7. Not done

* The Nielsen circle sum rule (`theta`-average of the `xi`-difference of the
  renormalised `zeta_1` must vanish and the difference must change sign).
* Meshes beyond the two used here, and the full angular quadrature.
* The two-loop potential, which enters `m_H^2` at the same order as `zeta_1`.
* The `O(p^4)` term of the derivative expansion, comparable in size to the `zeta_1`
  correction for any realistic `m_H L`.

## 8. Artifact identifiers

| artifact | SHA-256 |
|---|---|
| [certificate](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_CERTIFICATE.py) | `1DDC22123E407D9A362468D62C949326C2218AF08FC3B9C10AE28EE02C905D25` |
| [result](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_RESULT.json) | `9959DB2087EC9AD93F8BC5FA4EB23C73E828768F1E12874E5653A5CA70AC4B5C` |
| [junction boundary derivation](GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_CERTIFICATE.py) | `98631CFA658CCEB18978917A1F2B4ADBC9D572767987E258628472646B9FB061` |
| [derivative-background pilot (frozen lattice machinery)](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py) | `4FF82A98C3314C2EEDE8246AB952941A39DB456C22A8A95F60B463EDC8F165B0` |

Runtime: Python 3.12.13, numpy 2.3.5; `41893 s`.
