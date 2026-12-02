# Gate 761B lepton response diagnostics on the predeclared large-W family (v2)

**Original calculation:** 3 September 2026. **Scope correction:** 7 September 2026.

**Current decision:** `DIAGNOSTICS_PASS__LEPTON_LARGE_W_HYPOTHESES_NOT_CERTIFIED` when the existing sampled checks pass; consult the regenerated JSON for the actual run result. Analytical status is `NOT_CERTIFIED` regardless of those checks. This supersedes the former H1--H5-PASS and all-family convergence claims in this audit. The pre-repair audit and result are preserved in `tmp/whole_construction_repair_2026-09-07/algebra_certificates/`.

No Card coefficient, trajectory power, determinant engine, sample grid, numerical threshold, or canonical gate was changed. The calculation still uses the frozen inputs and `instantiate` function of `support-homogeneous-short-edge-collapse-v1`.

## 1. What the calculation establishes

The script samples eight family points `W = 2 pi * 2^k`, `k=0..7`, and compares reduced Schur responses to the finite proxy `W = 2 pi * 2^22`. The short edge has `ell_w = pi L/(2W)`, high kinetics scale as `s`, cross bridges as `sqrt(s)`, and `M_hh` and long data remain fixed, where `s=W_0/W`.

| Hypothesis | Evidence retained | Unresolved scope |
|---|---|---|
| H1 strict support | The implemented high-edge `N,D` responses have no theta argument. | The script's self-comparison is a tautology, not an independent test; the support claim comes from inspecting the formulas. |
| H2 passivity | The Hermitian part of the **bare** high response is positive at the sampled q and W values. | This does not prove the required contractive reflection bound for the **complete canonically normalized reduced response**, including junction and mixing terms. |
| H3 quantified limit | The script records maxima of `norm(Sigma_W-Sigma_proxy) (W/W_0)/(1+q)` at q-grid points in the moving window. | These are sampled maxima, not continuous suprema. The actual infinite-W limit and the proxy error are unbounded. A constant observed at eight W values is not a uniform O(1/W) theorem. |
| H4 long return | Scaled zeroth differences and finite-difference theta derivatives are sampled at 24 q values between 0.5 and 12 and four angles. | Fixing long data removes their explicit W dependence; it does not bound unsampled q/theta values or control finite-difference remainders and roundoff. The historical thresholds are diagnostics. |
| H5 coherent zero modes | Charged-kernel inertia and gaps are sampled at theta=0. Near-origin numerical rank is computed at q=1e-12 with a 1e-10 singular-value cutoff. | Finite-tolerance rank is not exact nullity at q=0. The separate neutral atlas retains its q/theta box domains at selected W values; it does not cover the continuous W family. |
| H6 canonical residue | Not evaluated by these constant-background determinants. | A consistent derivative-background calculation is needed. No full physical conclusion follows from this lepton-only calculation. |

All sample grids, thresholds, raw values, finite-difference step and actual statuses are recorded in [the result JSON](GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES_RESULT.json).

## 2. Quadrature and observed W differences

The calculated quantity is a finite-panel approximation to

`(1/(8 pi^2)) int_0^24 q^3 (-2 R_e(q,theta)-R_N(q,theta)) dq`.

The script uses five Gauss--Legendre panels in `t=q/(1+q)` ending at t=0.96, hence q=24. Orders 8 and 16 are compared. Their nodes are not nested, and their agreement is not a certified remainder bound. The expression formerly reported as an integral to infinity was missing a proved tail estimate. The separate UV/IR script now correctly identifies its envelope integral as an extrapolation based on finite sample maxima, not a certified upper bound; it cannot close this gap.

The result records successive differences and empirical rates at the eight finite W values. These are useful numerical diagnostics. They do not establish a finite infinite-W limit, its exact rate, a uniform remainder, or the absence of a growing contribution outside the sampled range. Similarly, the near-origin light-mass estimates remain finite-difference diagnostics; their persistence at the sampled W values does not establish all-family spectral stability.

## 3. Required successor proof

1. Identify the complete reduced response and its canonical boundary metric. Prove the relevant passivity or contractive reflection estimate with all junction and mixing terms included.
2. Derive the actual limiting response as `s=W_0/W -> 0`. Obtain bounds uniform in continuous q on the moving window and a controlled finite-proxy error.
3. Bound exact theta derivatives through order two with uniform ultraviolet estimates and suitable infrared expansions, including any joint q/theta endpoint needed by the theorem.
4. Prove coherent zero modes and zero-freeness on the continuous family. Existing interval atlases may be composed only over their stated domains and selected W values; continuous W coverage needs its own enclosure or theorem.
5. Bound quadrature remainders and the omitted q>=24 tail before identifying the numerical values with full relative integrals or proving their convergence.
6. Supply the derivative-background residue and the omitted coloured and gauge/BFV blocks before applying the result to the full physical model.

The coefficient trajectory remains a stipulated regularity family, not an action-derived scaling law. Correcting the certification language does not settle any of these analytical obligations.

## 4. Provenance and run semantics

The [diagnostic script](GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES_CERTIFICATE.py) retains its historical filename for provenance. The charged determinant still uses the frozen L/R frame with the Wentzell-signed configuration; the neutral determinant uses the all-left frame with v2 installed. The fields labeled `sample`, `proxy`, `finite_difference`, and `NOT_CERTIFIED` must not be promoted to uniform theorem hypotheses by downstream consumers.

The result records hashes of the frozen inputs, family sidecar, family certificate and current script. Result schema version 2 removes the misleading `pass` and continuous `sup` fields in favor of explicit diagnostic status and scope. A zero process exit code means the run completed and the unchanged sampled criteria passed; it does not mean H1--H5 are certified. No canonical status has been changed by this artifact.
