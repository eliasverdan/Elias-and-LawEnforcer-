# The ALE pushforward construction of gamma_hat (v94)

**Gate:** 417 — 2026-08-03
**Certificate:** `scripts/417_ale_pushforward_gamma_hat.py` (15/15; numpy only)
**Consumes:** Gates 413–416 (the kappa_Delta arc), Gate 329 (dilation
ledger §§2, 3, 8; on-shell carrier degree zero; Green-kernel warning),
Gate 337 (§3 metric lift, §4 missing-data list), Gate 335 (internal
susceptibility \(\varepsilon^{-2}\)), Gate 319 (cycle datum)
**Question:** construct the ALE pushforward functional whose ratio
\(\hat\gamma=\hat a^2/\hat M^4\) is the terminal residual of the
kappa_Delta arc — i.e., discharge Gate 337 §4's missing data
("a physical boundary/Green kernel, cycle and normalization").

## Executive verdict

**The functional is constructed: all of Gate 337 §4's data are forced,
dropped, or intrinsic, and the committed \(\hat\gamma\) becomes a
defined geometric quadrature.**

\[
\boxed{\ F_{\rm lift}(x;\Delta)
=\int_{\rm ALE}\bigl\|P_{\ker}\,\iota_W\,\Delta^T\bigr\|^2_{\rm conn}
\,d\mathrm{vol}\ }
\]

1. **Kernel — forced by the dilation class (A1/A2/D3).**  With the
   committed weights (volume \(+2\), ALE Green kernel \(-1\), on-shell
   carrier norm \(0\)), the wall-alive (uniform, weight-2) pushforwards
   form the graded ladder \(\#G=2\#\mathrm{vol}-2\); the minimal member
   is unique: **one volume integral, zero Green insertions.**  Gate 329
   §8's warning ("one Green kernel does not fix a collapse power…") is
   answered: the class-uniformity requirement of sc.416 fixes the
   counts.  A single Green insertion demotes the weight to 1 —
   wall-dead — verified in-model.
2. **Cycle — forced by Weyl invariance (B1/B2).**  Compact exceptional
   cycles are Weyl-permuted/sign-flipped (the \(A_1\) exceptional
   period flips under \(\eta\to-\eta\), verified); the full-space
   4-cycle is the unique invariant fiber cycle.  Gate 319's separate
   moduli-space cycle datum is **not consumed**: the lift enters only
   through the local Gaussian \(\Gamma_{\rm coll}\).
3. **Normalization — drops (C1).**  \(\hat\gamma(\lambda F)=
   \hat\gamma(F)\) exactly: the third datum never enters the
   supercriticality ratio.
4. **Coupling — intrinsic (D5).**  The carrier is **linear in the
   external parent field \(\Delta\)** (which "does not scale with the
   FI resolution", Gate 329 §2), so the pushforward is
   \(\Delta\)-quadratic, \(F_{\rm lift}=\langle\Delta,\mathcal T(x)
   \Delta\rangle\): the channel invariants \(\rho_R=|\Phi_R|^2\) couple
   for free.  No coupling kernel is a datum.
5. **Finiteness \(\equiv\) uniformity (D2).**  The non-decaying part of
   the integrand both diverges and breaks the \(\varepsilon^2\) law;
   the connected/localized part is exactly what scales — and it is
   what the committed Kronheimer–Nakajima decay class makes integrable
   (premise, cited).

**Pipeline demonstrated end-to-end** on the \(A_1\)/Eguchi–Hanson
model: exact weight-2 scaling (ratio \(16.000000\)), collective mass
\(\hat M^2\sim\varepsilon\), channel coupling \(\hat a\sim\varepsilon\),
exchange ratio \(\hat\gamma\) \(\varepsilon\)-free to
\(10^{-4}\) and Weyl-flip invariant.  The toy value
(\(0.4444\)) is a model artifact, labelled as such.

**Conflation flagged and separated:** the coupling to the *internal*
normal-mode bilinears (mixed \(\partial_u^2\partial_n^2\)) is a
different vertex; raw it is \(\varepsilon\)-free and pairs with the
committed \(\varepsilon^{-2}\) internal susceptibility — the known wall
IR-enhancement of Gate 335, not the external \(\Pi_6\) pipeline.  The
first draft of this certificate made exactly that conflation; the
corrected external-field pipeline is the committed Gate-324/329
structure (\(\rho_R\) external, weight zero).

## Standing after this gate

\[
\hat\gamma=\frac{\hat a^2}{\hat M^4}
\quad\text{from the slice Hessians of }F_{\rm lift},
\qquad\text{threshold }\hat\gamma>\frac{2\pi^2}{477}=0.0414 .
\]

The kappa_Delta arc's terminal object is now **constructive**: what
remains is one evaluation — rebuild the committed affine-\(E_6\) stable
point (script-337 machinery), form \(\mathcal T(x)\) by the
minimal-member fiber quadrature, take the two slice Hessians, and
compare with \(2\pi^2/477\) (plus the graded ladder tail as the
systematic correction).  That evaluation is a bounded numerical gate
with no remaining conceptual data.  Until it is run, the selector's
status is unchanged (declared boundary datum), but the "absent
functional" language of Gates 329/337 is retired: the functional
exists, uniquely, and is waiting to be integrated.

## Scope and honesty

- No committed value of \(\hat\gamma\) is computed or estimated here;
  supercriticality is undecided.
- The KN decay class enters as a cited premise for finiteness of the
  connected integrand; the toy verifies the mechanism, not the
  committed decay rate.
- The graded ladder (\(m\ge2\) members with \(2m-2\) Green insertions)
  is canonical-in-kind but contributes a systematic tail whose
  summation belongs to the evaluation gate.
