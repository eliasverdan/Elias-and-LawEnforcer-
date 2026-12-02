# The tied truncation with a bad eigenvalue: evidence for a truncation artefact

*Refereed 13 Nov 2026 (referee/REFEREE_TIED_2026-11-13.txt); dispositions in referee/DISPOSITIONS_TIED_2026-11-13.txt.*

*12 November 2026, after the referee report on `ALPHA.md`; revised 13 November 2026 after the referee report on
this note (pre-referee text: `referee/TIED_pre_referee_2026-11-13.md`). Written by the main session. Four
dimensions, static spherical sector; two geometries only: a flat cavity and one AdS cavity (below).*

## The question

The referee of `ALPHA.md` (finding M2(a)) found a truncation of *smooth* fields in which the LMS operator has one
eigenvalue with Re μ ≤ 0 on a *stable* saddle, sampled at α ≤ −1.9. The field space was the family of `CONE.md` §3
with the lapse tied to g_rr at the bolt, polynomials up to degree 6, and two functions concentrated at the bolt,
(r − R) exp(−x/εL) with ε = 1/100 and 1/1000. `PROOF.md` and `ADS2.md` say the continuum operator on smooth fields
has no such eigenvalue. Neither the referee nor I had looked at how the two fit together.

**What exactly is computed.**
- *Operator:* the LMS pencil Q_s v = μ G_α,s v, on the G_α-orthogonal complement of the retained gauge span in V,
  intersected with the tie a(r_h) = b(r_h) (notation of `CONE.md` §1; "the lapse tied to g_rr at the bolt").
  Eigenvalues are quoted in the 16/P units used throughout; "bad" means Re μ ≤ 0.
- *Field space:* V_iso of `CONE.md` §3 with S = (r − R) P_n + Σ_ε (r − R) exp(−x/(εL)), x = r − r_h, plus York's
  tangent; gauge directions ξ = r x (r − R) T_k, k < M (Chebyshev). "P_n + 2 exp" means degree n and
  ε = 1/100, 1/1000.
- *Geometries:* flat, (r_h, R) = (1, 1.2), inside the hypothesis R < r* = 1.5 of `PROOF.md`; AdS with s = 1,
  (r_h, R) = (1, 4), so 3 s r_h² = 3 ≥ 1, inside `ADS2.md` Theorem B. Both are covered by proved theorems, which
  is what makes the comparison meaningful.
- *α range:* the referee's "α ≤ −1.9" was a sampling. In the referee's case (P₆ + 2 exp, M = 60) the onset is
  α*_V ∈ (−1.870, −1.875) flat and (−1.885, −1.890) AdS. The window is (−2, −1/2).
- *"The engine":* the nodal discretisation of 15 Oct, called through the local `probe_spectrum.py` (this folder),
  `probe_spectrum.case`, N = 48 unless stated. It uses smooth (tied) fields, so it is the right independent
  comparison.

## Verdict

**Numerically, it behaves as a truncation artefact: its onset moves toward the degenerate edge α = −2 as the field
space is refined, and an independent discretisation never has it. This is evidence, not proof. The proved theorems
do not depend on it either way.**

1. **Reproduced**, with my own code: one eigenvalue with Re μ ≤ 0 at α = −1.9 and −1.97, in the flat cavity
   R = 1.2 r_h and in AdS (r_h, R) = (1, 4). None at α = −1.5 or −1.8.
2. **It comes in from −∞ at a truncation-dependent onset.** In every case it is accompanied by exactly one extra
   negative direction of the DeWitt metric on the slice (n₋(G_s) = n₋(Q_s) + 1), and it enters through μ = −∞ at
   an α*_V where G_s becomes singular (−4.4·10⁵ at α = −1.875, −8182 at −1.90, −517 at −1.97 for the referee's
   case). Its value at a given α measures the distance to α*_V, so the spread (−18 to −1.8·10⁴ across the variants
   run: −8182 and −517 at the two α; −4214, −587, −517 as the gauge set grows at α = −1.97 in flat space, but
   none → −16050 → −8182 at α = −1.9; −6027 or −33 with one exponential instead of two; −2170 with polynomials up
   to degree 12) is not by itself a test of convergence; the drift of α*_V (item 3) is. In the two cases with two
   bad eigenvalues (P₆ + 2 exp flat at α ≤ −1.99; P₆ + 5 exp flat at −1.999), n₋(G_s) = n₋(Q_s) + 2. n₋(Q_s) does
   not depend on α (9, 15, 23, 33 for P₆, P₁₂, P₂₀, P₃₀ + 2 exp).
3. **It is pushed toward α = −2 under refinement, not removed.** In every truncation with bolt-concentrated
   functions the bad eigenvalue exists on an interval (−2, α*_V). The onset α*_V moves toward −2 as the polynomial
   part is refined: in (−1.870, −1.875), (−1.90, −1.93), (−1.97, −1.98), (−1.990, −1.995) at degree 6, 12, 20, 30
   (flat; AdS similar). For each fixed α tested it is absent once the degree is high enough. In no truncation run
   is it absent from the whole window. Five exponentials also move the onset to about −1.98; they do not remove it.

   Refining the gauge set at fixed fields does the opposite: it creates the eigenvalue at α = −1.9 (flat: none,
   −16050, −8182 at M = 20, 40, 60; AdS: none, none, −5388), and the onset then saturates in M (P₂₀ and P₃₀: the
   same onset at M = 60 and 120). The onset is set by the field space once the gauge set is converged. This is the
   `CONE.md` item 3 / `ALPHA.md` A2 pattern: a gauge set over-resolved relative to the fields adds a negative
   direction.
4. **The low spectrum is unaffected throughout.** In every variant, with or without the bad eigenvalue, the lowest
   *three* positive eigenvalues agree with the engine's to about 10⁻⁵ (flat at α = −1.97: 0.17347, 0.57970,
   1.21957 or …58; at −1.99: 0.05773, 0.19283, 0.40522; AdS at −1.97: 1.70333, 2.10330, 2.21991 or …94). The
   lowest one agrees to 2·10⁻⁶ relative (0.582895 and 0.173475 in flat space, all printed digits; AdS 1.703285 vs
   1.703284 and 1.703328 vs 1.703326).
5. **The engine has no eigenvalue with Re μ ≤ 0** at α = −1.5, −1.9, −1.97 (N = 48) and at α = −1.99, −1.999
   (N = 32, 48, 64), in both geometries.
6. **The plain polynomial family has no bad eigenvalue anywhere in [−1.999, −1.8]** (degrees 6, 12, 20, gauge
   M = 60, both geometries; n₋(G_s) = n₋(Q_s) at every α).
7. **It is not the shadow of `ALPHA.md`'s cone-angle eigenvalue.** Tied fields are dense in the cone-inclusive
   space (the cone angle is a point value, not continuous in the DeWitt norm), and (r − R) exp(−x/(εL)) with ε → 0
   is how tied fields approximate untied ones. But in the untied version of the same truncation (P₆ + 2 exp,
   M = 60, flat) the cone-angle eigenvalue is small (−0.1095 at α = −1.9, −0.028 at −1.97) and the large one
   appears separately (−1234 at −1.97).

A genuine eigenvalue of the continuum operator would settle to a value at fixed α as the truncation is refined. At
every fixed α tested this one is present at low resolution and absent at high resolution; its onset drifts toward
the window's edge α = −2, while the low spectrum stays put. A secondary check at the edge: at α = −1.999 the values
are −89/−10.8, −43.6, −195, −1364 at degree 6, 12, 20, 30 (flat; AdS −51, −86, −251, −1627). They do not settle.

**The edge α = −2 is degenerate.** In flat space the whole low spectrum scales with (2 + α) (engine: 0.17347 at
−1.97, 0.05773 at −1.99, 0.00577 at −1.999), and the DeWitt norm on gauge directions carries the factor (1 + λ)
(`ALPHA.md` §1, referee identity). "For each fixed α in the open window the artefact is absent at high enough
resolution" is compatible with the theorems, but no truncation run gives a statement uniform in α, and none is
claimed here.

**Why it can happen.** What is seen: in every case with a bad eigenvalue, n₋(G_s) = n₋(Q_s) + 1 on the slice, and
the eigenvalue arrives from −∞ at the α where G_s becomes singular. That is the route by which a real eigenvalue can
turn negative without crossing zero (`ADS2.md`, after Theorem A). The proved theorems exclude it in both geometries
used here (`PROOF.md` for flat R < r*, `ADS2.md` Theorem B for 3 s r_h² ≥ 1). Why bolt-concentrated functions
produce the extra G-negative direction is not derived; the plain polynomial family does not, down to α = −1.999.
The rest is heuristic: the LMS operator is G⁻¹Q with G indefinite. With G indefinite there is no min-max principle
for G⁻¹Q, so Galerkin eigenvalues need not be bounds and the count is controlled by inertia, not by variational
monotonicity (Gohberg, Lancaster and Rodman 2005); a finite truncation is therefore not guaranteed to approximate
the spectrum from one side, and a field space that is rich in one place and poor elsewhere can produce stray
eigenvalues. Below α = −1, `ALPHA.md` adds that every lapse direction dressed by a gauge direction has negative
DeWitt norm, which plausibly makes the count of negative directions of G sensitive to the balance between the field
and gauge spaces; but the plain polynomial family has the same dressed directions and stays clean, so this is not an
explanation.

**Terminology.** In the numerical-analysis literature "spectral pollution" means points that are limits of
eigenvalues of a sequence of truncations but are not in the spectrum (typically in gaps of the essential spectrum).
Here no finite limit point is exhibited: at fixed α the eigenvalue either leaves through −∞ or is never there. So
this note calls it a spurious eigenvalue or truncation artefact, of the kind discussed under spectral pollution. The
closest structural analogue is spurious eigenvalues from incompatible discrete spaces in constrained (mixed)
eigenproblems, where the slice is a constraint against a gauge space and the onset depends on the field/gauge
balance; the physics analogue is spurious states in finite-basis Dirac calculations, cured by matching the two
component spaces ("kinetic balance"). I know of no published treatment for the DeWitt-metric LMS operator itself.

Prior art:
- M. Levitin and E. Shargorodsky, "Spectral pollution and second-order relative spectra for self-adjoint
  operators", IMA J. Numer. Anal. 24 (2004) 393–416.
- E. B. Davies and M. Plum, "Spectral pollution", IMA J. Numer. Anal. 24 (2004) 417–438.
- M. Lewin and E. Séré, "Spectral pollution and how to avoid it (with applications to Dirac and periodic
  Schrödinger operators)", Proc. London Math. Soc. 100 (2010) 864–900.
- S. Bögli, M. Marletta and C. Tretter, "The essential numerical range for unbounded linear operators", J. Funct.
  Anal. 279 (2020).
- D. Boffi, F. Brezzi and L. Gastaldi, "On the problem of spurious eigenvalues in the approximation of linear
  elliptic problems in mixed form", Math. Comp. 69 (2000) 121–140.
- D. Boffi, "Finite element approximation of eigenvalue problems", Acta Numerica 19 (2010) 1–120.
- G. W. F. Drake and S. P. Goldman, Phys. Rev. A 23 (1981) 2093.
- R. E. Stanton and S. Havriliak, J. Chem. Phys. 81 (1984) 1910.
- I. Gohberg, P. Lancaster and L. Rodman, *Indefinite Linear Algebra and Its Applications*, Birkhäuser (2005).

## What was run

`tied_check.py` (`tied_check_log.txt`, `tied_check_ads_log.txt`; both regenerated 13 Nov with the final script,
numerically identical to the 12 Nov logs, only the geometry header line changed). The form is the cone-inclusive
density of `cone_repair.py`, rewritten in x = r − r_h so it is exact at the bolt, and evaluated on functions given
by their derivatives, so non-polynomial fields are allowed. The referee's α scans, inertia counts, untied comparison
and engine runs at the edge are in `referee/tied_ref_tied_scan.py`, `referee/tied_ref_tied_scan2.py`,
`referee/tied_ref_engine_edge.py` with logs `referee/tied_ref_*_log.txt`.

- *Validation.* York's tangent gives ½ I″(δr_h)² to 2·10⁻¹³ (flat) and 2.4·10⁻¹¹ (AdS). The gauge residual is
  2·10⁻⁷ at M = 60 flat and 6·10⁻⁸ AdS. The plain polynomial family has no bad eigenvalue (n = 12 at α = −1.0001
  in `tied_check.py`; degrees 6, 12, 20 on [−1.999, −1.8] in the referee's scan).
- *Refinements at α = −1.97 and −1.9, tied:*

  | variant (flat R = 1.2, α = −1.97) | bad eigenvalue | lowest positive | onset α*_V (referee scan) | \|G\|min/max |
  |---|---|---|---|---|
  | P₆ + 2 exponentials, gauge M = 60 (the referee's case) | −517 | 0.17347 | (−1.870, −1.875) | 4·10⁻⁵ |
  | P₁₂ + 2 exponentials | −2170 | 0.17347 | (−1.90, −1.93) | 2·10⁻⁶ |
  | P₂₀ + 2 exponentials | none at α = −1.97 only; present for α ≤ −1.98 | 0.17347 | (−1.97, −1.98) | 2·10⁻⁹ |
  | P₃₀ + 2 exponentials | none at α = −1.97 only; present for α ≤ −1.995 | 0.17347 | (−1.990, −1.995) | 8·10⁻¹³ |
  | P₆ + exponential 1/100 only | −6027 | 0.17347 | not scanned | 3·10⁻⁵ |
  | P₆ + exponential 1/1000 only | −33 | 0.17347 | not scanned | 5·10⁻⁵ |
  | P₆ + 3 exponentials (1/10, 1/100, 1/1000) | −818 | 0.17347 | not scanned | 6·10⁻⁸ |
  | P₆ + 5 exponentials (1/10 … 1/1000) | none at α = −1.97 only; present for α ≤ −1.98 | 0.17347 | (−1.97, −1.98) | 2·10⁻⁹ |
  | P₆ + 2 exponentials, gauge M = 20 / 40 / 60 | −4214 / −587 / −517 (at α = −1.9: none / −16050 / −8182) | 0.17347 | M = 20: (−1.95, −1.97); M = 60: (−1.870, −1.875) | 2·10⁻⁵ / 4·10⁻⁵ / 4·10⁻⁵ |

  The AdS case behaves the same way (−275, −744, none, none along the first four rows at α = −1.97, with onsets
  (−1.885, −1.890), (−1.90, −1.93), (−1.97, −1.98), (−1.990, −1.995); |G|min/max 2·10⁻⁴, 7·10⁻⁵, 4·10⁻⁸, 1·10⁻¹¹;
  lowest positive 1.70333). P₆ + 5 exp in AdS: none at −1.97, onset in (−1.98, −1.99).
- *Onset scan* (referee, P₆ + 2 exp, M = 60, flat): −4.4·10⁵ at −1.875, −4.6·10⁴ at −1.88, −2.3·10⁴ at −1.885,
  −1.5·10⁴ at −1.89, −8182 at −1.90, −3529 at −1.92, −517 at −1.97.
- *Gauge saturation* (referee): P₂₀ onset (−1.98, −1.99) at M = 40, (−1.97, −1.98) at M = 60 and 120; P₃₀ onset
  (−1.990, −1.995) at M = 60 and 120.

## Limits

1. This is numerical evidence that the eigenvalue is spurious, not a proof. The theorems do not need it: they are
   statements about the continuum ODE eigenproblem, proved by other means and refereed, and do not depend on any
   truncation.
2. Conditioning. The rows that show "none" at high degree sit at the edge of numerical reliability (|G|min/max on
   the slice 2·10⁻⁹ at P₂₀, 8·10⁻¹³ / 9·10⁻¹³ at P₃₀ flat at −1.97 / −1.9). At P₄₀ + 2 exp with M = 120 (referee)
   bad eigenvalues appear at scattered α (flat −1.88, −1.93, −1.95, −1.97; AdS −1.90, −1.93) with
   n₋(Q_s) = n₋(G_s) = 42 instead of the expected 43: the slice pencil has lost numerical rank. So the Chebyshev
   basis cannot be pushed past degree about 30, and the drift of α*_V toward −2 rests on four field resolutions.
   An orthogonalised basis, or the nodal engine's own field space enriched by the exponentials, would let it be
   followed further.
3. Nothing uniform in α near the degenerate edge α = −2 is shown or claimed.
4. I also added gauge directions concentrated at the bolt, to resolve the exponentials. My conditioning cutoff
   discarded all but one or two of them, so that test says little; the bad eigenvalue was unchanged in it.
5. Two geometries. The most useful missing run is any truncation followed to α = −1.999 at higher field resolution
   than P₃₀ in a better-conditioned basis (item 2). The referee's P₁₂ + 3-exponential variant was not rerun.
6. Refereed 13 Nov 2026; this revision itself has not been re-refereed.
