# Majorana-triplet mechanisms in the KK + finite hybrid (27 Sep 2026)

Exploratory brainstorm, **not pre-registered**. It was run as a workflow
(run `wf_48a257c0-46f`, 9 agents) after the hybrid test
(`../../RESULTS_2026-09-27_hybrid_kk_finite.md`) found that the Majorana
(10,1,3) is never a light KK mode.
- Four proposers generated mechanisms from four angles: finite, geometric,
  dynamical and phenomenological.
- An adversarial critic assessed each proposer's list.
- A synthesis ranked the survivors.

| file | content |
|---|---|
| `SYNTHESIS.md` | the ranked table (0 viable, 5 marginal, 7 dead), the cross-cutting findings, the top candidates with frozen-test outlines, the dead list, and what it means |
| `raw_agent_results.json` | the proposers' and critics' structured returns, verbatim |

## Headlines

- **No geometric or KK origin for the Majorana carrier.**
  - The KK (10,1,3) is never the lightest mode.
  - Heavy KK mediators give m_ν3 of order keV.
  - The geometry has no small number to set the scale.
  - The warped null-cone throat is dead: the fibre's cone is flat, and
    control gets worse.
- **Every marginal survivor is ordinary Pati–Salam model building.** A light
  (10,1,3) + (10,3,1) near 10¹⁴ GeV is put in by hand, and bosonic
  tree-level selectors (triplets, a colour adjoint, or D5) fix the vacuum
  shape.
- **Leg drag, a caveat on Test M (in the hybrid).**
  - A renormalisable, PS-covariant Majorana Yukawa f on the (10,1,3) acts on
    the whole (4̄,1,2). So u^c gets the same f² wave-function leg as ν^c.
  - `scripts/pt_engine.py` (`ps_rhs`, l. 278–310) has β_yt with no f² term:
    f enters only β_yν (+½f²). This was checked on 27 Sep.
  - Test M's Majorana is a singlet stand-in (`f s N N/2`). Taken at face
    value inside the hybrid, where the Majorana carrier must be a
    renormalisable (10,1,3), the synthesis estimates the top mass tens of
    GeV low at fixed n, with f's Landau pole below M̄_Pl.
  - That estimate is unverified. A joint refit (f ∝ n at fixed m_ν3) may
    partly compensate.
  - The proposed Gate 0, "Test LD", is a frozen refit with the covariant legs
    and Δ content.
  - **Run since** (27–28 Sep): `../../RESULTS_2026-09-27_testLD_covariant_majorana.md`.
    After declared numerical deviations it is INCONCLUSIVE: variant R FAILS
    (no M_h fit, at most 113.4 GeV), and variant P is open (every solved point
    has λ(M_t) < 0). So the drag is confirmed and larger than estimated: it
    removes the Higgs-mass fit rather than shifting M_t.
- The synthesis's untested inference: a W_B = exp(4πiY) holonomy near M_KK
  would keep only the colour-singlet part of the triplet light. That would
  remove both the u^c drag and the colour-alignment problem. The KK repair
  search (`../kk_repair_2026-09-27/`) takes it up as a free Z3 quotient of N.
