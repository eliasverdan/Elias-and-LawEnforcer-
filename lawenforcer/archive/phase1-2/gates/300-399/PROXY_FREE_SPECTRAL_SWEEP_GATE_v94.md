# A6 rung 394: the proxy-free spectral sweep — the branch verdict splits sharply on the κ-normalisation (v94)

**Gate 394 - 2026-07-31**
**Certificate:** `scripts/394_proxy_free_spectral_sweep.py` (9/9)
**Dependencies:** numpy only
**Follows:** gate 393 (proxy arc closed; exact entries + engine), gate 392 (charged D1/D2 layer), G367–369 (the branch's own fits)

---

## What the sweep is

The first evaluation of the exploratory pencil branch on **realised
spectra only**: the full 3×3 light matrix from the exact seesaw entries
(gate 393 S1, re-validated in-engine to 5.5e-16), direct Δm² bands
×[0.5, 2], and the ν-block mixing angle with both pair assignments
(NO-like and IO-like separated-state columns) — over the gate-392
charged-constrained space (trace/quartic/up-det/D1/D2; 3,666
charged-valid tuples), with the b-phase, both sign structures, and the
weld ratio ρ = k2/k1 as adversarial dimensions (1.1M realised spectra,
2 s).

**The scale-invariance reduction** makes this cheap and complete in k1:
the angle depends only on M̂ = A + ρe^{iφ}B; the overall k1 rescales
masses, so the Δm² bands reduce to a closed-form k1-window test (the
splitting ratio dsol/datm must lie in the k1-free window
[7.37e-3, 0.118], then k1² intersects the regime range). Regime (a):
κ = 1 weld-pinned, k1 ∈ [1368, 12566] eV (the declared branch of gates
390–392). Regime (b): κ free (G369's actual fitted box).

## The verdict — a sharp two-part split

1. **Regime (a) is dead at the ν-band level, totally.** Zero realised
   spectra pass the Δm² bands anywhere on the charged-valid space —
   before any angle question is even posed. (This also resolves gates
   390–392 retroactively: only the 2–3-block proxy truncations made the
   weld-pinned branch look viable; the proxies were unsatisfiable with
   the exact entries — gate 393 — and the exact spectra never fit.)

2. **Regime (b) is alive at C = 9 — including the observed window.**
   65,392 band-passing spectra with s23² spanning [0.015, 1.0]; the
   attained set contains G368's fitted value 0.204 **exactly**
   (concordance — the sweep provably contains the branch's own fit);
   and **404 spectra reach the observed window sin²θ₂₃ ∈
   [0.548, 0.598]** (0.573 with the ±0.025 charged-rotation
   allowance). So at generous band level the κ-free branch is **not
   retirable**, and G369's "maximality costs ×38" is a χ²-landscape
   statement, not a band-level exclusion.

3. **The split is quantitatively sharp.** Band-passing spectra need
   k1 ∈ [0.05, 65.2] eV; the in-window spectra need
   k1 ∈ [0.364, 0.851] eV — a factor **≥ 1,608 below** the κ = 1 weld
   floor (1368 eV), i.e. κ ~ 0.005–0.02 for the observed window
   (κ ~ 0.03–0.3 for the branch's own best-fit region).

## What remains — one question, and it is not a sweep question

The entire branch verdict now reduces to a **model-commitment
question**: does the committed weld (M_R slaved to Λ) also pin the
ν-Yukawa normalisation κ? If κ = 1 (or κ within ~an order of unity) is
a commitment, the branch is retired outright — at the strongest grade
this programme has produced (no Δm²-fitting spectrum exists at all).
If κ is genuinely free to ~10⁻², the branch survives band-level
scrutiny and its tension with data is the χ²-landscape one (G368/369),
not a certificate. This is an author-level adjudication; the sweep has
made both horns exact.

Note the committed chain is unaffected either way: the pencil branch
is not a monolith claim (G370's correction), and the monolith's own
ν story (2+1 texture, maximal θ₂₃ derived, IO) stands separately.

## Caveats

Grid grade (det band at 3 values; charged tuples deterministically
thinned to 3,666; ratio/phase/sign grids as listed). The ±0.025 window
stands in for the exact charged-lepton diagonalisation. Certificate
grade = interval cells + Weyl enclosures over this same constraint set
(scoped; only worth building for whichever horn of the κ question the
author commits to).
