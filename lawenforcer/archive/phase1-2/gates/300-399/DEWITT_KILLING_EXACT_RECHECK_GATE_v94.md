# Exact-rational recheck of the DeWitt/Killing gate: 378 confirmed, proof prose fixed (v94)

**Gate 380 - 2026-07-30**
**Certificate:** `scripts/380_dewitt_killing_exact_recheck.py` (33/33)
**Cross-checks:** gate 378 (`DEWITT_SIGNATURE_KILLING_GATE_v94.md`); ledger items C6/C4
**Session:** audit session (second session of 2026-07-30)

---

## Why a second gate on the same items

Gate 378 verified `prop:gauge-signature` and `prop:coset-killing-norms` by
float diagonalisation (numpy `eigvalsh`, tolerance 1e-9, 4 checks) and fixed
the coset table's mixed normalisation. This gate re-derives the same content
— plus the surrounding claims of both propositions — **in exact rational
arithmetic**: `fractions.Fraction` throughout, signatures by symmetric
congruence, no floating point and no tolerance anywhere, written without
reading 378's code or `268_dewitt_signature_all_bases.py` (independence by
construction; this session drafted its checks from the tex alone).

## What is now exact that 378 had numerically

- the four base-signature rows (6,4)/(9,1)/(5,5)/(9,1) — by congruence, no
  eigenvalue tolerance;
- the λ-threshold behaviour of `prop:sig`, including the **exact degeneracy
  at λ = −1/4** (signature (6,3)+1 null);
- the g → −g invariance as an **entrywise identity** of the 10×10 Gram (the
  repaired (0,4) row's "quadratic in g⁻¹" argument);
- the conformal direction h = g with G(g,g) = 4(1+4λ) **in every base
  signature** (why (10,0) is impossible below threshold);
- the diagonal block as I + λ w wᵀ with D·w = (1+4λ)w, per signature;
- the per-signature off-diagonal splits (3,3) / (2,4) / (6,0);
- kernel of the Killing map = o(3,1) by **exact rank 10** plus explicit
  annihilation of all six rotation/boost generators;
- the diagonal-sector Killing Gram = 4I − 2J with **Gram² = 16I exactly**,
  hence eigenvalues (+4,+4,+4,−4) with no numerics;
- raw trace-combination norm −16 = 16(1+4λ); coset (6,4) ≡ fibre (6,4).

## Residual from 378, fixed here

378 corrected the **table** to Gram eigenvalues (+4/−4) and added the
normalisation note — but the **proof body** still read "giving G = −2 < 0,
while its three orthogonal (traceless-diagonal) partners keep G = +2": the
same mixed-convention numbers the table fix removed (−2 = 2(1+4λ) is a
formula, not the norm of any direction; the traceless-diagonal eigenvalues
are +4). The sentence now states the raw norm −16 = 16(1+4λ), eigenvalue −4,
partners +4, and cites this gate's script. Statement, table and the (6,4)
total were already correct; nothing load-bearing changes.

Rebuilt 428 pp, 0 undefined references. Backup:
`sm_from_lorentzian_metrics_standalone_clean.bak_20260730_pre_susy_scoping.tex`.

## Note on `268_dewitt_signature_all_bases.py`

Both propositions also cite `268_dewitt_signature_all_bases.py` (the repair
pass's own verifier). That file exists but collides with ledger-268
(`268_cartan_plancherel_spectral_module.py`) and has no ledger row; the
collision is recorded in `SCRIPT_NUMBER_LEDGER.md`'s footer. It is superseded
as a certificate by gates 378 + 380; the tex citations are left intact
because the file exists and the claims it is cited for are now doubly
verified.
