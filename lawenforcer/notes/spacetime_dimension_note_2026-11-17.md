# Test SD: the criterion of Test MM and the dimension of spacetime (17 Nov 2026)

Author, 17 Nov: "do 1&2" (1 = "test the dimension corollary exactly and, if it holds, add a line to S8").

Files: `PROTOCOL_SD.txt` (frozen prefix sha256 e3cf2efc…2f22; result appended below the line),
`working/FREEZE_WITNESS_SD.txt`, `working/sd_test.py` (sha256 2abbca15…7b3e), `working/sd_test_output.txt`,
`working/REFEREE_SD.txt`, `DISPOSITIONS_SD.txt`.
**Status: registered, run once, SD-HOLDS, refereed (17 Nov). `DISPOSITIONS_SD.txt` takes precedence over this note.**

## 0. Result

Labels: [C] computed by `sd_test.py`; [H] hand argument; [P] premise.

Setting [P]: one free graviton in D spacetime dimensions and no other field. Its polarisation space is Sym² of
ℝ^{1,D−1} with the Feynman-gauge inner product G(h,h) = tr(h²) − ½(tr h)². K is the compact group of that space and S
one half-spin module, as in Test MM.

- **(D1) [C, D ≤ 9; H in general].** The signature is (D(D−1)/2, D) for D ≥ 3. For D = 2 the form is degenerate.
- **(D2) [C].** Pure-gauge symbols of null momentum are null in every dimension: λ = −½ is not special to D = 4.
- **(D3) [C].** The four-dimensional conditions of Test MM, applied verbatim, hold exactly for D ≡ 4 mod 8.
- **(D4) [C, H].** Read as D-dimensional fermions of one chirality, S is a complex representation of K with no
  perturbative anomaly (gauge, gravitational or mixed) **exactly for D ≡ 4 mod 8**: D = 4, 12, 20 in the range
  2–24.
- **(D5) [C, H].** If only a mass term is excluded, D ≡ 0 mod 16 passes as well (D = 16: a real representation, for
  which the D-dimensional charge-conjugation form has the wrong symmetry for a mass term). Global anomalies were not
  examined there.
- **(D6).** In every reading the smallest passing dimension is four. (That the rank is ten only at D = 4 is a fact,
  not support: referee Must 3.)

Why, in two lines [H]. S is complex only if p and q are even and exactly one is 2 mod 4. With
(p, q) = (D(D−1)/2, D) that is D ≡ 4 mod 8. The anomaly condition then selects nothing: so(N) has no invariant
polynomial of odd degree below N/2 = D(D+1)/4, which exceeds D/2 + 1 (referee Must 2). It cuts only in the weak
reading, where it removes D ≡ 2 mod 4.

Premises the result rests on (referee Must 4): the graviton alone; the negative trace mode (for λ > −1/D the
signature is (D(D−1)/2 + 1, D − 1) and nothing passes); an odd number of time directions. By-product [referee,
unrefereed; D = 4 checked by hand]: on ℝ^{t,s} the signature is (t(t+1)/2 + s(s+1)/2 − 1, ts + 1); in four
dimensions S is complex for Lorentzian signature and not for Euclidean (9,1) or split (5,5).

## 1. What it does not say

- **It does not derive D = 4.** D = 12 and 20 pass. "Smallest" is a further premise, as minimality of the rank is
  in Test MM.
- **"A single graviton and nothing else" is a premise.** Part D [C, exploratory]: a graviton with c scalars passes
  for D ≡ 4 mod 8 with c ≡ 0 mod 4, and for D ≡ 0 mod 8 with c ≡ 2 mod 4. So in eight dimensions a graviton with two
  scalars passes.
- **The four-dimensional theorems of S8 are not extended.** That the internal space in D dimensions is Sym² with
  λ = −½ is taken from (D2) and the Feynman-gauge form of linearised gravity. In D > 4 there are further massless
  fields (mixed symmetry) that were not classified.
- **Global anomalies** are examined only for D = 4 (Witten's).
- **The criteria were written with the answer known.**
- **A different characterisation was already in the record**: the trace reversal h → h − ½ tr(h) g is an involution
  only for n = 4 (`../counting_route_2026-10-27/NOTE.md` row 4). The two are independent statements.

## 2. Blind and not blind

Nothing had been run before registration. All six predictions were hand results known to me when the protocol was
written; the script ran once, unmodified. Part D was registered as exploratory and not predicted.
