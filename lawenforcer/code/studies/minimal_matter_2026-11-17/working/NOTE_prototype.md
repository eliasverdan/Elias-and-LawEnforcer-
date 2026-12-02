# Minimal chiral matter and the rank of the internal space (17 Nov 2026)

Author, 17 Nov: "'Why nature's fermions should be sections of this bundle is still unexplained' this seems
attackable now no?". Exploratory, **prototype, not pre-registered, unrefereed**. Scripts `working/mm_check.py`
(output `mm_check_output.txt`) and `working/mm_scan.py` (output `mm_scan_output.txt`; run 1, with a weaker
definition of chirality, kept as `mm_scan_run1_output.txt`).

## 1. Result M1: the 16 is the only small chiral anomaly-free matter of the geometric Pati–Salam group

Group: G_PS = (SU(4) × SU(2)_L × SU(2)_R)/⟨(−1,−1,−1)⟩, the image of Spin(6) × Spin(4) in Spin(6,4). This is the
global form the fibre supplies (S8 §7). Matter: left-handed Weyl fermions in a multiset of irreducible
representations. Conditions: allowed in G_PS; no gauge anomaly (SU(4)³, and Witten for each SU(2)); chiral (no
representation together with its conjugate, no real irreducible, no pseudoreal one in even multiplicity).

`mm_check.py` enumerates every multiset of total dimension ≤ 24 (SU(4) irreducibles up to dimension 20, spins up to
2). **Exactly two pass: (4,2,1) ⊕ (4̄,1,2) and its conjugate, the two half-spin modules of Spin(6,4).** For the
simply connected group 152 multisets pass, the smallest of dimension 4. So the global form does the work.

Reading: once the gauge group is the compact group of the fibre in its own global form, "chiral, anomaly-free,
minimal" gives the half-spinor. This is route D of S8 §8.4 (consistency conditions), and it is a downstream
statement: S8 uses the half-spin premise (A2) upstream, to fix the rank and the signature.

## 2. Result M2: rank ten is minimal, with three candidates

Question: can the upstream use of the observed family be replaced by a principle? For a signature (p,q), let K be
the image of Spin(p) × Spin(q) in Spin(p,q), and take one half-spin module S⁺ as left-handed Weyl fermions. Ask
that S⁺ be a complex representation of K (no invariant bilinear form) and free of anomalies (Tr X = Tr X³ = 0 on
Lie(K); Witten for sp-type factors).

`mm_scan.py`, all signatures with p + q ≤ 12, explicit gamma matrices:

| rank | passing signatures |
|---|---|
| 2, 4, 6, 8 | none ((2,0): U(1) anomaly; (6,0): SU(4)³; (4,2), (3,1), (5,1): Witten or mixed; the rest self-conjugate) |
| 10 | (10,0), (8,2), (6,4), (4,6), (2,8), (0,10) |
| 12 | none (self-conjugate) |

That rank ten is the first is classical: so(10) is the smallest so(4k+2) with an anomaly-free complex spinor. What
is added here is the list of real forms and their relation to Test RV. The polarisation space of a healthy free
massless second-order theory with irreducible gauge symmetry (Test RV) built from a gravitons, b Maxwell fields and
c scalars has signature (6a + 3b + c, 4a + b). Of the six signatures, three are of that form:

| signature | free theory | compact group K | spinor matter |
|---|---|---|---|
| (10,0) | ten scalars | Spin(10) | 16 |
| (8,2) | two Maxwell fields and two scalars | Spin(8) × Spin(2) / Z₂ | 8_s(+½) ⊕ 8_c(−½) |
| (6,4) | one graviton | Pati–Salam | (4,2,1) ⊕ (4̄,1,2) |

So: **the smallest internal space that is the polarisation space of a healthy free gauge theory and whose own
spinors are chiral, anomaly-free matter for its own compact group has rank ten, and there are three.** The first
is the SO(10) of grand unification, on which spacetime does not act; (N0) removes it. The second has an abelian
factor and no Standard Model family (Proposition why:prop:fact of S8 needs the 6 + 4 split). The third is gravity.
If K is required to be semisimple, and the Lorentz group to act, gravity is the only one.

**What this would do for S8, if it survives a referee.** Premise (A2) now reads "a half-spin module carries the
net chiral content of one observed family", and the observed hypercharges fix the rank. It could be replaced by
"the half-spin module is chiral and anomaly-free for the compact group, and the internal space is minimal", which
does not use the observed family. The family, with its hypercharges, would then be a conclusion for the graviton
case, with one named rival, (8,2).

## 3. Limits and cautions

- Prototype. The expected values were worked out by hand before the scan, and the scan agrees, but nothing was
  frozen. Run 1 used "no symmetric invariant" as chirality and passed pseudoreal modules ((7,3), most of rank 12);
  run 2 uses "complex representation".
- "Chiral and anomaly-free for the compact group" presupposes that the whole compact group is gauged, which is a
  premise (S8 §8.3).
- Minimality is a premise, not a law. Rank 14 passes too (not scanned: so(14) has a complex anomaly-free spinor).
- The (8,2) rival is not excluded by anything here except semisimplicity or the observed family.
- The global anomaly test covers sp-type factors only; other discrete anomalies were not examined.
- Novelty: the so(10) minimality is textbook; whether the list of real forms and the link to free gauge theories
  are in the literature was not searched.
- This says nothing about why the fermions should be spinors of the internal space at all. It replaces "the
  observed family" by "minimal chiral anomaly-free", inside that premise.

## 4. Next

Register the statement of §2 as a test with a frozen protocol (signatures to rank 14 or 16, exact arithmetic for
the anomaly traces, the global anomalies listed), run it, and send it to a referee. Then decide with the author
whether (A2) in S8 is restated.
