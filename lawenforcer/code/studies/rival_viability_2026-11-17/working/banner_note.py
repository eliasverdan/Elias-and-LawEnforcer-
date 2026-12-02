"""One-off: put the referee banner on ../NOTE.md and fill its section 7 (17 Nov)."""
import pathlib
note = pathlib.Path(__file__).resolve().parent.parent / 'NOTE.md'
s = note.read_text(encoding='utf-8')
banner = """
> **Corrected after the referee (17 Nov). `DISPOSITIONS_RV.txt` takes precedence over this note.** Theorem RV is
> correct, but three claims below are withdrawn or changed: (1) the theorem needs an *irreducible* structure (rank
> at null k = generic rank) to conclude that the theory is linearised gravity; without it k² − Π_dD also passes;
> (2) "(N3a)/(A3) is derived" is withdrawn: nullness of the on-shell gauge plane is *equivalent* to irreducibility
> (referee's Lemma L); (3) "consistency premise" and "the rivals are excluded whether or not the symmetry is
> reducible" are withdrawn: Maxwell plus a two-form is a healthy theory on Λ²⊕V with signature (6,4), excluded
> only by irreducibility. The corrected statement is in S8, Theorem wn:thm:feynman and Remark wn:rem:feynman.
"""
marker = "Status: **unrefereed** until §7 is filled."
assert s.count(marker) == 1
s = s.replace(marker, "Status: refereed once, 17 Nov (§7)." + "\n" + banner)
ref = """Referee read 17 Nov by a separate instance: `working/REFEREE_RV.txt`, with exact (sympy) and numerical checks in
`working/referee/` (47 PASS, 0 FAIL). Verdict: Theorem RV correct as stated, no counterexample within its premises;
major revision of the statement and of the claims built on it (3 MUST / 6 SHOULD / 7 MINOR, all accepted:
`DISPOSITIONS_RV.txt`). Confirmed: §2's derivation (with one missing step supplied), Lemmas R1 and R2, all eleven
weight bounds (also by an exhaustive rank test over the whole space of covariant quadratics, independent of the
search), every step of Theorem RV, and all five cases of Proposition R3. Added by the referee: result U (the
generic-rank-4 structures on Y+1 are exactly the conjugates of de Donder), Lemma L (null on-shell gauge plane iff
irreducible), and the healthy theories outside the premise (Maxwell + two-form; WTDiff gravity; first-order
Maxwell). Novelty: on Y+1 the result is van Nieuwenhuizen 1973; the classification over modules and Lemma L were
not found in a check from memory; no literature search was done."""
assert s.count("REFEREE_PLACEHOLDER") == 1
s = s.replace("REFEREE_PLACEHOLDER", ref)
note.write_text(s, encoding='utf-8', newline='\n')
print('ok')
