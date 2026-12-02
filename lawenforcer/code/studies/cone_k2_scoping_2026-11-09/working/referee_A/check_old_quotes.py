"""Referee A: check that every OLD quotation in REFEREE_A.txt occurs in its source (whitespace-normalised),
and that REFEREE_A.txt has no line longer than 120 characters. Run: py -3.11 -B check_old_quotes.py"""
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
A = (ROOT / "A_REPORT.txt").read_text(encoding="utf-8")
S = (ROOT / "SYNTHESIS.md").read_text(encoding="utf-8")
R = (ROOT / "REFEREE_A.txt").read_text(encoding="utf-8")


def norm(t):
    return re.sub(r"\s+", " ", t).strip()


A_n, S_n = norm(A), norm(S)
A_old = [
    "4.7 eta on C2 is already computed [R: RO l.30-48, l.88-97]",
    "- [ARGUED] With C2 as the field space and a U(8)-invariant metric, the C2 scalars contribute equally at D5 and E, "
    "which are U(8)-conjugate. So RO's number is the C2 number.",
    "- C2: eta, the sextet's weight. Only a declared adjoint exchange (sign automatic) or the reading supplies it.",
    "- Even then, on C2 (i) would be eta, and RO has computed eta on exactly that orbit: the reading decides. A re-run "
    "with C2 as the field space cannot change this (4.7).",
    "The record's answer for eta there is \"the choice of reading\" (RO).",
    "- The rank is at most N for X in an N-dimensional hypercolour representation. Rank one needs N = 1, O(1) = Z2: the "
    "gauged X of 2.3, the product form [R: TCS l.325-326]. If that Z2 has no dynamics of its own (infinite coupling), "
    "it is the tipped cone of 2.4 written in X variables, i.e. M1/M2 again.",
    "GRADE: CLOSED (product form, K2', or the linear arena).",
    "- The smooth sigma model on the cone minus its tip is the product form [THEOREM, given TCS's isomorphism]. So is a "
    "cone written as X with a genuine (flat or deconfined) Z2. SPEC's discrete-h verdict applies to both.",
    "- Not an author's call. The one definitional point (2.5, group form against state form of strict K2) changes only "
    "how the tip is read, not the count. It is passed to brief B.",
    "with no elementary, gauged or hidden-confined c-odd boson and no declared constraint?",
    "2.3 The cone minus its tip [THEOREM; working/A/kinematics_argument.txt steps 1-3]",
    "- So the smooth sigma model on C - 0, with any PS-invariant metric, is the Z2-gauged X.",
    "The smooth sigma model on the cone minus its tip is the Z2-gauged X, so it is the product form (THEOREM, given "
    "TCS's isomorphism).",
    "Not as the smooth sigma model on the cone minus its tip, which is the product form (THEOREM).",
    "- The record agrees from four other sides:",
    "- Line operators. On C - 0 the square-root transport along a path is topological: a line with c-odd bosonic "
    "endpoints, the product-form signature. With the tip it is ambiguous across zero sheets, so it is not a genuine "
    "line operator.",
    "- Then the c-odd square root is confined where S fluctuates about 0, and Higgsed together with PS at D5.",
    "fixes a lift g~_UV in PS of the G_B transition function, uniquely, because the two lifts differ by c and c x = -x.",
    "Both are critical orbits of every PS-invariant potential, since they are the two ends of delta in [0, 1/4].",
    "but cor:onebit then no longer fixes the orbit: eta becomes all of (i),",
    "C3 is the affine cone over P^3 x P^1",
    "4.3 \"On the cone a U(8)-invariant Li sign alone would select D5\" [R: NAS l.47-48; BP l.1241-1243]",
    "[R: BP l.680-681]",
    "(four copies of the 8)",
    "GRADE: CIRCULAR.",
    "A bosonic X with N >= 2 does not give rank one,",
    "A one-loop (Hosotani) rank preference is not in the record (grep).",
    "With LR parity kept, the potential is unbounded along the light doublet on every arena.",
]
S_old = [
    "Every U(8)-invariant term is blind to η there (THEOREM), and RO computed η on exactly that orbit: "
    "\"the bit is the choice of reading\".",
    "U(8)-blind; \"the choice of reading\" (RO)",
    "On C2 the same gauge loops leave η to the reading: the mass-independent reading gives D5, a positive momentum "
    "cutoff gives E (RO).",
    "product form, elementary X",
    "The smooth sigma model on the cone minus its tip is the Z₂-gauged X, that is, the product form (THEOREM, given "
    "TCS's isomorphism).",
    "- **One sign survives every arena.** Changing the arena changes which sign is declared, never whether one is:",
    "In every arena and global form the record or these scopings could build, (i) is one declared condition. A new "
    "framework cannot remove it by changing the field space or the global form. It has to supply one sign, of whichever "
    "kind its arena leaves.",
    "Make rank one kinematic (C2, or an elementary X) and that argument loses its premise.",
]
bad = 0
for q in A_old:
    ok = norm(q) in A_n
    bad += not ok
    print(("OK  " if ok else "MISS") + " A: " + q[:90])
for q in S_old:
    ok = norm(q) in S_n
    bad += not ok
    print(("OK  " if ok else "MISS") + " S: " + q[:90])
long_lines = [(i + 1, len(l)) for i, l in enumerate(R.splitlines()) if len(l) > 120]
print("lines over 120 characters in REFEREE_A.txt:", long_lines)
print("missing quotations:", bad)
