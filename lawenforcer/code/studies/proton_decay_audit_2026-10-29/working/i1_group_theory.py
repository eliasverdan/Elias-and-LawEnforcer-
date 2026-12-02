"""i1_group_theory.py -- proton-decay audit (29 Oct 2026), link 2: the PS group theory and gauge coefficients.

Independent of the record: irrep data from highest weights, coefficients from the Machacek-Vaughn formulas typed afresh
(audit_common.py).  Compared with the record's coefficient function (so10_unification_check.py, run from the
import-path-adapted copy in record_copies/, definitions only).
Checks:
  G1  (dim, T, C2) of every SU(4) and SU(2) irrep used, including the record's added (20',1,1) entry (20, 8, 6);
  G2  SO(10) branchings: dimensions, and index sums T_4 = T_L = T_R = T_SO(10) for 10, 16, 45, 54, 120, 126, 210;
  G3  b and b_ab for every content K0-K3, K1/K2 + X1..X6: audit vs record (max abs difference);
  G4  (b_L - b_4) per multiplet: which multiplets can raise M_U.
"""
import math
import pathlib
import sys
from fractions import Fraction as Fr

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit_common as A  # noqa: E402

sys.stdout.reconfigure(newline="\n")
print("=" * 110)
print("G1  irrep data from highest weights (dim, Dynkin index T, Casimir C2)")
for k, (d, t, c) in A.SU4.items():
    print(f"  SU(4) {k:4s} Dynkin {A.SU4_DYN[k]}: dim {d:3d}, T = {str(t):5s}, C2 = {c}")
for k, (d, t, c) in A.SU2.items():
    print(f"  SU(2) {k:4s}: dim {d}, T = {t}, C2 = {c}")
assert A.SU4["20p"] == (20, Fr(8), Fr(6)), "record's (20',1,1) entry"
print("  record's (20',1,1) entry (20, 8, 6): CONFIRMED")

print("=" * 110)
print("G2  SO(10) branchings into PS: dimension and index sums (T_SO10(10) = 1 normalisation)")
BR = {
    "10": ([("6", "1", "1"), ("1", "2", "2")], 1),
    "16": ([("4", "2", "1"), ("4b", "1", "2")], 2),
    "45": ([("15", "1", "1"), ("1", "3", "1"), ("1", "1", "3"), ("6", "2", "2")], 8),
    "54": ([("1", "1", "1"), ("20p", "1", "1"), ("1", "3", "3"), ("6", "2", "2")], 12),
    "120": ([("1", "2", "2"), ("10", "1", "1"), ("10b", "1", "1"), ("6", "3", "1"), ("6", "1", "3"),
             ("15", "2", "2")], 28),
    "126": ([("6", "1", "1"), ("10", "3", "1"), ("10b", "1", "3"), ("15", "2", "2")], 35),
    "210": ([("1", "1", "1"), ("15", "1", "1"), ("6", "2", "2"), ("15", "3", "1"), ("15", "1", "3"),
             ("10", "2", "2"), ("10b", "2", "2")], 56),
}
for name, (parts, tso) in BR.items():
    dim = sum(A.SU4[a][0] * A.SU2[b][0] * A.SU2[c][0] for a, b, c in parts)
    T4 = sum(A.SU4[a][1] * A.SU2[b][0] * A.SU2[c][0] for a, b, c in parts)
    TL = sum(A.SU2[b][1] * A.SU4[a][0] * A.SU2[c][0] for a, b, c in parts)
    TR = sum(A.SU2[c][1] * A.SU4[a][0] * A.SU2[b][0] for a, b, c in parts)
    ok = dim == int(name) and T4 == TL == TR == tso
    print(f"  {name:4s}: dim {dim:4d}, T_4 = {T4}, T_L = {TL}, T_R = {TR}; T_SO10 = {tso}  {'ok' if ok else 'FAIL'}")
    assert ok

print("=" * 110)
print("G3  gauge coefficients: audit (exact fractions) vs record (so10_unification_check.py copy, definitions only)")
SO10 = HERE / "record_copies" / "so10_unification_check.py"
src = SO10.read_text(encoding="utf-8")
cut = src.index('print("B   results')
ns = {"__file__": str(SO10), "__name__": "defs", "print": lambda *a, **k: None}
exec(compile(src[:cut].replace('sys.stdout.reconfigure(newline="\\n")', "pass"), str(SO10), "exec"), ns)
rec_coeffs, rec_E = ns["coeffs"], ns["E"]
worst = 0.0
for name, sc in A.contents().items():
    b, B = A.coeffs(A.FERMIONS_PS, sc)
    bf, Bf = A.as_float(b, B)
    sc_rec = [(r4, rL, rR, float(n)) for (r4, rL, rR, n) in sc]
    b0, B0 = rec_coeffs(rec_E.FERMIONS_PS, sc_rec)
    d = max(np.max(np.abs(bf - b0)), np.max(np.abs(Bf - B0)))
    worst = max(worst, d)
    print(f"  {name:7s} b = ({str(b[0]):>6s}, {str(b[1]):>6s}, {str(b[2]):>6s});  b_L - b_4 = {str(b[1] - b[0]):>6s};"
          f"  b_44 = {float(B[0][0]):8.3f}, b_4L = {float(B[0][1]):7.3f}, b_L4 = {float(B[1][0]):7.3f}, "
          f"b_LL = {float(B[1][1]):7.3f};  |audit - record| = {d:.1e}")
print(f"  largest difference over all contents: {worst:.1e}  ->  {'CONFIRMED' if worst < 1e-12 else 'MISMATCH'}")

print("=" * 110)
print("G4  (b_L - b_4) per multiplet at one loop (negative = raises M_U when the multiplet is light)")
for lab, m in [("real (20',1,1) [54]", ("20p", "1", "1", Fr(1, 2))), ("real (1,3,3) [54]", ("1", "3", "3", Fr(1, 2))),
               ("real (15,1,1) [45/210]", ("15", "1", "1", Fr(1, 2))), ("cplx (15,1,1)", ("15", "1", "1", 1)),
               ("cplx (15,2,2) [126/120]", ("15", "2", "2", 1)), ("cplx (6,1,1) [10/126]", ("6", "1", "1", 1)),
               ("real (6,1,1) [real 10]", ("6", "1", "1", Fr(1, 2))), ("cplx (1,2,2) [10]", ("1", "2", "2", 1)),
               ("cplx (10,3,1) [126]", ("10", "3", "1", 1)), ("cplx (10,1,3) [126]", ("10", "1", "3", 1)),
               ("cplx (10,1,1) [120]", ("10", "1", "1", 1)), ("cplx (6,3,1) [120]", ("6", "3", "1", 1)),
               ("real (1,3,1)+(1,1,3) [45]", None), ("real (15,3,1)+(15,1,3) [210]", None),
               ("cplx (10,2,2) [210]", ("10", "2", "2", 1))]:
    if m is None:
        parts = ([("1", "3", "1", Fr(1, 2)), ("1", "1", "3", Fr(1, 2))] if "(1,3,1)" in lab
                 else [("15", "3", "1", Fr(1, 2)), ("15", "1", "3", Fr(1, 2))])
    else:
        parts = [m]
    b, _ = A.coeffs([], parts)
    b0, _ = A.coeffs([], [])
    db = [b[i] - b0[i] for i in range(3)]
    print(f"  {lab:30s}: delta b = ({str(db[0]):>5s}, {str(db[1]):>5s}, {str(db[2]):>5s}); "
          f"delta(b_L - b_4) = {str(db[1] - db[0]):>6s}")
print("  Weyl-fermion (15,1,1) for comparison: delta(b_L - b_4) = -8/3 (four times a real scalar)")
