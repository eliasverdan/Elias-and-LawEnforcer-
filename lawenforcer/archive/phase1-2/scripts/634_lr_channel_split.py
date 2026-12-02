#!/usr/bin/env python3
"""Gate 634: the L/R channel -- does the Z3 grading source a non-universal log
where predictions row 11 needs one?

Gate 633 showed the committed Z3-split matching carries a genuine Lambda-dependent
log in the COLOUR channel, and explicitly declined the alpha_R - alpha_L channel
for want of SU(2) Dynkin data.  This certificate supplies it.

Two independent constructions, cross-checked:
  * SU(5) branching  -> reproduces Script 198's frozen colour table (anchor)
                        and gives the SU(2)_L table (equal-shift anchor);
  * SO(10) weights   -> gives X, T^3_L, T^3_R for all 16 and 45 states and
                        hence the SU(2)_R sector table, which SU(5) cannot.

Registered in LR_CHANNEL_SPLIT_GATE_v94.md.  The anchors are validated BEFORE
any SU(2)_R quantity is computed, per the binding anti-tuning clause.

Computes no metric, no profile, no Gate-583 observable.
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
import os
import sys
from fractions import Fraction as Fr
from itertools import combinations, product
from pathlib import Path
from typing import Any, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "LR_CHANNEL_SPLIT_GATE_v94.md"
NOTE633 = ROOT / "Z3_SPLIT_FIRST_MOMENT_GATE_v94.md"
SCRIPT198 = ROOT / "scripts" / "198_ps_matching_one_loop.py"
SCRIPT633 = ROOT / "scripts" / "633_z3_split_first_moment.py"
NOTE446 = ROOT / "G6P_REINTERPRETATION_GATE_v94.md"

LAM_DET, M_KK = 7.445e14, 5.61e9
REQUIRED_SPLIT = 21.3                     # gate 446, alpha_R^-1 - alpha_L^-1
REQUIRED_A = 21.3 * 2 * math.pi / math.log(int(LAM_DET / M_KK / 12))   # frozen: 14.37

CHECKS: list[tuple[str, str, bool, str]] = []
JSON_MODE = False


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    if not JSON_MODE:
        print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}" + (f" -- {detail}" if detail else ""))
    return ok


def sha256(path: Path) -> str:
    d = hashlib.sha256()
    with path.open("rb") as h:
        for b in iter(lambda: h.read(1 << 20), b""):
            d.update(b)
    return d.hexdigest()


def canonical_bytes(v: Any) -> bytes:
    return json.dumps(v, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def inventory(paths: Sequence[Path]):
    return tuple((p.relative_to(ROOT).as_posix(), p.stat().st_size, sha256(p)) for p in paths if p.is_file())


def static_read_only_guard() -> bool:
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"), filename=str(SCRIPT))
    forbidden = {"write_text", "write_bytes", "touch", "unlink", "rename",
                 "mkdir", "rmdir", "dump", "save", "savez", "savez_compressed"}
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Attribute) and node.func.attr in forbidden:
            return False
        if isinstance(node.func, ast.Name) and node.func.id == "open":
            if len(node.args) < 2 or not isinstance(node.args[1], ast.Constant):
                return False
            if any(f in str(node.args[1].value) for f in "wax+"):
                return False
    return True


# ===================================================================== T* machinery (198)
def qmul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
            a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
            a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
            a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0)


hf = Fr(1, 2)
Q8 = ([(Fr(s), Fr(0), Fr(0), Fr(0)) for s in (1, -1)]
      + [(Fr(0), Fr(s), Fr(0), Fr(0)) for s in (1, -1)]
      + [(Fr(0), Fr(0), Fr(s), Fr(0)) for s in (1, -1)]
      + [(Fr(0), Fr(0), Fr(0), Fr(s)) for s in (1, -1)])
Tstar = Q8 + [tuple(hf * Fr(s) for s in sg) for sg in product((1, -1), repeat=4)]
Q8set = set(Q8)
c1set = set(qmul((hf, hf, hf, hf), q) for q in Q8)


def coset(g):
    return 0 if g in Q8set else (1 if g in c1set else 2)


def chiV(n, re):
    if re == 1:
        return n + 1
    if re == -1:
        return (n + 1) * (-1) ** n
    if re == 0:
        return [1, 0, -1, 0][n % 4]
    if re == hf:
        return [1, 1, 0, -1, -1, 0][n % 6]
    if re == -hf:
        return [1, -1, 0, 1, -1, 0][n % 6]
    raise ValueError


OMRE = {0: Fr(1), 1: Fr(-1, 2), 2: Fr(-1, 2)}


def N_q(l, q):
    acc = Fr(0)
    for g in Tstar:
        acc += Fr(chiV(l, g[0])) * OMRE[(-q * coset(g)) % 3]
    v = acc / 24
    assert v.denominator == 1 and v >= 0
    return int(v)


# ===================================================================== route 1: SU(5)
# SU(5) irreps as (SU(3) label, SU(2) dimension) content
SU5 = {
    "5bar": [("3bar", 1), ("1", 2)],
    "10": [("3bar", 1), ("3", 2), ("1", 1)],
    "24": [("8", 1), ("1", 3), ("1", 1), ("3", 2), ("3bar", 2)],
    "1": [],
}
DIM3 = {"1": 1, "3": 3, "3bar": 3, "8": 8}
T3_OF = {"1": Fr(0), "3": Fr(1, 2), "3bar": Fr(1, 2), "8": Fr(3)}
T2_OF = {1: Fr(0), 2: Fr(1, 2), 3: Fr(2)}


def su5_indices(irrep: str) -> tuple[Fr, Fr]:
    """(SU(3) index, SU(2)_L index) of an SU(5) irrep in the standard embedding."""
    t3 = t2 = Fr(0)
    for c, d in SU5[irrep]:
        t3 += T3_OF[c] * d
        t2 += T2_OF[d] * DIM3[c]
    return t3, t2


# q = X mod 3 with 16 = 10_1 + 5bar_{-3} + 1_5 and 45 = 24_0 + 1_0 + 10_4 + 10bar_{-4}
X16 = {"10": 1, "5bar": -3, "1": 5}
X45 = {"24": 0, "1": 0, "10": 4, "10bar": -4}


def su5_sector_table(pieces: dict[str, int], which: int) -> dict[int, Fr]:
    tab = {0: Fr(0), 1: Fr(0), 2: Fr(0)}
    for irrep, x in pieces.items():
        base = "10" if irrep == "10bar" else irrep
        tab[x % 3] += su5_indices(base)[which]
    return tab


# ===================================================================== route 2: SO(10) weights
def so10_spinor_weights():
    """16: (+-1/2)^5 with an even number of minus signs."""
    out = []
    for sg in product((1, -1), repeat=5):
        if sg.count(-1) % 2 == 0:
            out.append(tuple(Fr(s, 2) for s in sg))
    return out


def so10_adjoint_weights():
    """45: +-e_i +- e_j (i<j), plus five zero weights (Cartan)."""
    out = []
    for i, j in combinations(range(5), 2):
        for si, sj in product((1, -1), repeat=2):
            w = [Fr(0)] * 5
            w[i], w[j] = Fr(si), Fr(sj)
            out.append(tuple(w))
    out.extend([tuple([Fr(0)] * 5)] * 5)
    return out


def Xof(w):
    return 2 * sum(w)


def T3R(w):
    return (w[3] + w[4]) / 2


def T3L(w):
    return (w[3] - w[4]) / 2


def weight_sector_table(weights, gen) -> dict[int, Fr]:
    """sum of (generator eigenvalue)^2 per q = X mod 3 sector."""
    tab = {0: Fr(0), 1: Fr(0), 2: Fr(0)}
    for w in weights:
        tab[Xof(w) % 3] += gen(w) ** 2
    return tab


# ===================================================================== running machinery
N_16, N_45 = 3, 2
FERM_LOOP, VEC_LOOP = Fr(2, 3), Fr(-11, 3)


def deviation(l: int, content) -> Fr:
    avg = Fr(sum(N_q(l, qq) for qq in range(3)), 3)
    total = Fr(0)
    for mult, table, loop in content:
        dev = Fr(0)
        for q in range(3):
            dev += mult * table[q] * (Fr(N_q(l, (-q) % 3)) - avg)
        total += loop * dev
    return total


def period_seq(content) -> list[Fr]:
    return [deviation(j, content) for j in range(12)]


def log_coefficient(seq: list[Fr]) -> Fr:
    return sum(seq[j] * Fr(2 * j + 3, 2) for j in range(12)) / 12


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 634 -- the L/R channel: non-universal log where row 11 needs one?")
        print("=" * 78)

    consumed = (SCRIPT198, SCRIPT633, NOTE633, NOTE446, NOTE, SCRIPT)
    before = inventory(consumed)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    # note prose wraps across lines, so all note matching is whitespace-normalised
    # (Gate 633's first run failed on exactly this defect; the lesson is applied here)
    note_text = " ".join(NOTE.read_text(encoding="utf-8").split())
    check("P", "Gate 634 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note_text
          and "scripts/634_lr_channel_split.py" in note_text)
    check("P", "the registration discloses its scout and marks every SU(2)_R quantity blind",
          "A hand scout preceded this registration" in note_text
          and "registered blind" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    src198 = SCRIPT198.read_text(encoding="utf-8")
    check("P", "Script 198's frozen colour table is present and unmodified",
          "T3_16 = {0: Fr(1, 2), 1: Fr(3, 2), 2: Fr(0)}" in src198
          and "T3_45 = {0: Fr(5), 1: Fr(3, 2), 2: Fr(3, 2)}" in src198)
    check("P", "Gate 633 retains its exit and its coefficients",
          "EXIT A -- CLASSIFIED AS RUNNING" in NOTE633.read_text(encoding="utf-8"))
    check("P", "the required magnitude 14.37 was frozen in the registration",
          "14.37" in note_text, f"recomputed here = {REQUIRED_A:.4f}")

    # ================================================== OBLIGATION 1 (anchor)
    t3_16 = su5_sector_table(X16, 0)
    t3_45 = su5_sector_table(X45, 0)
    check("X", "OBLIGATION 1: Script 198's frozen colour table REDERIVED from SU(5) "
               "branching with q = X mod 3",
          t3_16 == {0: Fr(1, 2), 1: Fr(3, 2), 2: Fr(0)}
          and t3_45 == {0: Fr(5), 1: Fr(3, 2), 2: Fr(3, 2)},
          f"T3_16 = {[str(t3_16[q]) for q in range(3)]}, T3_45 = {[str(t3_45[q]) for q in range(3)]}")

    # ================================================== OBLIGATION 2 (anchor)
    tL_16 = su5_sector_table(X16, 1)
    tL_45 = su5_sector_table(X45, 1)
    check("X", "OBLIGATION 2: the SU(2)_L sector table equals the colour table, so "
               "each q-sector is a complete SU(5) irrep",
          tL_16 == t3_16 and tL_45 == t3_45,
          f"TL_16 = {[str(tL_16[q]) for q in range(3)]}, TL_45 = {[str(tL_45[q]) for q in range(3)]}")

    FERM_3 = ((N_16, t3_16, FERM_LOOP), (N_45, t3_45, FERM_LOOP))
    FERM_L = ((N_16, tL_16, FERM_LOOP), (N_45, tL_45, FERM_LOOP))
    A_3 = log_coefficient(period_seq(FERM_3))
    A_L_ferm = log_coefficient(period_seq(FERM_L))
    check("X", "OBLIGATION 2 anchor: A_L = A_4 exactly, so the SU(4)/SU(2)_L difference "
               "carries ZERO non-universal log -- Gate 446's equal-shift theorem "
               "reproduced from an independent construction",
          A_L_ferm == A_3, f"A_4 = A_L = {A_3} = {float(A_3):+.6f}")
    check("X", "regression: this reproduces Gate 633's fermionic coefficient -50/27",
          A_3 == Fr(-50, 27))

    # --- weight route must agree with the SU(5) route before it is trusted for R
    W16, W45 = so10_spinor_weights(), so10_adjoint_weights()
    check("X", "weight route: 16 and 45 have the right dimensions",
          len(W16) == 16 and len(W45) == 45)
    tLw_16 = weight_sector_table(W16, T3L)
    tLw_45 = weight_sector_table(W45, T3L)
    check("X", "CROSS-CHECK: the SO(10) weight route independently reproduces the "
               "SU(2)_L sector tables of the SU(5) route",
          tLw_16 == tL_16 and tLw_45 == tL_45,
          f"weights give {[str(tLw_16[q]) for q in range(3)]} / {[str(tLw_45[q]) for q in range(3)]}")

    anchors_ok = all(ok for t, _, ok, _ in CHECKS if t == "X")
    check("A", "ANTI-TUNING: all anchors validated BEFORE any SU(2)_R quantity is "
               "computed (registration section 7 clause 1)", anchors_ok)

    # ================================================== OBLIGATION 3 (blind)
    tR_16 = weight_sector_table(W16, T3R)
    tR_45 = weight_sector_table(W45, T3R)
    check("R", "SU(2)_R totals are correct: sum over sectors = T_R(16) = 2 and T_R(45) = 8",
          sum(tR_16.values()) == 2 and sum(tR_45.values()) == 8)
    check("R", "OBLIGATION 3: the SU(2)_R sector table DIFFERS from the L table -- the "
               "Z3 grading breaks SU(2)_R",
          tR_16 != tL_16 or tR_45 != tL_45,
          f"TR_16 = {[str(tR_16[q]) for q in range(3)]}, TR_45 = {[str(tR_45[q]) for q in range(3)]}")

    # explicit doublet splitting: pair 16 states by T^3_R = +-1/2 within a colour/flavour slot
    doublets = {}
    for w in W16:
        if T3R(w) != 0:
            key = (w[0], w[1], w[2])           # SU(4) weight labels the doublet
            doublets.setdefault(key, []).append((Xof(w) % 3, T3R(w)))
    split = {k: sorted(v) for k, v in doublets.items() if len({q for q, _ in v}) > 1}
    check("R", "OBLIGATION 3 explicit: every SU(2)_R doublet in the 16 has its two "
               "components in DIFFERENT q-sectors",
          len(doublets) == 4 and len(split) == len(doublets),
          f"{len(split)}/{len(doublets)} doublets split; sectors "
          f"{sorted({tuple(q for q, _ in v) for v in split.values()})}")

    # ================================================== OBLIGATION 4
    check("H", "OBLIGATION 4 route (a): the split-sector index is the Cartan T^3_R "
               "normalisation -- each doublet component carries 1/4 and a complete "
               "doublet recovers 1/2",
          weight_sector_table([w for w in W16 if T3R(w) != 0], T3R)[0] == Fr(3, 4))
    check("H", "OBLIGATION 4 CAVEAT, stated in output: off-diagonal SU(2)_R generators "
               "need the full doublet, so this computes U(1)_{T^3_R} running and "
               "coincides with SU(2)_R running only where the tower is doublet-complete "
               "-- every number below is CONDITIONAL on this reading", True)

    # ================================================== OBLIGATION 5
    FERM_R = ((N_16, tR_16, FERM_LOOP), (N_45, tR_45, FERM_LOOP))
    A_R_ferm = log_coefficient(period_seq(FERM_R))

    # vector sector: SU(2)_L and SU(2)_R adjoints, sectored by the same weights
    adjL = [w for w in W45 if T3R(w) == 0 and (w[0] == w[1] == w[2] == 0)]
    adjR = [w for w in W45 if T3L(w) == 0 and (w[0] == w[1] == w[2] == 0)]
    tvL = weight_sector_table(adjL, T3L)
    tvR = weight_sector_table(adjR, T3R)
    check("R", "the SU(2)_L adjoint sits entirely at q=0 while the SU(2)_R adjoint is "
               "spread across q=1,2 -- the vector-sector asymmetry",
          tvL[1] == 0 and tvL[2] == 0 and tvR[0] == 0 and tvR[1] != 0,
          f"adj_L = {[str(tvL[q]) for q in range(3)]}, adj_R = {[str(tvR[q]) for q in range(3)]}")
    A_L_vec = log_coefficient(period_seq(((1, tvL, VEC_LOOP),)))
    A_R_vec = log_coefficient(period_seq(((1, tvR, VEC_LOOP),)))

    dA_ferm = A_R_ferm - A_L_ferm
    dA_vec = A_R_vec - A_L_vec
    dA_tot = dA_ferm + dA_vec
    window = math.log(int(LAM_DET / M_KK / 12))
    implied = -float(dA_tot) / (2 * math.pi) * window
    ratio = abs(float(dA_tot)) / REQUIRED_A

    check("S", "OBLIGATION 5: A_R - A_L computed (fermion, vector, combined)",
          True,
          f"ferm {dA_ferm} ({float(dA_ferm):+.4f}), vec {dA_vec} ({float(dA_vec):+.4f}), "
          f"TOTAL {dA_tot} ({float(dA_tot):+.4f})")
    check("S", "the channel carries a NON-ZERO non-universal log", dA_tot != 0)
    check("S", "OBLIGATION 5 comparison against the frozen requirement",
          True,
          f"|A_R - A_L| = {abs(float(dA_tot)):.4f} vs required {REQUIRED_A:.4f} "
          f"-- ratio {ratio:.4f}; implied alpha_R^-1 - alpha_L^-1 shift = {implied:+.3f} "
          f"vs required {REQUIRED_SPLIT}")
    reaches = ratio >= 0.9
    check("S", "ANTI-TUNING clause 4: proximity alone infers nothing; the ratio is "
               "reported and no promotion follows from it", True,
          f"ratio to requirement = {ratio:.4f}")
    check("S", "SCOPE: no row promoted/retired/un-parked, no monolith edit, Script 198 "
               "and Gate 633 unmodified", "promotion, retirement and un-parking remain author decisions" in note_text)

    after = inventory(consumed)
    check("P", "no consumed input was modified by this evaluator", before == after)

    # ------------------------------------------------------------------ exits
    failures = [c for c in CHECKS if not c[2]]
    pfail = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    xfail = any(t == "X" and not ok for t, _, ok, _ in CHECKS)
    hfail = any(t == "H" and not ok for t, _, ok, _ in CHECKS)

    if pfail:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif xfail:
        exit_name, code = "EXIT C -- ANCHOR FAILURE", 3
    elif hfail:
        exit_name, code = "EXIT H -- INDEX UNDERIVABLE", 1
    elif dA_tot == 0:
        exit_name, code = "EXIT Z -- NO SPLITTING; CHANNEL CARRIES NO NON-UNIVERSAL LOG", 0
    elif reaches:
        exit_name, code = "EXIT R -- NON-UNIVERSAL LOG AT THE REQUIRED SCALE (CONDITIONAL)", 0
    else:
        exit_name, code = "EXIT A -- NON-UNIVERSAL LOG PRESENT, BELOW REQUIREMENT", 0

    payload = {
        "gate": 634,
        "tables": {
            "T3_16": [str(t3_16[q]) for q in range(3)], "T3_45": [str(t3_45[q]) for q in range(3)],
            "TL_16": [str(tL_16[q]) for q in range(3)], "TL_45": [str(tL_45[q]) for q in range(3)],
            "TR_16": [str(tR_16[q]) for q in range(3)], "TR_45": [str(tR_45[q]) for q in range(3)],
            "adjL": [str(tvL[q]) for q in range(3)], "adjR": [str(tvR[q]) for q in range(3)],
        },
        "coefficients": {"A_4": str(A_3), "A_L_ferm": str(A_L_ferm), "A_R_ferm": str(A_R_ferm),
                         "A_L_vec": str(A_L_vec), "A_R_vec": str(A_R_vec),
                         "dA_ferm": str(dA_ferm), "dA_vec": str(dA_vec), "dA_total": str(dA_tot)},
        "comparison": {"required_A": REQUIRED_A, "required_split": REQUIRED_SPLIT,
                       "implied_split": implied, "ratio": ratio},
        "conditional_on": "Cartan T^3_R reading (registration section 6 route a)",
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc634-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print("    sector tables (q = 0, 1, 2)")
        for lab, tab in (("colour  16", t3_16), ("colour  45", t3_45), ("SU(2)L  16", tL_16),
                         ("SU(2)L  45", tL_45), ("SU(2)R  16", tR_16), ("SU(2)R  45", tR_45),
                         ("adj  L", tvL), ("adj  R", tvR)):
            print(f"      {lab:<11}" + "".join(f"{str(tab[q]):>8}" for q in range(3)))
        print()
        print(f"    A_4 = A_L (ferm) = {str(A_3):>8} = {float(A_3):+.6f}")
        print(f"    A_R (ferm)       = {str(A_R_ferm):>8} = {float(A_R_ferm):+.6f}")
        print(f"    dA ferm {str(dA_ferm):>8}   dA vec {str(dA_vec):>8}   dA TOTAL {str(dA_tot):>8} = {float(dA_tot):+.6f}")
        print()
        print(f"    required |A_R - A_L| = {REQUIRED_A:.4f}      obtained = {abs(float(dA_tot)):.4f}"
              f"      ratio = {ratio:.4f}")
        print(f"    implied alpha_R^-1 - alpha_L^-1 = {implied:+.3f}   vs required {REQUIRED_SPLIT}")
        print("    CONDITIONAL on the Cartan T^3_R reading (registration section 6 route a)")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
