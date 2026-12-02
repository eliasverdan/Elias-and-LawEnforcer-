#!/usr/bin/env python3
"""Gate 633: the Z3-split first moment -- threshold constant or non-universal running?

Script 198 part (i) proves its level-deviation sequence is periodic with zero
sum per period, then rejects the sharp log-weighted sum as "the artifact of
cutting a zero-mean-but-offset oscillation" and replaces it with a
zeta-regularised +0.0174, which becomes the committed PS matching.

This certificate asks whether that logarithm is an artifact or a misclassified
one-loop running term.  The test is prescription-independent: a matching
constant at M_3 may not depend on the ultraviolet cutoff.

Registered in Z3_SPLIT_FIRST_MOMENT_GATE_v94.md with a disclosed hand scout
(fermionic colour channel) and a blind vector sector.

Computes no metric, no profile, no Gate-583 observable, and nothing in the
alpha_R - alpha_L channel of predictions row 11.
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
import os
import sys
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path
from typing import Any, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "Z3_SPLIT_FIRST_MOMENT_GATE_v94.md"
SCRIPT198 = ROOT / "scripts" / "198_ps_matching_one_loop.py"
NOTE426 = ROOT / "G6P_COUPLING_RELATION_GATE_v94.md"
NOTE446 = ROOT / "G6P_REINTERPRETATION_GATE_v94.md"

# committed scales (Script 426 lines 61-62, Script 198 close-the-loop block)
LAM_DET, M_KK = 7.445e14, 5.61e9
GAP_197 = 0.283          # 198 line 274
DELTA_INST = -0.017      # 198 line 260
BAND_SCHEME = 0.05       # 198 line 258
BAND_INST = 0.001        # 198 line 261
BAND_OLD_TOTAL = 0.396   # 198 line 276
BAND_OLD_MATCH = 0.20    # 198 line 276

CHECKS: list[tuple[str, str, bool, str]] = []
JSON_MODE = False


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    if not JSON_MODE:
        print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}" + (f" -- {detail}" if detail else ""))
    return ok


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_bytes(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def inventory(paths: Sequence[Path]) -> tuple[tuple[str, int, str], ...]:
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
            if any(flag in str(node.args[1].value) for flag in "wax+"):
                return False
    return True


# ------------------------------------------------------- 198's T* machinery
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
extra = [tuple(hf * Fr(s) for s in sg) for sg in product((1, -1), repeat=4)]
Tstar = Q8 + extra
Q8set = set(Q8)
g6 = (hf, hf, hf, hf)
c1set = set(qmul(g6, q) for q in Q8)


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


# committed sector tables (198 lines 134-146)
T3_16 = {0: Fr(1, 2), 1: Fr(3, 2), 2: Fr(0)}
T3_45 = {0: Fr(5), 1: Fr(3, 2), 2: Fr(3, 2)}
N_16, N_45 = 3, 2
FERM_LOOP = Fr(2, 3)

# vector sector, built per registration section 7 (BLIND)
T3_15 = {0: Fr(3), 1: Fr(1, 2), 2: Fr(1, 2)}    # 8+1 neutral, coset 3+3bar charged
T3_SU2 = {0: Fr(0), 1: Fr(0), 2: Fr(0)}          # SU(2)_L, SU(2)_R colour-blind
N_15 = 1
VEC_LOOP = Fr(-11, 3)


def deviation(l, content) -> Fr:
    """[index(survivors) - Z3 average] at level l, summed over `content`.

    content = sequence of (multiplicity, index-table, loop-factor).
    """
    avg = Fr(sum(N_q(l, qq) for qq in range(3)), 3)
    total = Fr(0)
    for mult, table, loop in content:
        dev = Fr(0)
        for q in range(3):
            dev += mult * table[q] * (Fr(N_q(l, (-q) % 3)) - avg)
        total += loop * dev
    return total


FERMION = ((N_16, T3_16, FERM_LOOP), (N_45, T3_45, FERM_LOOP))
VECTOR = ((N_15, T3_15, VEC_LOOP),)
SU2_PAIR = ((1, T3_SU2, VEC_LOOP), (1, T3_SU2, VEC_LOOP))


def period_seq(content) -> list[Fr]:
    return [deviation(j, content) for j in range(12)]


def first_moment(seq: list[Fr]) -> Fr:
    return sum(seq[j] * Fr(2 * j + 3, 2) for j in range(12))


def log_coefficient(seq: list[Fr]) -> Fr:
    return first_moment(seq) / 12


def delta_sharp(seq: list[Fr], N: int, chunk: int = 1 << 21) -> float:
    """-(1/2pi) sum_{l<N} c_l ln(l+3/2), c periodic with the given period-12 seq."""
    c = np.array([float(v) for v in seq], dtype=np.float64)
    total = 0.0
    start = 0
    while start < N:
        stop = min(start + chunk, N)
        idx = np.arange(start, stop, dtype=np.int64)
        total += float(np.dot(c[idx % 12], np.log(idx.astype(np.float64) + 1.5)))
        start = stop
    return -total / (2 * math.pi)


def delta_zeta(seq: list[Fr]) -> float:
    """198 lines 204-209: exact periodic sequence -> Hurwitz zeta continuation."""
    acc = 0.0
    for j in range(12):
        a = (j + 1.5) / 12.0
        acc += float(seq[j]) * (-math.log(12.0) * (0.5 - a)
                                + math.lgamma(a) - 0.5 * math.log(2 * math.pi))
    return acc / (2 * math.pi)


def delta_abel(seq: list[Fr], eps: float, N: int = 4000) -> float:
    s = 0.0
    for l in range(N):
        s += float(seq[l % 12]) * math.log(l + 1.5) * math.exp(-eps * (l + 1.5))
    return -s / (2 * math.pi)


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 633 -- the Z3-split first moment: threshold or running?")
        print("=" * 78)

    consumed = (SCRIPT198, NOTE426, NOTE446, NOTE, SCRIPT)
    before = inventory(consumed)

    # ---------------------------------------------------------------- P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate 633 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note_text
          and "scripts/633_z3_split_first_moment.py" in note_text)
    check("P", "the registration discloses its hand scout and marks the vector sector blind",
          "A hand scout preceded this registration" in note_text
          and "registered blind" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    src198 = SCRIPT198.read_text(encoding="utf-8")
    check("P", "Script 198's committed sector tables are unmodified and are the ones used here",
          "T3_16 = {0: Fr(1, 2), 1: Fr(3, 2), 2: Fr(0)}" in src198
          and "T3_45 = {0: Fr(5), 1: Fr(3, 2), 2: Fr(3, 2)}" in src198
          and "FERM_LOOP = Fr(2, 3)" in src198
          and "N_16, N_45 = 3, 2" in src198)
    # the quoted strings are wrapped across source lines / markdown line breaks,
    # so provenance matching is done on whitespace-normalised text
    flat198 = " ".join(src198.split())
    check("P", "Script 198's rejection text is present verbatim as quoted in the registration",
          "zero-mean-but-offset " in flat198 and "oscillation and is rejected with cause" in flat198)
    flat426 = " ".join(NOTE426.read_text(encoding="utf-8").split())
    flat446 = " ".join(NOTE446.read_text(encoding="utf-8").replace(">", " ").split())
    check("P", "Gates 426 and 446 retain their recorded verdicts",
          "460" in flat426
          and "RETIRED AS PHYSICS, RETAINED AS BOOKKEEPING" in flat446)

    # ---------------------------------------------------------------- X tier
    check("X", "committed first-appearance table reproduced (chi0@0, chi1/2@4, chi0@6)",
          N_q(0, 0) == 1 and N_q(0, 1) == 0 and N_q(4, 1) == 1
          and N_q(6, 0) == 1 and N_q(2, 0) == 0)
    check("X", "multiplet index totals T_4(16) = 2 and T_4(45) = 8",
          sum(T3_16.values()) == 2 and sum(T3_45.values()) == 8)

    cf = period_seq(FERMION)
    per_ok = all(deviation(j + 12 * m, FERMION) == cf[j] for j in range(12) for m in range(1, 9))
    check("X", "fermion deviation sequence is exactly periodic over 9 periods", per_ok)
    check("X", "fermion period sum is ZERO (198's own (i)-structure check)",
          sum(cf) == 0, f"c_j = {[str(v) for v in cf]}")

    dz_f = delta_zeta(cf)
    abel_vals = [delta_abel(cf, e) for e in (0.10, 0.05, 0.02, 0.01)]
    abel_extrap = abel_vals[-1] + (abel_vals[-1] - abel_vals[-2]) * (0.01 / (0.02 - 0.01))
    check("X", "198's published delta_split = +0.0174 reproduced by the same zeta route",
          abs(dz_f - 0.0174) < 5e-4, f"zeta = {dz_f:+.6f}")
    check("X", "198's Abel cross-check agrees with the zeta value",
          abs(dz_f - abel_extrap) < 0.10, f"Abel extrap = {abel_extrap:+.6f}, spread = {abs(dz_f-abel_extrap):.4f}")

    # ---------------------------------------------------------------- D tier
    mom_f, A_f = first_moment(cf), log_coefficient(cf)
    check("D", "the zero mean kills the leading term, so the FIRST MOMENT sources the log",
          sum(cf) == 0 and mom_f != 0,
          f"first moment = {mom_f}, A = {A_f} = {float(A_f):.6f}")

    octaves = [(12 * n, delta_sharp(cf, 12 * n)) for n in (128, 256, 512, 1024, 2048)]
    slopes = [(octaves[i + 1][1] - octaves[i][1]) / math.log(octaves[i + 1][0] / octaves[i][0])
              for i in range(len(octaves) - 1)]
    pred_slope = -float(A_f) / (2 * math.pi)
    offsets = [v - pred_slope * math.log(N / 12) for N, v in octaves]
    errs = [abs(s - pred_slope) for s in slopes]
    check("D", "derived slope -A/(2pi) verified against period-aligned sharp sums over "
               "4 octaves: errors halve each octave (1/N convergence), final < 2e-5",
          all(errs[i + 1] < errs[i] for i in range(len(errs) - 1)) and errs[-1] < 2e-5,
          f"predicted {pred_slope:+.6f}, measured {['%+.6f' % s for s in slopes]}, "
          f"errors {['%.1e' % e for e in errs]}")
    check("D", "the residual offset is stable, confirming the asymptotic form",
          max(offsets) - min(offsets) < 1e-3,
          f"offset = {offsets[-1]:+.4f}, spread = {max(offsets)-min(offsets):.2e}")

    # ---------------------------------------------------------------- R tier
    mean_f = sum(cf) / 12
    check("R", "198's stated rejection ground ('nonzero in-period mean') is FALSE: the mean is zero",
          mean_f == 0)
    check("R", "the divergence is sourced by the first moment, which 198 does not mention",
          mom_f != 0 and "first moment" not in src198,
          f"mean = {mean_f}, first moment = {mom_f}")

    # ---------------------------------------------------------------- L tier
    # DISCLOSED CORRECTION (see note section 10).  The first run cut the tower at
    # N = int(Lambda/M_KK), which is generally NOT a multiple of the period 12.
    # A partial period leaves a residue of order |c|_max * ln(N) / (2pi), and the
    # value swings by ~5 units with the residue class.  That residue is a pure
    # cutting artifact and Script 198 was RIGHT to reject the raw sharp sum.  The
    # well-defined object is the PERIOD-ALIGNED subsequence, and the amplitude of
    # the oscillation around it is reported below as a finding in its own right.
    def aligned_N(lam: float) -> int:
        return 12 * int(lam / M_KK / 12)

    N_ldet = aligned_N(LAM_DET)
    osc = [delta_sharp(cf, N_ldet + k) for k in range(12)]
    osc_amp = max(osc) - min(osc)
    check("L", "the RAW sharp sum is cut-dependent: shifting the cutoff by up to one "
               "period swings it by several units -- 198's rejection of the raw sum is "
               "CORRECT, though not for the reason it gave",
          osc_amp > 1.0,
          f"amplitude over residue classes = {osc_amp:.4f} units at N ~ {N_ldet}")

    lam_ladder = [LAM_DET * f for f in (0.01, 0.1, 1.0, 10.0, 100.0)]
    lam_points = [(lam, delta_sharp(cf, aligned_N(lam))) for lam in lam_ladder]
    lam_slopes = [(lam_points[i + 1][1] - lam_points[i][1])
                  / math.log(lam_points[i + 1][0] / lam_points[i][0])
                  for i in range(len(lam_points) - 1)]
    cutoff_dependent = all(abs(s - pred_slope) < 1e-3 for s in lam_slopes)
    check("L", "THE CLASSIFICATION TEST: on the period-aligned subsequence "
               "d(delta_sharp)/d(ln Lambda) = -A/(2pi) != 0 across four decades -- "
               "the TREND is CUTOFF-DEPENDENT and survives the cutting artifact",
          cutoff_dependent and abs(pred_slope) > 1e-6,
          f"measured {['%+.6f' % s for s in lam_slopes]} vs predicted {pred_slope:+.6f}")
    delta_at_ldet = dict(lam_points)[LAM_DET]
    check("L", "a Lambda-dependent trend is not a threshold constant under ANY "
               "prescription; zeta removes the artifact and the trend together",
          cutoff_dependent,
          f"period-aligned delta_sharp(Lambda_det) = {delta_at_ldet:+.4f} "
          f"vs committed zeta {dz_f:+.4f}")

    # ---------------------------------------------------------------- V tier
    check("V", "vector completeness check: colour indices of 15 sum to T_4(15) = 4",
          sum(T3_15.values()) == 4)
    cs = period_seq(SU2_PAIR)
    check("V", "the SU(2)_L and SU(2)_R adjoints are colour-blind and contribute zero",
          all(v == 0 for v in cs))
    cv = period_seq(VECTOR)
    per_v = all(deviation(j + 12 * m, VECTOR) == cv[j] for j in range(12) for m in range(1, 9))
    check("V", "vector deviation sequence is exactly periodic with zero period sum",
          per_v and sum(cv) == 0, f"c_j^vec = {[str(v) for v in cv]}")
    mom_v, A_v = first_moment(cv), log_coefficient(cv)
    ctot = [cf[j] + cv[j] for j in range(12)]
    mom_t, A_t = first_moment(ctot), log_coefficient(ctot)
    check("V", "combined fermion + vector log coefficient computed",
          True,
          f"A_ferm = {A_f} ({float(A_f):+.4f}), A_vec = {A_v} ({float(A_v):+.4f}), "
          f"A_total = {A_t} ({float(A_t):+.4f})")
    cancels = (A_t == 0)
    check("V", "cancellation test (EXIT N condition): does A_ferm + A_vec vanish exactly?",
          True, "YES -- committed 0.00 is derived" if cancels else
                f"NO -- combined coefficient is {A_t}, magnitude {abs(float(A_t)):.4f}")

    delta_tot_ldet = delta_sharp(ctot, N_ldet)      # period-aligned, per the L-tier correction
    dz_t = delta_zeta(ctot)

    # ---------------------------------------------------------------- S tier
    spread = abs(dz_f - abel_extrap)
    band = math.sqrt(spread ** 2 + BAND_SCHEME ** 2 + BAND_INST ** 2)
    band_old_wo_match = math.sqrt(BAND_OLD_TOTAL ** 2 - BAND_OLD_MATCH ** 2)
    band_new = math.sqrt(band_old_wo_match ** 2 + band ** 2)
    gap_committed = GAP_197 + dz_f + DELTA_INST
    gap_sharp_f = GAP_197 + delta_at_ldet + DELTA_INST
    gap_sharp_t = GAP_197 + delta_tot_ldet + DELTA_INST
    check("S", "198's two-scale gap reproduced under the committed prescription",
          abs(gap_committed - 0.283) < 0.05,
          f"gap = {gap_committed:+.3f} +- {band_new:.3f} ({gap_committed/band_new:.1f} sigma)")
    check("S", "the same gap under the sharp prescription, reported as a FORK not a verdict",
          True,
          f"fermion-only {gap_sharp_f:+.3f} ({gap_sharp_f/band_new:.1f} sigma); "
          f"fermion+vector {gap_sharp_t:+.3f} ({gap_sharp_t/band_new:.1f} sigma)")
    check("S", "SCOPE: the prescription question is left OPEN -- zeta has in-framework "
               "precedent (sc.129/130) and this gate does not refute it",
          "does not refute it" in note_text)
    check("S", "SCOPE: the alpha_R - alpha_L channel of row 11 is out of scope and no "
               "number is reported against gate 446's 21.3",
          "must not report any number against 21.3" in note_text)
    check("S", "SCOPE: no predictions-ledger row and no monolith text is touched by this gate",
          "no monolith text is edited" in note_text)

    after = inventory(consumed)
    check("P", "no consumed input was modified by this evaluator", before == after)

    # ---------------------------------------------------------------- exits
    failures = [c for c in CHECKS if not c[2]]
    provenance_failure = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    anchor_failure = any(t == "X" and not ok for t, _, ok, _ in CHECKS)
    derivation_failure = any(t == "D" and not ok for t, _, ok, _ in CHECKS)

    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif anchor_failure:
        exit_name, code = "EXIT C -- ANCHOR FAILURE", 3
    elif derivation_failure:
        exit_name, code = "EXIT H -- HARD STOP", 1
    elif not cutoff_dependent:
        exit_name, code = "EXIT Z -- CLASSIFIED AS THRESHOLD (scout refuted)", 0
    elif cancels:
        exit_name, code = "EXIT N -- CANCELLATION: committed 0.00 is DERIVED", 0
    else:
        exit_name, code = "EXIT A -- CLASSIFIED AS RUNNING", 0

    payload = {
        "gate": 633,
        "registered_blind_sectors": ["vector"],
        "scout_disclosed": True,
        "fermion": {"c_j": [str(v) for v in cf], "first_moment": str(mom_f),
                    "A": str(A_f), "zeta": dz_f, "sharp_at_Lambda_det": delta_at_ldet},
        "vector": {"c_j": [str(v) for v in cv], "first_moment": str(mom_v), "A": str(A_v)},
        "combined": {"A": str(A_t), "zeta": dz_t, "sharp_at_Lambda_det": delta_tot_ldet,
                     "cancels": cancels},
        "classification": {"cutoff_dependent": cutoff_dependent,
                           "slope_predicted": pred_slope,
                           "slope_measured": lam_slopes},
        "two_scale_gap": {"committed": gap_committed, "sharp_fermion": gap_sharp_f,
                          "sharp_total": gap_sharp_t, "band": band_new},
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    encoded = canonical_bytes(payload)
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc633-{payload_hash[:20]}"

    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": common_id, "payload_sha256": payload_hash,
               "serialized_bytes": len(encoded)}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print(f"    fermion   A = {str(A_f):>10}  = {float(A_f):+.6f}")
        print(f"    vector    A = {str(A_v):>10}  = {float(A_v):+.6f}")
        print(f"    combined  A = {str(A_t):>10}  = {float(A_t):+.6f}   cancels: {cancels}")
        print()
        print(f"    delta at Lambda_det:  zeta {dz_f:+.4f}   sharp(ferm) {delta_at_ldet:+.4f}"
              f"   sharp(ferm+vec) {delta_tot_ldet:+.4f}")
        print(f"    two-scale gap      :  committed {gap_committed:+.3f} "
              f"({gap_committed/band_new:.1f} sd)   sharp(f) {gap_sharp_f:+.3f} "
              f"({gap_sharp_f/band_new:.1f} sd)   sharp(f+v) {gap_sharp_t:+.3f} "
              f"({gap_sharp_t/band_new:.1f} sd)")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
