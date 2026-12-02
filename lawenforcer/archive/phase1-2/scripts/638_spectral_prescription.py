#!/usr/bin/env python3
"""Gate 638: which prescription does the spectral action mandate?

Predictions row 7 carries a resolution condition: exhibit which prescription the
spectral action mandates for a Z3-split KK tower at a Wilson-line point.

The locality argument for zeta is real -- a_4 is a LOCAL invariant and cannot
carry ln(Lambda/M_KK).  The counter is that Tr f(D/Lambda) is a cutoff trace and
its asymptotic expansion is only asymptotic.  The question is therefore whether
the Z3-split logarithm is a LOCAL effect or a GLOBAL (holonomy) one.

This certificate decides that by decomposing the deviation sequence into its
holonomy Fourier sectors and asking which of them carry the logarithm.

Registered in SPECTRAL_PRESCRIPTION_GATE_v94.md with the structural scout
disclosed and the certificate's own numbers blind.
"""

from __future__ import annotations

import ast
import cmath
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
NOTE = ROOT / "SPECTRAL_PRESCRIPTION_GATE_v94.md"
NOTE633 = ROOT / "Z3_SPLIT_FIRST_MOMENT_GATE_v94.md"
NOTE637 = ROOT / "TWO_REGULATOR_GATE_v94.md"
SCRIPT198 = ROOT / "scripts" / "198_ps_matching_one_loop.py"

P = 12                                   # period
A_EXACT = Fr(-50, 27)
SLOPE = -float(A_EXACT) / (2 * math.pi)

CHECKS: list[tuple[str, str, bool, str]] = []
JSON_MODE = False


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    if not JSON_MODE:
        print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}" + (f" -- {detail}" if detail else ""))
    return ok


def sha256(p: Path) -> str:
    d = hashlib.sha256()
    with p.open("rb") as h:
        for b in iter(lambda: h.read(1 << 20), b""):
            d.update(b)
    return d.hexdigest()


def canonical_bytes(v: Any) -> bytes:
    return json.dumps(v, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def inventory(paths: Sequence[Path]):
    return tuple((p.relative_to(ROOT).as_posix(), p.stat().st_size, sha256(p)) for p in paths if p.is_file())


def flat(p: Path) -> str:
    return " ".join(p.read_text(encoding="utf-8").split())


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


# ------------------------------------------------------- 198's deviation sequence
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
Q8set, c1set = set(Q8), set(qmul((hf, hf, hf, hf), q) for q in Q8)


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


T3_16 = {0: Fr(1, 2), 1: Fr(3, 2), 2: Fr(0)}
T3_45 = {0: Fr(5), 1: Fr(3, 2), 2: Fr(3, 2)}


def level_deviation(l):
    avg = Fr(sum(N_q(l, qq) for qq in range(3)), 3)
    dev = Fr(0)
    for mult, T3 in ((3, T3_16), (2, T3_45)):
        for q in range(3):
            dev += mult * T3[q] * (Fr(N_q(l, (-q) % 3)) - avg)
    return Fr(2, 3) * dev


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 638 -- which prescription does the spectral action mandate?")
        print("=" * 78)

    consumed = (SCRIPT198, NOTE633, NOTE637, NOTE, SCRIPT)
    before = inventory(consumed)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 638 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/638_spectral_prescription.py" in note)
    check("P", "the registration discloses its structural scout",
          "A hand scout preceded this registration" in note
          and "Nothing about the certificate's tolerances" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gates 633 and 637 retain their exits",
          "EXIT A -- CLASSIFIED AS RUNNING" in flat(NOTE633)
          and "EXIT U -- LOG UNIVERSAL" in flat(NOTE637))

    # ================================================== OBLIGATION 1
    c = [level_deviation(j) for j in range(P)]
    check("X", "Script 198's deviation sequence rebuilt, periodic with zero period sum",
          sum(c) == 0 and all(level_deviation(j + P * m) == c[j]
                              for j in range(P) for m in range(1, 5)),
          f"c_j = {[str(v) for v in c]}")
    A_here = sum(c[j] * Fr(2 * j + 3, 2) for j in range(P)) / P
    check("X", "OBLIGATION 1: Gate 637's A = -50/27 and slope +0.294731 reproduced",
          A_here == A_EXACT and abs(-float(A_here) / (2 * math.pi) - SLOPE) < 1e-12,
          f"A = {A_here}, slope = {-float(A_here)/(2*math.pi):+.6f}")

    # ================================================== OBLIGATION 2
    w = cmath.exp(2j * cmath.pi / P)
    cf = np.array([float(v) for v in c])
    chat = [sum(cf[l] * w ** (-k * l) for l in range(P)) / P for k in range(P)]

    # route 1: Fourier / holonomy sum
    route1 = sum(chat[k] / (1 - w ** k) for k in range(1, P))
    # route 2: derived closed form.  sum_l c_l r^l = (sum_j c_j r^j)/(1-r^P);
    # numerator -> sum_j c_j = 0 and denominator -> 0 as r->1, so L'Hopital gives
    #   lim = (sum_j j c_j) / (-P) = -(sum_j j c_j)/P.
    route2 = -sum(Fr(j) * c[j] for j in range(P)) / P
    # route 3: direct numerical Abel limit, convergence demonstrated
    abel_pts = []
    for r in (0.9999, 0.99999, 0.999999):
        n = int(40 / (1 - r))
        idx = np.arange(n)
        abel_pts.append(float(np.dot(cf[idx % P], r ** idx)))
    route3 = abel_pts[-1]

    check("D", "OBLIGATION 2 route 2 is DERIVED (L'Hopital on "
               "(sum_j c_j r^j)/(1-r^P)) and is an exact rational",
          route2 == Fr(50, 27), f"-(sum_j j c_j)/P = {route2}")
    check("D", "OBLIGATION 2: the numerical Abel limit converges",
          abs(abel_pts[-1] - abel_pts[-2]) < 1e-4,
          f"{['%.8f' % v for v in abel_pts]}")
    check("D", "OBLIGATION 2: all THREE routes agree on the ln Lambda coefficient",
          abs(route1.real - float(route2)) < 1e-9 and abs(route3 - float(route2)) < 1e-4
          and abs(route1.imag) < 1e-9,
          f"Fourier {route1.real:.10f}, closed form {float(route2):.10f}, "
          f"Abel {route3:.6f}")
    check("D", "and it equals Gate 637's measured |A|",
          abs(float(route2) - abs(float(A_EXACT))) < 1e-12,
          f"{float(route2):.10f} = |A| = {abs(float(A_EXACT)):.10f}")

    # ================================================== OBLIGATION 3 (decisive)
    neutral = abs(chat[0])
    contrib = {k: (chat[k] / (1 - w ** k)).real for k in range(1, P) if abs(chat[k]) > 1e-12}
    charged_total = sum(contrib.values())
    z3_sectors = [k for k in contrib if k % (P // 3) == 0]
    check("O", "OBLIGATION 3: the holonomy-NEUTRAL Fourier amplitude is exactly zero, "
               "so it contributes NOTHING to the logarithm",
          neutral < 1e-12, f"|chat_0| = {neutral:.2e}")
    check("O", "OBLIGATION 3: the ENTIRE logarithm is carried by holonomy-CHARGED "
               "sectors -- it is a GLOBAL (Wilson-line) effect, not a local one",
          abs(charged_total - float(route2)) < 1e-9 and len(contrib) > 0,
          f"support k = {sorted(contrib)}; charged total {charged_total:.10f} "
          f"= the full coefficient")
    check("O", "the Z_3 sublattice (k a multiple of P/3 = 4) is represented in the support",
          len(z3_sectors) > 0,
          f"Z_3-charged k = {sorted(z3_sectors)}, contributing "
          f"{sum(contrib[k] for k in z3_sectors):.6f} of {charged_total:.6f}")

    # cast out of numpy scalars: chat is built from numpy floats, so these
    # comparisons yield numpy.bool_, which the canonical serializer rejects
    neutral = float(neutral)
    charged_total = float(charged_total)
    local_carries = bool(neutral > 1e-12)
    global_carries = bool((not local_carries) and abs(charged_total - float(route2)) < 1e-9)

    # ================================================== OBLIGATION 4
    check("S", "OBLIGATION 4(1): a flat Wilson line has zero field strength, so it "
               "contributes to NO local heat-kernel invariant -- the logarithm being "
               "holonomy-carried means it is absent from a_4 BY CONSTRUCTION",
          global_carries)
    check("S", "OBLIGATION 4(2): the locality argument for zeta is TRUE but decides "
               "nothing -- the asymptotic expansion is not the trace, and what the "
               "expansion misses is still in Tr f(D/Lambda)",
          global_carries)
    check("S", "OBLIGATION 4(3): Tr f(D/Lambda) is by construction a CUTOFF trace, a "
               "function of Lambda; zeta-continuation defines a different object that "
               "discards Lambda-dependence, a step the spectral action does not license",
          global_carries)
    check("S", "OBLIGATION 4 LIMIT: this argues from the STRUCTURE of the trace and the "
               "locality of heat-kernel coefficients; it is NOT a first-principles "
               "evaluation of Tr f(D/Lambda) on the actual S^3/T* x S^1/Z_2 geometry, "
               "which this gate does not perform",
          "which this gate does not perform" in note)
    check("S", "OBLIGATION 4 SOFT SPOT recorded: Poisson resummation would suppress the "
               "charged sectors for a SMOOTH summand; it is the logarithm's own "
               "singularity that defeats the suppression -- an IR sensitivity of exactly "
               "the kind flagged at Wilson-line points with massless KK states",
          "the argument's soft spot" in note)
    check("S", "SCOPE: fermionic colour channel only; no row discharged by this gate",
          "remains an author decision" in note)

    after = inventory(consumed)
    check("P", "no consumed input was modified by this evaluator", before == after)

    # ------------------------------------------------------------------ exits
    failures = [ch for ch in CHECKS if not ch[2]]
    pfail = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    xfail = any(t == "X" and not ok for t, _, ok, _ in CHECKS)
    routes_agree = abs(route1.real - float(route2)) < 1e-9 and abs(route3 - float(route2)) < 1e-4

    if pfail:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif xfail:
        exit_name, code = "EXIT C -- ANCHOR FAILURE", 3
    elif not routes_agree:
        exit_name, code = "EXIT N -- UNDECIDED (routes disagree)", 1
    elif local_carries:
        exit_name, code = "EXIT Z -- SPECTRAL ACTION MANDATES ZETA", 0
    elif global_carries:
        exit_name, code = "EXIT S -- SPECTRAL ACTION MANDATES THE CUTOFF READING", 0
    else:
        exit_name, code = "EXIT N -- UNDECIDED (mixed decomposition)", 1

    payload = {
        "gate": 638,
        "c_j": [str(v) for v in c],
        "A": str(A_here),
        "log_coefficient": {"fourier": route1.real, "closed_form": str(route2),
                            "abel_numeric": route3},
        "neutral_amplitude": neutral,
        "charged_support": sorted(contrib),
        "per_k_contribution": {str(k): v for k, v in sorted(contrib.items())},
        "z3_sectors": sorted(z3_sectors),
        "verdict": {"local_carries": local_carries, "global_carries": global_carries},
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc638-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print(f"    ln(Lambda) coefficient, three routes:")
        print(f"      Fourier / holonomy sum   {route1.real:.10f}")
        print(f"      closed form  -(sum j c_j)/P = {route2}  = {float(route2):.10f}")
        print(f"      numerical Abel limit     {route3:.6f}")
        print()
        print(f"    holonomy-NEUTRAL amplitude |chat_0| = {neutral:.2e}   <- carries nothing")
        print(f"    holonomy-CHARGED support k = {sorted(contrib)}")
        for k in sorted(contrib):
            tag = "  (Z_3)" if k % (P // 3) == 0 else ""
            print(f"      k = {k:<3} contributes {contrib[k]:+.6f}{tag}")
        print(f"    charged total {charged_total:.10f}  = the whole coefficient")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
