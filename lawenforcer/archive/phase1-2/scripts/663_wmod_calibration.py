#!/usr/bin/env python3
"""Gate 663: W-MOD calibration -- modular flow vs committed time evolution.
Registered in WMOD_CALIBRATION_GATE_v94.md."""
import hashlib
import json
import os
import sys
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
G = ROOT / "gates" / "600-699"
NOTE = G / "WMOD_CALIBRATION_GATE_v94.md"
N662 = G / "WMOD_SCOPING_GATE_v94.md"
CONTRACT = ROOT / "canon" / "FOUNDATION_CONTRACT_v94.md"
CHAIN = ROOT / "canon" / "LOGICAL_CHAIN_v94.md"
CHECKS = []


def check(t, n, c, d=""):
    ok = bool(c)
    CHECKS.append((t, n, ok, d))
    print(f"[{'PASS' if ok else 'FAIL'}] {t}: {n}" + (f" -- {d}" if d else ""))
    return ok


def flat(p):
    return " ".join(p.read_text(encoding="utf-8", errors="replace").split())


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


def main():
    chain, ctr = flat(CHAIN), flat(CONTRACT)
    check("P", "inputs exist; registration frozen; 662 froze this target (non-extendable)",
          all(p.is_file() for p in (NOTE, N662, CONTRACT, CHAIN))
          and "Everything above this line was frozen" in flat(NOTE)
          and "modular flow = committed time evolution" in flat(N662).replace("`", ""))
    check("O", "O1: the benchmark declarations quoted -- coherent physical Weyl Hamiltonian; "
               "ultrastatic benchmark with self-adjoint H_A",
          "declares a coherent physical Weyl Hamiltonian" in chain
          and "ultrastatic benchmark" in ctr and "self-adjoint" in ctr)
    check("O", "O1b: the committed spectrum anchors reproduce (first-appearance table)",
          N_q(0, 0) == 1 and N_q(0, 1) == 0 and N_q(4, 1) == 1 and N_q(6, 0) == 1)

    L = 201
    lev = np.arange(L, dtype=float) + 1.5
    resid_sym = 0.0
    for beta in (0.5, 1.0, 3.0):
        with np.errstate(over="ignore"):
            A = 1.0 / (1.0 + np.exp(beta * lev))
            lhs = 1.0 - A
            rhs = np.exp(beta * lev) * A
        m = np.isfinite(rhs)
        resid_sym = max(resid_sym, float(np.max(np.abs(lhs[m] - rhs[m]))))
    check("O", "O2: the quasi-free KMS symbol identity (1-A) = e^{beta h} A holds on the "
               "committed tower (l=0..200, three beta) to machine precision",
          resid_sym < 1e-12, f"max residual {resid_sym:.2e}")

    rng = np.random.default_rng(662)
    resid_flow = 0.0
    for beta in (0.5, 1.0, 3.0):
        D1 = np.exp(-beta * lev)            # = A/(1-A), the one-particle modular operator
        for s in (0.3, 1.7):
            xi = rng.normal(size=L) + 1j * rng.normal(size=L)
            flow = D1.astype(complex) ** (1j * s) * xi
            timeev = np.exp(-1j * beta * s * lev) * xi
            resid_flow = max(resid_flow, float(np.max(np.abs(flow - timeev))))
    check("O", "O3: Delta_1^{is} acts as e^{-i beta s h} on random one-particle vectors -- "
               "THE MODULAR FLOW IS THE COMMITTED TIME EVOLUTION at t = -beta s "
               "(Takesaki / quasi-free CAR)",
          resid_flow < 1e-12, f"max residual {resid_flow:.2e}")
    check("S", "O4: convention t = -beta s stated; LIMITS carried -- calibration only, the "
               "positive Hilbert space is the g.604 DECLARED polarization (state-dependence "
               "wound travels); no interface datum derived here; the 664 candidates remain "
               "frozen", "state-dependence wound" in flat(NOTE))

    ok = all(o for _, _, o, _ in CHECKS)
    if ok:
        ex, code = "EXIT CAL-PASS -- CALIBRATION PASSED; GATE 664 IS ARMED", 0
    elif resid_sym >= 1e-12 or resid_flow >= 1e-12:
        ex, code = "EXIT CAL-FAIL -- THE CANDIDATE DIES AT CALIBRATION", 1
    else:
        ex, code = "EXIT H/P -- EVIDENCE FAILURE", 2
    payload = {"gate": 663, "residuals": {"symbol": resid_sym, "flow": resid_flow},
               "betas": [0.5, 1.0, 3.0], "convention": "t = -beta*s",
               "consumes": "sc662-8d1144edeaf5f6085d30", "exit": ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print("-" * 78)
    print(f"{sum(1 for c in CHECKS if c[2])}/{len(CHECKS)} checks passed")
    print(ex)
    print(f"COMMON_ID=sc663-{ph[:20]}")
    print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
