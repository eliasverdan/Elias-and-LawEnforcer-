"""Exact finite identities only; this checker does not prove PDE existence."""
from datetime import datetime, timezone
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent
PREFIX = "FOUNDATION_EVOLUTION_BOSON_2026-09-07"
CHECKS = []


def check(name, condition):
    CHECKS.append({"name": name, "passed": bool(condition)})
    if not condition:
        raise AssertionError(name)


def add(a, b):
    out = dict(a)
    for key, value in b.items():
        out[key] = out.get(key, F(0)) + value
    return {key: value for key, value in out.items() if value}


def scale(a, value):
    return {key: value * coefficient for key, coefficient in a.items()
            if value * coefficient}


def wedge(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            if set(ka) & set(kb):
                continue
            seq = ka + kb
            inversions = sum(seq[i] > seq[j]
                             for i in range(len(seq))
                             for j in range(i + 1, len(seq)))
            key = tuple(sorted(seq))
            out[key] = out.get(key, F(0)) + (-1)**inversions * va * vb
    return {key: value for key, value in out.items() if value}


def contract(a, index):
    out = {}
    for key, value in a.items():
        if index in key:
            place = key.index(index)
            out[key[:place] + key[place + 1:]] = (-1)**place * value
    return out


dt = {(0,): F(1)}
beta = {(i,): F(i + 1, 3) for i in range(1, 5)}
f = {(i, j): F(2*i - j, 5) for i, j in combinations(range(1, 5), 2)}
h = {(i, j): F(i + 2*j, 7) for i, j in combinations(range(1, 5), 2)}
e = {(i,): F(3*i - 2, 11) for i in range(1, 5)}
eb = {(i,): F(2 - i, 13) for i in range(1, 5)}
B = add(scale(dt, F(3, 7)), beta)
FA = add(wedge(dt, e), f)
FB = add(wedge(dt, eb), h)
split = wedge(dt, add(scale(wedge(f, f), F(3, 7)),
                      scale(wedge(beta, wedge(e, f)), -2)))
check("five_form_time_split", wedge(B, wedge(FA, FA)) == split)

for index in range(5):
    exchange = add(wedge(contract(FA, index), scale(wedge(FB, FA), 2)),
                   wedge(contract(FB, index), wedge(FA, FA)))
    check(f"metric_free_current_identity_component_{index}", not exchange)


def lagrangian(velocities):
    e_test = {(i + 1,): velocities[i] for i in range(4)}
    f_test = add(wedge(dt, e_test), f)
    return wedge(B, wedge(f_test, f_test)).get((0, 1, 2, 3, 4), F(0))


velocities = [F(i, 3) for i in range(4)]
for i in range(4):
    for j in range(4):
        vi, vj, vij = velocities.copy(), velocities.copy(), velocities.copy()
        vi[i] += 1
        vj[j] += 1
        vij[i] += 1
        vij[j] += 1
        second_difference = (lagrangian(vij) - lagrangian(vi)
                             - lagrangian(vj) + lagrangian(velocities))
        check(f"zero_velocity_hessian_{i}_{j}", second_difference == 0)

A = [[F(3), F(1), F(0)], [F(1), F(4), F(1)], [F(0), F(1), F(5)]]
z = [F(1, 3), F(-2, 5), F(3, 7)]
q = [F(2, 3), F(1, 7), F(-4, 5)]
beta_test, k = F(5, 4), F(7, 3)


def bilinear(u, v):
    return sum(u[i] * A[i][j] * v[j] for i in range(3) for j in range(3))


mixed = -bilinear(z, q)
c = k + bilinear(z, z)
shifted = [q[i] - beta_test*z[i] for i in range(3)]
check("radion_amplitude_schur_completion",
      bilinear(q, q) + 2*beta_test*mixed + c*beta_test**2
      == bilinear(shifted, shifted) + k*beta_test**2)

result = {
    "scope": "Independent exact finite checks; not a PDE existence certificate",
    "status": "PASS",
    "exact_checks": len(CHECKS),
    "generated_utc": datetime.now(timezone.utc).isoformat(),
    "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
    "note_sha256": sha256((BASE / (PREFIX + ".md")).read_bytes()).hexdigest(),
    "checks": CHECKS,
}
output = BASE / (PREFIX + "_CHECKS.json")
output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
print(json.dumps({"status": result["status"], "exact_checks": len(CHECKS),
                  "output": str(output)}))
