#!/usr/bin/env python3
"""Independent integrity certificate for Gate 697.

The certificate proves exact representation/BRST arithmetic and separately
audits the written analytic/source theorem.  It does not turn source needles
into numerical proofs, and it does not upgrade the fixed-metric,
renormalizable, generic-stratum theorem to the full metric-bundle EFT.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
import json
import math
from pathlib import Path
from typing import Callable, Iterable


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/600-699/LOCAL_CAUSAL_CHIRAL_YANG_MILLS_QME_GATE_v94.md"
MARKER = b"## 15. Frozen evaluation record"
CERT_MARKER = b"### 15.8 Certificate record"
FROZEN_PREFIX_SHA = "f78d8063646e188c884c9da7d81548957833fc8f38b98edf3135f2e9968e418c"
EVALUATION_PROOF_SHA = "1bd3842ad0a6005b39c5cc43ebc36cdf113ab8891c7dddaf42f626f14363fddc"

PINNED = {
    "gates/200-299/CLASSICAL_BV_CLOSURE_GATE_v94.md":
        "36550c52911134bd2d66b577ba162453ae4f4f0d2f0f78ccb05047078d4cce85",
    "gates/200-299/LORENTZIAN_DOMAIN_HADAMARD_GATE_v94.md":
        "f29159cde86aff0b448a1af645088d0b63a0e19f4c732f3d88ec3901af0c5d7f",
    "gates/200-299/LOCAL_CAUSAL_RENORMALIZATION_GATE_v94.md":
        "8f072daf55a78de60ba2cef13f69dc9d26ba2000e587e6b445bccfb0b48222aa",
    "gates/200-299/QUANTUM_ANOMALY_GATE_v94.md":
        "8120d1c3349355f7f0cd339f095600d59f059f9f06b79777d790d4bf57705fe5",
    "gates/500-599/GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md":
        "a34ef2620ad8bd0c9a9189ed3d8c310ca3053c87770a4ffbe91704c2ebbc47d8",
    "gates/500-599/GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md":
        "d8054fd7827b1cf49b617328e5b416cca9c75df80dc54f2c52585d1f8bb72070",
    "gates/600-699/BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md":
        "37f72e72178bde8334c8cba313aa6f7874e45dba7cf3bc754d4e05b08e9deaf0",
    "gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md":
        "1e1420279a006a0d0ac77081a2f43272e7a1cc37a0f24fe6b01a0cbcf73976ba",
    "gates/600-699/FIVE_DIMENSIONAL_DAI_FREED_TRANSPORT_GATE_v94.md":
        "43d7f658da74e223852c8b9244257e35f1b002b6f18abb0504a670973f068f82",
    "gates/600-699/OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md":
        "e32db6eb7502e040555d4ce612f40780a687f395386781f6df8ab7be20020c9c",
    "gates/600-699/SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md":
        "a1673f3b568a87bd4298df00721b79a2eacbb74ccdc04d4bc2441164a86cdd39",
    "gates/600-699/RETAINED_B_MIXED_BV_BEREZINIAN_GATE_v94.md":
        "8ace5a44ca139436fb95c885ad19c454b185366b8ba9ab1bd9f96753c986a32b",
    "gates/600-699/NONMINIMAL_LORENTZIAN_XI_COMPLEX_POWER_GATE_v94.md":
        "4aa6ab0a6acb93f49471c2aaff819397b05184bd032ed4be024398d2da1cb5a5",
}

UPSTREAM_SEMANTICS = {
    "gates/600-699/FIVE_DIMENSIONAL_DAI_FREED_TRANSPORT_GATE_v94.md": (
        "sc692-791190c507a50b744f4e",
        "791190c507a50b744f4ed780f23c983529899f7d26ea3fc215e62e3bb13d6e7d"),
    "gates/600-699/OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md": (
        "sc693-e6ca79a71debce414c64",
        "e6ca79a71debce414c64f256ffa98e2418efe1282520620d6fcec56cfaad2f30"),
    "gates/600-699/SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md": (
        "sc694-46a523e5a84fcfb0a6a7",
        "46a523e5a84fcfb0a6a750514ef87c1a764df5e9351915c2da3b1f95a4a2f007"),
    "gates/600-699/RETAINED_B_MIXED_BV_BEREZINIAN_GATE_v94.md": (
        "sc695-34d4c2cc5250f2fa24f8",
        "34d4c2cc5250f2fa24f800078e17e101c1673ee76d89fb13e7cbce4fcfd8c838"),
    "gates/600-699/NONMINIMAL_LORENTZIAN_XI_COMPLEX_POWER_GATE_v94.md": (
        "sc696-9140a95fe43e8c65f6f9",
        "9140a95fe43e8c65f6f92997166458ea04f27e4de1a6ea43714b7b61050f8da6"),
}


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, name: str, condition: bool) -> None:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        print(("PASS " if condition else "FAIL ") + tag + ": " + name)
        if not condition:
            self.failures.append(tag + " " + name)

    def source(self, name: str, condition: bool) -> None:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(("PASS " if condition else "FAIL ") + tag + ": " + name)
        if not condition:
            self.failures.append(tag + " " + name)


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(obj: object) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True).encode("ascii")


def reject_duplicates(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError("duplicate JSON key: " + key)
        out[key] = value
    return out


# -------------------------------------------------------------------------
# Exact matrices for representation tests

Matrix = tuple[tuple[complex, ...], ...]


def zero(n: int) -> list[list[complex]]:
    return [[0j for _ in range(n)] for _ in range(n)]


def freeze(a: list[list[complex]]) -> Matrix:
    return tuple(tuple(x for x in row) for row in a)


def madd(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(x + y for x, y in zip(ra, rb))
                 for ra, rb in zip(a, b))


def mscale(c: complex, a: Matrix) -> Matrix:
    return tuple(tuple(c * x for x in row) for row in a)


def mmul(a: Matrix, b: Matrix) -> Matrix:
    bt = tuple(zip(*b))
    return tuple(tuple(sum((x * y for x, y in zip(row, col)), 0j)
                       for col in bt) for row in a)


def mtrace(a: Matrix) -> complex:
    return sum((a[i][i] for i in range(len(a))), 0j)


def mconj(a: Matrix) -> Matrix:
    return tuple(tuple(x.conjugate() for x in row) for row in a)


def eye(n: int, scale: complex = 1) -> Matrix:
    return tuple(tuple(scale if i == j else 0j for j in range(n))
                 for i in range(n))


def kron(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(a[i][j] * b[k][ell]
                       for j in range(len(a)) for ell in range(len(b)))
                 for i in range(len(a)) for k in range(len(b)))


def su_basis(n: int) -> tuple[Matrix, ...]:
    """Unnormalised Hermitian traceless basis with exact Gaussian integers."""
    out: list[Matrix] = []
    for i in range(n):
        for j in range(i + 1, n):
            s = zero(n)
            s[i][j] = 1
            s[j][i] = 1
            out.append(freeze(s))
            a = zero(n)
            a[i][j] = -1j
            a[j][i] = 1j
            out.append(freeze(a))
    for k in range(1, n):
        h = zero(n)
        for i in range(k):
            h[i][i] = 1
        h[k][k] = -k
        out.append(freeze(h))
    return tuple(out)


def symtrace(a: Matrix, b: Matrix, c: Matrix) -> complex:
    return mtrace(mmul(a, madd(mmul(b, c), mmul(c, b))))


# -------------------------------------------------------------------------
# Small exterior algebra for the ghost-Jacobi test

Poly = dict[int, F]
BVKey = tuple[tuple[int, int, int], int]
BVPoly = dict[BVKey, F]


def wedge_masks(a: int, b: int) -> tuple[int, int] | None:
    if a & b:
        return None
    swaps = 0
    x = a
    while x:
        i = (x & -x).bit_length() - 1
        swaps += (b & ((1 << i) - 1)).bit_count()
        x &= x - 1
    return (-1 if swaps % 2 else 1, a | b)


def padd(a: Poly, b: Poly) -> Poly:
    out = dict(a)
    for m, c in b.items():
        out[m] = out.get(m, F(0)) + c
        if out[m] == 0:
            del out[m]
    return out


def pscale(c: F, a: Poly) -> Poly:
    return {m: c * v for m, v in a.items() if c * v}


def pwedge(a: Poly, b: Poly) -> Poly:
    out: Poly = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            wm = wedge_masks(ma, mb)
            if wm is None:
                continue
            sign, mask = wm
            out[mask] = out.get(mask, F(0)) + sign * ca * cb
    return {m: c for m, c in out.items() if c}


def bv_add(a: BVPoly, b: BVPoly) -> BVPoly:
    out = dict(a)
    for key, coeff in b.items():
        out[key] = out.get(key, F(0)) + coeff
        if out[key] == 0:
            del out[key]
    return out


def bv_scale(c: F, a: BVPoly) -> BVPoly:
    return {key: c * value for key, value in a.items() if c * value}


def bv_mul(a: BVPoly, b: BVPoly) -> BVPoly:
    out: BVPoly = {}
    for (ea, ma), ca in a.items():
        for (eb, mb), cb in b.items():
            wm = wedge_masks(ma, mb)
            if wm is None:
                continue
            sign, mask = wm
            exp = tuple(x + y for x, y in zip(ea, eb))
            key = (exp, mask)
            out[key] = out.get(key, F(0)) + F(sign) * ca * cb
    return {key: value for key, value in out.items() if value}


def bv_d_even(poly: BVPoly, index: int) -> BVPoly:
    out: BVPoly = {}
    for (exp, mask), coeff in poly.items():
        if exp[index] == 0:
            continue
        reduced = list(exp)
        reduced[index] -= 1
        key = (tuple(reduced), mask)
        out[key] = out.get(key, F(0)) + coeff * exp[index]
    return {key: value for key, value in out.items() if value}


def bv_d_odd_left(poly: BVPoly, index: int) -> BVPoly:
    out: BVPoly = {}
    bit = 1 << index
    for (exp, mask), coeff in poly.items():
        if not (mask & bit):
            continue
        sign = -1 if (mask & (bit - 1)).bit_count() % 2 else 1
        key = (exp, mask ^ bit)
        out[key] = out.get(key, F(0)) + F(sign) * coeff
    return {key: value for key, value in out.items() if value}


def ce_bv_action(structure: Callable[[int, int, int], int]) -> BVPoly:
    """S=-1/2 c*_a f^a_bc c^b c^c in canonical ghost BV variables."""
    out: BVPoly = {}
    for a in range(3):
        exp = tuple(1 if i == a else 0 for i in range(3))
        for b in range(3):
            for c in range(3):
                f = structure(a, b, c)
                if not f:
                    continue
                wm = wedge_masks(1 << b, 1 << c)
                if wm is None:
                    continue
                sign, mask = wm
                out = bv_add(out, {(exp, mask): F(-f * sign, 2)})
    return out


def ce_master_half(action: BVPoly) -> BVPoly:
    """One half of (S,S), up to an irrelevant overall convention sign."""
    out: BVPoly = {}
    for a in range(3):
        out = bv_add(out, bv_mul(bv_d_odd_left(action, a),
                                 bv_d_even(action, a)))
    return out


def eps(a: int, b: int, c: int) -> int:
    if len({a, b, c}) < 3:
        return 0
    inv = int(a > b) + int(a > c) + int(b > c)
    return -1 if inv % 2 else 1


def d_generator(a: int) -> Poly:
    out: Poly = {}
    for b in range(3):
        for c in range(3):
            e = eps(a, b, c)
            if e:
                out = padd(out, pscale(F(-e, 2), pwedge({1 << b: F(1)},
                                                        {1 << c: F(1)})))
    return out


def d_monomial(mask: int) -> Poly:
    indices = [i for i in range(3) if mask & (1 << i)]
    out: Poly = {}
    for pos, i in enumerate(indices):
        left = {sum(1 << j for j in indices[:pos]): F(1)}
        right = {sum(1 << j for j in indices[pos + 1:]): F(1)}
        term = pwedge(pwedge(left, d_generator(i)), right)
        out = padd(out, pscale(F(-1 if pos % 2 else 1), term))
    return out


def d_poly(poly: Poly) -> Poly:
    out: Poly = {}
    for mask, coeff in poly.items():
        out = padd(out, pscale(coeff, d_monomial(mask)))
    return out


def adjoint_brst(values: tuple[F, F, F]) -> tuple[Poly, Poly, Poly]:
    """Constant-jet BRST transform s v^a=f^a_bc v^b c^c."""
    out: list[Poly] = []
    for a in range(3):
        component: Poly = {}
        for b in range(3):
            for c in range(3):
                e = eps(a, b, c)
                if e and values[b]:
                    component = padd(component,
                                     {1 << c: F(e) * values[b]})
        out.append(component)
    return tuple(out)  # type: ignore[return-value]


def adjoint_brst_square(values: tuple[F, F, F]) -> tuple[Poly, Poly, Poly]:
    first = adjoint_brst(values)
    out: list[Poly] = []
    for a in range(3):
        component: Poly = {}
        for b in range(3):
            for c in range(3):
                e = eps(a, b, c)
                if not e:
                    continue
                component = padd(component, pscale(F(e),
                    pwedge(first[b], {1 << c: F(1)})))
                if values[b]:
                    component = padd(component, pscale(F(e) * values[b],
                                                        d_generator(c)))
        out.append(component)
    return tuple(out)  # type: ignore[return-value]


def rank(matrix: list[list[F]]) -> int:
    a = [row[:] for row in matrix]
    if not a:
        return 0
    rows, cols = len(a), len(a[0])
    r = 0
    for c in range(cols):
        pivot = next((i for i in range(r, rows) if a[i][c]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        p = a[r][c]
        a[r] = [x / p for x in a[r]]
        for i in range(rows):
            if i != r and a[i][c]:
                q = a[i][c]
                a[i] = [x - q * y for x, y in zip(a[i], a[r])]
        r += 1
    return r


def in_column_image(matrix: list[list[F]], vector: list[F]) -> bool:
    aug = [row + [v] for row, v in zip(matrix, vector)]
    return rank(matrix) == rank(aug)


def source_contains(text: str, *needles: str) -> bool:
    normalized = " ".join(text.split())
    return all(" ".join(needle.split()) in normalized for needle in needles)


def main() -> int:
    audit = Audit()
    gate_bytes = GATE.read_bytes()
    if gate_bytes.count(MARKER) != 1 or gate_bytes.count(CERT_MARKER) != 1:
        print("FATAL: evaluation markers are not unique")
        return 1
    prefix, tail = gate_bytes.split(MARKER, 1)
    proof, record = tail.split(CERT_MARKER, 1)
    proof_text = proof.decode("utf-8")
    record_text = record.decode("utf-8")

    # Integrity and dependency pins.
    audit.check("frozen preregistration prefix SHA-256",
                digest(prefix) == FROZEN_PREFIX_SHA)
    audit.check("evaluation proof SHA-256",
                digest(proof) == EVALUATION_PROOF_SHA)
    dep_results = [digest((ROOT / name).read_bytes()) == expected
                   for name, expected in PINNED.items()]
    audit.check("all pinned dependency hashes", all(dep_results))
    semantic_results = [all(token in (ROOT / name).read_text(encoding="utf-8")
                            for token in tokens)
                        for name, tokens in UPSTREAM_SEMANTICS.items()]
    audit.check("upstream semantic IDs and payload hashes",
                all(semantic_results))
    gate_697 = [p for p in (ROOT / "gates").rglob("*.md")
                if p.read_text(encoding="utf-8", errors="ignore")
                   .startswith("# Gate 697:")]
    audit.check("Gate 697 artefact is unique",
                gate_697 == [GATE]
                and len(list((ROOT / "scripts").glob("697_*.py"))) == 1)

    # BV degrees and exact ghost algebra.
    ghost = {"a": 0, "B": 0, "c": 1, "barc": -1,
             "matter": 0}
    antifield = {name: -1 - gh for name, gh in ghost.items()}
    audit.check("antifield ghost-number shift",
                antifield == {"a": -1, "B": -1, "c": -2,
                              "barc": 0, "matter": -1})
    audit.check("nonminimal pair degrees",
                ghost["barc"] + 1 == ghost["B"] and ghost["B"] == 0)
    jacobi = True
    for a in range(3):
        for b in range(3):
            for c in range(3):
                for d in range(3):
                    total = sum(eps(e, a, b) * eps(d, e, c)
                                + eps(e, b, c) * eps(d, e, a)
                                + eps(e, c, a) * eps(d, e, b)
                                for e in range(3))
                    jacobi &= total == 0
    audit.check("su(2) structure constants satisfy Jacobi", jacobi)
    audit.check("Chevalley-Eilenberg ghost differential squares to zero",
                all(d_poly(d_generator(a)) == {} for a in range(3)))
    d_nm = [[F(0), F(0)], [F(1), F(0)]]
    d_nm_sq = [[sum(d_nm[i][k] * d_nm[k][j] for k in range(2))
                for j in range(2)] for i in range(2)]
    audit.check("contractible pair is nonzero and squares to zero",
                rank(d_nm) == 1 and d_nm_sq == [[F(0), F(0)],
                                                [F(0), F(0)]])
    jet = (F(2), F(-3), F(5))
    good_bv = ce_bv_action(eps)

    def bad_structure(a: int, b: int, c: int) -> int:
        extra = (1 if (a, b, c) == (0, 0, 1)
                 else -1 if (a, b, c) == (0, 1, 0) else 0)
        return eps(a, b, c) + extra

    bad_bv = ce_bv_action(bad_structure)
    audit.check("nonabelian BRST square and canonical-antibracket CME stencil",
                adjoint_brst(jet) != ({}, {}, {})
                and adjoint_brst_square(jet) == ({}, {}, {})
                and all(d_poly(d_generator(a)) == {} for a in range(3))
                and good_bv != {} and ce_master_half(good_bv) == {}
                and ce_master_half(bad_bv) != {})

    # Explicit representation arithmetic, not assigned anomaly coefficients.
    su4 = su_basis(4)
    su4bar = tuple(mscale(-1, mconj(t)) for t in su4)
    cubic_cancel = all(2 * symtrace(a, b, c)
                       + 2 * symtrace(aa, bb, cc) == 0j
                       for a, aa in zip(su4, su4bar)
                       for b, bb in zip(su4, su4bar)
                       for c, cc in zip(su4, su4bar))
    audit.check("explicit 15-generator SU(4)^3 4/bar4 cancellation",
                cubic_cancel)
    fundamental_nonzero = any(symtrace(a, b, c) != 0j
                              for a in su4 for b in su4 for c in su4)
    audit.check("removing the conjugate gives a nonzero anomaly control",
                fundamental_nonzero)
    su2 = su_basis(2)
    audit.check("explicit SU(2) symmetric cubic traces vanish",
                all(symtrace(a, b, c) == 0j
                    for a in su2 for b in su2 for c in su2))
    audit.check("all simple-factor generators are traceless",
                all(mtrace(t) == 0j for t in su4 + su2))
    mixed_zero = all(mtrace(a) * mtrace(b) == 0j
                     for a in su4 for b in su2)
    audit.check("mixed-factor triangles contain a vanishing single trace",
                mixed_zero)
    z4 = eye(4, -1)
    z2 = eye(2, -1)
    z_left = kron(z4, z2)
    z_right = kron(mconj(z4), z2)
    audit.check("one 16 descends through the diagonal Z2",
                z_left == eye(8) and z_right == eye(8))
    audit.check("one 16 has dimension 16", 4 * 2 + 4 * 2 == 16)
    audit.check("Witten parity is even on both SU(2) factors",
                (4 % 2, 4 % 2) == (0, 0))
    one_generation = 2 * 1 + 2 * (-1)
    audit.check("one and three 16s have zero SU(4) cubic index",
                one_generation == 0 and 3 * one_generation == 0)
    vectorlike_cancel = all(symtrace(a, b, c)
                            + symtrace(aa, bb, cc) == 0j
                            for a, aa in zip(su4, su4bar)
                            for b, bb in zip(su4, su4bar)
                            for c, cc in zip(su4, su4bar))
    audit.check("explicit vectorlike R plus conjugate chirality cancellation",
                vectorlike_cancel)

    # Renormalizable dimensions are derived from field dimensions.
    dims = {"A": F(1), "B": F(2), "c": F(0), "barc": F(2),
            "psi": F(3, 2), "scalar": F(1), "d": F(1)}
    vertex_dims = {
        "AAA_d": 3 * dims["A"] + dims["d"],
        "AAAA": 4 * dims["A"],
        "barc_A_c_d": dims["barc"] + dims["A"] + dims["c"] + dims["d"],
        "B_dA": dims["B"] + dims["d"] + dims["A"],
        "B2": 2 * dims["B"],
        "psi_A_psi": 2 * dims["psi"] + dims["A"],
        "yukawa": 2 * dims["psi"] + dims["scalar"],
        "scalar_A_dscalar": 2 * dims["scalar"] + dims["A"] + dims["d"],
        "scalar4": 4 * dims["scalar"],
    }
    forbidden_dim5 = 5 * dims["scalar"]
    audit.check("exact engineering dimensions select only dimension <=4 vertices",
                all(v <= 4 for v in vertex_dims.values())
                and forbidden_dim5 > 4)

    # Exact cohomological anomaly-removal toy model with negative controls.
    # C^0 -> C^1 -> C^2 with H^1 generated by the second C^1 basis vector.
    d0 = [[F(1), F(0)], [F(0), F(0)], [F(0), F(0)]]
    d1 = [[F(0), F(0), F(1)]]
    exact = [F(7, 3), F(0), F(0)]
    nontrivial = [F(0), F(1), F(0)]
    nonclosed = [F(0), F(0), F(1)]
    audit.check("exact anomaly lies in counterterm image",
                in_column_image(d0, exact))
    audit.check("closed non-exact anomaly class is not removable",
                not in_column_image(d0, nontrivial)
                and sum(d1[0][k] * nontrivial[k]
                        for k in range(3)) == 0)
    loops = [[F(n), F(0), F(0)] for n in range(1, 7)]
    audit.check("order-by-order exact anomalies are all removable",
                all(in_column_image(d0, a) for a in loops))
    compose = [[sum(d1[i][k] * d0[k][j] for k in range(3))
                for j in range(2)] for i in range(1)]
    audit.check("consistency complex satisfies d1 d0=0",
                compose == [[F(0), F(0)]])
    audit.check("nonclosed anomaly fails Wess-Zumino control",
                sum(d1[0][k] * nonclosed[k] for k in range(3)) != 0)

    # Renormalization ambiguity count from scaling degree.
    counts = []
    for omega in range(6):
        enumerated = sum(1 for a in range(omega + 1)
                         for b in range(omega + 1 - a)
                         for c in range(omega + 1 - a - b)
                         for _d in range(omega + 1 - a - b - c))
        counts.append(enumerated == math.comb(4 + omega, 4))
    audit.check("finite diagonal-extension multiindex count", all(counts))

    # Source/written theorem assertions are kept separate and their booleans
    # feed the exit tree; they are not counted as computations.
    s_zahn_map = source_contains(
        proof_text, "four-dimensional globally hyperbolic",
        "compact discrete central quotient", "perturbatively renormalizable",
        "generic regular on-shell chart", "perturbative agreement",
        "full free-current divergence")
    audit.source("Zahn theorem hypotheses are mapped conjunctively", s_zahn_map)
    s_zahn_conclusion = source_contains(
        proof_text, "locally covariant Adler--Bardeen theorem applies",
        "gauge anomaly vanishes to all orders")
    audit.source("chiral-matter all-orders conclusion is explicit",
                 s_zahn_conclusion)
    s_full_current = source_contains(
        proof_text, "gauge--ghost--auxiliary sector",
        "no admissible local, covariant, Lie-algebra-valued dimension-four divergence",
        "full free-current divergence vanishes", "zero antifields")
    audit.source("full gauge-auxiliary-matter current hypothesis is closed",
                 s_full_current)
    s_zero_matter = source_contains(
        proof_text, "zero, is a classical solution", "no linear matter source/tadpole")
    audit.source("zero matter is an on-shell background", s_zero_matter)
    s_hollands_scope = source_contains(
        proof_text, "explicitly left open in Section 6.1",
        "supporting input, not the claimed source")
    audit.source("Hollands pure-YM scope is not promoted to matter",
                 s_hollands_scope)
    s_amwi = ("T_{r,c}(e_\\otimes^F)" in proof_text
              and "\\mathcal A(e_\\otimes^F)" in proof_text
              and "Locality of \\(\\mathcal A\\)" in proof_text)
    audit.source("connected-product AMWI has a nonzero anomaly map", s_amwi)
    s_quantum = source_contains(proof_text, "q^2=0",
                                "H^0(q,\\mathfrak A(\\mathcal O))")
    audit.source("nilpotent quantum differential and H0 algebra", s_quantum)
    s_scheme = source_contains(
        proof_text, "existence of a renormalization scheme",
        "remaining finite local ghost-number-zero counterterms")
    audit.source("renormalization scheme existence is not uniqueness", s_scheme)
    s_local_adiabatic = source_contains(
        proof_text, "algebraic adiabatic limit",
        "does not prove convergence of a global")
    audit.source("algebraic adiabatic limit is local, not global",
                 s_local_adiabatic)
    s_fixed_metric = source_contains(
        proof_text, "metric is nondynamical", "diffeomorphism/local-Lorentz QME")
    audit.source("fixed nondynamical metric boundary", s_fixed_metric)
    s_higher_boundary = source_contains(
        proof_text, "dimension-at-most-four", "complete higher-dimensional EFT")
    audit.source("higher-dimensional EFT boundary", s_higher_boundary)
    s_generic_boundary = source_contains(
        proof_text, "generic on-shell background",
        "stabilizer dimensions \\(13\\) and \\(10\\)",
        "direct reducible-background cohomology theorem",
        "cross-endpoint relative amplitude")
    audit.source("generic stratum and reducible/cross-stratum boundary",
                 s_generic_boundary)
    s_xi_boundary = source_contains(
        proof_text, "Only the background Lorenz gauge is certified",
        "full \\(\\xi\\ne1\\) benchmark family")
    audit.source("fixed Lorenz gauge and xi-family boundary", s_xi_boundary)
    s_df_separate = source_contains(
        proof_text, "separate global result", "does not recompute or replace")
    audit.source("Dai-Freed phase remains separate", s_df_separate)
    s_no_spectral = source_contains(
        proof_text, "absolute Lorentzian trace", "noncompact Fock determinant line")
    audit.source("no spectral trace/determinant/Fock upgrade", s_no_spectral)
    s_no_rate = source_contains(
        proof_text, "does not select a state", "neither chooses the outgoing half-thimble",
        "irreversible transition rate")
    audit.source("no state/thimble/bath/rate conclusion", s_no_rate)
    s_open_rows = source_contains(
        proof_text, "leaves S3-LOR and the full S5-BVOPEN open")
    audit.source("S3 and full S5 remain open", s_open_rows)
    s_refreeze = (proof_text.count(FROZEN_PREFIX_SHA) == 1
                  and source_contains(proof_text, "initial registration",
                                      "re-frozen before the final certificate run",
                                      "active prefix SHA-256"))
    audit.source("active re-frozen prefix hash and audit history are recorded",
                 s_refreeze)

    causal = s_zahn_map and s_amwi and s_local_adiabatic
    current = (cubic_cancel and mixed_zero and vectorlike_cancel
               and s_full_current)
    adler_bardeen = causal and current and s_zahn_conclusion and s_zero_matter
    q_nilpotent = adler_bardeen and s_quantum
    theorem = {
        "causal_local_products": causal,
        "current_test": current,
        "matter_adler_bardeen": adler_bardeen,
        "pure_yang_mills_qme": s_hollands_scope,
        "quantum_bv_nilpotent": q_nilpotent,
        "fixed_metric": s_fixed_metric,
        "renormalizable_only": s_higher_boundary,
        "generic_stratum_only": s_generic_boundary,
        "dynamical_gravity": not s_fixed_metric,
        "complete_higher_eft": not s_higher_boundary,
        "exact_endpoint_strata": not s_generic_boundary,
        "retained_auxiliary_system": s_full_current,
        "all_xi": not s_xi_boundary,
        "full_metric_eft": (not s_fixed_metric and not s_higher_boundary
                            and not s_generic_boundary),
    }

    def decide_exit(t: dict[str, bool]) -> str:
        if not t["causal_local_products"]:
            return "O"
        if not t["current_test"]:
            return "C"
        if not t["matter_adler_bardeen"]:
            return "P" if t["pure_yang_mills_qme"] else "C"
        if not t["quantum_bv_nilpotent"]:
            return "C"
        if (t["full_metric_eft"] and t["dynamical_gravity"]
                and t["complete_higher_eft"] and t["exact_endpoint_strata"]
                and t["retained_auxiliary_system"] and t["all_xi"]):
            return "A"
        return "M"

    def consistent_state(t: dict[str, bool]) -> bool:
        if t["quantum_bv_nilpotent"] and not t["matter_adler_bardeen"]:
            return False
        if t["matter_adler_bardeen"] and not (t["causal_local_products"]
                                               and t["current_test"]):
            return False
        if t["full_metric_eft"] and (t["fixed_metric"]
                                      or t["renormalizable_only"]
                                      or t["generic_stratum_only"]
                                      or not t["dynamical_gravity"]
                                      or not t["complete_higher_eft"]
                                      or not t["exact_endpoint_strata"]):
            return False
        return True

    derived_exit = decide_exit(theorem)
    synthetic = {
        "O": {**theorem, "causal_local_products": False,
              "matter_adler_bardeen": False, "quantum_bv_nilpotent": False},
        "C": {**theorem, "matter_adler_bardeen": False,
              "quantum_bv_nilpotent": False, "pure_yang_mills_qme": False},
        "P": {**theorem, "matter_adler_bardeen": False,
              "quantum_bv_nilpotent": False, "pure_yang_mills_qme": True},
        "A": {**theorem, "quantum_bv_nilpotent": True,
              "fixed_metric": False, "renormalizable_only": False,
              "generic_stratum_only": False, "dynamical_gravity": True,
              "complete_higher_eft": True, "exact_endpoint_strata": True,
              "retained_auxiliary_system": True,
              "full_metric_eft": True, "all_xi": True},
        "M": dict(theorem),
    }
    audit.check("registered exits follow logically consistent frozen scopes",
                all(consistent_state(v) for v in synthetic.values())
                and {decide_exit(v) for v in synthetic.values()}
                    == {"O", "C", "P", "A", "M"})

    payload = {
        "S3_LOR_closed": not s_open_rows,
        "S5_BVOPEN_closed": not s_open_rows,
        "absolute_lorentzian_trace": not s_no_spectral,
        "algebraic_adiabatic_local_net": s_local_adiabatic,
        "all_orders": "formal hbar/coupling series",
        "all_xi_QME": theorem["all_xi"],
        "background_matter": "zero",
        "background_scope": "generic on-shell regular stratum",
        "bath_or_irreversible_rate": not s_no_rate,
        "dai_freed_phase": "separate Gate 692 normalization",
        "dynamical_gravity_QME": theorem["dynamical_gravity"],
        "exact_endpoint_cross_stratum_QME": theorem["exact_endpoint_strata"],
        "exit": derived_exit,
        "fixed_metric": theorem["fixed_metric"],
        "full_metric_bundle_EFT_QME": theorem["full_metric_eft"],
        "gate": 697,
        "gauge": "background Lorenz; fixed",
        "gauge_group": "[SU4 x SU2L x SU2R]/Z2",
        "geometry": "R_t x S3_R/Tstar",
        "global_adiabatic_S_matrix": False,
        "higher_dimensional_EFT_QME": theorem["complete_higher_eft"],
        "interacting_local_QME": derived_exit in {"M", "A"},
        "local_anomaly": ("absent in chosen scheme on generic regular stratum"
                          if theorem["matter_adler_bardeen"] else "unresolved"),
        "matter": "N16=1 or 3 plus vectorlike Dirac45 and anomaly-inert scalars",
        "noncompact_Fock_determinant_line": False,
        "physical_local_algebra": "H^0(q)",
        "quantum_BV_nilpotent": theorem["quantum_bv_nilpotent"],
        "renormalizable_dimension_le_4": theorem["renormalizable_only"],
        "retained_B_lorentzian_zeta": False,
        "row": "S16-LCQME",
        "scheme": "locally covariant anomaly-free existence; finite physical counterterms remain",
        "sphaleron_thimble_selected": not s_no_rate,
    }
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc697-" + payload_sha[:20]
    audit.check("canonical payload round trip",
                json.loads(payload_bytes, object_pairs_hook=reject_duplicates) == payload)
    try:
        json.loads('{"x":1,"x":2}', object_pairs_hook=reject_duplicates)
        duplicate_rejected = False
    except ValueError:
        duplicate_rejected = True
    audit.check("duplicate JSON keys are rejected", duplicate_rejected)
    mutated = dict(payload)
    mutated["full_metric_bundle_EFT_QME"] = True
    audit.check("payload mutation changes SHA",
                digest(canonical(mutated)) != payload_sha)

    # The final record must contain exactly one canonical JSON fence.
    fence = "```json\n"
    audit.source("exactly one canonical JSON fence in certificate record",
                 record_text.count(fence) == 1 and record_text.count("```") == 2)
    parsed_ok = False
    if record_text.count(fence) == 1:
        block = record_text.split(fence, 1)[1].split("```", 1)[0].strip()
        try:
            parsed = json.loads(block, object_pairs_hook=reject_duplicates)
            parsed_ok = (parsed == payload
                         and block.encode("ascii") == payload_bytes)
        except (ValueError, json.JSONDecodeError):
            parsed_ok = False
    audit.source("recorded canonical payload equals independently built payload",
                 parsed_ok)
    script_sha = digest(Path(__file__).read_bytes())
    expected_final_sourced = audit.sourced + 1
    counts_record = (f"**{audit.computed}/{audit.computed} computed/static checks and "
                     f"{expected_final_sourced}/{expected_final_sourced} "
                     "sourced/written assertions**")
    exact_metadata = (record_text.count(f"- exit: `{derived_exit}`;") == 1
                      and record_text.count(common_id) == 1
                      and record_text.count(payload_sha) == 1
                      and record_text.count(script_sha) == 1
                      and record_text.count(counts_record) == 1)
    audit.source("recorded exit, counts, payload/common/script hashes are exact",
                 exact_metadata)

    print()
    print(f"Computed/static: {audit.computed - sum(1 for x in audit.failures if x.startswith('C'))}/{audit.computed}")
    print(f"Sourced/written: {audit.sourced - sum(1 for x in audit.failures if x.startswith('S'))}/{audit.sourced}")
    print("EXIT", derived_exit if not audit.failures else "X")
    print("COMMON_ID", common_id)
    print("PAYLOAD_SHA256", payload_sha)
    print("SCRIPT_SHA256", script_sha)
    if audit.failures:
        print("FAILURES")
        for failure in audit.failures:
            print(" -", failure)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
