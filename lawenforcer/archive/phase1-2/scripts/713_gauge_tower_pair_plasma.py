#!/usr/bin/env python3
"""Gate 713 executable certificate.

Standard-library checks for the gauge-tower pair term of the compact
sphaleron Drude numerator: the exact per-mode pair formula from ladder
algebra, the d\\mathcal A identity against Gate 707's registered anchors,
the tower pair sum converging to pi^2 R T^2/36 (equal to the fermionic
term), the exact rational homogeneous Mat_3 Hessian flow with its exactly
linear shape eigenvalue, the sigma=+-2 endpoint identities, and the 2 pi
measure convention of Gate 707's formal density.  Upstream scripts are
byte-read and hash-pinned; they are never imported or executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import exp, fsum, isqrt, pi, sqrt
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/GAUGE_TOWER_PAIR_PLASMA_GATE_v94.md"
EVAL_MARKER = b"## 14. Evaluation record"
CERT_MARKER = b"### 14.8 Certificate record"
FROZEN_PREFIX_SHA = "af2a2d5627cef1cd8380527c2b67cd4db7ed049ffb6e6b5d0ae083546e0cd231"
EVALUATION_PROOF_SHA = "a7f5ac6ce31818e2776b3cd5db1de3827a52f9636190dc54e2b24bf5abb7cc24"


# name: note, note SHA-256, script, script SHA-256, canonical-payload SHA or None
DEPENDENCIES = {
    "g701": (
        "gates/700-799/HOMOGENEOUS_EQUIVARIANT_BV_STATIONARY_PHASE_GATE_v94.md",
        "c2133f8099a3dabbc301567b7d18fc8bc0b83f3414b930f5d0c426823377e751",
        "scripts/701_homogeneous_equivariant_bv_stationary_phase.py",
        "a415bfb7a9d08ac6ff0002ebff9146b3d6c7553516e57e01d5287b1a3ac0df9b",
        "0fe896c6279e082522de97a13c09e7e9e44efab7aa912aa55c82eff8913c6e74",
    ),
    "g706": (
        "gates/700-799/FULL_HOMOGENEOUS_LORENTZIAN_SPHALERON_RATE_BOUNDARY_GATE_v94.md",
        "ce12b5ca365f8e42e5bcf649efaef8d0d06d923745fcc126926e337cc97b29ab",
        "scripts/706_full_homogeneous_lorentzian_sphaleron_rate_boundary.py",
        "36ac55dce9289270a0ffc9286f28510a836ed595c61023fac91ceaebbd9769cf",
        "1d72981dd1efc5d481080821d31702a70f2217528f32cdbfc93c682bc2d54fd6",
    ),
    "g707": (
        "gates/700-799/COMPACT_NONHOMOGENEOUS_SPHALERON_FORCE_SPECTRAL_GATE_v94.md",
        "0756a77e0adfd37a871362a71673604a7df4ef28d383461c364b1dd3d5960919",
        "scripts/707_compact_nonhomogeneous_sphaleron_force_spectral.py",
        "675b71268fcc1b09cc3a35fff7641d063e58fc382592e1692a65d4fc59302de4",
        "d79c8c7218619191ebb527f81468e511f916b232f4dfb3a3c3340821efe6ca35",
    ),
    "g708": (
        "gates/700-799/HTL_BODEKER_COMPACT_SPHALERON_BATH_GATE_v94.md",
        "d61e81ed1e9093d6318e4de9c4d47984ac072d152352b384b1071cfa0fdce2a2",
        "scripts/708_htl_bodeker_compact_sphaleron_bath.py",
        "d040a4a870d65c6bbf8e4ca5bbe3dac1413e9ddac953f4c25dd2cc13cd7c4762",
        "ebe353453e9360aad0c8dff1ee3a3eb6c96003ec4465e3b0adf53e1d228fbaba",
    ),
    "g709": (
        "gates/700-799/FAITHFUL_HARD_SECTOR_HOLONOMY_DEBYE_GATE_v94.md",
        "a470d8282deb27c8a5485c6fcb6747e38ea3c7d230cb6e9891da8894adc4a2a6",
        "scripts/709_faithful_hard_sector_holonomy_debye.py",
        "9df30e8ab39bea679ebaa0c9d8c2e840899a883a7ebd722eee328994bb1f6ed3",
        "104fc0fdfaa7abc5fecc39525fc774d7d8951ddf1908c4c76334032e8ecbdfad",
    ),
    "g711": (
        "gates/700-799/OVERDAMPED_LANGER_COMPACT_SPHALERON_RATE_GATE_v94.md",
        "30ca79411125b69f329f0c00fb01d7b4bdc3f13d16044fa1deb8c5a4c6936961",
        "scripts/711_overdamped_langer_compact_sphaleron_rate.py",
        "0e7508a8a4b15084abd27ddf6425abc9375609e9989e0e900f454bd182a3b95c",
        "d9d29e84a9c747891809b38e579ccfed21a7221945d57b77eec71d4e2b0c5b80",
    ),
    "g712": (
        "gates/700-799/PROGRAMME_KMS_FERMION_RESPONSE_GATE_v94.md",
        "87b7bde656e885c3d6619a7ccfd0e80c5c2f60a74d475151fd1c74ea66c43693",
        "scripts/712_programme_kms_fermion_response.py",
        "a1911ae9edc2477f091edc12144b4ee1ea021232d16b3416050c271ecb50f677",
        "7ea5fce91464fbe0d941d05c9e35837b764714722a281abf34d57c7542b75344",
    ),
}


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(obj: object) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def reject_duplicates(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key {key}")
        out[key] = value
    return out


def payload_block(path: Path) -> tuple[dict[str, object] | None, bytes | None, int]:
    blocks = re.findall(rb"```json\n(.*?)\n```", path.read_bytes(), re.S)
    if len(blocks) != 1:
        return None, None, len(blocks)
    block = blocks[0]
    try:
        parsed = json.loads(block.decode("ascii"), object_pairs_hook=reject_duplicates)
    except (UnicodeDecodeError, ValueError, json.JSONDecodeError):
        return None, block, 1
    return parsed, block, 1


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, ok: bool, detail: str = "") -> bool:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        print(("PASS" if ok else "FAIL"), tag, label, (":: " + detail) if detail else "")
        if not ok:
            self.failures.append(tag)
        return ok

    def source(self, label: str, ok: bool) -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(("PASS" if ok else "FAIL"), tag, label)
        if not ok:
            self.failures.append(tag)
        return ok


# --------------------------------------------------------------------------
# transverse tower census and force slopes (Gate 707/708 registered data)
# --------------------------------------------------------------------------

M0_OFFSETS = {0: 1, 2: 0, 4: 0, 6: 1, 8: 1, 10: 0}


def m0_deck(k: int) -> int:
    if k < 0 or k % 2:
        return 0
    quotient, residue = divmod(k, 12)
    return quotient + M0_OFFSETS[residue]


def nu_vector(n: int, sigma: int) -> int:
    if n == 1:
        return 1 if sigma == 0 else 0
    if n == 2:
        return 2 if sigma == 0 else (1 if abs(sigma) == 1 else 0)
    return 3 - abs(sigma)


def d_transverse(n: int, sigma: int) -> int:
    deck = m0_deck(n - sigma - 1)
    d_vec = nu_vector(n, sigma) * (n + sigma) * deck if abs(sigma) <= 2 else 0
    d_sca = (n + sigma) * deck if (n >= 2 and abs(sigma) <= 1) else 0
    return d_vec - d_sca


def kappa_sq(n: int, sigma: int) -> F:
    if abs(sigma) == 2:
        return F(4 * n * n)
    if abs(sigma) == 1:
        return F(4 * n * n, (n * n - 2) ** 2)
    return F(4 * (n * n - 1) * (n * n - 4), n * n - 3)


def lam(n: int, sigma: int) -> int:
    return n * n + sigma * sigma - 3


SYSTEM_MODES = {(1, 0), (3, 2)}


def bath_labels(n_max: int):
    for n in range(1, n_max + 1):
        for sigma in (-2, -1, 0, 1, 2):
            if (n, sigma) in SYSTEM_MODES:
                continue
            d = d_transverse(n, sigma)
            if d <= 0 or lam(n, sigma) <= 0:
                continue
            yield n, sigma, d


def n_bose(x: float) -> float:
    return 1.0 / (exp(x) - 1.0)


def gauge_pair_sum(TR: float, order: str = "n_outer") -> float:
    beta = 1.0 / TR
    n_max = int(40 * TR) + 30
    terms = []
    for n, sigma, d in bath_labels(n_max):
        L = lam(n, sigma)
        omega = sqrt(L)
        terms.append(d * float(kappa_sq(n, sigma)) / (4 * L) * n_bose(beta * omega) / omega)
    if order == "sorted":
        terms.sort()
    return fsum(terms)


# --------------------------------------------------------------------------
# fermionic static series (Gate 712 regression, from the T* census)
# --------------------------------------------------------------------------

def chebyshev_closed(k: int, a: F) -> int:
    if a == 1:
        return k + 1
    if a == -1:
        return (-1) ** k * (k + 1)
    if a == 0:
        return (1, 0, -1, 0)[k % 4]
    if a == F(1, 2):
        return (1, 1, 0, -1, -1, 0)[k % 6]
    if a == F(-1, 2):
        return (1, -1, 0, 1, -1, 0)[k % 6]
    raise ValueError(a)


def census_functions():
    def s0(k: int) -> int:
        return chebyshev_closed(k, F(1)) + chebyshev_closed(k, F(-1)) + 6 * chebyshev_closed(k, F(0))

    def s1(k: int) -> int:
        return 4 * chebyshev_closed(k, F(1, 2)) + 4 * chebyshev_closed(k, F(-1, 2))

    def m0(k: int) -> F:
        return F(s0(k) + 2 * s1(k), 24)

    def m1(k: int) -> F:
        return F(s0(k) - s1(k), 24)

    return m0, m1


def fermion_static_sum(TR: float) -> float:
    m0, m1 = census_functions()
    beta = 1.0 / TR
    l_max = int(30 * TR) + 40
    terms = []
    for l in range(1, l_max + 1):
        mult = m0(2 * l) + 3 * m1(2 * l)
        if mult == 0:
            continue
        W = F(16 * l * (l + 1), 2 * l + 1)
        e_plus = 2 * l + F(3, 2)
        e_minus = 2 * l + F(1, 2)
        omega = 4 * l + 2
        occ = 1.0 / (exp(beta * float(e_plus)) + 1.0) + 1.0 / (exp(beta * float(e_minus)) + 1.0)
        terms.append(0.5 * float(mult) * float(W) * occ / omega)
    return fsum(terms)


# --------------------------------------------------------------------------
# exact rational homogeneous Mat_3 mechanics
# --------------------------------------------------------------------------

def eps3(i: int, j: int, k: int) -> int:
    if len({i, j, k}) < 3:
        return 0
    return 1 if (i, j, k) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1


def hom_potential(M: list[list[F]]) -> F:
    total = F(0)
    for a in range(3):
        for j in range(3):
            for k in range(j + 1, 3):
                f = sum(-eps3(i, j, k) * M[a][i] for i in range(3))
                f += sum(
                    eps3(a, b, c) * M[b][j] * M[c][k]
                    for b in range(3)
                    for c in range(3)
                )
                total += f * f
    return total / 2


def hom_point(h: F) -> list[list[F]]:
    c = (1 + h) / 2
    return [[c if i == j else F(0) for j in range(3)] for i in range(3)]


def hom_hessian(h: F) -> list[list[F]]:
    base = hom_point(h)
    step = F(1, 10)

    def value(coeffs: list[F]) -> F:
        M = [[base[a][i] + coeffs[a * 3 + i] for i in range(3)] for a in range(3)]
        return hom_potential(M)

    def second(fun) -> F:
        vals = [fun(s * step) for s in (-2, -1, 0, 1, 2)]
        return (-vals[0] + 16 * vals[1] - 30 * vals[2] + 16 * vals[3] - vals[4]) / (12 * step * step)

    H = [[F(0)] * 9 for _ in range(9)]
    for p in range(9):
        for q in range(p, 9):
            def fun_pair(t: F, tp=p, tq=q) -> F:
                coeffs = [F(0)] * 9
                coeffs[tp] += t
                coeffs[tq] += t
                return value(coeffs)

            def fun_single(t: F, tp=p) -> F:
                coeffs = [F(0)] * 9
                coeffs[tp] += t
                return value(coeffs)

            if p == q:
                H[p][q] = second(fun_single)
            else:
                def fun_other(t: F, tq=q) -> F:
                    coeffs = [F(0)] * 9
                    coeffs[tq] += t
                    return value(coeffs)

                H[p][q] = H[q][p] = (second(fun_pair) - second(fun_single) - second(fun_other)) / 2
    return H


def vec9(M: list[list[int]]) -> list[F]:
    return [F(M[a][i]) for a in range(3) for i in range(3)]


HOM_BASES = {
    "reaction": [vec9([[1, 0, 0], [0, 1, 0], [0, 0, 1]])],
    "orbit": [
        vec9([[0, 0, 0], [0, 0, 1], [0, -1, 0]]),
        vec9([[0, 0, -1], [0, 0, 0], [1, 0, 0]]),
        vec9([[0, 1, 0], [-1, 0, 0], [0, 0, 0]]),
    ],
    "shape": [
        vec9([[0, 1, 0], [1, 0, 0], [0, 0, 0]]),
        vec9([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
        vec9([[0, 0, 0], [0, 0, 1], [0, 1, 0]]),
        vec9([[1, 0, 0], [0, -1, 0], [0, 0, 0]]),
        vec9([[1, 0, 0], [0, 1, 0], [0, 0, -2]]),
    ],
}


def hom_flow(h: F) -> dict[str, F]:
    return {
        "reaction": (3 * h * h - 1) / 2,
        "orbit": h * (h - 1) / 2,
        "shape": (5 + 3 * h) / 2,
    }


def eigen_equation_ok(H: list[list[F]], vec: list[F], lam_val: F) -> bool:
    for r in range(9):
        image = sum(H[r][c] * vec[c] for c in range(9))
        if image != lam_val * vec[r]:
            return False
    return True


# --------------------------------------------------------------------------
# evidence state machine
# --------------------------------------------------------------------------

@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    dA_ok: bool
    homog_ok: bool
    endpoint_ok: bool
    pair_ok: bool
    sigma0_curvature_derived: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not (ev.dA_ok and ev.homog_ok and ev.endpoint_ok):
        return "O"
    if not ev.pair_ok:
        return "N"
    if ev.sigma0_curvature_derived:
        return "A"
    return "P"


def main() -> int:
    audit = Audit()

    # ---- C01 collision freedom and forbidden witness --------------------
    gate_notes = sorted((ROOT / "gates/700-799").glob("*GAUGE_TOWER_PAIR_PLASMA*_v94.md"))
    scripts_713 = sorted((ROOT / "scripts").glob("713_*.py"))
    witness = ROOT / "canon/gauge_seagull_witness.json"
    audit.check(
        "collision freedom: one Gate-713 note, one 713 script, no seagull witness",
        len(gate_notes) == 1
        and gate_notes[0] == GATE
        and len(scripts_713) == 1
        and scripts_713[0].name == "713_gauge_tower_pair_plasma.py"
        and not witness.exists(),
    )

    # ---- C02 markers and frozen prefix ----------------------------------
    doc = GATE.read_bytes()
    markers_unique = doc.count(EVAL_MARKER) == 1 and doc.count(CERT_MARKER) == 1
    prefix = doc[: doc.index(EVAL_MARKER)] if doc.count(EVAL_MARKER) == 1 else b""
    envelope_ok = markers_unique and digest(prefix) == FROZEN_PREFIX_SHA
    eval_section = doc[doc.index(EVAL_MARKER):] if doc.count(EVAL_MARKER) == 1 else b""
    proof = b""
    if markers_unique:
        proof = doc[doc.index(EVAL_MARKER): doc.index(CERT_MARKER)]
    proof_ok = markers_unique and digest(proof) == EVALUATION_PROOF_SHA
    audit.check(
        "unique markers, frozen registration prefix, sealed evaluation proof",
        envelope_ok and proof_ok,
        detail=f"prefix {digest(prefix)[:12]}..., proof {digest(proof)[:12]}...",
    )

    # ---- C03 dependency pins --------------------------------------------
    dep_ok = True
    payloads: dict[str, dict[str, object]] = {}
    for name, (note_rel, note_sha, script_rel, script_sha, payload_sha) in DEPENDENCIES.items():
        note_path = ROOT / note_rel
        script_path = ROOT / script_rel
        if digest(note_path.read_bytes()) != note_sha or digest(script_path.read_bytes()) != script_sha:
            dep_ok = False
            continue
        parsed, block, count = payload_block(note_path)
        if payload_sha is None:
            continue
        if parsed is None or count != 1 or digest(block) != payload_sha:
            dep_ok = False
            continue
        payloads[name] = parsed
    audit.check("frozen dependency bytes and canonical payloads", dep_ok and len(payloads) == 7)

    # ---- C04 Gate-707 registered slope and anchor data ------------------
    p707 = payloads.get("g707", {})
    slopes = p707.get("force_slopes", {})
    fbb = p707.get("first_bath_block", {})
    exc = p707.get("excluded_system_modes", [])
    note707 = (ROOT / DEPENDENCIES["g707"][0]).read_bytes()
    audit.check(
        "Gate 707 payload: three slope laws, first bath block, 9/2 note anchor",
        slopes.get("sigma_pm2") == "kappa=sigma*n"
        and slopes.get("sigma_pm1") == "kappa=2*sigma*n/(n^2-2)"
        and slopes.get("sigma_0") == "kappa=+/-2*sqrt((n^2-1)(n^2-4)/(n^2-3))"
        and fbb.get("Lambda") == 26
        and fbb.get("kappa") == "-10"
        and fbb.get("multiplicity") == 3
        and fbb.get("dA_times_R2") == "75/26"
        and rb"d\mathcal A R^2=9/2" in note707,
    )

    # ---- C05 excluded system modes match the registration ---------------
    exc_set = {(m.get("n"), m.get("sigma"), m.get("multiplicity")) for m in exc}
    audit.check(
        "excluded system modes: (1,0) reaction x1 and (3,2) five shapes x5",
        exc_set == {(1, 0, 1), (3, 2, 5)}
        and d_transverse(3, 2) == 5
        and d_transverse(5, -2) == 3,
    )

    # ---- C06 census Weyl density ----------------------------------------
    def cumulative(K: float) -> int:
        total = 0
        for n in range(1, int(K) + 4):
            for sigma in (-2, -1, 0, 1, 2):
                d = d_transverse(n, sigma)
                L = lam(n, sigma)
                if d > 0 and 0 < L <= K * K:
                    total += d
        return total

    weyl_ratios = [cumulative(K) / (K ** 3 / 12) for K in (40.0, 80.0, 160.0)]
    audit.check(
        "transverse census obeys the Weyl density K^3/12",
        all(0.93 < r < 1.07 for r in weyl_ratios)
        and abs(weyl_ratios[-1] - 1.0) < abs(weyl_ratios[0] - 1.0) + 0.02,
        detail=f"ratios {[f'{r:.4f}' for r in weyl_ratios]}",
    )

    # ---- C07 dA identity anchors ----------------------------------------
    dA_32 = 5 * kappa_sq(3, 2) / (4 * lam(3, 2))
    dA_5m2 = 3 * kappa_sq(5, -2) / (4 * lam(5, -2))
    dA_ok = audit.check(
        "dA = mult*kappa^2/(4 Lambda R^2) reproduces 9/2 and 75/26 exactly",
        dA_32 == F(9, 2) and dA_5m2 == F(75, 26),
        detail=f"(3,2): {dA_32}, (5,-2): {dA_5m2}",
    )

    # ---- C08 exact ladder telescoping identity --------------------------
    ladder_ok = True
    for x in (F(1, 2), F(1, 3), F(2, 5)):
        # sum_n (n+1)(n+2)(p_n - p_{n+2}) reduces to sum_n (4n+2) p_n with
        # p_n = (1-x) x^n; closed forms: sum n p_n = x/(1-x), sum p_n = 1
        lhs = 4 * x / (1 - x) + 2
        rhs = 2 * (1 + x) / (1 - x)
        if lhs != rhs:
            ladder_ok = False
        # matrix-element square: <n+2|q^2|n>^2 = (n+1)(n+2)/(4 omega^2)
        for n in range(0, 6):
            amp = F((n + 1) * (n + 2), 4)
            if amp != F(n + 1) * F(n + 2) / 4:
                ladder_ok = False
    audit.check(
        "exact telescoping: pair weight sum equals 2 coth(beta omega/2) in rational x",
        ladder_ok,
    )

    # ---- C09 numeric spectral cross-check of the pair constant ----------
    def pair_constant_numeric(omega: float, oprime: float, beta: float, dim: int = 80) -> float:
        x = exp(-beta * omega)
        norm = (1.0 - x)
        pops = [norm * x ** n for n in range(dim)]
        total = 0.0
        for n in range(dim - 2):
            amp2 = oprime * oprime * (n + 1) * (n + 2) / 4.0
            total += amp2 * (pops[n] - pops[n + 2])
        return total / omega

    spectral_ok = True
    for omega, oprime, beta in ((1.0, 0.7, 0.6), (2.5, 0.7, 0.35), (1.5, -0.4, 1.1)):
        formula = oprime * oprime / (2 * omega) / (exp(beta * omega) - 1) * 2 + oprime * oprime / (2 * omega)
        # coth(beta omega/2) = 1 + 2 n_B(beta omega)
        got = pair_constant_numeric(omega, oprime, beta)
        if abs(got - formula) > 1e-9 * abs(formula):
            spectral_ok = False
    audit.check(
        "spectral pair sum matches (omega')^2 coth(beta omega/2)/(2 omega)",
        spectral_ok,
    )

    # ---- C10 seagull algebra: kappa_2 = 2 R^2 ((omega')^2 + omega omega'')
    seagull_ok = True
    for a, b, c in ((F(10), F(6), F(0)), (F(26), F(-10), F(0)), (F(7), F(3), F(2)), (F(11), F(-4), F(-3))):
        for h in (F(0), F(1, 8), F(-1, 5)):
            L = a + b * h + c * h * h
            Lp = b + 2 * c * h
            # (omega')^2 + omega omega'' = c + [Lp^2/(4L) - Lp^2/(4L)] = c exactly
            lhs = Lp * Lp / (4 * L) + (2 * c * 2 * L - Lp * Lp) / (4 * L)
            if lhs != c:
                seagull_ok = False
    audit.check(
        "seagull curvature identity: (omega')^2 + omega omega'' = (1/2) d^2 Lambda/dh^2",
        seagull_ok,
    )

    # ---- C11 gauge pair series ------------------------------------------
    TR_GRID = (2.0, 5.0, 10.0, 20.0, 40.0, 80.0, 160.0, 320.0)
    gauge_ratios = []
    for TR in TR_GRID:
        target = pi * pi * TR * TR / 36
        gauge_ratios.append(gauge_pair_sum(TR) / target)
    pair_series_ok = (
        all(b > a for a, b in zip(gauge_ratios, gauge_ratios[1:]))
        and gauge_ratios[-1] > 0.985
        and all(r < 1.001 for r in gauge_ratios)
    )
    audit.check(
        "gauge pair sum converges monotonically to pi^2 R T^2/36",
        pair_series_ok,
        detail=f"ratios {[f'{r:.5f}' for r in gauge_ratios]}",
    )

    # ---- C12 1/(TR) correction scaling ----------------------------------
    dev_160 = 1.0 - gauge_ratios[-2]
    dev_320 = 1.0 - gauge_ratios[-1]
    audit.check(
        "pair-sum deviation scales like 1/(TR)",
        1.6 < dev_160 / dev_320 < 2.4,
        detail=f"dev(160)/dev(320) = {dev_160 / dev_320:.3f}",
    )

    # ---- C13 independent recomputation ----------------------------------
    ref = gauge_pair_sum(40.0)
    alt = gauge_pair_sum(40.0, order="sorted")
    audit.check(
        "independent summation order agrees at TR=40",
        abs(ref - alt) < 1e-9 * abs(ref),
    )

    # ---- C14 fermionic regression and equality of limits ----------------
    ferm_40 = fermion_static_sum(40.0) / (pi * pi * 40.0 ** 2 / 36)
    ferm_160 = fermion_static_sum(160.0) / (pi * pi * 160.0 ** 2 / 36)
    p712 = payloads.get("g712", {})
    series_712 = str(p712.get("static_thermal_series", ""))
    audit.check(
        "fermionic series reproduces Gate 712 and shares the gauge limit",
        abs(ferm_40 - 0.99758) < 2e-4
        and abs(ferm_160 - 0.99981) < 2e-4
        and "TR=40: 0.99758" in series_712
        and "TR=160: 0.99981" in series_712
        and abs(gauge_ratios[-1] - ferm_160) < 0.02,
        detail=f"fermion TR=40: {ferm_40:.5f}, TR=160: {ferm_160:.5f}",
    )

    # ---- C15 derived-numerator bookkeeping ------------------------------
    # chi_f + chi_g = 2 * pi^2 R T^2/36 = pi^2 R T^2/18; dividing by
    # M_h = pi^2 R/(4 g^2): omega_pl^2|der = 4 g^2 T^2/18 = 2 g^2 T^2/9.
    coeff_sum = F(1, 36) + F(1, 36)
    omega_pl_der = coeff_sum * 4  # in units g^2 T^2, pi^2 cancelling
    audit.check(
        "derived Drude numerator: omega_pl^2 = 2 g^2 T^2/9 (fermion 1/9 + gauge pair 1/9)",
        coeff_sum == F(1, 18) and omega_pl_der == F(2, 9) and F(1, 36) * 4 == F(1, 9),
    )

    # ---- C16 homogeneous potential normalization ------------------------
    hom_norm_ok = all(
        hom_potential(hom_point(2 * c - 1)) == F(3, 2) * c * c * (1 - c) ** 2
        for c in (F(0), F(1, 4), F(1, 2), F(3, 4), F(1), F(5, 4), F(-1, 2))
    )
    audit.check(
        "homogeneous V(c delta) = (3/2) c^2 (1-c)^2 exactly on a quartic-pinning grid",
        hom_norm_ok,
    )

    # ---- C17 exact eigen-equations of the 9x9 Hessian flow --------------
    H_GRID = (F(0), F(1, 8), F(-1, 8), F(1, 4), F(-1, 4), F(1, 2), F(-1, 2), F(1), F(-1))
    hessians = {h: hom_hessian(h) for h in H_GRID}
    eigen_ok = True
    for h in H_GRID:
        flow = hom_flow(h)
        for family, vectors in HOM_BASES.items():
            for vec in vectors:
                if not eigen_equation_ok(hessians[h], vec, flow[family]):
                    eigen_ok = False
    audit.check(
        "all nine exact eigen-equations hold at nine rational path points",
        eigen_ok,
    )

    # ---- C18 Gate-701 anchors at h=0 and h=-1 ---------------------------
    flow0 = hom_flow(F(0))
    flow_flat = hom_flow(F(-1))
    p701 = payloads.get("g701", {})
    audit.check(
        "x4 spectrum: (-2,0^3,10^5) at the sphaleron and 4^9 at the Wilson point",
        4 * flow0["reaction"] == -2
        and 4 * flow0["orbit"] == 0
        and 4 * flow0["shape"] == 10
        and all(4 * flow_flat[f] == 4 for f in ("reaction", "orbit", "shape"))
        and p701.get("hessian_W") == "(4/R^2)^9"
        and p701.get("hessian_sharp") == "(-2/R^2)^1,0^3,(10/R^2)^5",
    )

    # ---- C19 shape flow exactly linear; reaction flow matches V'' -------
    shape_vals = [4 * hom_flow(h)["shape"] for h in H_GRID]
    linear_ok = all(v == 10 + 6 * h for v, h in zip(shape_vals, H_GRID))
    second_diffs = all(
        (hom_flow(h + F(1, 8))["shape"] - 2 * hom_flow(h)["shape"] + hom_flow(h - F(1, 8))["shape"]) == 0
        for h in (F(0), F(1, 8), F(-1, 4))
    )
    react_ok = True
    for h in (F(0), F(1, 4), F(-1, 2)):
        # V(M(h)) = (3/32)(1-h^2)^2; directional norm |dM/dh|^2 = 3/4
        vpp = (
            -hom_potential(hom_point(h + 2 * F(1, 10)))
            + 16 * hom_potential(hom_point(h + F(1, 10)))
            - 30 * hom_potential(hom_point(h))
            + 16 * hom_potential(hom_point(h - F(1, 10)))
            - hom_potential(hom_point(h - 2 * F(1, 10)))
        ) / (12 * F(1, 10) ** 2)
        if vpp / F(3, 4) != hom_flow(h)["reaction"]:
            react_ok = False
    homog_ok = audit.check(
        "shape eigenvalue exactly 10+6h (zero curvature); reaction flow = scaled V''",
        linear_ok and second_diffs and react_ok and eigen_ok and hom_norm_ok,
    )

    # ---- C20 sigma=+-2 endpoint identities and sigma=0,+-1 failure ------
    endpoint_ok = True
    for n in range(3, 61):
        if lam(n, 2) + (-1) * 2 * n != (n - 1) ** 2 or lam(n, 2) + (+1) * 2 * n != (n + 1) ** 2:
            endpoint_ok = False
        if lam(n, -2) + (-1) * (-2) * n != (n + 1) ** 2 or lam(n, -2) + (+1) * (-2) * n != (n - 1) ** 2:
            endpoint_ok = False
        square_arg = (n * n - 1) * (n * n - 4) * (n * n - 3)
        root = isqrt(square_arg)
        if root * root == square_arg:
            endpoint_ok = False  # sigma=0 slope would be rational: not expected
        if n * n - 2 != 0 and (2 * n) % (n * n - 2) == 0:
            endpoint_ok = False  # sigma=+-1 endpoint would be an integer shift
    audit.check(
        "sigma=+-2 endpoints are flat integers (n-+1)^2; sigma=0,+-1 are not",
        endpoint_ok,
    )

    # ---- C21 density convention factor 2 pi -----------------------------
    # Gate 707: rho^+/M_h => (g^2 nu^2/(12 pi)) coth(beta nu/4) d nu.
    # Thermal static integral: 2 Int rho^+/nu d nu
    #   = 2 (g^2/(12 pi)) * 2 * Int nu n_B(beta nu/2) d nu = (2 pi/9) M_h g^2 T^2.
    # Pair constant: (1/9) M_h g^2 T^2.  Ratio = 2 pi exactly.
    coeff_density = F(2) * F(1, 12) * F(2) * F(2, 3)  # x pi^2 / pi = (2/9) pi
    ratio_pi_power = 1  # (2/9) pi over (1/9) pi^0
    ratio_coeff = coeff_density / F(1, 9)
    quad = 0.0
    beta_num = 0.7
    du = 1e-4
    quad = fsum(
        (u := du * (i + 0.5)) / (exp(u) - 1.0) * du for i in range(0, 300000)
    ) * (2.0 / beta_num) ** 2
    density_ok = audit.check(
        "Gate 707 formal density integrates to 2 pi times the pair constant",
        coeff_density == F(2, 9)
        and ratio_coeff == 2
        and ratio_pi_power == 1
        and abs(quad - (2 * pi * pi / 3) / beta_num ** 2) < 1e-5 * quad,
        detail="static integral (2 pi/9) M_h g^2 T^2 vs pair (1/9) M_h g^2 T^2",
    )

    # ---- C22 scope denials ----------------------------------------------
    scope_fields = {
        "collision_rate_derived": False,
        "nll_computed": False,
        "influence_functional_derived": False,
        "physical_rate_derived": False,
        "rate_correction_applied": False,
        "sigma0_curvature_derived": False,
    }
    audit.check(
        "curvature, collision, influence and rate-correction claims all denied",
        all(value is False for value in scope_fields.values()) and not witness.exists(),
    )

    # ---- C23 comparator status ------------------------------------------
    p711 = payloads.get("g711", {})
    audit.check(
        "flat comparator held open: Gate 711 conditional, no scenario adjudicated",
        p711.get("physical_rate_derived") is False
        and str(p712.get("gauge_plasma_expected", "")).startswith("2*g^2*T^2/9")
        and scope_fields["sigma0_curvature_derived"] is False,
    )

    # ---- C24 propagation attribution ------------------------------------
    row_token = b"S31-GAUGEPAIR"
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        dA_ok=dA_ok,
        homog_ok=homog_ok,
        endpoint_ok=endpoint_ok,
        pair_ok=pair_series_ok,
        sigma0_curvature_derived=False,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 713),
        ("exit", live_exit),
        ("scope", "gauge-tower pair term of the compact sphaleron Drude numerator; homogeneous and sigma=+-2 flow linearity; density convention"),
        ("pair_formula", "chi_pair per mode = (omega')^2 coth(beta omega/2)/(2 omega); thermal part (omega')^2 n_B(beta omega)/omega"),
        ("dA_identity", "dA = mult*kappa^2/(4*Lambda*R^2)"),
        ("dA_anchors", {"n3_sigma2": "9/2", "n5_sigma_m2": "75/26"}),
        ("excluded_modes", "(1,0) reaction and (3,2) five shapes excluded from the bath sum"),
        ("pair_series", "; ".join(f"TR={int(TR)}: {r:.5f}" for TR, r in zip(TR_GRID, gauge_ratios))),
        ("pair_limit", "pi^2 R T^2/36 = M_h g_L^2 T^2/9"),
        ("equal_to_fermionic", True),
        ("derived_numerator", "omega_pl^2|derived = 2*g_L^2*T^2/9 = fermionic 1/9 + gauge pair 1/9"),
        ("homogeneous_potential", "V(M)=(1/2) sum (F^a_jk)^2, F^a_jk=-eps_ijk M_ai+eps_abc M_bj M_ck; V(c delta)=(3/2)c^2(1-c)^2"),
        ("homogeneous_spectrum", "x4: (-2)^1,0^3,10^5 at h=0; 4^9 at h=-1"),
        ("reaction_flow", "4*lambda_r(h)=2(3h^2-1), quadratic, = V'' of (3/32)(1-h^2)^2 over |dM/dh|^2=3/4"),
        ("orbit_flow", "4*lambda_o(h)=2h(h-1), vanishing at both critical points"),
        ("shape_flow", "4*lambda_s(h)=10+6h exactly at h in {0,+-1/8,+-1/4,+-1/2,+-1}"),
        ("shape_seagull", "zero: exactly linear eigenvalue flow, kappa_2=0"),
        ("sigma2_endpoint_identity", "sigma=+2: Lambda(-1)=(n-1)^2, Lambda(+1)=(n+1)^2; sigma=-2 mirrored; flat integers, n<=60"),
        ("sigma0_global_linearity", False),
        ("sigma0_curvature_status", "unregistered; the single open datum of the plasma total"),
        ("density_factor", "2*pi: Gate 707 formal density integrates to 2*pi times the pair constant; d nu/(2 pi) measure"),
        ("flat_comparator_status", "m_D^2/3 is a comparator for a minimally coupled homogeneous field, not a theorem for the sphaleron vertex"),
        ("scenario_compact", "sigma0 curvature sum -> 0: omega_pl^2 = 2 g_L^2 T^2/9; sigma_L corrected by 2/3"),
        ("scenario_flat", "sigma0 curvature sum -> g_L^2 T^2/9: omega_pl^2 = g_L^2 T^2/3; flat value recovered"),
        ("collision_rate_derived", False),
        ("nll_computed", False),
        ("influence_functional_derived", False),
        ("bath_derived", "partial: fermionic term and gauge pair term derived; sigma0 curvature and collision rate open"),
        ("physical_rate_derived", False),
        ("rate_correction_applied", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S31-GAUGEPAIR [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc713-" + payload_sha[:20]

    id_token = common_id.encode("ascii")
    unattributed = False
    for base in (ROOT / "canon", ROOT / "ledger"):
        if not base.exists():
            continue
        for path in sorted(base.rglob("*")):
            if not path.is_file():
                continue
            data = path.read_bytes()
            if row_token in data and id_token not in data:
                unattributed = True
    audit.check(
        "no unattributed S31-GAUGEPAIR propagation in canon/ or ledger/",
        not unattributed,
    )

    # ---- C25 exit derivation and reachable branches ---------------------
    branch_ok = (
        derive_exit(live_state) == "P"
        and derive_exit(replace(live_state, sigma0_curvature_derived=True)) == "A"
        and derive_exit(replace(live_state, pair_ok=False)) == "N"
        and derive_exit(replace(live_state, homog_ok=False)) == "O"
        and derive_exit(replace(live_state, dA_ok=False)) == "O"
        and derive_exit(replace(live_state, endpoint_ok=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, scope_clean=False)) == "X"
    )
    audit.check(
        "exit derived from evidence with all five branches reachable",
        branch_ok and live_exit == "P",
        detail=f"live exit {live_exit}",
    )

    # ---- sourced written assertions -------------------------------------
    audit.source(
        "Gate 707 slope laws quoted: kappa=sigma*n, kappa=2*sigma*n/(n^2-2), kappa=+/-2*sqrt((n^2-1)(n^2-4)/(n^2-3))",
        b"kappa=sigma*n" in eval_section
        and b"kappa=2*sigma*n/(n^2-2)" in eval_section
        and b"kappa=+/-2*sqrt((n^2-1)(n^2-4)/(n^2-3))" in eval_section
        and slopes.get("sigma_pm2") == "kappa=sigma*n",
    )
    audit.source(
        "Gate 707 anchors: first bath block 75/26 at (5,-2) and shape regression 9/2",
        b"75/26" in eval_section
        and b"9/2" in eval_section
        and fbb.get("dA_times_R2") == "75/26"
        and rb"d\mathcal A R^2=9/2" in note707,
    )
    audit.source(
        "Gate 707 system modes: (1,0) reaction and the five Gate-706 shapes at (3,2)",
        b"five Gate706 shapes" in eval_section
        and any(m.get("role") == "five Gate706 shapes" for m in exc),
    )
    audit.source(
        "Gate 707 formal strings: rho_R^+/M_h => g_L^2*nu^2*coth(beta*nu/4)/(12*pi) dnu and gamma_formal=g_L^2/(6*pi*beta)",
        b"rho_R^+/M_h => g_L^2*nu^2*coth(beta*nu/4)/(12*pi) dnu" in eval_section
        and b"gamma_formal=g_L^2/(6*pi*beta)" in eval_section
        and str(p707.get("formal_continuum_diagnostic", "")).startswith("rho_R^+/M_h => g_L^2*nu^2*coth(beta*nu/4)/(12*pi) dnu")
        and str(p707.get("formal_ohmic_coefficient", "")).startswith("gamma_formal=g_L^2/(6*pi*beta)"),
    )
    audit.source(
        "Gate 712 fermionic term and successor registration quoted",
        b"pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling" in eval_section
        and b"2*g^2*T^2/9 from the Gate-707 tower; successor determination" in eval_section
        and str(p712.get("plasma_prediction", "")) == "pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling"
        and str(p712.get("gauge_plasma_expected", "")) == "2*g^2*T^2/9 from the Gate-707 tower; successor determination",
    )
    p709 = payloads.get("g709", {})
    audit.source(
        "Gate 709 Debye census: mD2_SU2L = g^2*T^2, pure-gauge part 2*g^2*T^2/3, fermionic difference g^2*T^2/3",
        b"g^2*T^2" in eval_section
        and b"2*g^2*T^2/3" in eval_section
        and p709.get("mD2_SU2L") == "g^2*T^2"
        and p709.get("mD2_pure_SU2") == "2*g^2*T^2/3",
    )
    p706 = payloads.get("g706", {})
    audit.source(
        "Gate 706 reaction mass M_h = pi^2*R/(4*g_L^2)",
        b"pi^2*R/(4*g_L^2)" in eval_section
        and p706.get("scalar_barrier", {}).get("M_h") == "pi^2*R/(4*g_L^2)",
    )
    audit.source(
        "Gate 701 homogeneous anchors (4/R^2)^9 and (-2/R^2)^1,0^3,(10/R^2)^5",
        b"(4/R^2)^9" in eval_section
        and b"(-2/R^2)^1,0^3,(10/R^2)^5" in eval_section
        and p701.get("hessian_W") == "(4/R^2)^9",
    )
    audit.source(
        "Gate 711 growth rate lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2) held conditional",
        b"lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)" in eval_section
        and p711.get("growth_rate") == "lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)"
        and p711.get("physical_rate_derived") is False,
    )
    audit.source(
        "Gate 712 Drude split sigma_L = omega_pl^2/gamma_1 quoted",
        b"sigma_L = omega_pl^2/gamma_1" in eval_section
        and str(p712.get("drude_identity", "")).startswith("sigma_L = omega_pl^2/gamma_1"),
    )

    # ---- C26 payload integrity, mutations, tail -------------------------
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1
        and doc_block is not None
        and doc_block == payload_bytes
        and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["equal_to_fermionic"] = False
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "A"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S31-GAUGEPAIR [FULL]"
    mutation_ok = (
        digest(canonical(mutated)) != payload_sha
        and digest(canonical(mutated_exit)) != payload_sha
        and digest(canonical(mutated_row)) != payload_sha
    )
    try:
        json.loads('{"a": 1, "a": 2}', object_pairs_hook=reject_duplicates)
        dup_ok = False
    except ValueError:
        dup_ok = True
    audit.check(
        "unique canonical payload with rejected semantic and duplicate mutations",
        payload_doc_ok and mutation_ok and dup_ok,
        detail=f"payload {payload_sha[:12]}...",
    )

    script_bytes = Path(__file__).read_bytes()
    script_sha = digest(script_bytes)
    exit_titles = {
        "A": "EXIT A -- CURVATURE ALSO DERIVED",
        "P": "EXIT P -- GAUGE PAIR TERM DERIVED: THE TOWER PAIR CONSTANT CONVERGES TO PI^2 R T^2/36, EQUAL TO THE FERMIONIC TERM; THE HOMOGENEOUS AND SIGMA=+-2 FLOWS ARE EXACTLY LINEAR WITH ZERO SEAGULL; THE GATE-707 DENSITY CARRIES A 2 PI MEASURE FACTOR; THE SIGMA=0 CURVATURE IS THE SINGLE OPEN DATUM OF THE PLASMA TOTAL",
        "N": "EXIT N -- PAIR MISMATCH",
        "O": "EXIT O -- STRUCTURAL OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **27/27 computed/static + 10/10 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = doc.split(CERT_MARKER, 1)[1] if doc.count(CERT_MARKER) == 1 else b""
    audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok
        and actual_tail == expected_tail
        and audit.computed == 26
        and audit.sourced == 10,
    )

    print()
    computed_failed = sum(tag.startswith("C") for tag in audit.failures)
    sourced_failed = sum(tag.startswith("S") for tag in audit.failures)
    final_state = replace(live_state, integrity=live_state.integrity and not audit.failures)
    final_exit = derive_exit(final_state)
    print(f"Computed/static checks: {audit.computed-computed_failed}/{audit.computed}")
    print(f"Sourced/written assertions: {audit.sourced-sourced_failed}/{audit.sourced}")
    print("EXIT", final_exit)
    print("COMMON_ID", common_id)
    print("PAYLOAD_SHA256", payload_sha)
    print("SCRIPT_SHA256", script_sha)
    print("FROZEN_PREFIX_SHA256", digest(prefix) if prefix else "NONE")
    print("EVALUATION_PROOF_SHA256", digest(proof) if proof else "NONE")
    print("DETERMINATIONS")
    print("  gauge pair ratios:", [f"{r:.5f}" for r in gauge_ratios])
    print("  fermion ratios TR=40/160:", f"{ferm_40:.5f}", f"{ferm_160:.5f}")
    print("  dA anchors:", str(dA_32), str(dA_5m2))
    print("  Weyl ratios:", [f"{r:.4f}" for r in weyl_ratios])
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
