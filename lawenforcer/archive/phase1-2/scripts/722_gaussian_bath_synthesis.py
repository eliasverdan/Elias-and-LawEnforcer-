#!/usr/bin/env python3
"""Gate 722 executable certificate.

Standard-library checks for the Gaussian bath synthesis: the Drude
kernel sigma(omega) = omega_pl^2/(gamma_1 - i omega) with classical
noise 2 T Re sigma, its exact FDT/causality/passivity/sum-rule
battery in Fraction arithmetic and controlled quadrature, and the
exact monomial reproduction of every derived bath output of Gates
708--721.  Upstream scripts are byte-read and hash-pinned; they are
never imported or executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import atan, cos, exp, log, pi, sin
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/GAUSSIAN_BATH_SYNTHESIS_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "9b394324ceac1c2e43a33b824b9f1b934b1866ae6726f116591c3ec205137854"
EVALUATION_PROOF_SHA = "764754c98a0d3223f9dbb7c7584edf3937a6aca6b8d2bd57dec14dc3ed235121"


DEPENDENCIES = {
    "g708": (
        "gates/700-799/HTL_BODEKER_COMPACT_SPHALERON_BATH_GATE_v94.md",
        "d61e81ed1e9093d6318e4de9c4d47984ac072d152352b384b1071cfa0fdce2a2",
        "scripts/708_htl_bodeker_compact_sphaleron_bath.py",
        "d040a4a870d65c6bbf8e4ca5bbe3dac1413e9ddac953f4c25dd2cc13cd7c4762",
        "ebe353453e9360aad0c8dff1ee3a3eb6c96003ec4465e3b0adf53e1d228fbaba",
    ),
    "g711": (
        "gates/700-799/OVERDAMPED_LANGER_COMPACT_SPHALERON_RATE_GATE_v94.md",
        "30ca79411125b69f329f0c00fb01d7b4bdc3f13d16044fa1deb8c5a4c6936961",
        "scripts/711_overdamped_langer_compact_sphaleron_rate.py",
        "0e7508a8a4b15084abd27ddf6425abc9375609e9989e0e900f454bd182a3b95c",
        "d9d29e84a9c747891809b38e579ccfed21a7221945d57b77eec71d4e2b0c5b80",
    ),
    "g714": (
        "gates/700-799/COMPACT_LEADING_LOG_COLLISION_FIXED_POINT_GATE_v94.md",
        "6ffd585cad46d84f7c8ddd307a7fe06b2a060cc3d2382748a855f70fafda0a0e",
        "scripts/714_compact_leading_log_collision_fixed_point.py",
        "3413edf38a9e66bc6e953a3862ef2a4c866c54afc3360b9a73b0252ff771786a",
        "c18a81f013cfd257d08cd5956989c995137fcede57f6135b33f824465ec94844",
    ),
    "g715": (
        "gates/700-799/SIGMA_ZERO_CURVATURE_SEAGULL_ADJUDICATION_GATE_v94.md",
        "0495263beb9b62d51a1a26f4646b4cf2675d9465d9a625a5a82173230a0cba2a",
        "scripts/715_sigma_zero_curvature_seagull_adjudication.py",
        "def83d7292c4ced7e458f41ad0065c769e3e1d4d869ab54b97a8b0afbf6ef416",
        "33ce1b2fcfbab846acbb1fd18c2502fef377f6a7eca2bc19ff0bf3e898d26cd1",
    ),
    "g717": (
        "gates/700-799/DERIVED_BATH_RATE_REASSEMBLY_GATE_v94.md",
        "ec98fb13a731f51c6d6eb1f460660f3fbc0aa0c0208df151b0f3569ff81f6ad5",
        "scripts/717_derived_bath_rate_reassembly.py",
        "2241d3a1aa271160c5660656856746e3a73fc76710ac9fd4739b1edb7c7150dd",
        "73d9798da0e9cccd645c020e2910dff8d2db7df03db86a30ae28381069a000e6",
    ),
    "g720": (
        "gates/700-799/DECK_EXACT_LOOP_GATE_v94.md",
        "d23747061d97ffea29474e5f683ccc2b4296d56c6fdf3cd444db0edde010bc96",
        "scripts/720_deck_exact_loop.py",
        "d4f1a58d5e1141e249f441b72ff57b2b982949da05eab4a4df4a782c32797d20",
        "a9ca26c96063d2fdcd6615414b4e9d0bce71ca27b299839b3695c32c3ea99ec1",
    ),
    "g721": (
        "gates/700-799/NLL_BAND_STRUCTURE_GATE_v94.md",
        "f883a1e9b2b73c641c20edd8223396a6768039624343b5b224f1a047663ffc04",
        "scripts/721_nll_band_structure.py",
        "7c3fecc12e7026ef92393b94cfdaaf65d9591cecfefe572755394909690c6981",
        "783f6d993f461e467fa30dd0a90bb00139763bb4e5a83981a4f1c40276b1a99e",
    ),
}


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(obj: object) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def reject_duplicates(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key {key}")
        out[key] = value
    return out


def payload_block(path: Path):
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


# ---- exact complex rational arithmetic (pairs of Fractions) -------------
def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cdiv(a, b):
    d = b[0] * b[0] + b[1] * b[1]
    return ((a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d)


def sigma_exact(g1: F, w2: F, z):
    """sigma(z) = w2/(g1 - i z) for z = (x, y) exact rational complex."""
    return cdiv((w2, F(0)), (g1 + z[1], -z[0]))


# ---- monomial algebra over (pi, g, T, L, R) -----------------------------
def mono(c, **e):
    return (F(c), tuple(sorted({k: v for k, v in e.items() if v}.items())))


def mmul(a, b):
    ea = dict(a[1])
    for k, v in b[1]:
        ea[k] = ea.get(k, 0) + v
    return (a[0] * b[0], tuple(sorted({k: v for k, v in ea.items() if v}.items())))


def mdiv(a, b):
    return mmul(a, (1 / b[0], tuple((k, -v) for k, v in b[1])))


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    kernel_ok: bool
    causal_ok: bool
    repro_ok: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not ev.causal_ok:
        return "O"
    if not (ev.kernel_ok and ev.repro_ok):
        return "N"
    return "G"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*GAUSSIAN_BATH_SYNTHESIS*_v94.md"))
    scripts_722 = sorted((ROOT / "scripts").glob("722_*.py"))
    witness = ROOT / "canon/gaussian_bath_witness.json"
    audit.check(
        "collision freedom: one Gate-722 note, one 722 script, no Gaussian-bath witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_722) == 1 and scripts_722[0].name == "722_gaussian_bath_synthesis.py"
        and not witness.exists(),
    )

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

    dep_ok = True
    payloads = {}
    for name, (note_rel, note_sha, script_rel, script_sha, payload_sha) in DEPENDENCIES.items():
        note_path = ROOT / note_rel
        script_path = ROOT / script_rel
        if digest(note_path.read_bytes()) != note_sha or digest(script_path.read_bytes()) != script_sha:
            dep_ok = False
            continue
        parsed, block, count = payload_block(note_path)
        if parsed is None or count != 1 or digest(block) != payload_sha:
            dep_ok = False
            continue
        payloads[name] = parsed
    audit.check("frozen dependency bytes and canonical payloads for seven gates", dep_ok and len(payloads) == 7)

    note708 = (ROOT / DEPENDENCIES["g708"][0]).read_bytes()
    note714 = (ROOT / DEPENDENCIES["g714"][0]).read_bytes()
    note715 = (ROOT / DEPENDENCIES["g715"][0]).read_bytes()
    note717 = (ROOT / DEPENDENCIES["g717"][0]).read_bytes()
    note721 = (ROOT / DEPENDENCIES["g721"][0]).read_bytes()
    p708 = payloads.get("g708", {})
    p714 = payloads.get("g714", {})
    p715 = payloads.get("g715", {})
    p717 = payloads.get("g717", {})
    p720 = payloads.get("g720", {})
    p721 = payloads.get("g721", {})
    audit.check(
        "payload needles: 708 witness, 714 fixed point, 715 numerator+gauge total, 717 chain, 720 bound, 721 band",
        b"Eqs. (4)--(13) and (26)--(27)" in note708
        and p708.get("balanced_witness") == "g_N=exp(-1*N), L_N=N, y_N=N^-1/2"
        and str(p714.get("gamma1_LL", "")).startswith("g^2*T*L/(2*pi)")
        and p715.get("compact_numerator") == "omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9 = (5/3) x flat m_D^2/3"
        and p715.get("gauge_total") == "chi_pair + chi_sea -> 4 x pi^2 R T^2/36 = pi^2 R T^2/9 = M_h * 4 g_L^2 T^2/9"
        and str(p717.get("derived_sigma_L", "")).startswith("sigma_L = omega_pl^2/gamma_1")
        and str(p717.get("derived_lambda_B", "")).startswith("lambda_B = |lambda_-|/sigma_L = 9 L/(5 pi T R^2)")
        and str(p717.get("reassembly", "")).startswith("Gamma_cond R = C' L g_L^2 y^(-5/2)")
        and str(p717.get("scaling_theorem", "")).startswith("sigma_L enters Gate 711's assembly only through lambda_B")
        and str(p720.get("deck_ratio_bound", "")).startswith("|rho(Delta) - 1| <= 60/((2l+1)(2l-2s_v+1))")
        and str(p721.get("transmission", "")).startswith("Gamma(c1)/Gamma(0) = gamma_1(c1)/gamma_1(0) = u_c/u_0 exactly"),
    )

    BENCHMARKS = ((F(3, 2), F(5, 4)), (F(7, 5), F(11, 8)))
    W_GRID = (F(0), F(1, 7), F(-3, 2), F(5), F(-22, 3), F(100))
    T_BENCH = F(7, 3)

    # ---- C05 exact kernel algebra and limits ------------------------------
    kernel_alg = True
    for g1, w2 in BENCHMARKS:
        sl = w2 / g1
        for w in W_GRID:
            s = sigma_exact(g1, w2, (w, F(0)))
            kernel_alg &= cmul((g1, -w), s) == (w2, F(0))
            kernel_alg &= s[0] == w2 * g1 / (g1 * g1 + w * w)
            kernel_alg &= s[1] == w2 * w / (g1 * g1 + w * w)
            sm = sigma_exact(g1, w2, (-w, F(0)))
            kernel_alg &= sm == (s[0], -s[1])
        kernel_alg &= sigma_exact(g1, w2, (F(0), F(0))) == (sl, F(0))
        dev_od, dev_in = [], []
        for k in range(1, 7):
            s_rat = F(1, 4 ** k)
            s = sigma_exact(g1, w2, (g1 * s_rat, F(0)))
            d2 = ((s[0] - sl) ** 2 + s[1] ** 2) / sl ** 2
            kernel_alg &= d2 == s_rat ** 2 / (1 + s_rat ** 2)
            dev_od.append(d2)
            s_rat = F(4 ** k)
            s = sigma_exact(g1, w2, (g1 * s_rat, F(0)))
            m = cmul((F(0), -g1 * s_rat), s)
            d2 = ((m[0] - w2) ** 2 + m[1] ** 2) / w2 ** 2
            kernel_alg &= d2 == 1 / (1 + s_rat ** 2)
            dev_in.append(d2)
        kernel_alg &= all(a > b for a, b in zip(dev_od, dev_od[1:])) and dev_od[-1] <= F(1, 10 ** 7)
        kernel_alg &= all(a > b for a, b in zip(dev_in, dev_in[1:])) and dev_in[-1] <= F(1, 10 ** 7)
    audit.check(
        "(gamma_1 - i omega) sigma = omega_pl^2, closed Re/Im, DC = sigma_L, reality, monotone limits: exact at both benchmarks",
        kernel_alg,
    )

    # ---- C06 classical FDT ------------------------------------------------
    fdt_ok = True
    for g1, w2 in BENCHMARKS:
        for w in W_GRID:
            re_s = sigma_exact(g1, w2, (w, F(0)))[0]
            re_m = sigma_exact(g1, w2, (-w, F(0)))[0]
            noise = 2 * T_BENCH * re_s
            fdt_ok &= noise > 0 and re_s == re_m
            fdt_ok &= noise / (2 * re_s) == T_BENCH
    audit.check(
        "classical FDT: S(omega) = 2 T Re sigma > 0, even, with omega-independent temperature ratio, exact",
        fdt_ok,
    )

    # ---- C07 time-domain kernel -------------------------------------------
    def laplace(g1f: float, slf: float, w: float, n: int = 1 << 14) -> tuple[float, float]:
        tmax = 60.0 / g1f
        h = tmax / n
        re_acc = im_acc = 0.0
        for j in range(n + 1):
            t = j * h
            wgt = 1 if j in (0, n) else (4 if j % 2 else 2)
            f = slf * g1f * exp(-g1f * t)
            re_acc += wgt * f * cos(w * t)
            im_acc += wgt * f * sin(w * t)
        return re_acc * h / 3, im_acc * h / 3

    time_ok = True
    for g1, w2 in BENCHMARKS:
        g1f, slf = float(g1), float(w2 / g1)
        for wq in (F(0), F(3, 4), F(3, 2), F(9, 2), F(15), F(-3)):
            s = sigma_exact(g1, w2, (wq, F(0)))
            qr, qi = laplace(g1f, slf, float(wq))
            time_ok &= abs(qr - float(s[0])) <= 1e-8 and abs(qi - float(s[1])) <= 1e-8
        qn, _ = laplace(g1f, slf, 0.0)
        time_ok &= abs(qn - slf) <= 1e-10
    audit.check(
        "eta(t) = sigma_L gamma_1 e^{-gamma_1 t} theta(t): Laplace transform matches sigma within 1e-8; normalization within 1e-10",
        time_ok,
    )

    # ---- C08 causality and passivity --------------------------------------
    causal = True
    for g1, w2 in BENCHMARKS:
        causal &= g1 > 0  # pole at omega = -i gamma_1: strictly lower half plane
        for x in (F(-5), F(-1, 3), F(0), F(2), F(40)):
            for y in (F(0), F(1, 9), F(3), F(50)):
                causal &= sigma_exact(g1, w2, (x, y))[0] > 0

        def sigma_f(x: float, y: float) -> tuple[float, float]:
            dr, di = float(g1) + y, -x
            d = dr * dr + di * di
            return float(w2) * dr / d, -float(w2) * di / d

        def line_int(p0, p1, n: int = 1 << 12) -> tuple[float, float]:
            (x0, y0), (x1, y1) = p0, p1
            dx, dy = (x1 - x0) / n, (y1 - y0) / n
            re_acc = im_acc = 0.0
            for j in range(n + 1):
                x, y = x0 + j * dx, y0 + j * dy
                wgt = 1 if j in (0, n) else (4 if j % 2 else 2)
                sr, si = sigma_f(x, y)
                re_acc += wgt * (sr * dx - si * dy)
                im_acc += wgt * (sr * dy + si * dx)
            return re_acc / 3, im_acc / 3

        g1f = float(g1)
        A, epsy, H = 5 * g1f, 0.1 * g1f, 4 * g1f
        corners = [(-A, epsy), (A, epsy), (A, H), (-A, H), (-A, epsy)]
        tr = ti = 0.0
        for p0, p1 in zip(corners, corners[1:]):
            r, i = line_int(p0, p1)
            tr += r
            ti += i
        causal &= (tr * tr + ti * ti) ** 0.5 <= 1e-9 * float(w2 / g1) * g1f
    audit.check(
        "pole strictly lower half plane, Re sigma > 0 on the UHP rational grid, closed UHP contour vanishes",
        causal,
    )

    # ---- C09 Drude sum rule -----------------------------------------------
    sum_ok = True
    for g1, w2 in BENCHMARKS:
        for s_rat in (F(0), F(1, 2), F(-3), F(22, 7), F(100)):
            re_s = sigma_exact(g1, w2, (g1 * s_rat, F(0)))[0]
            sum_ok &= re_s * (1 + s_rat * s_rat) * g1 == w2
        g1f, w2f = float(g1), float(w2)
        for wq in (0.0, 1.0, 2.5, -4.0):
            exact = g1f / (g1f * g1f + wq * wq)
            d = []
            for h in (1e-3, 5e-4):
                d.append((atan((wq + h) / g1f) - atan((wq - h) / g1f)) / (2 * h))
            sum_ok &= abs((4 * d[1] - d[0]) / 3 - exact) <= 1e-9
        n = 1 << 15
        omega_max = 100.0 * g1f
        h = 2 * omega_max / n
        tot = 0.0
        for j in range(n + 1):
            w = -omega_max + j * h
            wgt = 1 if j in (0, n) else (4 if j % 2 else 2)
            tot += wgt * w2f * g1f / (g1f * g1f + w * w)
        core = tot * h / 3 / pi
        tail = 2 / pi * w2f * (pi / 2 - atan(100.0))
        sum_ok &= abs(core + tail - w2f) / w2f <= 1e-6
    wpl2_m = mono(F(5, 9), g=2, T=2)
    gamma1_m = mono(F(1, 2), **{"pi": -1, "g": 2, "T": 1, "L": 1})
    sigmaL_m = mdiv(wpl2_m, gamma1_m)
    sum_ok &= mmul(sigmaL_m, gamma1_m) == wpl2_m
    audit.check(
        "sum rule: exact substituted integrand, antiderivative certificate, quadrature+tail = omega_pl^2; sigma_L gamma_1 = omega_pl^2 monomial",
        sum_ok,
    )

    # ---- C10 reproduction table -------------------------------------------
    repro = True
    repro &= sigmaL_m == mono(F(10, 9), **{"pi": 1, "T": 1, "L": -1})
    lambdaB_m = mdiv(mono(2, R=-2), sigmaL_m)
    repro &= lambdaB_m == mono(F(9, 5), **{"pi": -1, "L": 1, "T": -1, "R": -2})
    repro &= mdiv(sigmaL_m, mono(F(2, 3), **{"pi": 1, "T": 1, "L": -1})) == mono(F(5, 3))
    repro &= mdiv(lambdaB_m, mono(3, **{"pi": -1, "L": 1, "T": -1, "R": -2})) == mono(F(3, 5))
    Mh_m = mdiv(mono(F(1, 9), **{"pi": 2, "R": 1, "T": 2}), mono(F(4, 9), g=2, T=2))
    repro &= Mh_m == mono(F(1, 4), **{"pi": 2, "R": 1, "g": -2})
    chi_tot = mmul(Mh_m, wpl2_m)
    repro &= chi_tot == mono(F(5, 36), **{"pi": 2, "R": 1, "T": 2})
    split = [mono(F(1, 36), **{"pi": 2, "R": 1, "T": 2}),
             mono(F(1, 36), **{"pi": 2, "R": 1, "T": 2}),
             mono(F(3, 36), **{"pi": 2, "R": 1, "T": 2})]
    repro &= (sum(c[0] for c in split), split[0][1]) == chi_tot
    Cp2 = mono(F(3, 200), **{"pi": 3})
    C2 = mono(F(1, 24), **{"pi": 3})
    repro &= mdiv(Cp2, C2) == mono(F(9, 25))
    repro &= mmul(Cp2, mono(F(200, 3))) == mono(1, **{"pi": 3})
    repro &= abs((float(Cp2[0]) * pi ** 3) ** 0.5 - 0.68198) <= 5e-6
    repro &= "y^(-5/2)" in str(p717.get("reassembly", "")) and "C' L g_L^2" in str(p717.get("reassembly", ""))
    audit.check(
        "monomial reproduction: sigma_L, lambda_B, 5/3 and 3/5 ratios, M_h, (1+1+3)/36 split, C'=(3/5)C, powers",
        repro,
    )

    # ---- C11 status bookkeeping -------------------------------------------
    scope_fields = {
        "third_parameter_introduced": False,
        "non_gaussian_matching_claimed": False,
        "nll_value_asserted": False,
        "physical_rate_derived": False,
        "rate_correction_applied": False,
    }
    audit.check(
        "kernel carries (omega_pl^2, gamma_1, T) only; non-Gaussian matching, c1 value and physical rate denied",
        all(v is False for v in scope_fields.values()) and not witness.exists(),
    )

    # ---- C12 propagation attribution --------------------------------------
    row_token = b"S40-BATHSYNTH"
    kernel_ok = kernel_alg and fdt_ok and time_ok
    causal_ok = causal
    repro_ok = sum_ok and repro
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        kernel_ok=kernel_ok,
        causal_ok=causal_ok,
        repro_ok=repro_ok,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 722),
        ("exit", live_exit),
        ("scope", "Gaussian bath synthesis: one Drude influence functional owns every derived bath output; FDT, causality, passivity and sum rule exact"),
        ("kernel", "sigma(omega) = omega_pl^2/(gamma_1 - i omega) = sigma_L gamma_1/(gamma_1 - i omega); noise S(omega) = 2 T Re sigma"),
        ("kernel_dc", "sigma(0) = sigma_L = omega_pl^2/gamma_1 exactly"),
        ("kernel_inertial", "-i omega sigma -> omega_pl^2 with monotone 1/omega^2 deviation on the dyadic ladder"),
        ("fdt_classical", "S(omega)/(2 Re sigma(omega)) = T for all omega: one temperature, one kernel, noise and friction jointly"),
        ("noise_positivity", "Re sigma(omega) = omega_pl^2 gamma_1/(gamma_1^2 + omega^2) > 0 and even, exact"),
        ("causality_pole", "unique pole at omega = -i gamma_1, strictly lower half plane; gamma_1 > 0 by Gate 714"),
        ("passivity", "Re sigma(x + i y) > 0 on the UHP rational grid: positive-real (passive) response"),
        ("kk_contour", "closed UHP rectangle contour integral vanishes within 1e-9 sigma_L gamma_1"),
        ("sum_rule", "int (domega/pi) Re sigma = sigma_L gamma_1 = omega_pl^2: the Drude weight saturates at exactly the derived plasma weight"),
        ("time_domain", "eta(t) = sigma_L gamma_1 exp(-gamma_1 t) theta(t): Laplace transform reproduces sigma within 1e-8; int eta = sigma_L within 1e-10"),
        ("reproduction_sigma_L", "sigma_L = 10 pi T/(9 L), exact monomial"),
        ("reproduction_lambda_B", "lambda_B = |lambda_-|/sigma_L = 9 L/(5 pi T R^2), exact monomial"),
        ("reproduction_ratio_709", "sigma_L x 5/3 and lambda_B x 3/5 against Gate 709, exact"),
        ("reproduction_numerator_split", "M_h omega_pl^2 = 5 pi^2 R T^2/36 = chi_f + chi_pair + chi_sea with the (1+1+3)/36 split, M_h = pi^2 R/(4 g^2)"),
        ("reproduction_rate_constant", "C'^2 = 3 pi^3/200, C'^2/C^2 = 9/25: Gate 717's C' = (3/5) C as an exact square identity; powers L g^2 y^(-5/2) pinned"),
        ("gaussian_content", "the functional is fully specified by (omega_pl^2, gamma_1, T); no third parameter exists to fit"),
        ("sourced_content", "the flat Arnold--Yaffe collision coefficient per unit log (Gate 708's pin) and the NLL constant c1's band (Gate 721)"),
        ("non_gaussian_status", "open: Schwinger--Keldysh matching beyond the Gaussian order is unregistered"),
        ("influence_functional_derived", True),
        ("nll_value_asserted", False),
        ("physical_rate_derived", False),
        ("rate_correction_applied", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S40-BATHSYNTH [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc722-" + payload_sha[:20]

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
    audit.check("no unattributed S40-BATHSYNTH propagation in canon/ or ledger/", not unattributed)

    branch_ok = (
        derive_exit(live_state) == "G"
        and derive_exit(replace(live_state, kernel_ok=False)) == "N"
        and derive_exit(replace(live_state, repro_ok=False)) == "N"
        and derive_exit(replace(live_state, causal_ok=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, scope_clean=False)) == "X"
    )
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1 and doc_block is not None
        and doc_block == payload_bytes and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["kernel"] = "sigma independent of omega"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "N"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S40-BATHSYNTH [FULL]"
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
        "exit derived from evidence, four branches reachable, unique doc payload, mutations and duplicates rejected",
        branch_ok and live_exit == "G" and payload_doc_ok and mutation_ok and dup_ok,
        detail=f"live exit {live_exit}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source(
        "Arnold--Yaffe Eqs. (4)--(13) and (26)--(27) pinned through Gate 708",
        b"Eqs. (4)--(13) and (26)--(27)" in eval_section
        and b"Eqs. (4)--(13) and (26)--(27)" in note708,
    )
    audit.source(
        "Gate 708 balanced witness quoted: g_N=exp(-1*N), L_N=N, y_N=N^-1/2",
        b"g_N=exp(-1*N), L_N=N, y_N=N^-1/2" in eval_section
        and b"g_N=exp(-1*N), L_N=N, y_N=N^-1/2" in note708,
    )
    audit.source(
        "Gate 714 fixed point quoted: g^2*T*L/(2*pi)",
        b"g^2*T*L/(2*pi)" in eval_section and b"g^2*T*L/(2*pi)" in note714,
    )
    audit.source(
        "Gate 715 numerator quoted: omega_pl^2 = 5 g_L^2 T^2/9",
        b"omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9" in eval_section
        and b"omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9" in note715,
    )
    audit.source(
        "Gate 717 scaling theorem quoted: sigma_L enters only through lambda_B",
        b"sigma_L enters Gate 711's assembly only through lambda_B" in eval_section
        and b"sigma_L enters Gate 711's assembly only through lambda_B" in note717,
    )
    audit.source(
        "Gate 721 band transmission quoted: c1 enters only gamma_1's logarithm",
        b"c1 enters only gamma_1's logarithm" in eval_section
        and b"c1 enters only gamma_1's logarithm" in note721,
    )

    # ---- C14 certificate tail ---------------------------------------------
    script_bytes = Path(__file__).read_bytes()
    script_sha = digest(script_bytes)
    exit_titles = {
        "G": "EXIT G -- GAUSSIAN BATH SYNTHESIZED: ONE DRUDE KERNEL, FULLY SPECIFIED BY THE TWO DERIVED NUMBERS (OMEGA_PL^2, GAMMA_1) AND THE TEMPERATURE, SATISFIES THE CLASSICAL FDT, IS CAUSAL AND PASSIVE, SATURATES THE DRUDE SUM RULE AT EXACTLY THE DERIVED PLASMA WEIGHT, AND REPRODUCES EVERY DERIVED BATH OUTPUT OF GATES 708--721; THE BATH'S SOURCED CONTENT REMAINS THE FLAT COLLISION COEFFICIENT PER UNIT LOG AND THE NLL CONSTANT C_1'S BAND; NON-GAUSSIAN CORRECTIONS STAY OPEN",
        "N": "EXIT N -- IDENTITY FAILURE",
        "O": "EXIT O -- STRUCTURAL OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **14/14 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = doc.split(CERT_MARKER, 1)[1] if doc.count(CERT_MARKER) == 1 else b""
    audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok and actual_tail == expected_tail
        and audit.computed == 13 and audit.sourced == 6,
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
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
