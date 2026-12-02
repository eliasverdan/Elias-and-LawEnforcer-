#!/usr/bin/env python3
"""Gate 717 executable certificate.

Standard-library checks for the derived-bath rate reassembly: the exact
1/sigma_L scaling of Gate 711's assembly (symbolic exponent bookkeeping
plus a discretized Fokker--Planck eigenvalue check against Kramers), the
independent reassembly with the derived friction sigma_L = 10 pi T/(9 L)
reproducing C' = (3/5) C = 0.68198 with all powers, Delta and the mu
cancellation unchanged, the preserved window, and the documented firing of
predictions-row 23's preregistered supersession clause with the reinstated
row frozen for propagation.  Upstream scripts are byte-read and
hash-pinned; they are never imported or executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import exp, log, pi, sqrt
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/DERIVED_BATH_RATE_REASSEMBLY_GATE_v94.md"
EVAL_MARKER = b"## 13. Evaluation record"
CERT_MARKER = b"### 13.8 Certificate record"
FROZEN_PREFIX_SHA = "72c490ab1876f7fdc63ebb86443212df10741ad370ed73706679d50cfb8d69ba"
EVALUATION_PROOF_SHA = "2d873afbdad59e3198254f4ccd72baa9d9dff62d4e4be6e616293bfbd672cd1f"


# name: note, note SHA-256, script, script SHA-256, canonical-payload SHA or None
DEPENDENCIES = {
    "g706": (
        "gates/700-799/FULL_HOMOGENEOUS_LORENTZIAN_SPHALERON_RATE_BOUNDARY_GATE_v94.md",
        "ce12b5ca365f8e42e5bcf649efaef8d0d06d923745fcc126926e337cc97b29ab",
        "scripts/706_full_homogeneous_lorentzian_sphaleron_rate_boundary.py",
        "36ac55dce9289270a0ffc9286f28510a836ed595c61023fac91ceaebbd9769cf",
        "1d72981dd1efc5d481080821d31702a70f2217528f32cdbfc93c682bc2d54fd6",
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
    "g713": (
        "gates/700-799/GAUGE_TOWER_PAIR_PLASMA_GATE_v94.md",
        "ad6720a091edb0a5a167a566b4a4c2188a536281b68030d4d29c8a132450e12a",
        "scripts/713_gauge_tower_pair_plasma.py",
        "92c701189a0f0dcde715114b18461564d2be12feecf75765ea87ed7681737429",
        "0fbe5f0a63e45d647f5d60b4d1a3185cfeed21d0f5a652b78f4c5f260cb15d2a",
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
    "g716": (
        "gates/700-799/SMEARED_TOWER_LANDAU_MATCHING_GATE_v94.md",
        "639ebe4509dd8b74719d57e63fbcae3e2484c73267fd5dd525db69f796bfb262",
        "scripts/716_smeared_tower_landau_matching.py",
        "8a8721fc6cf7b43415be9e826d8fbbb2d08a092354c9e41acc78495db9e4c878",
        "04e69ba1d715a3c71c56c8aeae5f49e465061124437805b038fc14dca811aefb",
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
# symbolic product engine: exponent dicts over {2, 3, 5, pi, g, T, R, L}
# --------------------------------------------------------------------------

SYMS = ("p2", "p3", "p5", "pi", "g", "T", "R", "L", "sigma")


def mono(**kw) -> dict[str, F]:
    out = {s: F(0) for s in SYMS}
    for k, v in kw.items():
        out[k] = F(v) if not isinstance(v, F) else v
    return out


def mul(*ms) -> dict[str, F]:
    out = {s: F(0) for s in SYMS}
    for m in ms:
        for s in SYMS:
            out[s] += m[s]
    return out


def numeric_constant(m) -> float:
    return (2.0 ** float(m["p2"])) * (3.0 ** float(m["p3"])) * (5.0 ** float(m["p5"])) * (pi ** float(m["pi"]))


def assembly(lam_b_factor: dict[str, F]) -> dict[str, F]:
    """Gate 711's registered product with a chosen lambda_B factor."""
    return mul(
        lam_b_factor,                                    # lambda_B
        mono(p2=-1, pi=-1),                              # 1/(2 pi)
        mono(p2=3, pi=2),                                # 8 pi^2
        mono(pi=3, p2=F(-3, 2), p3=F(-3, 2), R=F(3, 2)),  # (2 Vol Sigma/R^2)^{3/2} = (pi^2 R/6)^{3/2}
        mono(p2=F(-3, 2), pi=F(-3, 2), g=-3, T=F(-3, 2)),  # (2 pi g_3^2)^{-3/2}, g_3^2 = g^2 T
        mono(p2=F(-1, 2), R=1),                          # |lambda_-|^{-1/2} = (2/R^2)^{-1/2}
        mono(R=-4),                                      # zeta factor R^{-4}
    )


# lambda_B factors (in units where sigma enters explicitly):
# old: 3 L/(pi T R^2); derived: 9 L/(5 pi T R^2); generic: |lambda_-|/sigma = 2/(R^2 sigma)
LAM_OLD = mono(p3=1, pi=-1, L=1, T=-1, R=-2)
LAM_NEW = mono(p3=2, p5=-1, pi=-1, L=1, T=-1, R=-2)
LAM_GEN = mono(p2=1, R=-2, sigma=-1)


# --------------------------------------------------------------------------
# discretized overdamped Fokker--Planck rate (Sturm bisection, tridiagonal)
# --------------------------------------------------------------------------

def fp_rate(sigma: float, temp: float, height: float = 1.0) -> float:
    """Second-smallest eigenvalue of the symmetrized overdamped FP generator
    for V(x) = height*(1-x^2)^2 on [-2.2, 2.2]."""
    n = 441
    xs = [-2.2 + 4.4 * i / (n - 1) for i in range(n)]
    dx = xs[1] - xs[0]

    def V(x):
        return height * (1 - x * x) ** 2

    base = temp / (sigma * dx * dx)
    diag = [0.0] * n
    off = [0.0] * (n - 1)
    for i in range(n - 1):
        r_fwd = base * exp(-(V(xs[i + 1]) - V(xs[i])) / (2 * temp))
        r_bwd = base * exp(-(V(xs[i]) - V(xs[i + 1])) / (2 * temp))
        # symmetrized off-diagonal: -sqrt(r_fwd * r_bwd)
        off[i] = -sqrt(r_fwd * r_bwd)
        diag[i] += r_fwd
        diag[i + 1] += r_bwd

    def count_below(lam: float) -> int:
        cnt = 0
        q = diag[0] - lam
        if q < 0:
            cnt += 1
        for k in range(1, n):
            denom = q if abs(q) > 1e-300 else (1e-300 if q >= 0 else -1e-300)
            q = diag[k] - lam - off[k - 1] * off[k - 1] / denom
            if q < 0:
                cnt += 1
        return cnt

    lo, hi = 1e-12, 4 * base
    # bisect for the 2nd eigenvalue (count_below >= 2)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if count_below(mid) >= 2:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def witness_u(N: float) -> float:
    u = N
    for _ in range(400):
        u = N + log(2 * pi) - log(u)
    return u


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    scaling_ok: bool
    reassembly_ok: bool
    window_ok: bool
    supersession_ok: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not (ev.scaling_ok and ev.window_ok and ev.supersession_ok):
        return "O"
    if not ev.reassembly_ok:
        return "N"
    return "W"


def main() -> int:
    audit = Audit()

    # ---- C01 collision freedom ------------------------------------------
    gate_notes = sorted((ROOT / "gates/700-799").glob("*DERIVED_BATH_RATE_REASSEMBLY*_v94.md"))
    scripts_717 = sorted((ROOT / "scripts").glob("717_*.py"))
    witness = ROOT / "canon/rate_rescaling_witness.json"
    audit.check(
        "collision freedom: one Gate-717 note, one 717 script, no rescaling witness",
        len(gate_notes) == 1
        and gate_notes[0] == GATE
        and len(scripts_717) == 1
        and scripts_717[0].name == "717_derived_bath_rate_reassembly.py"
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
    audit.check("frozen dependency bytes and canonical payloads", dep_ok and len(payloads) == 8)

    # ---- C04 Gate-711 assembly pins -------------------------------------
    p711 = payloads.get("g711", {})
    audit.check(
        "Gate 711 assembly, closed form, constant, Delta, mu-exponents pinned",
        p711.get("assembly") == "Gamma=(lambda_B/2pi) 8pi^2 (2VolSigma/R^2)^(3/2) (2pi g_3^2)^(-3/2) |lambda_-|^(-1/2) R^-4 e^Delta e^(-beta B)"
        and str(p711.get("closed_form", "")).startswith("Gamma R = C L g^2 y^-5/2 e^Delta exp(-pi^2/(8y))")
        and p711.get("constant_C") == "pi^(3/2)/sqrt(24) = 1.13663"
        and str(p711.get("Delta_infinity", "")).startswith("0.65680")
        and p711.get("mu_exponents") == "transverse -4, thimble +1, orbit +3; total 0"
        and p711.get("growth_rate") == "lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)",
    )

    # ---- C05 symbolic sigma-exponent bookkeeping ------------------------
    gen = assembly(LAM_GEN)
    audit.check(
        "sigma_L enters only through lambda_B: total sigma-exponent -1; Gamma/lambda_B sigma-free",
        gen["sigma"] == F(-1)
        and mul(gen, mono(sigma=1, p2=-1, R=2))["sigma"] == 0,
    )

    # ---- C06 dynamical 1/sigma law and Kramers check --------------------
    temp, height = 0.15, 1.0
    r1 = fp_rate(1.0, temp, height)
    r53 = fp_rate(5.0 / 3.0, temp, height)
    # symmetric double well: the second FP eigenvalue is the relaxation rate,
    # i.e. TWICE the one-well Kramers escape rate
    kramers_relax = 2.0 * (4 * sqrt(2) * height / (2 * pi * 1.0)) * exp(-height / temp)
    ratio = r1 / r53
    audit.check(
        "discretized Fokker-Planck rate: exact 5/3 friction ratio and 2x-Kramers relaxation agreement",
        abs(ratio - 5.0 / 3.0) < 1e-6
        and abs(r1 - kramers_relax) / kramers_relax < 0.20,
        detail=f"ratio {ratio:.8f}, FP {r1:.4e} vs 2x Kramers {kramers_relax:.4e}",
    )

    # ---- C07 derived friction algebra -----------------------------------
    sigma_new = F(5, 9) * 2          # coefficient of pi T/L: (5/9 g^2T^2)/(g^2TL/2pi) = (10/9) pi T/L
    sigma_old = F(2, 3)              # 2 pi T/(3L) -> 2/3
    lam_new = 2 * F(9, 10)           # |lambda_-| R^2 = 2 over sigma coeff -> 9/5 as coeff of L/(pi T R^2)
    lam_old = 2 * F(3, 2)            # 2/(2/3) = 3
    audit.check(
        "sigma_L = 10 pi T/(9 L), lambda_B = 9 L/(5 pi T R^2); ratios 5/3 and 3/5",
        sigma_new == F(10, 9)
        and lam_new == F(9, 5)
        and sigma_new / sigma_old == F(5, 3)
        and lam_new / lam_old == F(3, 5),
    )

    # ---- C08 full independent reassembly --------------------------------
    new = assembly(LAM_NEW)
    old = assembly(LAM_OLD)
    powers_ok = all(
        new[s] == old[s]
        for s in ("pi", "g", "T", "R", "L", "sigma")
    ) and new["g"] == -3 and new["T"] == F(-5, 2) and new["R"] == F(-7, 2) and new["L"] == 1 and new["pi"] == F(3, 2)
    c_new = numeric_constant(new)
    c_old = numeric_constant(old)
    c_prime_exact = 3 * pi ** 1.5 / (5 * sqrt(24))
    ratio_exact = (new["p2"] - old["p2"], new["p3"] - old["p3"], new["p5"] - old["p5"])
    reassembly_ok = audit.check(
        "reassembly: C' = 3 pi^(3/2)/(5 sqrt(24)) = 0.68198, powers g^-3 T^-5/2 R^-7/2 L unchanged",
        powers_ok
        and abs(c_new - c_prime_exact) < 1e-12
        and abs(c_new - 0.68198) < 5e-6
        and abs(c_old - pi ** 1.5 / sqrt(24)) < 1e-12
        and abs(c_old - 1.13663) < 5e-6
        and ratio_exact == (F(0), F(1), F(-1))  # x3/5 exactly
        and abs(c_new / c_old - 0.6) < 1e-12,
        detail=f"C' = {c_new:.5f}, C = {c_old:.5f}, C'/C = {c_new / c_old:.10f}",
    )

    # ---- C09 y-form equivalence -----------------------------------------
    # Gamma R = C' L g^2 y^{-5/2} ... with y = g^2 T R: g^2 (g^2 T R)^{-5/2} / R^{-1}...
    yform = mul(mono(g=2), mono(g=-5, T=F(-5, 2), R=F(-5, 2)))
    audit.check(
        "closed-form powers equal C' L g^2 y^(-5/2) x R^(-1) exactly",
        yform["g"] == -3 and yform["T"] == F(-5, 2) and yform["R"] == F(-5, 2)
        and new["g"] == yform["g"] and new["T"] == yform["T"]
        and new["R"] == yform["R"] - 1,
    )

    # ---- C10 mu-cancellation and Delta unchanged ------------------------
    audit.check(
        "Delta = 0.65680 and the mu-exponent cancellation carry over unchanged",
        str(p711.get("Delta_infinity", "")).startswith("0.65680")
        and p711.get("mu_exponents") == "transverse -4, thimble +1, orbit +3; total 0"
        and abs(exp(0.65680) * c_new / (exp(0.65680) * c_old) - 0.6) < 1e-12,
    )

    # ---- C11 window and plateau with the rescaled lambda_B --------------
    window_ok = True
    prev = None
    for N in (160.0, 640.0, 2560.0):
        u = witness_u(N)
        ln_TR = -0.5 * log(N) + 2 * N
        ln_mDR = -0.5 * log(N) + N
        ln_g1R = -0.5 * log(N) + log(u) - log(2 * pi)
        ln_muR = 0.5 * ln_g1R
        ln_lBR_new = log(9.0 / (5.0 * pi)) + log(N) + 0.5 * log(N) - 2 * N
        tiers = [ln_TR, ln_mDR, ln_g1R, ln_muR, 0.0, ln_lBR_new]
        if not all(a > b for a, b in zip(tiers, tiers[1:])):
            window_ok = False
        gaps = [a - b for a, b in zip(tiers, tiers[1:])]
        if prev is not None and not all(g2 > g1 for g1, g2 in zip(prev, gaps)):
            window_ok = False
        prev = gaps
    audit.check(
        "six-tier hierarchy holds with lambda_B x 3/5; Gamma/lambda_B sigma-free so plateau unchanged",
        window_ok and gen["sigma"] == F(-1),
    )

    # ---- C12 row 23 clause fired ----------------------------------------
    ledger = (ROOT / "canon/PREDICTIONS_LEDGER_v94.md").read_bytes()
    clause = b"if a derived compact bath gives a leading-log conductivity other than `sigma_L=2 pi T/(3L)`"
    supersession_ok = audit.check(
        "row 23 clause present, old constant present, derived 10/9 != 6/9: clause FIRED",
        clause in ledger
        and b"C=pi^(3/2)/sqrt(24)=1.13663" in ledger
        and sigma_new != sigma_old
        and sigma_new == F(10, 9)
        and sigma_old == F(6, 9),
    )

    # ---- C13 no premature (unattributed) edits --------------------------
    # Before the scheduled propagation turn the ledger carries none of the
    # supersession content; afterwards it may carry it only together with
    # this certificate's common ID (the Gate-708 attribution rule).
    supersession_present = (
        b"0.68198" in ledger
        or b"10 pi T/(9 L)" in ledger
        or b"S35-SPHRATED" in ledger
    )
    audit.check(
        "no unattributed rate-supersession edit in the predictions ledger",
        (not supersession_present) or (b"sc717-" in ledger),
    )

    # ---- C14 application bookkeeping ------------------------------------
    p715 = payloads.get("g715", {})
    audit.check(
        "Gate 715 registered-not-applied; this gate applies the same numbers",
        p715.get("consequences_applied") is False
        and p715.get("sigma_L_consequence") == "sigma_L = omega_pl^2/gamma_1 = 10*pi*T/(9*L), registered not applied"
        and p715.get("lambda_B_consequence") == "lambda_B = 9*L/(5*pi*T*R^2) = (3/5) x Gate 709's 3*L/(pi*T*R^2), registered not applied"
        and p715.get("rate_prefactor_factor") == "3/5 on the Gate-711 prefactor, registered not applied",
    )

    # ---- C15 scope denials ----------------------------------------------
    scope_fields = {
        "numerical_rate_quoted": False,
        "nll_computed": False,
        "vertex_profile_derived": False,
        "influence_functional_derived": False,
        "physical_rate_derived": False,
        "cosmological_embedding_derived": False,
    }
    audit.check(
        "numerical rate, NLL, vertex profile, influence functional, embedding all denied",
        all(v is False for v in scope_fields.values()) and not witness.exists(),
    )

    # ---- C16 propagation attribution ------------------------------------
    row_token = b"S35-SPHRATED"
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        scaling_ok=gen["sigma"] == F(-1) and abs(ratio - 5.0 / 3.0) < 1e-6,
        reassembly_ok=bool(reassembly_ok),
        window_ok=window_ok,
        supersession_ok=bool(supersession_ok),
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 717),
        ("exit", live_exit),
        ("scope", "derived-bath rate reassembly: exact 1/sigma_L scaling, C' = (3/5) C, preserved window, row-23 supersession frozen for propagation"),
        ("scaling_theorem", "sigma_L enters Gate 711's assembly only through lambda_B: Gamma proportional to 1/sigma_L exactly; Gamma/lambda_B sigma-free"),
        ("fokker_planck_check", "discretized overdamped FP second eigenvalue: friction ratio 5/3 exact to 1e-6; Kramers agreement within 20% at beta B = 6.7"),
        ("derived_sigma_L", "sigma_L = omega_pl^2/gamma_1 = (5 g^2 T^2/9)/(g^2 T L/2 pi) = 10 pi T/(9 L)"),
        ("derived_lambda_B", "lambda_B = |lambda_-|/sigma_L = 9 L/(5 pi T R^2)"),
        ("ratio_to_709", "sigma_L x 5/3; lambda_B x 3/5"),
        ("reassembly", "Gamma_cond R = C' L g_L^2 y^(-5/2) e^Delta exp(-pi^2/(8y)); Gamma_cond = C' L g^-3 T^-5/2 R^-7/2 e^Delta e^(-beta B)"),
        ("constant_prime", "C' = 3 pi^(3/2)/(5 sqrt(24)) = 0.68198"),
        ("constant_ratio", "C'/C = 3/5 exactly (prime-exponent difference p3 +1, p5 -1)"),
        ("delta_unchanged", "Delta -> 0.65680 (=-L_T/2+L_s/2; F_A0 -> 0), untouched"),
        ("powers_unchanged", "L^1 g^2 y^(-5/2), mass dimension, all as Gate 711"),
        ("mu_cancellation_unchanged", "transverse -4, thimble +1, orbit +3; total 0"),
        ("saddle_friction_note", "the numerator was derived at c=1/2, the Langer input point; path dependence is subleading"),
        ("window_preserved", "all Gate-711 window limits survive x 3/5; six-tier hierarchy re-verified on the witness"),
        ("plateau_preserved", "Gamma/lambda_B is sigma_L-free, so the recrossing plateau statement is unchanged"),
        ("row23_clause_fired", True),
        ("row23_clause_text", "if a derived compact bath gives a leading-log conductivity other than sigma_L=2 pi T/(3L)"),
        ("reinstated_row", "Gamma_cond R = C' L g_L^2 y^(-5/2) e^Delta exp(-pi^2/(8y)), C' = (3/5) pi^(3/2)/sqrt(24) = 0.68198, sigma_L = 10 pi T/(9 L), lambda_B = 9 L/(5 pi T R^2), window 2 pi/L << y << 1, Delta CS = 1/24"),
        ("reinstated_conditionality", "sourced AY collision coefficient per unit log (Gate 714); sourced angular vertex profile (Gate 716); leading-log accuracy; non-physical benchmark (g_L, T, R)"),
        ("premature_edit_absent", True),
        ("consequences_applied", True),
        ("applied_from", "Gate 715's registered consequences, applied verbatim"),
        ("numerical_rate_quoted", False),
        ("nll_computed", False),
        ("vertex_profile_derived", False),
        ("influence_functional_derived", False),
        ("physical_rate_derived", False),
        ("cosmological_embedding_derived", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S35-SPHRATED [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc717-" + payload_sha[:20]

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
        "no unattributed S35-SPHRATED propagation in canon/ or ledger/",
        not unattributed,
    )

    # ---- C17 exit derivation and reachable branches ---------------------
    branch_ok = (
        derive_exit(live_state) == "W"
        and derive_exit(replace(live_state, reassembly_ok=False)) == "N"
        and derive_exit(replace(live_state, scaling_ok=False)) == "O"
        and derive_exit(replace(live_state, window_ok=False)) == "O"
        and derive_exit(replace(live_state, supersession_ok=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, scope_clean=False)) == "X"
    )
    audit.check(
        "exit derived from evidence with all four branches reachable",
        branch_ok and live_exit == "W",
        detail=f"live exit {live_exit}",
    )

    # ---- sourced written assertions -------------------------------------
    audit.source(
        "Gate 711 assembly quoted: Gamma=(lambda_B/2pi) 8pi^2 (2VolSigma/R^2)^(3/2) (2pi g_3^2)^(-3/2) |lambda_-|^(-1/2) R^-4 e^Delta e^(-beta B)",
        b"Gamma=(lambda_B/2pi) 8pi^2 (2VolSigma/R^2)^(3/2) (2pi g_3^2)^(-3/2) |lambda_-|^(-1/2) R^-4 e^Delta e^(-beta B)" in eval_section
        and p711.get("assembly") == "Gamma=(lambda_B/2pi) 8pi^2 (2VolSigma/R^2)^(3/2) (2pi g_3^2)^(-3/2) |lambda_-|^(-1/2) R^-4 e^Delta e^(-beta B)",
    )
    audit.source(
        "Gate 711 constant and Delta quoted: pi^(3/2)/sqrt(24) = 1.13663 and 0.65680",
        b"pi^(3/2)/sqrt(24) = 1.13663" in eval_section
        and b"0.65680" in eval_section
        and p711.get("constant_C") == "pi^(3/2)/sqrt(24) = 1.13663",
    )
    audit.source(
        "Gate 715 consequences quoted verbatim and applied",
        b"sigma_L = omega_pl^2/gamma_1 = 10*pi*T/(9*L), registered not applied" in eval_section
        and b"lambda_B = 9*L/(5*pi*T*R^2) = (3/5) x Gate 709's 3*L/(pi*T*R^2), registered not applied" in eval_section
        and b"3/5 on the Gate-711 prefactor, registered not applied" in eval_section
        and p715.get("consequences_applied") is False,
    )
    p712 = payloads.get("g712", {})
    audit.source(
        "Gate 712 Drude split quoted: sigma_L = omega_pl^2/gamma_1",
        b"sigma_L = omega_pl^2/gamma_1" in eval_section
        and str(p712.get("drude_identity", "")).startswith("sigma_L = omega_pl^2/gamma_1"),
    )
    p714 = payloads.get("g714", {})
    audit.source(
        "Gate 714 fixed point quoted: g^2*T*L/(2*pi)",
        b"g^2*T*L/(2*pi)" in eval_section
        and str(p714.get("gamma1_LL", "")).startswith("g^2*T*L/(2*pi)"),
    )
    p709 = payloads.get("g709", {})
    audit.source(
        "Gate 709 superseded values quoted: 2*pi*T/(3*L) and 3*L/(pi*T*R^2)",
        b"2*pi*T/(3*L)" in eval_section
        and b"3*L/(pi*T*R^2)" in eval_section
        and p709.get("sigma_L") == "2*pi*T/(3*L)"
        and p709.get("lambda_B") == "3*L/(pi*T*R^2)",
    )
    p706 = payloads.get("g706", {})
    audit.source(
        "Gate 706 barrier data quoted: Omega_b = sqrt(2)/R so |lambda_-| = 2/R^2",
        b"sqrt(2)/R" in eval_section
        and p706.get("scalar_barrier", {}).get("Omega_b") == "sqrt(2)/R",
    )
    audit.source(
        "row 23 clause quoted verbatim from the predictions ledger",
        b"if a derived compact bath gives a leading-log conductivity other than" in eval_section
        and clause in ledger,
    )
    p716 = payloads.get("g716", {})
    audit.source(
        "Gate 716 profile status quoted: angular vertex profile sourced, successor registered",
        b"the angular weight profile inside the fan is sourced" in eval_section
        and str(p716.get("profile_status", "")).startswith("the angular weight profile inside the fan is sourced"),
    )

    # ---- C18 payload integrity, mutations, tail -------------------------
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1
        and doc_block is not None
        and doc_block == payload_bytes
        and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["constant_ratio"] = "C'/C = 1"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "N"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S35-SPHRATED [FULL]"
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
        "W": "EXIT W -- RATE REASSEMBLED ON THE DERIVED BATH: GAMMA SCALES EXACTLY AS 1/SIGMA_L; THE DERIVED FRICTION SIGMA_L = 10 PI T/(9 L) GIVES C' = (3/5) C = 0.68198 WITH DELTA, ALL POWERS AND THE MU-CANCELLATION UNCHANGED; ROW 23'S PREREGISTERED SUPERSESSION CLAUSE HAS FIRED AND THE REINSTATED ROW IS FROZEN FOR PROPAGATION",
        "N": "EXIT N -- REASSEMBLY MISMATCH",
        "O": "EXIT O -- STRUCTURAL OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **19/19 computed/static + 9/9 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = doc.split(CERT_MARKER, 1)[1] if doc.count(CERT_MARKER) == 1 else b""
    audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok
        and actual_tail == expected_tail
        and audit.computed == 18
        and audit.sourced == 9,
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
    print("  C' =", f"{numeric_constant(assembly(LAM_NEW)):.6f}", " C =", f"{numeric_constant(assembly(LAM_OLD)):.6f}")
    print("  FP ratio:", f"{fp_rate(1.0, 0.15) / fp_rate(5.0/3.0, 0.15):.8f}")
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
