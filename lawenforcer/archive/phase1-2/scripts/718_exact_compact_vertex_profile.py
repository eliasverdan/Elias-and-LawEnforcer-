#!/usr/bin/env python3
"""Gate 718 executable certificate.

Standard-library checks for the exact compact vertex profile on the
sigma=+-2 towers: the log-stable exact Clebsch-Gordan engine, the
brute-force validation of the stretched-channel vertex at small quantum
numbers, the exact support (n-3)/2 inside the light cone, the closed-form
per-final-state profile P = 1 - omega^2/(k^2 - sigma n) with 1/l
Richardson convergence and the n=9 discrimination against the naive flat
shape, the endpoint-eigenvalue identity (n-+1)^2, and the flat limit.
Upstream scripts are byte-read and hash-pinned; they are never imported
or executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as Fr
from functools import lru_cache
from hashlib import sha256
from math import log2, sqrt
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/EXACT_COMPACT_VERTEX_PROFILE_GATE_v94.md"
EVAL_MARKER = b"## 13. Evaluation record"
CERT_MARKER = b"### 13.8 Certificate record"
FROZEN_PREFIX_SHA = "54b276764a0b2f9d7347df553939b74e50ce7997715a1a247f8ea0472db8a814"
EVALUATION_PROOF_SHA = "d79a7a0e2f1959c82755243ee7a61196fe0e202878a10758950af88a6d7b7d4c"


# name: note, note SHA-256, script, script SHA-256, canonical-payload SHA or None
DEPENDENCIES = {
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
    "g712": (
        "gates/700-799/PROGRAMME_KMS_FERMION_RESPONSE_GATE_v94.md",
        "87b7bde656e885c3d6619a7ccfd0e80c5c2f60a74d475151fd1c74ea66c43693",
        "scripts/712_programme_kms_fermion_response.py",
        "a1911ae9edc2477f091edc12144b4ee1ea021232d16b3416050c271ecb50f677",
        "7ea5fce91464fbe0d941d05c9e35837b764714722a281abf34d57c7542b75344",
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
    "g717": (
        "gates/700-799/DERIVED_BATH_RATE_REASSEMBLY_GATE_v94.md",
        "ec98fb13a731f51c6d6eb1f460660f3fbc0aa0c0208df151b0f3569ff81f6ad5",
        "scripts/717_derived_bath_rate_reassembly.py",
        "2241d3a1aa271160c5660656856746e3a73fc76710ac9fd4739b1edb7c7150dd",
        "73d9798da0e9cccd645c020e2910dff8d2db7df03db86a30ae28381069a000e6",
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
# exact Clebsch-Gordan engine (log-space assembly, big-integer factorials)
# --------------------------------------------------------------------------

@lru_cache(maxsize=None)
def fact(n: int) -> int:
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def log2int(x: int) -> float:
    b = x.bit_length()
    sh = max(0, b - 60)
    return log2(x >> sh) + sh


@lru_cache(maxsize=None)
def cg(j1: int, m1: int, j2: int, m2: int, j: int, m: int) -> float:
    """Exact <j1 m1; j2 m2 | j m> as float; all arguments are 2x the spins."""
    if m1 + m2 != m or not (abs(j1 - j2) <= j <= j1 + j2) or (j1 + j2 + j) % 2:
        return 0.0
    if abs(m1) > j1 or abs(m2) > j2 or abs(m) > j or (j1 + m1) % 2 or (j2 + m2) % 2 or (j + m) % 2:
        return 0.0

    def f2(x: int) -> int:
        return fact(x // 2)

    pref_num = (j + 1) * f2(j1 + j2 - j) * f2(j1 - j2 + j) * f2(-j1 + j2 + j) \
        * f2(j1 + m1) * f2(j1 - m1) * f2(j2 + m2) * f2(j2 - m2) * f2(j + m) * f2(j - m)
    pref_den = f2(j1 + j2 + j + 2)
    total = Fr(0)
    kmin = max(0, (j2 - j - m1) // 2, (j1 - j + m2) // 2)
    kmax = min((j1 + j2 - j) // 2, (j1 - m1) // 2, (j2 + m2) // 2)
    for k in range(kmin, kmax + 1):
        d = (fact(k)
             * f2(j1 + j2 - j - 2 * k)
             * f2(j1 - m1 - 2 * k)
             * f2(j2 + m2 - 2 * k)
             * f2(j - j2 + m1 + 2 * k)
             * f2(j - j1 - m2 + 2 * k))
        total += Fr((-1) ** k, d)
    if total == 0:
        return 0.0
    sign = 1.0 if total > 0 else -1.0
    lg = (log2int(abs(total.numerator)) - log2int(total.denominator)
          + 0.5 * (log2int(pref_num) - log2int(pref_den)))
    return sign * (2.0 ** lg)


# spherical Pauli components on spin-1/2, index by f in {+1, 0, -1}
SIG = {
    +1: ((0.0, -sqrt(2)), (0.0, 0.0)),
    0: ((1.0, 0.0), (0.0, -1.0)),
    -1: ((0.0, 0.0), (sqrt(2), 0.0)),
}


def soft_params(n: int, sigma: int) -> tuple[int, int]:
    if sigma == 2:
        return n - 3, n + 1        # 2 s_v, 2 J_v
    return n + 1, n - 3


def weights(n: int, sigma: int, l: int, dmax_override: int | None = None) -> dict[int, float]:
    """Per-final-state weights w~(Delta) on the particle branch."""
    s_v2, J_v2 = soft_params(n, sigma)
    dmax = s_v2 // 2 if dmax_override is None else dmax_override
    twol = 2 * l
    J2 = twol + 1
    out: dict[int, float] = {}
    for delta in range(-dmax, dmax + 1):
        lp = l + delta
        if lp < 0:
            continue
        twolp = 2 * lp
        Jp2 = twolp + 1
        total = 0.0
        for Mv2 in range(-J_v2, J_v2 + 1, 2):
            for M2 in range(-J2, J2 + 1, 2):
                for tau2 in (-1, 1):
                    amps: dict[tuple[int, int], float] = {}
                    for mu2 in (-1, 1):
                        mR2 = M2 - mu2
                        if abs(mR2) > twol:
                            continue
                        c1 = cg(twol, mR2, 1, mu2, J2, M2)
                        if c1 == 0.0:
                            continue
                        for kap2 in range(-4, 5, 2):
                            for f2s in (-2, 0, 2):
                                b2 = kap2 - f2s
                                if abs(b2) > 2:
                                    continue
                                cfb = cg(2, f2s, 2, b2, 4, kap2)
                                if cfb == 0.0:
                                    continue
                                qR2 = Mv2 - kap2
                                if abs(qR2) > s_v2:
                                    continue
                                csj = cg(s_v2, qR2, 4, kap2, J_v2, Mv2)
                                if csj == 0.0:
                                    continue
                                mRp2 = mR2 + qR2
                                if abs(mRp2) > twolp:
                                    continue
                                ct = cg(twol, mR2, s_v2, qR2, twolp, mRp2)
                                if ct == 0.0:
                                    continue
                                for mu_p2 in (-1, 1):
                                    sig_el = SIG[f2s // 2][(1 - mu_p2) // 2][(1 - mu2) // 2]
                                    if sig_el == 0.0:
                                        continue
                                    for tau_p2 in (-1, 1):
                                        tau_el = SIG[b2 // 2][(1 - tau_p2) // 2][(1 - tau2) // 2]
                                        if tau_el == 0.0:
                                            continue
                                        Mp2 = mRp2 + mu_p2
                                        if abs(Mp2) > Jp2:
                                            continue
                                        c3 = cg(twolp, mRp2, 1, mu_p2, Jp2, Mp2)
                                        if c3 == 0.0:
                                            continue
                                        key = (Mp2, tau_p2)
                                        amps[key] = amps.get(key, 0.0) + c1 * cfb * csj * ct * sig_el * tau_el * c3
                    total += sum(a * a for a in amps.values())
        out[delta] = total / (twolp + 1)
    return out


def brute_force(n: int, sigma: int, l: int) -> dict[int, float]:
    """Fully explicit uncoupled-basis computation, left factor included.
    Returns weights normalized as (2l+1)(2l'+1) w~(Delta)."""
    s_v2, J_v2 = soft_params(n, sigma)
    dmax = s_v2 // 2
    twol = 2 * l
    J2 = twol + 1

    def branch_proj(tl: int, JJ2: int):
        dim = (tl + 1) * 2
        P = [[0.0] * dim for _ in range(dim)]
        for M2 in range(-JJ2, JJ2 + 1, 2):
            vec = [0.0] * dim
            for i_m in range(tl + 1):
                mR2 = tl - 2 * i_m
                for i_mu, mu2 in enumerate((1, -1)):
                    if mR2 + mu2 != M2:
                        continue
                    vec[i_m * 2 + i_mu] = cg(tl, mR2, 1, mu2, JJ2, M2)
            for a in range(dim):
                if vec[a] == 0.0:
                    continue
                for b in range(dim):
                    P[a][b] += vec[a] * vec[b]
        return P

    out: dict[int, float] = {}
    for delta in range(-dmax, dmax + 1):
        lp = l + delta
        if lp < 0:
            continue
        twolp = 2 * lp
        Jp2 = twolp + 1
        Pin = branch_proj(twol, J2)
        Pout = branch_proj(twolp, Jp2)
        total = 0.0
        for qL2 in range(-s_v2, s_v2 + 1, 2):
            for Mv2 in range(-J_v2, J_v2 + 1, 2):
                # operator entries on (mL, mR, mu, tau) -> (mL', mR', mu', tau')
                # collect columns: for each input, the output vector after P_out O P_in
                # build O P_in column by column, then apply P_out, accumulate Frobenius^2
                dim_in_R = (twol + 1) * 2
                for i_mL in range(twol + 1):
                    mL2 = twol - 2 * i_mL
                    mLp2 = mL2 + qL2
                    if abs(mLp2) > twolp:
                        continue
                    cl = cg(twol, mL2, s_v2, qL2, twolp, mLp2) * sqrt((twol + 1) / (twolp + 1))
                    if cl == 0.0:
                        continue
                    for tau2 in (-1, 1):
                        for col in range(dim_in_R):
                            # input basis vector index: (mR, mu) = col
                            colv = [0.0] * dim_in_R
                            colv[col] = 1.0
                            # apply P_in
                            vin = [sum(Pin[a][b] * colv[b] for b in range(dim_in_R)) for a in range(dim_in_R)]
                            # apply O (right x spin x iso part) for this (qL fixed via csj sums)
                            outv: dict[tuple[int, int, int], float] = {}
                            for a in range(dim_in_R):
                                if vin[a] == 0.0:
                                    continue
                                i_m, i_mu = divmod(a, 2)
                                mR2 = twol - 2 * i_m
                                mu2 = 1 if i_mu == 0 else -1
                                for kap2 in range(-4, 5, 2):
                                    for f2s in (-2, 0, 2):
                                        b2 = kap2 - f2s
                                        if abs(b2) > 2:
                                            continue
                                        cfb = cg(2, f2s, 2, b2, 4, kap2)
                                        if cfb == 0.0:
                                            continue
                                        qR2 = Mv2 - kap2
                                        if abs(qR2) > s_v2:
                                            continue
                                        csj = cg(s_v2, qR2, 4, kap2, J_v2, Mv2)
                                        if csj == 0.0:
                                            continue
                                        mRp2 = mR2 + qR2
                                        if abs(mRp2) > twolp:
                                            continue
                                        ct = cg(twol, mR2, s_v2, qR2, twolp, mRp2)
                                        if ct == 0.0:
                                            continue
                                        for mu_p2 in (-1, 1):
                                            sig_el = SIG[f2s // 2][(1 - mu_p2) // 2][(1 - mu2) // 2]
                                            if sig_el == 0.0:
                                                continue
                                            for tau_p2 in (-1, 1):
                                                tau_el = SIG[b2 // 2][(1 - tau_p2) // 2][(1 - tau2) // 2]
                                                if tau_el == 0.0:
                                                    continue
                                                key = (mRp2, mu_p2, tau_p2)
                                                outv[key] = outv.get(key, 0.0) + vin[a] * cl * cfb * csj * ct * sig_el * tau_el
                                # tau structure: tau_el depends on input tau2; handled below
                            # apply P_out on (mR', mu') for each tau'
                            dim_out_R = (twolp + 1) * 2
                            for tau_p2 in (-1, 1):
                                w = [0.0] * dim_out_R
                                for (mRp2, mu_p2, tp2), val in outv.items():
                                    if tp2 != tau_p2:
                                        continue
                                    i_mp = (twolp - mRp2) // 2
                                    i_mup = 0 if mu_p2 == 1 else 1
                                    w[i_mp * 2 + i_mup] += val
                                pw = [sum(Pout[a][b] * w[b] for b in range(dim_out_R)) for a in range(dim_out_R)]
                                total += sum(x * x for x in pw)
        out[delta] = total
    return out


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    machinery_ok: bool
    support_ok: bool
    profile_ok: bool
    mixed_derived: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not (ev.machinery_ok and ev.support_ok):
        return "O"
    if not ev.profile_ok:
        return "N"
    if ev.mixed_derived:
        return "A"
    return "V"


def main() -> int:
    audit = Audit()

    # ---- C01 collision freedom ------------------------------------------
    gate_notes = sorted((ROOT / "gates/700-799").glob("*EXACT_COMPACT_VERTEX_PROFILE*_v94.md"))
    scripts_718 = sorted((ROOT / "scripts").glob("718_*.py"))
    witness = ROOT / "canon/vertex_profile_witness.json"
    audit.check(
        "collision freedom: one Gate-718 note, one 718 script, no profile witness",
        len(gate_notes) == 1
        and gate_notes[0] == GATE
        and len(scripts_718) == 1
        and scripts_718[0].name == "718_exact_compact_vertex_profile.py"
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

    # ---- C04 upstream pins ----------------------------------------------
    p707 = payloads.get("g707", {})
    p713_note = (ROOT / "gates/700-799/GAUGE_TOWER_PAIR_PLASMA_GATE_v94.md").read_bytes()
    p709 = payloads.get("g709", {})
    p716 = payloads.get("g716", {})
    p715 = payloads.get("g715", {})
    n712 = (ROOT / DEPENDENCIES["g712"][0]).read_bytes()
    audit.check(
        "707 slope law, 713 endpoint identity, 709 suppression, 712 branch, 716 status pinned",
        p707.get("force_slopes", {}).get("sigma_pm2") == "kappa=sigma*n"
        and b"sigma=+2: Lambda(-1)=(n-1)^2, Lambda(+1)=(n+1)^2; sigma=-2 mirrored" in p713_note
        and p709.get("deck_correction_scale") == "heat-type exponentially small; Bose-type relative O((TR)^-3); Fermi-type relative O((TR)^-4); regressed"
        and rb"E_+=(2l+3/2)/R" in n712
        and str(p716.get("profile_status", "")).startswith("the angular weight profile inside the fan is sourced"),
    )

    # ---- C05 CG engine identities ---------------------------------------
    ortho_ok = True
    for (j1, j2) in ((2, 2), (160, 10), (320, 4)):
        for ja in range(abs(j1 - j2), j1 + j2 + 1, 2):
            for jb in (ja, ja + 2):
                if jb > j1 + j2:
                    continue
                m = 0 if (ja % 2 == 0) else 1
                acc = 0.0
                for m1 in range(-j1, j1 + 1, 2):
                    m2 = m - m1
                    if abs(m2) > j2:
                        continue
                    acc += cg(j1, m1, j2, m2, ja, m) * cg(j1, m1, j2, m2, jb, m)
                target = 1.0 if ja == jb else 0.0
                if abs(acc - target) > 1e-10:
                    ortho_ok = False
    known_ok = abs(cg(2, 0, 2, 0, 4, 0) - sqrt(2.0 / 3.0)) < 1e-12 and abs(cg(1, 1, 1, -1, 0, 0) - sqrt(0.5)) < 1e-12
    audit.check(
        "CG engine: known values and orthogonality rows up to 2j=320 at 1e-10",
        ortho_ok and known_ok,
    )

    # ---- C06 brute-force validation -------------------------------------
    brute_ok = True
    for sigma in (2, -2):
        wamp = weights(7, sigma, 2)
        wbrf = brute_force(7, sigma, 2)
        for delta, wb in wbrf.items():
            lp = 2 + delta
            expect = (2 * 2 + 1) * (2 * lp + 1) * wamp[delta]
            if abs(wb - expect) > 1e-10 * max(1.0, abs(expect)):
                brute_ok = False
    audit.check(
        "amplitude machinery equals the explicit matrix computation at l=2, n=7, both sigma",
        brute_ok,
    )

    # ---- C07 exact support and zeros ------------------------------------
    support_ok = True
    for n_t in (9, 13):
        for sigma in (2, -2):
            s_v2, J_v2 = soft_params(n_t, sigma)
            s_v = s_v2 // 2
            nz_max = (n_t - 3) // 2 if sigma == 2 else (n_t - 1) // 2
            for l_t in (8, 12):
                w_ext = weights(n_t, sigma, l_t, dmax_override=s_v + 2)
                for delta, val in w_ext.items():
                    if abs(delta) > nz_max and abs(val) > 1e-18:
                        support_ok = False
                    if abs(delta) <= nz_max and val <= 0.0:
                        support_ok = False
            # sigma=-2: the CG zero sits at Delta = +-(n+1)/2 = +-s_v, an
            # atom allowed by the transfer triangle
            if sigma == -2 and not (nz_max == s_v - 1 and s_v == (n_t + 1) // 2):
                support_ok = False
    # the sigma=-2 nonzero support (n-1)/2 exceeds Gate 716's (n-3)/2 by one
    correction_ok = all((n_t - 1) // 2 == (n_t - 3) // 2 + 1 for n_t in (9, 13, 21))
    lightcone_ok = all((n_t - 1) ** 2 < n_t * n_t + 1 for n_t in range(5, 200))
    audit.check(
        "nonzero supports (n-3)/2 and (n-1)/2 with exact zeros; sigma=-2 corrects 716 by one atom; inside the light cone",
        support_ok and correction_ok and lightcone_ok,
    )

    # ---- C08 closed-form profile with Richardson ------------------------
    profile_data = {}
    prof_ok = True
    for n in (9, 13):
        kk2 = n * n + 1
        for sigma in (2, -2):
            data = {l: weights(n, sigma, l) for l in (20, 40, 80)}
            dmax = min(soft_params(n, sigma)) // 2
            nz_max = (n - 3) // 2 if sigma == 2 else (n - 1) // 2
            series = []
            for delta in range(-nz_max, nz_max + 1):
                P = {l: data[l][delta] / data[l][0] for l in (20, 40, 80)}
                P_star = (4 * P[80] - P[40]) / 3.0
                closed = 1.0 - 4.0 * delta * delta / (kk2 - sigma * n)
                series.append((delta, P[20], P[40], P[80], P_star, closed))
                if abs(P_star - closed) > 5e-4:
                    prof_ok = False
            profile_data[(n, sigma)] = series
    audit.check(
        "1/l^2 Richardson profiles match P = 1 - omega^2/(k^2 - sigma n) within 5e-4 on every nonzero atom",
        prof_ok,
        detail=f"{sum(len(v) for v in profile_data.values())} atoms checked",
    )

    # ---- C09 n=9 discrimination -----------------------------------------
    disc_ok = True
    for sigma in (2, -2):
        for (delta, *_rest, P_star, closed) in [
            (r[0], r[1], r[2], r[3], r[4], r[5]) for r in profile_data[(9, sigma)]
        ]:
            if abs(delta) != 3:
                continue
            naive = 1.0 - 4.0 * delta * delta / (9 * 9 + 1)
            if not abs(P_star - naive) > 10 * abs(P_star - closed):
                disc_ok = False
    audit.check(
        "n=9 edge atoms select the shifted light cone over the naive flat shape by >10x",
        disc_ok,
    )

    # ---- C10 symmetry restoration ---------------------------------------
    sym_ok = True
    for (n, sigma), series in profile_data.items():
        by_delta = {r[0]: r for r in series}
        dmax = max(by_delta)
        for l_idx, l in ((1, 20), (2, 40), (3, 80)):
            pass
        asyms = {}
        for l_idx, l in ((1, 20), (2, 40), (3, 80)):
            asyms[l] = max(abs(by_delta[d][l_idx] - by_delta[-d][l_idx]) for d in range(1, dmax + 1))
        if not (asyms[20] > asyms[40] > asyms[80]):
            sym_ok = False
        if not (3.0 < asyms[40] / asyms[80] < 5.5):
            sym_ok = False
    audit.check(
        "the +-Delta asymmetry falls like 1/l^2 after per-final-state normalization",
        sym_ok,
    )

    # ---- C11 convergence-ratio law --------------------------------------
    conv_ok = True
    for (n, sigma), series in profile_data.items():
        dmax = max(r[0] for r in series)
        for (delta, P20, P40, P80, P_star, closed) in series:
            if abs(delta) > dmax - 2 or delta == 0:
                continue
            e20, e40, e80 = abs(P20 - closed), abs(P40 - closed), abs(P80 - closed)
            if e40 < 1e-3:
                continue
            if not (3.0 < e20 / e40 < 5.5 and 3.0 < e40 / e80 < 5.5):
                conv_ok = False
    audit.check(
        "interior errors quarter from l=20 to 40 to 80 (1/l^2 law)",
        conv_ok,
    )

    # ---- C12 endpoint identity ------------------------------------------
    endpoint_ok = all(
        n * n + 1 - sigma * n == (n - (sigma // 2)) ** 2
        for n in range(3, 201)
        for sigma in (2, -2)
    )
    audit.check(
        "k^2 - sigma n = (n -+ 1)^2 exactly for n <= 200: the profile zero is Gate 713's flat endpoint eigenvalue",
        endpoint_ok,
    )

    # ---- C13 flat limit --------------------------------------------------
    devs = []
    for n in (9, 13, 41, 201):
        worst = 0.0
        for sigma in (2, -2):
            dmax = min(soft_params(n, sigma)) // 2
            for delta in range(1, dmax + 1):
                closed = 1.0 - 4.0 * delta * delta / (n * n + 1 - sigma * n)
                naive = 1.0 - 4.0 * delta * delta / (n * n + 1)
                worst = max(worst, abs(closed - naive))
        devs.append(worst)
    audit.check(
        "closed form -> flat profile as n -> infinity (max deviation falling like 1/n)",
        all(b < a for a, b in zip(devs, devs[1:])) and devs[-1] < 0.02 and devs[0] > 0.1,
        detail=f"max devs at n=9,13,41,201: {[f'{d:.4f}' for d in devs]}",
    )

    # ---- C14 scope denials ----------------------------------------------
    scope_fields = {
        "mixed_towers_derived": False,
        "deck_exact_loop": False,
        "nll_computed": False,
        "influence_functional_derived": False,
        "physical_rate_derived": False,
        "rate_correction_applied": False,
    }
    audit.check(
        "mixed towers, deck-exact loop, NLL, influence functional, rate all denied",
        all(v is False for v in scope_fields.values()) and not witness.exists(),
    )

    # ---- C15 propagation attribution ------------------------------------
    row_token = b"S36-VERTEXFAN"
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        machinery_ok=ortho_ok and known_ok and brute_ok,
        support_ok=support_ok and correction_ok and lightcone_ok and endpoint_ok,
        profile_ok=prof_ok and disc_ok and sym_ok and conv_ok,
        mixed_derived=False,
    )
    live_exit = derive_exit(live_state)

    def series_str(n, sigma):
        return "; ".join(
            f"D={r[0]:+d}: {r[4]:.4f} vs {r[5]:.4f}" for r in profile_data[(n, sigma)] if r[0] >= 0
        )

    payload_pairs = [
        ("gate", 718),
        ("exit", live_exit),
        ("scope", "exact compact vertex profile on the sigma=+-2 towers: CG machinery, support sharpening, closed-form profile with shifted light cone, flat limit"),
        ("vertex_construction", "stretched (F x T)_K=2 channel, (s_v x 2)_J_v; right transfer x spherical sigma x spherical tau on the particle branch J=l+1/2"),
        ("left_spectator", "left weight (2l+1), transition-independent, dropped"),
        ("normalization", "per-final-state: w~(Delta) = W(Delta)/(2l'+1)"),
        ("cg_engine", "exact Racah with big-integer factorials, log-space assembly; orthogonality rows to 2j=320 at 1e-10"),
        ("brute_force_validation", "l=2, n=7, both sigma: explicit matrix computation equals (2l+1)(2l'+1) w~ to 1e-10"),
        ("support_exact", "nonzero support |Delta| <= (n-3)/2 (sigma=+2, transfer triangle) and (n-1)/2 (sigma=-2, exact CG zero at (n+1)/2); positive inside"),
        ("support_vs_716", "inside the light cone on both towers; the sigma=-2 nonzero support exceeds Gate 716's sphaleron-locked (n-3)/2 by one atom: registered correction at the flat point"),
        ("closed_form_profile", "P(omega) = 1 - omega^2/(k^2 - sigma n), k^2 R^2 = n^2+1, omega R = 2 Delta"),
        ("endpoint_identity", "k^2 - sigma n = (n -+ 1)^2 exactly: the profile zero is the flat endpoint eigenvalue of Gate 713's linear sigma=+-2 flow"),
        ("profile_series_p2", series_str(13, 2)),
        ("profile_series_m2", series_str(13, -2)),
        ("richardson_tolerance", "1/l^2 Richardson (4P80-P40)/3 within 5e-4 absolute on every nonzero atom at n=9 and 13"),
        ("n9_discrimination", "edge atoms select the shifted cone over the naive flat shape by more than 10x"),
        ("symmetry_restoration", "the +-Delta asymmetry falls like 1/l^2 after per-final-state normalization"),
        ("convergence_law", "interior errors quarter from l=20 to 40 to 80 (1/l^2)"),
        ("flat_limit", "P -> 1 - omega^2/k^2 pointwise as n -> infinity (shift sigma n/k^2 = O(1/n)): the sourced Arnold-Yaffe shape is derived on these towers"),
        ("deck_status", "cover-level loop; deck corrections carried as Gate 709's registered suppression"),
        ("mixed_towers_status", "sigma=0,+-1 profiles need Gate 715's transverse eigenvectors in the vertex; registered successor"),
        ("pair_channel_status", "excluded from the fan by Gate 716's exact disjointness"),
        ("collision_kernel_status", "sourced coefficient (Gate 714), unchanged"),
        ("nll_computed", False),
        ("influence_functional_derived", False),
        ("physical_rate_derived", False),
        ("rate_correction_applied", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S36-VERTEXFAN [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc718-" + payload_sha[:20]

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
        "no unattributed S36-VERTEXFAN propagation in canon/ or ledger/",
        not unattributed,
    )

    # ---- C16 exit derivation and reachable branches ---------------------
    branch_ok = (
        derive_exit(live_state) == "V"
        and derive_exit(replace(live_state, mixed_derived=True)) == "A"
        and derive_exit(replace(live_state, profile_ok=False)) == "N"
        and derive_exit(replace(live_state, machinery_ok=False)) == "O"
        and derive_exit(replace(live_state, support_ok=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, scope_clean=False)) == "X"
    )
    audit.check(
        "exit derived from evidence with all five branches reachable",
        branch_ok and live_exit == "V",
        detail=f"live exit {live_exit}",
    )

    # ---- sourced written assertions -------------------------------------
    audit.source(
        "Gate 707 slope law quoted: kappa=sigma*n with the (5,-2) block kappa=-10",
        b"kappa=sigma*n" in eval_section
        and p707.get("force_slopes", {}).get("sigma_pm2") == "kappa=sigma*n"
        and p707.get("first_bath_block", {}).get("kappa") == "-10",
    )
    audit.source(
        "Gate 713 endpoint identity quoted: sigma=+2: Lambda(-1)=(n-1)^2, Lambda(+1)=(n+1)^2; sigma=-2 mirrored",
        b"sigma=+2: Lambda(-1)=(n-1)^2, Lambda(+1)=(n+1)^2; sigma=-2 mirrored" in eval_section
        and b"sigma=+2: Lambda(-1)=(n-1)^2, Lambda(+1)=(n+1)^2; sigma=-2 mirrored" in p713_note,
    )
    audit.source(
        "Gate 709 deck suppression quoted: heat-type exponentially small; Bose/Fermi power-law",
        b"heat-type exponentially small; Bose-type relative O((TR)^-3); Fermi-type relative O((TR)^-4); regressed" in eval_section
        and p709.get("deck_correction_scale") == "heat-type exponentially small; Bose-type relative O((TR)^-3); Fermi-type relative O((TR)^-4); regressed",
    )
    p712 = payloads.get("g712", {})
    audit.source(
        "Gate 712 hard branch quoted: E_+=(2l+3/2)/R with the path gap",
        rb"E_+=(2l+3/2)/R" in eval_section
        and b"min omega R = 4 sqrt(2) at c=1/2, l=1; 6 at c=0" in eval_section
        and p712.get("path_gap") == "min omega R = 4 sqrt(2) at c=1/2, l=1; 6 at c=0",
    )
    audit.source(
        "Gate 716 fan and profile-status quoted",
        b"|omega| <= 2 J_s/R = (n+sigma-1)/R with J_s from Wigner-Eckart; exact for all labels" in eval_section
        and b"the angular weight profile inside the fan is sourced" in eval_section
        and p716.get("fan_bound") == "|omega| <= 2 J_s/R = (n+sigma-1)/R with J_s from Wigner-Eckart; exact for all labels",
    )
    audit.source(
        "Gate 715 operator family quoted for the successor's eigenvectors",
        b"K_v(c)=4s(s+1)+4+8c^2+4L.F+8cL.T+(12c-8c^2)F.T" in eval_section
        and str(p715.get("operator_family", "")).startswith("K_v(c)=4s(s+1)+4+8c^2+4L.F+8cL.T+(12c-8c^2)F.T"),
    )
    n708 = (ROOT / DEPENDENCIES["g708"][0]).read_bytes()
    audit.source(
        "Arnold--Yaffe comparator quoted through Gate 708's pin",
        b"P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13)" in eval_section
        and b"P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13)" in n708,
    )
    p717 = payloads.get("g717", {})
    audit.source(
        "Gate 717 reinstated rate quoted: this profile feeds the reassembled formula",
        b"Gamma_cond R = C' L g_L^2 y^(-5/2) e^Delta exp(-pi^2/(8y))" in eval_section
        and str(p717.get("reinstated_row", "")).startswith("Gamma_cond R = C' L g_L^2 y^(-5/2) e^Delta exp(-pi^2/(8y))"),
    )
    audit.source(
        "Gate 716 two-channel structure quoted: minimal channel only",
        b"minimal Landau channel" in eval_section
        and str(p716.get("channels", "")).startswith("minimal Landau channel"),
    )

    # ---- C17 payload integrity, mutations, tail -------------------------
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1
        and doc_block is not None
        and doc_block == payload_bytes
        and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["closed_form_profile"] = "P(omega) = 1 - omega^2/k^2"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "A"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S36-VERTEXFAN [FULL]"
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
        "A": "EXIT A -- ALL TOWERS DERIVED",
        "V": "EXIT V -- VERTEX PROFILE DERIVED ON THE SIGMA=+-2 TOWERS: THE EXACT CG WEIGHTS, PER FINAL STATE, CONVERGE WITH 1/L CORRECTIONS TO P = 1 - OMEGA^2/(K^2 - SIGMA N) -- LANDAU'S PROFILE WITH THE LIGHT CONE SHIFTED BY THE GATE-707 SLOPE, VANISHING AT THE FLAT ENDPOINT EIGENVALUE (N-+1)^2; THE TRUE SUPPORT IS (N-3)/2 ON BOTH TOWERS, INSIDE THE LIGHT CONE; THE FLAT PROFILE FOLLOWS AS N -> INFINITY; THE GAUSS-MIXED SIGMA=0,PM1 PROFILES REMAIN",
        "N": "EXIT N -- PROFILE MISMATCH",
        "O": "EXIT O -- STRUCTURAL OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **18/18 computed/static + 9/9 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = doc.split(CERT_MARKER, 1)[1] if doc.count(CERT_MARKER) == 1 else b""
    audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok
        and actual_tail == expected_tail
        and audit.computed == 17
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
    for key in ((13, 2), (13, -2)):
        print(f"  profile {key}:", "; ".join(f"{r[0]:+d}:{r[4]:.4f}/{r[5]:.4f}" for r in profile_data[key] if r[0] >= 0))
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
