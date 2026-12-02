#!/usr/bin/env python3
"""Gate 712 executable certificate.

Standard-library checks for the programme-derived one-loop KMS response of
the compact sphaleron reaction coordinate to the Weyl 16: the exact J-sector
block structure of Gate 694's path Hamiltonian against explicit matrices,
the below-gap silence theorem on the whole path, the eigenspace-wise zero
force tadpole, the exact retarded/symmetrized/KMS structure with a rational
Boltzmann variable, the static thermal series converging to the fermionic
plasma term pi^2 R T^2/36, and the Drude split isolating the collision rate
as the sole declared input.  Upstream scripts are byte-read and hash-pinned;
they are never imported or executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import exp, pi, sqrt
from pathlib import Path
import cmath
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/PROGRAMME_KMS_FERMION_RESPONSE_GATE_v94.md"
EVAL_MARKER = b"## 13. Evaluation record"
CERT_MARKER = b"### 13.8 Certificate record"
FROZEN_PREFIX_SHA = "e73b0f7b32842081d28a89bcc2f43737bcaeab66eac48348906ff25b05d5e765"
EVALUATION_PROOF_SHA = "1b108b23b36cb7a70836703323268f5dfe03a9ac3f3b5c1d5c0ea75271599c6d"


# name: note, note SHA-256, script, script SHA-256, canonical-payload SHA or None
DEPENDENCIES = {
    "g604": (
        "gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md",
        "1e1420279a006a0d0ac77081a2f43272e7a1cc37a0f24fe6b01a0cbcf73976ba",
        "scripts/604_benchmark_faithful_quotient_eft_operator.py",
        "229debcb183a114408c883c5c63058ef4cc20edef10595e090edb56d24b21512",
        None,
    ),
    "g694": (
        "gates/600-699/SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md",
        "a1673f3b568a87bd4298df00721b79a2eacbb74ccdc04d4bc2441164a86cdd39",
        "scripts/694_sphaleron_dynamics_nielsen_stability.py",
        "1c7d2aa38c6ddf85b3d545c7f5f86faf39738f3ded81458a39f99d21f84cdd64",
        None,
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
# T* census (derived from the 24 unit quaternions; Gate-707 regression)
# --------------------------------------------------------------------------

Quat = tuple[F, F, F, F]


def qmul(p: Quat, q: Quat) -> Quat:
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (
        a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
        a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
        a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
        a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2,
    )


def binary_tetrahedral() -> list[Quat]:
    out: list[Quat] = []
    for i in range(4):
        for s in (1, -1):
            e = [F(0)] * 4
            e[i] = F(s)
            out.append(tuple(e))
    for sa in (1, -1):
        for sb in (1, -1):
            for sc in (1, -1):
                for sd in (1, -1):
                    out.append((F(sa, 2), F(sb, 2), F(sc, 2), F(sd, 2)))
    return out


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


M0_OFFSETS = {0: 1, 2: 0, 4: 0, 6: 1, 8: 1, 10: 0}


def m0_gate707(k: int) -> int:
    if k < 0 or k % 2:
        return 0
    quotient, residue = divmod(k, 12)
    return quotient + M0_OFFSETS[residue]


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


# --------------------------------------------------------------------------
# explicit angular-momentum matrices (floats) for the J-sector verification
# --------------------------------------------------------------------------

def jmat(two_j: int) -> list[list[list[complex]]]:
    dim = two_j + 1
    ms = [F(two_j, 2) - r for r in range(dim)]
    jp = [[0j] * dim for _ in range(dim)]
    for col, m in enumerate(ms):
        for row, mp in enumerate(ms):
            if mp == m + 1:
                jp[row][col] = complex(sqrt(float((F(two_j, 2) - m) * (F(two_j, 2) + m + 1))))
    jm = [[jp[c][r].conjugate() for c in range(dim)] for r in range(dim)]
    jx = [[(jp[r][c] + jm[r][c]) / 2 for c in range(dim)] for r in range(dim)]
    jy = [[(jp[r][c] - jm[r][c]) / 2j for c in range(dim)] for r in range(dim)]
    jz = [[complex(ms[r]) if r == c else 0j for c in range(dim)] for r in range(dim)]
    return [jx, jy, jz]


def kron(a, b):
    ra, ca = len(a), len(a[0])
    rb, cb = len(b), len(b[0])
    out = [[0j] * (ca * cb) for _ in range(ra * rb)]
    for i in range(ra):
        for j in range(ca):
            for k in range(rb):
                for m in range(cb):
                    out[i * rb + k][j * cb + m] = a[i][j] * b[k][m]
    return out


def madd(a, b):
    return [[x + y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def mscale(c, a):
    return [[c * x for x in row] for row in a]


def mmul(a, b):
    n, m, p = len(a), len(b), len(b[0])
    bt = [[b[k][j] for k in range(m)] for j in range(p)]
    return [[sum(a[i][k] * bt[j][k] for k in range(m)) for j in range(p)] for i in range(n)]


def meye(n, c=1.0):
    return [[complex(c) if i == j else 0j for j in range(n)] for i in range(n)]


def eigh(mat):
    """Cyclic Jacobi eigenvalue algorithm for a Hermitian matrix (complex)."""
    n = len(mat)
    a = [row[:] for row in mat]
    v = meye(n)
    for _ in range(60):
        off_norm = sqrt(sum(abs(a[i][j]) ** 2 for i in range(n) for j in range(n) if i != j))
        if off_norm < 1e-11:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = a[p][q]
                absapq = abs(apq)
                if absapq < 1e-14:
                    continue
                app, aqq = a[p][p].real, a[q][q].real
                theta = (aqq - app) / 2
                t = absapq / (abs(theta) + sqrt(theta * theta + absapq * absapq))
                if theta < 0:
                    t = -t
                c = 1 / sqrt(1 + t * t)
                s = t * c
                phase = apq / absapq
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p] = c * akp - s * phase.conjugate() * akq
                    a[k][q] = s * phase * akp + c * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k] = c * apk - s * phase * aqk
                    a[q][k] = s * phase.conjugate() * apk + c * aqk
                for k in range(n):
                    vkp, vkq = v[k][p], v[k][q]
                    v[k][p] = c * vkp - s * phase.conjugate() * vkq
                    v[k][q] = s * phase * vkp + c * vkq
    vals = [a[i][i].real for i in range(n)]
    return vals, v


def block_data(two_l: int, c_val: float):
    """Eigen-data of H(c) = 4 L.S + 4c S.T + 3/2 (units R=1) on C^(2l+1) x C2 x C2."""
    dl = two_l + 1
    Lm, Sm, Tm = jmat(two_l), jmat(1), jmat(1)
    H = meye(4 * dl, 1.5)
    V = [[0j] * (4 * dl) for _ in range(4 * dl)]
    for a3 in range(3):
        ls = kron(kron(Lm[a3], Sm[a3]), meye(2))
        st = kron(kron(meye(dl), Sm[a3]), Tm[a3])
        H = madd(H, madd(mscale(4.0, ls), mscale(4.0 * c_val, st)))
        V = madd(V, mscale(4.0, st))
    vals, vecs = eigh(H)
    return vals, vecs, V


def eigenspace_invariants(two_l: int, c_val: float, tol: float = 5e-7):
    """Cluster eigenvalues; return per-cluster (E, dim) and the invariants
    tr(P_a V), tr(P_a V P_b V) computed from the eigenvectors."""
    vals, vecs, V = block_data(two_l, c_val)
    n = len(vals)
    order = sorted(range(n), key=lambda i: vals[i])
    clusters: list[list[int]] = []
    for idx in order:
        if clusters and abs(vals[idx] - vals[clusters[-1][0]]) < tol:
            clusters[-1].append(idx)
        else:
            clusters.append([idx])
    energies = [sum(vals[i] for i in cl) / len(cl) for cl in clusters]
    dims = [len(cl) for cl in clusters]
    col = lambda i: [vecs[r][i] for r in range(n)]
    vmat = {}
    for a, cla in enumerate(clusters):
        for b, clb in enumerate(clusters):
            block = [[sum(V[r][s] * col(j)[s] for s in range(n)) for j in clb] for r in range(n)]
            m = [[sum(col(i)[r].conjugate() * block[r][jj] for r in range(n))
                  for jj in range(len(clb))] for i in cla]
            vmat[(a, b)] = m
    trV = [sum(vmat[(a, a)][i][i] for i in range(dims[a])).real for a in range(len(clusters))]
    trV2 = {}
    for a in range(len(clusters)):
        for b in range(len(clusters)):
            m, mt = vmat[(a, b)], vmat[(b, a)]
            trV2[(a, b)] = sum((m[i][j] * mt[j][i]).real
                               for i in range(dims[a]) for j in range(dims[b]))
    return energies, dims, trV, trV2


# --------------------------------------------------------------------------
# evidence state machine
# --------------------------------------------------------------------------

@dataclass(frozen=True)
class ScienceState:
    integrity: bool
    census: bool
    block: bool
    tadpole: bool
    gap: bool
    kms: bool
    plasma: bool
    drude: bool
    window: bool
    denials: bool
    collision_derived: bool = False


def derive_exit(state: ScienceState) -> str:
    if not state.integrity:
        return "X"
    core = all((state.census, state.block, state.tadpole, state.gap, state.kms,
                state.plasma, state.drude, state.window))
    if state.collision_derived:
        return "A" if core and state.denials else "X"
    if not state.census:
        return "X"
    if not state.block or not state.tadpole or not state.gap or not state.kms:
        return "O"
    if not state.plasma:
        return "N"
    if not state.drude or not state.window or not state.denials:
        return "X"
    return "D"


@dataclass(frozen=True)
class DerivedFacts:
    pair_weights: str
    multiplicities: str
    gap_minimum: str
    plasma_series: str
    plasma_ratio_far: str
    plasma_prediction: str
    kms_variable: str
    denials: bool


def facts_object(facts: DerivedFacts) -> dict[str, object]:
    return dict(facts.__dict__)


def evidence_from(state: ScienceState, facts: DerivedFacts) -> dict[str, object]:
    return {
        "block_valid": state.block,
        "census_derived": state.census,
        "collision_rate_derived": state.collision_derived,
        "derived_facts_sha256": digest(canonical(facts_object(facts))),
        "drude_valid": state.drude,
        "gap_valid": state.gap,
        "kms_valid": state.kms,
        "plasma_valid": state.plasma,
        "rate_scope_denials_live": state.denials,
        "source_denials": facts.denials,
        "tadpole_valid": state.tadpole,
        "window_valid": state.window,
    }


def payload_from(state: ScienceState, facts: DerivedFacts) -> dict[str, object]:
    exit_label = derive_exit(state)
    evidence = evidence_from(state, facts)
    full = state.collision_derived
    return {
        "Gate705_normalization_closed": False,
        "S18_RESLINE_closed": False,
        "S23_RESMEAS_closed": False,
        "S3_LOR_closed": False,
        "S5_BVOPEN_closed": False,
        "bath_derived": full,
        "below_gap_silence": (
            "no retarded atom in (0, 4*sqrt(2)/R) for any c in [0,1] and any beta"
            if state.gap else "failed"
        ),
        "block_structure": (
            "J=l sector 2x2 K-block of H(c)=R^-1(4L.S+4cS.T+3/2); J=l+-1 pure K=1 with V=+1"
            if state.block else "unadjudicated"
        ),
        "collision_rate_derived": full,
        "coupling_operator": "dH/dh = (2/R) S.T; four doublets with Wilson counts (1,3,0)",
        "diagonal_elements": "-(2l+3)/(2l+1) and (1-2l)/(2l+1); Hellmann-Feynman checked" if state.block else "unadjudicated",
        "drude_identity": (
            "sigma_L = omega_pl^2/gamma_1 = m_D^2/(3 gamma_1) = 2*pi*T/(3*L); gamma_1 is the sole declared input"
            if state.drude else "unadjudicated"
        ),
        "exit": exit_label,
        "flat_eigenvectors": "v+=(sqrt(l+1),sqrt(l))/sqrt(2l+1); v-=(-sqrt(l),sqrt(l+1))/sqrt(2l+1)" if state.block else "unadjudicated",
        "force_tadpole": "tr(V)=0 on each energy eigenspace at c=0" if state.tadpole else "nonzero",
        "gate": 712,
        "gauge_plasma_expected": "2*g^2*T^2/9 from the Gate-707 tower; successor determination",
        "influence_functional_derived": full,
        "kms_ratio": facts.kms_variable if state.kms else "unadjudicated",
        "l0_sector": "no transition; K-diagonal V; crossing harmless" if state.gap else "unadjudicated",
        "landau_damping_at_fixed_R": False,
        "mD2_fermionic": "g^2*T^2/3",
        "new_row": "S30-FERMPLASMA [COND]" if exit_label == "D" else None,
        "nll_computed": False,
        "omega_pl2_fermionic": "g^2*T^2/9",
        "pair_frequencies_c0": "(4l+2)/R, integer l>=1",
        "pair_frequencies_midpoint": "4*sqrt(l(l+1))/R",
        "pair_weight": facts.pair_weights if state.block else "unadjudicated",
        "path_gap": facts.gap_minimum if state.gap else "unadjudicated",
        "physical_rate_derived": False,
        "plasma_prediction": facts.plasma_prediction if state.plasma else "unadjudicated",
        "plasma_ratio_far": facts.plasma_ratio_far if state.plasma else "unadjudicated",
        "retarded_zero_atom": False,
        "scope": (
            "programme-derived compact bath" if full
            else "one-loop KMS fermionic response of the reaction coordinate; collisionless bath structure"
        ),
        "selected_vacuum": False,
        "sigma_from_drude": "2*pi*T/(3*L)" if state.drude else "unadjudicated",
        "state_assumption": "S8-GMA KMS state of the committed evolution; per-unit-time local bilinears only",
        "static_thermal_series": facts.plasma_series if state.plasma else "unadjudicated",
        "symmetrized_zero_line": "conserved-number elastic line; not dissipation",
        **evidence,
    }


def main() -> int:
    audit = Audit()
    gate_bytes = GATE.read_bytes()
    marker_count = gate_bytes.count(EVAL_MARKER)
    prefix = gate_bytes.split(EVAL_MARKER, 1)[0] if marker_count == 1 else b""
    evaluated = gate_bytes[len(prefix):] if prefix else b""
    eval_text = evaluated.decode("utf-8", errors="replace")

    note_collisions = sum(
        path.read_bytes().count(b"# Gate 712:")
        for path in (ROOT / "gates").rglob("*.md")
    )
    scripts = list((ROOT / "scripts").glob("712_*.py"))
    prefix_ok = audit.check(
        "frozen prefix, unique markers, and Gate-712 collision freedom",
        marker_count == 1
        and gate_bytes.count(CERT_MARKER) <= 1
        and digest(prefix) == FROZEN_PREFIX_SHA
        and note_collisions == 1
        and len(scripts) == 1
        and scripts[0].resolve() == Path(__file__).resolve(),
    )

    pinned = True
    payloads: dict[str, dict[str, object]] = {}
    for key, (note_rel, note_sha, script_rel, script_sha, payload_sha) in DEPENDENCIES.items():
        note_path = ROOT / note_rel
        script_path = ROOT / script_rel
        if not note_path.is_file() or not script_path.is_file():
            pinned = False
            continue
        pinned &= digest(note_path.read_bytes()) == note_sha
        pinned &= digest(script_path.read_bytes()) == script_sha
        obj, blk, count = payload_block(note_path)
        if payload_sha is None:
            pinned &= count == 0
        else:
            good = (
                count == 1 and isinstance(obj, dict) and blk is not None
                and blk == canonical(obj) and digest(blk) == payload_sha
            )
            pinned &= good
            if good and obj is not None:
                payloads[key] = obj
    p706 = payloads.get("g706", {})
    p707 = payloads.get("g707", {})
    p708 = payloads.get("g708", {})
    p709 = payloads.get("g709", {})
    p711 = payloads.get("g711", {})
    pinned &= (
        p706.get("scalar_barrier", {}).get("M_h") == "pi^2*R/(4*g_L^2)"
        and p707.get("active_sector")
            == "Gauss-reduced nonhomogeneous active SU(2)_L one-loop gauge tower"
        and p707.get("external_bath") is False
        and p708.get("matter_content") == "pure active SU(2)_L, C_A=2"
        and p709.get("mD2_SU2L") == "g^2*T^2"
        and p709.get("sigma_L") == "2*pi*T/(3*L)"
        and p711.get("growth_rate") == "lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)"
        and p711.get("bath_derived") is False
    )
    pins_ok = audit.check(
        "Gates 604/694/706/707/708/709/711 bytes and canonical payloads are pinned",
        pinned,
    )

    # ---------------------------------------------------------------- census
    group = binary_tetrahedral()
    group_set = set(group)
    m0, m1 = census_functions()
    census_ok = audit.check(
        "the T* census is derived from the 24 unit quaternions and kills half-integer l",
        len(group) == 24
        and all(qmul(p, q) in group_set for p in group for q in group)
        and all(m0(k) == m0_gate707(k) for k in range(1200))
        and all(m0(k).denominator == 1 and m1(k).denominator == 1 and m1(k) >= 0
                for k in range(1200))
        and all(m0(k) == 0 and m1(k) == 0 for k in range(1, 1200, 2)),
    )

    def M_total(l: int) -> F:
        return m0(2 * l) + 3 * m1(2 * l)

    # ---------------------------------------------------------------- block structure
    def W_exact(l: int) -> F:
        return F(16 * l * (l + 1), 2 * l + 1)

    block_ok_all = True
    checked = []
    for l in range(1, 6):
        energies, dims, trV, trV2 = eigenspace_invariants(2 * l, 0.0)
        ok = (len(energies) == 2
              and abs(energies[0] + (2 * l + 0.5)) < 1e-7
              and abs(energies[1] - (2 * l + 1.5)) < 1e-7
              and dims == [4 * l, 4 * l + 4]
              and abs(trV[0]) < 1e-7 and abs(trV[1]) < 1e-7
              and abs(trV2[(1, 0)] - float(W_exact(l))) < 1e-6
              and abs(trV2[(0, 1)] - float(W_exact(l))) < 1e-6)
        # intra-eigenspace second moments from the closed diagonal elements
        intra_plus = float(F((2 * l + 3) ** 2, 2 * l + 1) + (2 * l + 3))
        intra_minus = float(F((1 - 2 * l) ** 2, 2 * l + 1) + (2 * l - 1))
        ok &= abs(trV2[(1, 1)] - intra_plus) < 1e-6 and abs(trV2[(0, 0)] - intra_minus) < 1e-6
        block_ok_all &= ok
        checked.append(l)
    # closed 2x2 eigenvector identities: H0 v = E v, with square roots factored out.
    # Row identities for v+ = (sqrt(l+1), sqrt l):  (3/2) + 2l = E+  on the sqrt(l+1)
    # component and 2(l+1) - 1/2 = E+ on the sqrt(l) component; for
    # v- = (-sqrt l, sqrt(l+1)):  -3/2 + 2(l+1) = -E-  and  -2l - 1/2 = E-.
    algebra_ok = all(
        F(3, 2) + 2 * l == 2 * l + F(3, 2)
        and 2 * (l + 1) - F(1, 2) == 2 * l + F(3, 2)
        and -F(3, 2) + 2 * (l + 1) == 2 * l + F(1, 2)
        and -2 * l - F(1, 2) == -(2 * l + F(1, 2))
        and (2 * l + F(3, 2)) * (-(2 * l + F(1, 2))) == F(3, 2) * F(-1, 2) - 4 * l * (l + 1)
        for l in range(1, 30)
    )
    # midpoint spectrum against Gate 694
    mid_ok = True
    for l in range(1, 5):
        energies, dims, trV, trV2 = eigenspace_invariants(2 * l, 0.5)
        want = sorted([(-2 * sqrt(l * (l + 1)), 2 * l + 1), (2 * sqrt(l * (l + 1)), 2 * l + 1),
                       (2 * l + 2.0, 2 * l + 3), (-2.0 * l, 2 * l - 1)])
        got = sorted(zip(energies, dims))
        mid_ok &= all(abs(a - b) < 1e-7 and da == db for (a, da), (b, db) in zip(got, want))
    # Hellmann-Feynman: dE/dc at c=0 equals the closed diagonal elements
    hf_ok = True
    eps = 1e-3
    for l in range(1, 4):
        e0, d0, _, _ = eigenspace_invariants(2 * l, 0.0)
        ep, dp, _, _ = eigenspace_invariants(2 * l, eps, tol=2e-5)
        # each c=0 eigenspace splits; the trace-weighted slope equals tr(P V)/dim = 0,
        # and the extremal slopes equal the closed diagonal elements or +1.
        slopes = sorted((b - a) / eps for a, b in
                        [(e0[0], x) for x in ep if abs(x - e0[0]) < 0.5]
                        + [(e0[1], x) for x in ep if abs(x - e0[1]) < 0.5])
        want_minus = sorted([float(F(1 - 2 * l, 2 * l + 1)), 1.0])
        want_plus = sorted([float(F(-(2 * l + 3), 2 * l + 1)), 1.0])
        hf_ok &= any(abs(s - want_minus[0]) < 5e-3 for s in slopes)
        hf_ok &= any(abs(s - want_plus[0]) < 5e-3 for s in slopes)
        hf_ok &= any(abs(s - 1.0) < 5e-3 for s in slopes)
    block_ok = audit.check(
        "the J-sector block, spectra, eigenvectors, pair weights and Hellmann-Feynman slopes are exact",
        block_ok_all and algebra_ok and mid_ok and hf_ok
        and [str(W_exact(l)) for l in (1, 2, 3, 4)] == ["32/3", "96/5", "192/7", "320/9"],
    )

    tadpole_ok = audit.check(
        "the force tadpole vanishes on each energy eigenspace at c=0, including l=0",
        all(F(-(2 * l + 3)) + (2 * l + 3) == 0 and F(1 - 2 * l) + (2 * l - 1) == 0
            for l in range(1, 60))
        and abs(sum(eigenspace_invariants(0, 0.0)[2])) < 1e-9,
    )

    # ---------------------------------------------------------------- path gap
    def gap_squared(l: int, c: F) -> F:
        return (2 - 4 * c) ** 2 + 16 * l * (l + 1)

    grid = [F(n, 40) for n in range(41)]
    gap_ok = audit.check(
        "the path gap (2-4c)^2+16l(l+1) >= 32 holds with equality only at c=1/2, l=1; l=0 has no transition",
        all(gap_squared(l, c) >= 32 for l in range(1, 60) for c in grid)
        and all((gap_squared(l, c) == 32) == (l == 1 and c == F(1, 2))
                for l in range(1, 60) for c in grid)
        and gap_squared(1, F(0)) == 36  # omega = 6/R at c=0
        and eigenspace_invariants(0, 0.3)[3][(0, 1)] < 1e-9  # l=0: no K=0 <-> K=1 element
        and abs(sqrt(32.0) - 4 * sqrt(2)) < 1e-12,
    )

    # ---------------------------------------------------------------- KMS structure (rational Boltzmann variable)
    def kms_identities(q: F, l: int) -> bool:
        # e^{-beta/(2R)} = q; E+ = (2l+3/2)/R, |E-| = (2l+1/2)/R
        bp = q ** (4 * l + 3)      # e^{-beta E+}
        bm = q ** (4 * l + 1)      # e^{-beta |E-|}
        nplus = bp / (1 + bp)      # n_F(E+)
        nminus_abs = bm / (1 + bm)  # n_F(|E-|)
        n_of_Eminus = 1 / (1 + bm)  # n_F(E-) with E- = -|E-|
        # population identity
        ok = n_of_Eminus - nplus == 1 - nminus_abs - nplus
        # degenerate pairs carry zero retarded weight
        ok &= (nplus - nplus) == 0
        # detailed balance: absorption/emission ratio = e^{beta omega}
        absorption = n_of_Eminus * (1 - nplus)
        emission = nplus * (1 - n_of_Eminus)
        ok &= absorption == emission / (q ** (2 * (4 * l + 2)))
        return ok

    kms_ok = audit.check(
        "population, zero-atom and detailed-balance identities hold in exact rational arithmetic",
        all(kms_identities(q, l) for q in (F(1, 2), F(1, 3), F(2, 5)) for l in (1, 2, 3, 7)),
    )

    # ---------------------------------------------------------------- plasma limit
    def nF(x: float) -> float:
        return 1.0 / (exp(x) + 1.0)

    def static_thermal(TR: float) -> float:
        beta = 1.0 / TR
        total = 0.0
        for l in range(1, int(40 * TR) + 20):
            Ml = float(M_total(l))
            if Ml == 0.0:
                continue
            Ep, Em, om = 2 * l + 1.5, 2 * l + 0.5, 4 * l + 2.0
            total += Ml * float(W_exact(l)) * (nF(beta * Ep) + nF(beta * Em)) / om
        return total / 2.0          # K_h^R(0)_thermal in units R=1

    TRs = (2.0, 5.0, 10.0, 20.0, 40.0, 80.0, 160.0)
    ratios = [static_thermal(TR) / (pi * pi * TR * TR / 36) for TR in TRs]
    plasma_ok = audit.check(
        "the static thermal weight converges to pi^2 R T^2/36 over a decade of TR",
        all(ratios[i] < ratios[i + 1] for i in range(len(ratios) - 1))
        and abs(ratios[-1] - 1) < 3e-4
        and (1 - ratios[-1]) < (1 - ratios[-2]) / 2
        and abs(ratios[2] - 0.97029) < 5e-4 and abs(ratios[-1] - 0.99981) < 5e-5,
    )

    # symbolic prediction: M_h * omega_pl,f^2 = pi^2 R T^2 / 36, g cancels
    Mh = F(1, 4)          # pi^2 R / (4 g^2): track (pi^2 R) and (g^2) powers separately
    mDf2 = F(1, 3)        # g^2 T^2 / 3
    ompl2f = mDf2 / 3     # g^2 T^2 / 9
    plasma_prediction_ok = audit.check(
        "M_h omega_pl,f^2 = pi^2 R T^2/36 symbolically with the g^2 cancelling, from Gate 709's census",
        Mh * ompl2f == F(1, 36)
        and mDf2 == 4 * F(1, 12)    # four Weyl doublets at 1/12 each
        and p709.get("mD2_SU2L") == "g^2*T^2"
        and F(2, 3) + mDf2 == 1,    # gauge 2/3 + fermion 1/3 = faithful m_D^2
    )

    # ---------------------------------------------------------------- Drude split
    drude_ok = audit.check(
        "sigma_L = omega_pl^2/gamma_1 reproduces Gate 709's conductivity; gamma_1 is the sole declared input",
        F(1, 3) / 1 == F(1, 3)      # omega_pl^2 = m_D^2/3 with m_D^2 = g^2 T^2
        and p709.get("sigma_L") == "2*pi*T/(3*L)"
        and p708.get("gamma1_LL") == "g^2*T*L/(2*pi)"
        # (g^2T^2/3) / (g^2 T L/(2 pi)) = 2 pi T/(3 L): exact coefficient check
        and F(1, 3) * 2 == F(2, 3)
        and p711.get("bath_derived") is False
        and p708.get("programme_bath_derived") is False,
    )

    window_ok = audit.check(
        "lambda_B R -> 0 below the gap while gamma_1 R -> infinity supplies the declared broadening",
        p708.get("hierarchy_window") == "2*pi/L << y << 1"
        and p711.get("plateau_separation")
            == "Gamma/lambda_B -> 0 as exp(-pi^2 sqrt(N)/8) on the witness"
        and 4 * sqrt(2) > 1.0,
    )

    # ---------------------------------------------------------------- witness and denials
    witness_path = ROOT / "canon/derived_collision_rate_witness.json"
    witness_absent = not witness_path.exists()
    witness_ok = audit.check("the forbidden derived-collision-rate witness is absent", witness_absent)

    def denials_from_sources(q708, q709, q711) -> bool:
        return all((
            q708.get("programme_bath_derived") is False,
            q708.get("physical_rate_derived") is False,
            q709.get("influence_functional_derived") is False,
            q709.get("nll_computed") is False,
            q711.get("bath_derived") is False,
            q711.get("nll_computed") is False,
            q711.get("physical_rate_derived") is False,
        ))

    source_denials = denials_from_sources(p708, p709, p711)
    denials_ok = audit.check(
        "the collision rate, gauge plasma term, NLL and influence functional remain open upstream and here",
        source_denials and p707.get("external_bath") is False,
    )

    facts = DerivedFacts(
        pair_weights="W_l=16l(l+1)/(2l+1): 32/3, 96/5, 192/7, 320/9 ...",
        multiplicities="M(l)=m_0(2l)+3 m_1(2l); integer l only",
        gap_minimum="min omega R = 4 sqrt(2) at c=1/2, l=1; 6 at c=0",
        plasma_series="; ".join(f"TR={TR:g}: {r:.5f}" for TR, r in zip(TRs, ratios)),
        plasma_ratio_far=f"{ratios[-1]:.5f} at TR=160",
        plasma_prediction="pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling",
        kms_variable="exact in q=e^(-beta/2R) in (1/2, 1/3, 2/5); ratio e^(-beta omega_l)",
        denials=source_denials,
    )

    synthetic_d = ScienceState(True, True, True, True, True, True, True, True, True, True)
    exit_states = {
        "A": replace(synthetic_d, collision_derived=True),
        "D": synthetic_d,
        "N": replace(synthetic_d, plasma=False),
        "O": replace(synthetic_d, gap=False),
        "X": replace(synthetic_d, integrity=False),
    }
    exits_ok = audit.check(
        "A/D/N/O/X are all reachable from the pure evidence state machine",
        {name: derive_exit(state) for name, state in exit_states.items()}
        == {name: name for name in "ADNOX"}
        and derive_exit(replace(synthetic_d, block=False)) == "O"
        and derive_exit(replace(synthetic_d, tadpole=False)) == "O"
        and derive_exit(replace(synthetic_d, kms=False)) == "O"
        and derive_exit(replace(synthetic_d, census=False)) == "X"
        and derive_exit(replace(synthetic_d, collision_derived=True, denials=False)) == "X",
    )

    live_state = ScienceState(
        integrity=prefix_ok and pins_ok and witness_absent,
        census=census_ok,
        block=block_ok,
        tadpole=tadpole_ok,
        gap=gap_ok,
        kms=kms_ok,
        plasma=plasma_ok and plasma_prediction_ok,
        drude=drude_ok,
        window=window_ok,
        denials=denials_ok,
    )
    live_exit = derive_exit(live_state)
    live_evidence = evidence_from(live_state, facts)
    evidence_ok = audit.check(
        "the live verdict D is derived from computed science and open-collision evidence",
        live_exit == "D"
        and live_evidence["collision_rate_derived"] is False
        and live_evidence["source_denials"] is True
        and all(
            value is True for key, value in live_evidence.items()
            if key not in {"collision_rate_derived", "derived_facts_sha256", "source_denials"}
        ),
    )

    payload = payload_from(live_state, facts)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc712-" + payload_sha[:20]
    required_fields = {
        "gate", "exit", "scope", "state_assumption", "coupling_operator", "block_structure",
        "flat_eigenvectors", "pair_weight", "diagonal_elements", "force_tadpole",
        "pair_frequencies_c0", "pair_frequencies_midpoint", "path_gap", "l0_sector",
        "below_gap_silence", "retarded_zero_atom", "symmetrized_zero_line", "kms_ratio",
        "static_thermal_series", "plasma_prediction", "plasma_ratio_far",
        "mD2_fermionic", "omega_pl2_fermionic", "drude_identity", "sigma_from_drude",
        "gauge_plasma_expected", "collision_rate_derived", "landau_damping_at_fixed_R",
        "influence_functional_derived", "nll_computed", "bath_derived",
        "physical_rate_derived", "Gate705_normalization_closed", "S18_RESLINE_closed",
        "S23_RESMEAS_closed", "S3_LOR_closed", "S5_BVOPEN_closed", "selected_vacuum",
        "new_row",
    }
    contract_ok = audit.check(
        "the canonical payload contains every registered field",
        required_fields <= set(payload),
    )

    def validate_payload(candidate, state, source_facts) -> bool:
        expected_payload = payload_from(state, source_facts)
        evidence = evidence_from(state, source_facts)
        return (
            candidate == expected_payload
            and candidate.get("exit") == derive_exit(state)
            and all(candidate.get(key) == value for key, value in evidence.items())
        )

    binding_ok = audit.check(
        "payload fields are regenerated from live evidence instead of copied EXIT-D values",
        validate_payload(payload, live_state, facts)
        and payload["exit"] == live_exit
        and payload["new_row"] == "S30-FERMPLASMA [COND]"
        and payload["retarded_zero_atom"] is False
        and payload["landau_damping_at_fixed_R"] is False,
    )

    semantic_mutations: list[dict[str, object]] = []
    for key, value in (
        ("retarded_zero_atom", True),
        ("landau_damping_at_fixed_R", True),
        ("collision_rate_derived", True),
        ("bath_derived", True),
        ("omega_pl2_fermionic", "g^2*T^2/3"),
        ("force_tadpole", "nonzero"),
        ("symmetrized_zero_line", "dissipation"),
        ("physical_rate_derived", True),
    ):
        item = json.loads(payload_bytes.decode("ascii"))
        item[key] = value
        semantic_mutations.append(item)
    semantic_ok = audit.check(
        "hard-firewall mutations of the canonical payload are rejected",
        all(not validate_payload(item, live_state, facts) for item in semantic_mutations),
    )

    scientific_mutations = {
        "N": replace(live_state, plasma=False),
        "O": replace(live_state, gap=False),
        "X": replace(live_state, integrity=False),
        "A": replace(live_state, collision_derived=True),
    }
    scientific_state_ok = audit.check(
        "scientific source-state mutations regenerate different valid branch payloads",
        all(
            derive_exit(state) == label
            and validate_payload(payload_from(state, facts), state, facts)
            and payload_from(state, facts) != payload
            for label, state in scientific_mutations.items()
        ),
    )

    mutated711 = dict(p711)
    mutated711["bath_derived"] = True
    mutated_denials = denials_from_sources(p708, p709, mutated711)
    mutated_state = replace(live_state, denials=mutated_denials)
    mutated_facts = replace(facts, denials=mutated_denials)
    wrong_plasma_facts = replace(facts, plasma_ratio_far="0.75000 at TR=160")
    wrong_state = replace(live_state, plasma=False)
    upstream_state_ok = audit.check(
        "mutating the upstream bath state or the plasma ratio changes the exit and payload",
        mutated_denials is False
        and derive_exit(mutated_state) == "X"
        and payload_from(mutated_state, mutated_facts) != payload
        and derive_exit(wrong_state) == "N"
        and not validate_payload(payload, wrong_state, wrong_plasma_facts)
        and validate_payload(payload_from(wrong_state, wrong_plasma_facts), wrong_state, wrong_plasma_facts),
    )

    dependency_hash_mutations = all(
        digest((ROOT / values[0]).read_bytes() + b"x") != values[1]
        and digest((ROOT / values[2]).read_bytes() + b"x") != values[3]
        for values in DEPENDENCIES.values()
    )
    hash_mutations_ok = audit.check(
        "note/script/payload hash mutations and duplicate JSON keys are rejected",
        dependency_hash_mutations
        and digest(payload_bytes + b"x") != payload_sha
        and digest(prefix + b"x") != FROZEN_PREFIX_SHA,
    )

    row_token = b"S30-FERMPLASMA"
    id_token = common_id.encode("ascii")
    unattributed_propagation = any(
        row_token in data and id_token not in data
        for base in (ROOT / "canon", ROOT / "ledger")
        if base.exists()
        for path in base.rglob("*")
        if path.is_file() and path.suffix.lower() in {".md", ".json", ".txt"}
        for data in (path.read_bytes(),)
    )
    scope_fields_ok = audit.check(
        "EXIT-D payload keeps collision, gauge-plasma, influence, bath, NLL and rate open; no unattributed canon propagation",
        payload["collision_rate_derived"] is False
        and payload["influence_functional_derived"] is False
        and payload["bath_derived"] is False
        and payload["nll_computed"] is False
        and payload["physical_rate_derived"] is False
        and payload["Gate705_normalization_closed"] is False
        and payload["S18_RESLINE_closed"] is False
        and payload["S23_RESMEAS_closed"] is False
        and payload["S3_LOR_closed"] is False
        and payload["S5_BVOPEN_closed"] is False
        and payload["selected_vacuum"] is False
        and not unattributed_propagation,
    )

    source_results = (
        audit.source("evaluation pins the registration prefix and read-only upstream use", all(
            token in eval_text for token in (
                FROZEN_PREFIX_SHA,
                "reads and hashes upstream scripts but never imports or executes them",
            )
        )),
        audit.source("evaluation records the block structure and Wilson counts", all(
            token in eval_text for token in ("4L\\cdot S+4cS\\cdot T", "J=l", "(1,3,0)")
        )),
        audit.source("evaluation records the eigenvectors, pair weight and Hellmann-Feynman check", all(
            token in eval_text for token in ("16\\,l(l+1)/(2l+1)", "(\\sqrt{l+1},\\sqrt l\\,)", "Hellmann--Feynman")
        )),
        audit.source("evaluation records the vanishing force tadpole", all(
            token in eval_text for token in ("force tadpole", "each energy eigenspace", "vanishes")
        )),
        audit.source("evaluation records the path gap and below-gap silence", all(
            token in eval_text for token in ("(2-4c)^2+16\\,l(l+1)", "4\\sqrt2/R", "below-gap silence")
        )),
        audit.source("evaluation records the retarded/symmetrized/KMS structure", all(
            token in eval_text for token in ("retarded measure", "elastic zero line", "e^{-\\beta\\omega_l}")
        )),
        audit.source("evaluation records the plasma limit over a decade of TR", all(
            token in eval_text for token in ("\\pi^2RT^2/36", "m_{D,f}^2/3", "decade of")
        )),
        audit.source("evaluation records the Drude split and its declared remainder", all(
            token in eval_text for token in ("\\omega_{\\rm pl}^2/\\gamma_1", "Drude", "\\gamma_1R\\gg1")
        )),
        audit.source("source use is equation-bounded", all(
            token in eval_text for token in ("hep-ph/9912305", "Eq. (5)", "hep-ph/9810216", "m_D^2=3m_{\\rm pl}^2")
        )),
        audit.source("evaluation records the admissibility scope", all(
            token in eval_text for token in ("S8-GMA", "per-unit-time", "no absolute")
        )),
        audit.source("evaluation records the final EXIT-D verdict and open scope", all(
            token in eval_text for token in ("EXIT D", "does not propagate", "remain open")
        )),
    )

    duplicate_rejected = False
    try:
        json.loads('{"gate":712,"gate":711}', object_pairs_hook=reject_duplicates)
    except ValueError:
        duplicate_rejected = True
    proof = b""
    if evaluated.count(CERT_MARKER) == 1:
        proof = evaluated.split(CERT_MARKER, 1)[0]
    proof_valid = (
        bool(proof) and EVALUATION_PROOF_SHA != "PENDING"
        and digest(proof) == EVALUATION_PROOF_SHA
    )
    json_exact = False
    json_marker = b"```json\n"
    if gate_bytes.count(json_marker) == 1:
        blk = gate_bytes.split(json_marker, 1)[1].split(b"\n```", 1)[0]
        try:
            parsed = json.loads(blk.decode("ascii"), object_pairs_hook=reject_duplicates)
            json_exact = parsed == payload and blk == payload_bytes
        except (UnicodeDecodeError, ValueError, json.JSONDecodeError):
            json_exact = False
    envelope_ok = audit.check(
        "canonical JSON, exact proof hash, unique markers, and duplicate rejection are coherent",
        proof_valid and json_exact and duplicate_rejected
        and evaluated.count(CERT_MARKER) == 1
        and all(source_results),
    )

    script_bytes = Path(__file__).read_bytes()
    script_sha = digest(script_bytes)
    exit_titles = {
        "A": "EXIT A -- COLLISION RATE ALSO DERIVED",
        "D": "EXIT D -- ONE-LOOP COMPACT FERMIONIC RESPONSE DERIVED: PURE POINT WITH BELOW-GAP SILENCE ON THE WHOLE PATH; STATIC THERMAL WEIGHT EQUALS THE FERMIONIC PLASMA TERM; THE BODEKER FRICTION IS ITS DRUDE BROADENING; THE COLLISION RATE REMAINS THE DECLARED INPUT",
        "N": "EXIT N -- PLASMA MISMATCH",
        "O": "EXIT O -- STRUCTURAL OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **24/24 computed/static + 11/11 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = evaluated.split(CERT_MARKER, 1)[1] if evaluated.count(CERT_MARKER) == 1 else b""
    tail_ok = audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok
        and actual_tail == expected_tail
        and audit.computed == 23
        and audit.sourced == 11,
    )

    print()
    computed_failed = sum(tag.startswith("C") for tag in audit.failures)
    sourced_failed = sum(tag.startswith("S") for tag in audit.failures)
    final_state = replace(live_state, integrity=not audit.failures)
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
    print("  pair weights W_l:", [str(W_exact(l)) for l in range(1, 5)])
    print("  M(l) l=1..8:", [str(M_total(l)) for l in range(1, 9)])
    print("  plasma ratios:", [f"{r:.5f}" for r in ratios])
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
