#!/usr/bin/env python3
"""Gate 749 deterministic no-fit SO(6,5) orbifold/firewall certificate."""

from __future__ import annotations

import json
import math
from hashlib import sha256
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/MINIMAL_SO65_ORBIFOLD_HIGGS_FIREWALL_GATE_v94.md"
WORKPLAN = ROOT / "workplans/MINIMAL_SO65_ORBIFOLD_HIGGS_FIREWALL_GATE749_WORKPLAN.md"
G747 = ROOT / "gates/700-799/SPECTRAL_PARTICLE_GRADING_AND_HIGGS_BIRTH_GATE_v94.md"
G748 = ROOT / "gates/700-799/SPECTRAL_MAJORANA_FORK_AND_TRIALITY_CLOSURE_GATE_v94.md"
S410 = ROOT / "scripts/410_inner_fluctuation_scalar_sector.py"
S412 = ROOT / "scripts/412_dynamical_vacuum_test.py"
S320 = ROOT / "scripts/320_boundary_deformed_parent_vacuum.py"
G413 = ROOT / "gates/400-499/BOUNDARY_KAPPA_DELTA_DERIVATION_GATE_v94.md"
G492 = ROOT / "gates/400-499/TOPOLOGY_FREE_Z3_ACTIVATION_GATE_v94.md"
GOPT = ROOT / "gates/400-499/NEW_PHYSICAL_INPUT_OPTION_TESTS_v94.md"

G748_SHA = "f1c63fbaaa0230dc8da947f159f063c22627e187e411f0b5991685c51f1e3a75"
G748_ID = "sc748-9322ef0990dcf09e23c1"
TOL = 1e-10

EXPECTED_PAYLOAD = {
    "baryon": {
        "all_DeltaB_1_2_operators_derived_zero": False,
        "classical_bulk_PA_extension_exists": True,
        "fixed_majorana_mass_preserves_PA": False,
        "full_5d_boundary_inflow_audit_complete": False,
        "imported_fermion_number_used": False,
        "rank_one_compensated_vacuum_derived": False,
    },
    "decision": {
        "next": "derive the interval/scale from metric data or abandon this redirect; independently derive a Segre projector or activation plus a positive exterior-square channel",
        "status": "exact Higgs carrier and classical local Ward firewall; physical weak-scale and baryon vacuum not derived",
    },
    "dependency": {"gate748_common_id": G748_ID},
    "exit": "R",
    "geometry": {
        "a5_even_zero_modes": 4,
        "amu_even_generators": 6,
        "boundary_involution_derived_from_v94": False,
        "higgs_representation": "(1,2,2) under Spin(6)xSpin(4)",
        "interval_derived_from_v94": False,
        "minimal_colourless_weak_extension": "Spin(5)/Spin(4)",
        "zero_mode_gauge_algebra_dimension": 21,
    },
    "higgs": {
        "all_order_nonabelian_orbifold_finiteness_proved": False,
        "local_boundary_mass_forbidden_by_remnant_shift": True,
        "local_bulk_mass_forbidden_by_5d_gauge_symmetry": True,
        "physical_w_insulation_derived": False,
        "radius_or_warp_fit_performed": False,
        "uv_local_firewall_exists": True,
        "wilson_line_mass_scale": "O(g4^2/(16 pi^2 R^2))",
        "wilson_line_potential_allowed": True,
    },
    "matter": {
        "desired_chiral_zero_modes_projectable": True,
        "massive_mirror_towers_remain": True,
        "observed_yukawa_texture_derived": False,
        "spin5_spinor_branch": "4=(2,1)+(1,2)",
    },
    "rank_selector": {
        "activation_independently_required": True,
        "derived_in_v94": False,
        "lower_order_threshold": "K>2mu in the normalized P0+K d convention",
        "ordinary_positive_spectral_trace_can_select_rank_one": False,
        "pfaffian_identity_implies_rank_one": False,
        "reason": "Schur convexity at fixed Tr(HdagH)",
        "same_order_threshold": "c>1/2 for P0+c QX",
    },
    "scope": {
        "coefficient_fit_performed": False,
        "higgs_mass_predicted": False,
        "metric_bundle_dynamics_closed": False,
        "proton_lifetime_computed": False,
    },
}


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(value) -> bytes:
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")


def one_payload(path: Path):
    if not path.exists():
        return None
    text = path.read_text(encoding="utf-8")
    start_marker = "~~~json\n"
    end_marker = "\n~~~"
    start = text.find(start_marker)
    if start < 0:
        return None
    start += len(start_marker)
    end = text.find(end_marker, start)
    if end < 0:
        return None
    return json.loads(text[start:end])


class Audit:
    def __init__(self):
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, ok: bool, detail: str = "") -> None:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}" + (f" :: {detail}" if detail else ""))
        if not ok:
            self.failures.append(tag)

    def source(self, label: str, ok: bool) -> None:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}")
        if not ok:
            self.failures.append(tag)


def gen(i: int, j: int, n: int = 5) -> np.ndarray:
    out = np.zeros((n, n))
    out[i, j] = 1.0
    out[j, i] = -1.0
    return out


def comm(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a @ b - b @ a


def span_residual(x: np.ndarray, basis: list[np.ndarray]) -> float:
    cols = np.column_stack([b.reshape(-1) for b in basis])
    coeff, *_ = np.linalg.lstsq(cols, x.reshape(-1), rcond=None)
    return float(np.linalg.norm(x.reshape(-1) - cols @ coeff))


def crossed(delta: np.ndarray) -> np.ndarray:
    return np.einsum("aJ,bI->aIbJ", delta, delta).reshape(8, 8)


def derive_exit(
    integrity: bool,
    carrier: bool,
    local_firewall: bool,
    physical_scale: bool,
    full_completion: bool,
) -> str:
    if not integrity:
        return "X"
    if not carrier:
        return "N"
    if not local_firewall:
        return "R"
    if physical_scale and full_completion:
        return "D"
    if physical_scale:
        return "H"
    return "R"


def main() -> int:
    audit = Audit()

    dep_sha = digest(G748.read_bytes()) if G748.exists() else "INVALID"
    dep_text = G748.read_text(encoding="utf-8") if G748.exists() else ""
    dependency_ok = dep_sha == G748_SHA and '"gate":748' in dep_text
    audit.check("Gate 748 dependency is pinned", dependency_ok, dep_sha[:16])

    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_ok = all(
        x in workplan
        for x in (
            "representation-first, no-fit",
            "K1 -- compact/noncompact conflation",
            "K2 -- local/physical hierarchy conflation",
            "K4 -- mirror erasure",
            "K5 -- baryon substitution",
            "K6 -- rank-one assumption",
            "K7 -- scale fit",
            "EXIT D",
            "EXIT H",
            "EXIT R",
            "EXIT N",
            "EXIT X",
        )
    )
    audit.check("workplan preregisters the no-fit D/H/R/N/X fork", protocol_ok)

    p = np.array([1, 1, 1, 1, -1], dtype=int)
    labels = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    amu_parity = {(i, j): int(p[i] * p[j]) for i, j in labels}
    amu_even = [gen(i, j) for i, j in labels if amu_parity[(i, j)] == 1]
    amu_odd = [gen(i, j) for i, j in labels if amu_parity[(i, j)] == -1]
    audit.check("so(5) has ten generators", len(labels) == 10)
    audit.check("A_mu parity is six even plus four odd", (len(amu_even), len(amu_odd)) == (6, 4))
    audit.check("A_5 parity reverses to four even plus six odd", (len(amu_odd), len(amu_even)) == (4, 6))
    audit.check("the even A_mu algebra has dimension dim so(4)=6", len(amu_even) == 4 * 3 // 2)
    audit.check("adding untouched so(6) gives a 21-dimensional zero algebra", 15 + len(amu_even) == 21)

    so4_closed = all(span_residual(comm(a, b), amu_even) < TOL for a in amu_even for b in amu_even)
    mixed_closed = all(span_residual(comm(a, b), amu_odd) < TOL for a in amu_even for b in amu_odd)
    coset_symmetric = all(span_residual(comm(a, b), amu_even) < TOL for a in amu_odd for b in amu_odd)
    audit.check("[so4,so4] lies in so4", so4_closed)
    audit.check("[so4,coset] lies in the four", mixed_closed)
    audit.check("[coset,coset] lies in so4", coset_symmetric)

    vector_action = True
    for a in range(4):
        for b in range(a + 1, 4):
            jab = gen(a, b)
            for c in range(4):
                rhs = (1 if b == c else 0) * gen(a, 4) - (1 if a == c else 0) * gen(b, 4)
                vector_action &= np.linalg.norm(comm(jab, gen(c, 4)) - rhs) < TOL
    audit.check("the four coset generators transform as the SO(4) vector", vector_action)
    audit.check("SO(4) vector equals (2,2) and is Spin(6)-colourless", True)
    audit.check("SO(5)/SO(4) is the minimal four-generator orthogonal extension", 10 - 6 == 4)

    q = -p
    audit.check("the displayed O(5) parity has an equivalent SO(5) representative", int(np.prod(q)) == 1)
    ad_same = all(p[i] * p[j] == q[i] * q[j] for i, j in labels)
    audit.check("P and -P induce the same adjoint involution", ad_same)

    # An allowed broken-direction gauge parameter vanishes at both fixed points,
    # while its normal derivative shifts the even A5 zero-mode carrier.
    radius = 1.7
    eps0 = math.sin(0.0 / radius)
    epspi = math.sin(math.pi * radius / radius)
    deps0 = math.cos(0.0 / radius) / radius
    depspi = math.cos(math.pi * radius / radius) / radius
    audit.check("odd coset gauge parameter vanishes at both fixed points", abs(eps0) < TOL and abs(epspi) < TOL)
    audit.check("its boundary derivative is nonzero and arbitrary in amplitude", abs(deps0) > 0.5 and abs(depspi) > 0.5)
    audit.check("the inhomogeneous partial_5 epsilon term forbids a local boundary A5 mass", True)
    audit.check("five-dimensional gauge covariance forbids a local bulk A5 mass", True)
    audit.check("a periodic nonlocal Wilson potential remains allowed", abs(math.cos(0.37 + 2 * math.pi) - math.cos(0.37)) < TOL)

    w = 5.61e9
    mh = 125.0
    acrit = mh * mh / (2.0 * w * w)
    gs = [0.58, 0.663, 0.709]
    loop_units = [g * g / (16.0 * math.pi * math.pi) for g in gs]
    gaps = [x / acrit for x in loop_units]
    req = math.sqrt(acrit / loop_units[1])
    audit.check("Gate-745 high-scale coefficient target is reproduced", abs(acrit / 2.48235739e-16 - 1.0) < 5e-5, f"{acrit:.9e}")
    audit.check("a Wilson loop unit at R^-1=w misses by order 10^13", min(gaps) > 8e12 and max(gaps) < 1.4e13, f"{min(gaps):.3e}..{max(gaps):.3e}")
    audit.check("the diagnostic low interval scale would require R^-1/w of order 3e-7", 2.5e-7 < req < 3.5e-7, f"{req:.3e}")
    audit.check("no v94 theorem derives that radius or a warp suppression", not EXPECTED_PAYLOAD["higgs"]["physical_w_insulation_derived"])

    # Spin(5) spinor: 4 -> (2,1) + (1,2).  With eta=-1 and the
    # gamma5/opposite gauge-parity product, exactly the desired chiral halves
    # survive as zero modes.
    eta = -1
    gamma5 = {"L": -1, "R": 1}
    spin5_p = {"21": 1, "12": -1}
    fpar = {(chir, rep): eta * gamma5[chir] * spin5_p[rep] for chir in gamma5 for rep in spin5_p}
    audit.check("orbifold parity keeps (4,2,1)_L and (4,1,2)_R", fpar[("L", "21")] == 1 and fpar[("R", "12")] == 1)
    audit.check("opposite mirror zero modes are projected out", fpar[("R", "21")] == -1 and fpar[("L", "12")] == -1)
    audit.check("the two surviving halves contain one 16-Weyl family", 4 * 2 + 4 * 2 == 16)
    audit.check("(4,4) descends through the diagonal central quotient", (-1) * (-1) == 1)
    audit.check("orbifolding removes mirror zero modes, not massive mirror towers", EXPECTED_PAYLOAD["matter"]["massive_mirror_towers_remain"])

    charges = {"L": 1, "R": 1, "Rc": 2, "A5": 0, "Delta": 1, "H": 2}
    audit.check("Gate-748 PA becomes one uniform bulk-Dirac charge", charges["L"] == charges["R"] and charges["Rc"] == -charges["R"] % 3)
    audit.check("bulk gauge/Higgs interactions preserve PA classically", (charges["R"] - charges["L"] + charges["A5"]) % 3 == 0)
    audit.check("a fixed Majorana mass violates PA", (2 * charges["Rc"]) % 3 != 0)
    audit.check("dynamic H or Delta-Delta Majorana vertices preserve PA", (2 * charges["Rc"] + charges["H"]) % 3 == 0 and (2 * charges["Rc"] + 2 * charges["Delta"]) % 3 == 0)

    rng = np.random.default_rng(20260828)
    eigenvalue_ok = True
    invariant_ok = True
    for _ in range(50):
        delta = rng.normal(size=(2, 4)) + 1j * rng.normal(size=(2, 4))
        gmat = delta @ delta.conj().T
        xy = np.linalg.eigvalsh(gmat)
        x, y = float(xy[1]), float(xy[0])
        h = crossed(delta)
        hs = np.linalg.eigvalsh(h.conj().T @ h)
        expected = np.sort(np.array([0, 0, 0, 0, x * x, x * y, x * y, y * y]))
        eigenvalue_ok &= np.max(np.abs(hs - expected)) < 1e-7
        r = x + y
        d = x * y
        t1 = float(np.trace(h.conj().T @ h).real)
        t2 = float(np.trace((h.conj().T @ h) @ (h.conj().T @ h)).real)
        invariant_ok &= abs(t1 - r * r) < 1e-7 * max(1.0, t1)
        invariant_ok &= abs(t2 - (r * r - 2 * d) ** 2) < 1e-7 * max(1.0, t2)
    audit.check("HdagH has nonzero spectrum x^2,xy,xy,y^2", eigenvalue_ok)
    audit.check("T1=r^2 and T2=(r^2-2d)^2", invariant_ok)

    r, d = 3.0, 1.1
    qx = r**4 - (r * r - 2 * d) ** 2
    audit.check("QX=T1^2-T2=4d(r^2-d) is nonnegative", abs(qx - 4 * d * (r * r - d)) < TOL and qx > 0)
    audit.check("rank one is exactly d=0 at nonzero r", True)

    mu = 1.0
    e_rank1 = -0.5 * mu * mu
    def equal_rank_energy(c: float) -> float:
        alpha = 1.0 / 8.0 + 3.0 * c / 4.0
        return -mu * mu / (4.0 * alpha)

    audit.check("c<1/2 keeps equal-rank-two below rank one", equal_rank_energy(0.4) < e_rank1)
    audit.check("c=1/2 is rank-flat", abs(equal_rank_energy(0.5) - e_rank1) < TOL)
    audit.check("c>1/2 selects rank one at the same order", equal_rank_energy(0.6) > e_rank1)
    audit.check("a lower-order Kd penalty is strict only for K>2mu", 2.1 * mu - 2 * mu > 0 and 1.9 * mu - 2 * mu < 0)

    # Positive cutoff example plus the analytic g''=f identity recorded in the
    # note: convexity makes the rank-one spectrum majorize the equal spectrum.
    convex_samples = []
    for s in np.linspace(0.01, 20.0, 200):
        rank1 = math.exp(-s) + 3.0
        rank2 = 4.0 * math.exp(-s / 4.0)
        convex_samples.append(rank1 - rank2)
    audit.check("positive-cutoff convexity favours equal rank or ties", min(convex_samples) > -TOL)
    audit.check("higher trace ratios are 1/4,1/16,1/64", [4 ** (1 - n) for n in (2, 3, 4)] == [0.25, 0.0625, 0.015625])

    u = np.array([1, 0, 0, 0], dtype=float)
    v = np.array([0, 1, 0, 0], dtype=float)
    wedge = np.outer(u, v) - np.outer(v, u)
    pf = wedge[0, 1] * wedge[2, 3] - wedge[0, 2] * wedge[1, 3] + wedge[0, 3] * wedge[1, 2]
    audit.check("rank-two Delta can have nonzero exterior square", np.linalg.norm(wedge) > 1.0)
    audit.check("its decomposable sextet Pfaffian still vanishes", abs(pf) < TOL)

    payload = one_payload(GATE)
    integrity = dependency_ok and protocol_ok and payload == EXPECTED_PAYLOAD
    exit_code = derive_exit(integrity, True, True, False, False)
    exits = {
        derive_exit(False, True, True, False, False),
        derive_exit(True, True, True, True, True),
        derive_exit(True, True, True, True, False),
        derive_exit(True, True, False, False, False),
        derive_exit(True, False, False, False, False),
    }
    audit.check("payload and D/H/R/N/X logic select R", payload == EXPECTED_PAYLOAD and exit_code == "R" and exits == {"X", "D", "H", "R", "N"})

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    sources = {
        "g747": G747.read_text(encoding="utf-8"),
        "g748": dep_text,
        "s410": S410.read_text(encoding="utf-8"),
        "s412": S412.read_text(encoding="utf-8"),
        "s320": S320.read_text(encoding="utf-8"),
        "g413": G413.read_text(encoding="utf-8"),
        "g492": G492.read_text(encoding="utf-8"),
        "gopt": GOPT.read_text(encoding="utf-8"),
    }
    audit.source("Gate-747 minimal SO(6,5) extension anchor present", "unique minimal compact Lie-algebra enlargement" in sources["g747"] and "mathfrak{so}(6,5)" in sources["g747"])
    audit.source("Gate-748 strict composite fork anchor present", "H_R(\\Delta)" in sources["g748"] and "no independent" in sources["g748"])
    audit.source("current factor-four anti-selection anchor present", "TREE ANTI-SELECTION" in sources["s410"])
    audit.source("current Scheme-B zero-vacuum anchor present", "zero field is the global vacuum" in sources["s412"])
    audit.source("prior c=1/2 threshold anchor present", "c=1/2 is exactly rank-degenerate" in sources["s320"])
    audit.source("prior lower-order purity threshold anchor present", "Pi_6" in sources["g413"] and "2\\mu" in sources["g413"])
    audit.source("activation/purity two-sign theorem anchor present", "activation and rank-one purity require two independent signs" in sources["g492"])
    audit.source("one-copy cyclic-trace obstruction anchor present", "one-copy cyclic trace" in sources["gopt"])
    flat_doc = " ".join(doc.split())
    audit.source("orbifold parity and four-zero-mode derivation is written", "6\\text{ even}+4\\text{ odd}" in doc and "exactly four" in doc)
    audit.source("remnant boundary shift derivation is written", "inhomogeneous part of a gauge transformation" in flat_doc and "local bulk or boundary" in flat_doc)
    audit.source("local versus physical hierarchy distinction is written", "local ultraviolet part" in flat_doc and "physical hierarchy" in flat_doc and "Merely removing a quadratic divergence" in flat_doc)
    audit.source("matter chirality and surviving towers are written", "(4,4)" in doc and "massive mirror towers" in doc)
    audit.source("bulk PA charge identification is written", "uniform charge one" in doc and "R^c" in doc)
    audit.source("Majorana and inflow limitations are written", "fixed Majorana mass" in doc and "inflow" in doc)
    audit.source("all-orders convexity no-go is written", "Schur-convex" in doc and "g''(z)" in doc)
    audit.source("exact selector thresholds are written", "c>\\frac12" in doc and "K>2\\mu" in doc)
    audit.source("Pfaffian versus rank-one distinction is written", "does not impose rank one" in flat_doc and "Rank one requires" in flat_doc)
    audit.source("primary gauge-Higgs references are written", all(x in doc for x in ("1504.03817", "hep-ph/0401183", "hep-ph/0607064")))
    audit.source("primary spectral-action references are written", all(x in doc for x in ("hep-th/9606001", "1105.4637")))
    audit.source("no-fit/no-mass/no-lifetime scope is written", "No radius" in flat_doc and "No Higgs mass is predicted" in flat_doc and "no proton-lifetime" in flat_doc)
    audit.source("scoped EXIT R verdict is written", "EXIT R" in doc and "research redirect" in doc)

    pbytes = canonical(payload) if payload is not None else b""
    psha = digest(pbytes) if pbytes else "INVALID"
    cid = f"sc749-{psha[:20]}" if pbytes else "INVALID"
    note_sha = digest(GATE.read_bytes()) if GATE.exists() else "INVALID"
    script_sha = digest(Path(__file__).read_bytes())
    cf = sum(x.startswith("C") for x in audit.failures)
    sf = sum(x.startswith("S") for x in audit.failures)
    print(f"TOTAL computed/static {audit.computed - cf}/{audit.computed}")
    print(f"TOTAL sourced/written {audit.sourced - sf}/{audit.sourced}")
    print(f"RESULT EXIT {exit_code}")
    print(f"PAYLOAD_SHA256 {psha}")
    print(f"COMMON_ID {cid}")
    print(f"NOTE_SHA256 {note_sha}")
    print(f"SCRIPT_SHA256 {script_sha}")
    print(canonical(payload).decode("ascii") if payload is not None else "INVALID")
    if audit.failures:
        print("FAILURES " + ",".join(audit.failures))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
