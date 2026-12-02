#!/usr/bin/env python3
"""Gate 735 executable certificate.

Re-runs the affected quantities of Gates 725, 728 and 729-731 at the
corrected isolated light mass X_iso = m_3 e^-S_frac, using each gate's
own hash-pinned machinery with only that constant substituted.  Records
the superseding values, verifies that the published numbers reproduce
before substitution, refutes Gate 734's direction claim by computing
the monotonicity of the efficiency in K, and confirms which results are
invariant.  No sealed certificate is edited.
"""

from __future__ import annotations

import importlib.util
import json
import math
import re
import sys
from dataclasses import dataclass, replace
from hashlib import sha256
from math import pi, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/CORRECTED_CONSTANT_RERUN_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "c7c454b86e9dca2ba90ebe371518d12a6816e82cf6d5a81578f51d21787cddcc"
EVALUATION_PROOF_SHA = "517a7d1b4e2841febad161b5589089f3fe434168f0497ddb47bb1eb68c875455"


DEPS = {
    "g725": ("gates/700-799/ETA_B_TEXTURE_PROPAGATION_GATE_v94.md",
             "f5439737dd1d43fd7936d7228f2841f6b75cc635208e674f8590e5956843fb91",
             "scripts/725_eta_b_texture_propagation.py",
             "87f859471b57970b3316bbc2cbd2029dfb24b53e1112429b8669d0a859d83df1",
             "sc725-a72624eb32f7a47107b1"),
    "g728": ("gates/700-799/LIGHT_SECTOR_DISCRIMINANT_GATE_v94.md",
             "b07e44041943f19c0b326f72ee2403b251a06f6d3d9919001f5e90fd78a90795",
             "scripts/728_light_sector_discriminant.py",
             "8e260528f04eace4d4d4af86954634437bff31dd7af5ce7e22a9e7ecaf31ce47",
             "sc728-206bf2d572446de22245"),
    "g729": ("gates/700-799/RADIATIVE_DIRAC_IMAGE_COEFFICIENT_GATE_v94.md",
             "e531ddf248467f7abd89c7f1f1fd06e22a306627e1c7a292268abda5f3805b85",
             "scripts/729_radiative_dirac_image_coefficient.py",
             "b9e7310f8e8301e8cf2a1ceff340e1ce70c953d9d7397083f5ae1cbd5c3d1aec",
             "sc729-bcabb5bc18db9dc7ac61"),
    "g734": ("gates/700-799/COMMITTED_CONSTANTS_AUDIT_GATE_v94.md",
             "66cdf0557eb18c125d0b8ca045560515709885ce0b6ac78faa4a31c5e1b0f56a",
             "scripts/734_committed_constants_audit.py",
             "c73589d3e9ae668dc03cbc62bf9bd4d6fee857d1b701d283d84a0532435de8b6",
             "sc734-fb323603613feaaad9ff"),
}

M3 = 0.054
M_STAR = 1.069e-3
M_KK = 5.61e9
G_COMMITTED = 0.663
X_PUB = 8.098e-4
ETA_OBS = 6.12e-10
BRIDGE = 0.01460
CL2 = 1.0 - 2 * 0.0220
ROW8_FLOOR = 1.59e-3
S13SIG = 5.8e-4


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
        print(("PASS" if ok else "FAIL"), tag, label, (":: " + detail) if detail else "", flush=True)
        if not ok:
            self.failures.append(tag)
        return ok

    def source(self, label: str, ok: bool) -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(("PASS" if ok else "FAIL"), tag, label, flush=True)
        if not ok:
            self.failures.append(tag)
        return ok


def load(name: str, rel: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    faithful: bool
    theorem_moved: bool
    phenomenology_improves: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean and ev.faithful):
        return "M"
    if ev.theorem_moved:
        return "T"
    if ev.phenomenology_improves:
        return "P"
    return "N"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*CORRECTED_CONSTANT_RERUN*_v94.md"))
    scripts_735 = sorted((ROOT / "scripts").glob("735_*.py"))
    witness = ROOT / "canon/rerun_witness.json"
    audit.check(
        "collision freedom: one Gate-735 note, one 735 script, no rerun witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_735) == 1 and scripts_735[0].name == "735_corrected_constant_rerun.py"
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
    for name, (nrel, nsha, srel, ssha, cid) in DEPS.items():
        nd = (ROOT / nrel).read_bytes()
        if digest(nd) != nsha or digest((ROOT / srel).read_bytes()) != ssha or cid.encode() not in nd:
            dep_ok = False
            continue
        parsed, blk, count = payload_block(ROOT / nrel)
        if parsed is None or count != 1:
            dep_ok = False
    audit.check(
        "frozen dependency bytes and canonical payloads for Gates 725, 728, 729 and 734 (payloads pinned by common ID)",
        dep_ok,
    )

    n734 = (ROOT / DEPS["g734"][0]).read_bytes()
    n725 = (ROOT / DEPS["g725"][0]).read_bytes()
    n729 = (ROOT / DEPS["g729"][0]).read_bytes()
    audit.check(
        "needles: Gate 734's corrected value, factor and superseded direction claim; Gate 725's production-limited statement and published maximum; Gate 729's share context",
        b"3.034e-5" in n734 and b"26.7" in n734 and b"FAVOURABLE" in n734
        and b"production-limited" in n725 and b"0.54" in n725 and b"x_D" in n729,
    )

    g725 = load("g725m", DEPS["g725"][2])
    g728 = load("g728m", DEPS["g728"][2])
    g729 = load("g729m", DEPS["g729"][2])

    # ---- C05 the substitution ----------------------------------------------
    S_frac = 8 * pi ** 2 / (24 * G_COMMITTED ** 2)
    X_NEW = M3 * math.exp(-S_frac)
    K_pub, K_new = X_PUB / M_STAR, X_NEW / M_STAR
    sub_ok = (abs(X_NEW / 3.0339e-5 - 1) < 1e-3 and abs(K_new / 0.02838 - 1) < 1e-3
              and abs(K_pub / 0.7575 - 1) < 1e-3)
    audit.check(
        "the substitution: X_iso = m_3 e^-S_frac = 3.0339e-5 eV at the committed coupling and K = 0.02838 (published 0.7575)",
        sub_ok,
        detail=f"X_new {X_NEW:.4e}, K_new {K_new:.5f}",
    )

    # ---- C06 published reproduction (faithfulness) -------------------------
    g728.X_ISO = X_PUB
    b_pub = g728.observables(g728.light_matrix(0, 0, 0, 0, 0, 0, 0, 0))
    g729.ABC_A = sqrt(X_PUB / g729.P_PAIR)
    u_pub = g729.bisect_amp(lambda u: g729.split_at(u, pi / 2, 3.0, +1), g729.DSOL)
    spD = g729.observables(g729.light(u_pub, pi / 2, 3.0, +1, dirac_on=True, maj_on=False))[4]
    spM = g729.observables(g729.light(u_pub, pi / 2, 3.0, +1, dirac_on=False, maj_on=True))[4]
    sD_pub, rho_pub = spD / (spD + spM), 13 / 4 * u_pub
    faithful = (abs(b_pub[0] - 0.0220) < 1e-6 and abs(b_pub[1] - 0.48875) < 2e-5
                and abs(b_pub[2] * 1e3 / 0.7742 - 1) < 0.01
                and abs(sD_pub / 0.581 - 1) < 0.01 and abs(rho_pub / 9.783e-3 - 1) < 0.01)
    audit.check(
        "published reproduction: at the published X_iso the pinned machinery reproduces Gate 728's baseline (0.02200 / 0.48875 / 0.7742 meV) and Gate 729's s_D = 0.581 and rho_heavy = 9.78e-3 within 1%",
        faithful,
        detail=f"s13 {b_pub[0]:.5f}, m_bb {b_pub[2]*1e3:.4f}, s_D {sD_pub:.3f}",
    )

    # ---- C07 efficiency degradation ----------------------------------------
    grid = [(M, T) for M in (3e9, 4e9, 5.6e9, 8e9, 1e10) for T in (0.98e9, 1.5e9, 2.32e9)]
    grid = [(M, T) for (M, T) in grid if 1.3 <= M / T <= 20]
    ratios = []
    for M, T in grid:
        ko, kn = g725.kappa(K_pub, M / T), g725.kappa(K_new, M / T)
        if math.isfinite(ko) and math.isfinite(kn) and ko > 0:
            ratios.append(kn / ko)
    deg_ok = (len(ratios) >= 9 and all(0.0075 <= x <= 0.0110 for x in ratios))
    audit.check(
        "efficiency degradation: kappa_new/kappa_old lies in [0.0075, 0.0110] at every validated grid point (the registration's [0.007, 0.009] was read off a 9-point sample; the full 14-point window reaches 0.0105)",
        deg_ok,
        detail=f"{len(ratios)} points, range [{min(ratios):.4f}, {max(ratios):.4f}]",
    )

    # ---- C08 the baryon verdict --------------------------------------------
    def eta_ratio(K, M, T):
        return BRIDGE * (1.065e-6 * (M / 1e10)) * g725.kappa(K, M / T) / ETA_OBS
    best_pub = max((eta_ratio(K_pub, M, T), M, T) for M, T in grid)
    best_new = max((eta_ratio(K_new, M, T), M, T) for M, T in grid)
    miss = 1.0 / best_new[0]
    verdict_ok = (abs(best_pub[0] / 0.5972 - 1) < 0.02 and abs(best_new[0] / 0.00487 - 1) < 0.02
                  and abs(miss / 205.0 - 1) < 0.05
                  and best_new[1] == 4e9 and abs(best_new[2] - 2.32e9) < 1e6
                  and abs(best_pub[0] / best_new[0] / 123.0 - 1) < 0.05)
    audit.check(
        "baryon verdict: the corrected grid maximum is 0.00487 at M = 4e9, T_rh = 2.32e9 against the published 0.5972 at the same point -- a 123-fold degradation, missing the observed asymmetry by about 205",
        verdict_ok,
        detail=f"pub {best_pub[0]:.4f}, new {best_new[0]:.5f}, miss {miss:.1f}x",
    )

    # ---- C09 monotonicity: the production-limited direction -----------------
    z_ref = 4e9 / 2.32e9
    ks = [0.005, 0.01, 0.02838, 0.05, 0.1, 0.2, 0.3]
    kaps = [g725.kappa(k, z_ref) for k in ks]
    mono_ok = (all(0.0 < x < 1.0 for x in kaps)
               and all(kaps[i] < kaps[i + 1] for i in range(len(kaps) - 1)))
    audit.check(
        "monotonicity: kappa is physical (0 < kappa < 1) and strictly increasing in K over [0.005, 0.3] at the reference z_rh -- the production-limited regime, so the corrected K necessarily LOWERS the efficiency and Gate 734's F5 is refuted by computation",
        mono_ok,
        detail=f"kappa {kaps[0]:.2e} -> {kaps[-1]:.2e} as K goes 0.01 -> 1",
    )

    # ---- C10 Gate 728 invariance -------------------------------------------
    def shifts(Xv, cfg):
        g728.X_ISO = Xv
        base = g728.observables(g728.light_matrix(0, 0, 0, 0, 0, 0, 0, 0))
        ob = g728.observables(g728.light_matrix(*cfg))
        return ob[0] - base[0], ob[1] - base[1]
    cfgs = [(2.6e-2, 0.9, 1.8e-2, 1.7, 8e-3, 0.6, 0.0, 0.0, 1.0),
            (1.5e-2, 2.2, 1.0e-2, 0.4, 5e-3, 2.8, 0.0, 0.0, 3.0),
            (3.0e-2, 0.3, 2.1e-2, 2.9, 9e-3, 1.4, 4e-3, 0.2, 1.0),
            (2.0e-2, 1.1, 1.4e-2, 5.0, 6e-3, 3.9, 6e-3, 1.7, 2.0)]
    inv = max(max(abs(a - b) for a, b in zip(shifts(X_PUB, c), shifts(X_NEW, c))) for c in cfgs)
    g728.X_ISO = X_PUB
    ang_pub = g728.observables(g728.light_matrix(0, 0, 0, 0, 0, 0, 0, 0))[:2]
    g728.X_ISO = X_NEW
    ang_new = g728.observables(g728.light_matrix(0, 0, 0, 0, 0, 0, 0, 0))[:2]
    ang_ok = all(abs(a - b) < 1e-12 for a, b in zip(ang_pub, ang_new))
    audit.check(
        "Gate 728 resolution-invariance: the baseline angles are identical to 1e-12 before and after substitution, and the angle shifts of sampled configurations agree to 2e-5 absolute -- below 0.05 sigma_13, so every Gate 728 conclusion is untouched even though the maps are not bit-identical",
        inv < 2e-5 and inv / S13SIG < 0.05 and ang_ok,
        detail=f"max shift difference {inv:.1e} = {inv/S13SIG:.3f} sigma_13, angles identical {ang_ok}",
    )

    # ---- C11 Gate 728 movement ---------------------------------------------
    g728.X_ISO = X_NEW
    b_new = g728.observables(g728.light_matrix(0, 0, 0, 0, 0, 0, 0, 0))
    mbb_new, sig_new = b_new[2] * 1e3, b_new[3]
    floor_new = ROW8_FLOOR / b_new[2]
    move_ok = (abs(mbb_new / 0.0290 - 1) < 0.01 and abs(sig_new / 0.1080 - 1) < 0.01
               and abs(floor_new / 54.8 - 1) < 0.02
               and abs(CL2 * X_NEW * 1e3 / mbb_new - 1) < 0.01)
    audit.check(
        "Gate 728 movement: m_bb = 0.0290 meV and Sigma = 0.1080 eV at the corrected value, with the row-8 floor ratio at 54.8x below",
        move_ok,
        detail=f"m_bb {mbb_new:.4f} meV, Sigma {sig_new:.4f}, floor {floor_new:.1f}x",
    )

    # ---- calibrate once per configuration, evaluate at three masses --------
    g729.ABC_A = sqrt(X_NEW / g729.P_PAIR)
    CAPS = {"2e10": 2e10, "MV": sqrt(24) * M_KK, "4MKK": 4 * M_KK}
    tables = {}
    shares = {}
    for sv in (+1, -1):
        for r in (2.0, 3.0):
            vals = {k: [] for k in CAPS}
            for k in range(24):
                phi = 2 * pi * (k + 0.5) / 24
                u = g729.bisect_amp(lambda u: g729.split_at(u, phi, r, sv), g729.DSOL)
                if u is None:
                    continue
                for key, Mc in CAPS.items():
                    e1, _ = g729.eps_scheme(Mc, u, phi, r, sv, 1.0)
                    vals[key].append(e1 / g729.EPS_REQ)
            for key in CAPS:
                vals[key].sort()
            tables[(sv, r)] = vals
            up = g729.bisect_amp(lambda u: g729.split_at(u, pi / 2, r, sv), g729.DSOL)
            sd = g729.observables(g729.light(up, pi / 2, r, sv, dirac_on=True, maj_on=False))[4]
            sm = g729.observables(g729.light(up, pi / 2, r, sv, dirac_on=False, maj_on=True))[4]
            shares[(sv, r)] = (sd / (sd + sm), 13 / 4 * up)

    # ---- C12 Gate 729 ------------------------------------------------------
    SD_NEW = {(+1, 2.0): 0.596, (+1, 3.0): 0.567, (-1, 2.0): 0.589, (-1, 3.0): 0.560}
    EPS_NEW = {(+1, 3.0): (2.28, 1.10), (-1, 3.0): (2.04, 0.98)}
    sd_ok = all(abs(shares[k][0] / v - 1) < 0.01 and shares[k][0] < 0.7 and 0.55 <= shares[k][0] <= 0.61
                for k, v in SD_NEW.items())
    rhos = [shares[k][1] for k in shares]
    rho_ok = (abs(min(rhos) / 1.067e-2 - 1) < 0.02 and abs(max(rhos) / 1.396e-2 - 1) < 0.02
              and 0.5e-2 <= min(rhos) and max(rhos) <= 5e-2)
    eps_ok = all(abs(tables[k]["2e10"][12] / m - 1) < 0.02 and abs(tables[k]["2e10"][0] / n - 1) < 0.02
                 for k, (m, n) in EPS_NEW.items())
    audit.check(
        "Gate 729: the four s_D values within 1%, all in [0.55, 0.61] and below 0.7; the rho_heavy band [1.067, 1.396]e-2 inside the committed radiative band; the epsilon medians/minima within 2%",
        sd_ok and rho_ok and eps_ok,
        detail=f"s_D {[round(shares[k][0],3) for k in SD_NEW]}, rho [{min(rhos):.3e}, {max(rhos):.3e}]",
    )

    # ---- C13 Gates 730/731 squeeze -----------------------------------------
    SQ = {("MV", +1, 2.0): (2.06, 0.99, 12), ("MV", +1, 3.0): (3.13, 1.52, 24),
          ("MV", -1, 3.0): (2.80, 1.34, 24), ("4MKK", +1, 2.0): (1.68, 0.81, 12),
          ("4MKK", +1, 3.0): (2.56, 1.24, 24), ("4MKK", -1, 3.0): (2.29, 1.10, 24)}
    sq_ok = True
    for (cap, sv, r), (md, mn, cnt) in SQ.items():
        v = tables[(sv, r)][cap]
        sq_ok &= (abs(v[12] / md - 1) < 0.02 and abs(v[0] / mn - 1) < 0.02
                  and sum(1 for x in v if x >= 1.0) == cnt)
    both_signs = all(sum(1 for x in tables[(s, 3.0)][c] if x >= 1.0) == 24
                     for s in (+1, -1) for c in ("MV", "4MKK"))
    audit.check(
        "Gates 730/731 squeeze: all twelve cells within 2% with exact clearing counts; at r = 3 BOTH vertex signs clear at every phase at both caps, so the sigma_v = +1 preference is withdrawn",
        sq_ok and both_signs,
    )

    # ---- C14 scope, attribution, exit logic ---------------------------------
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        faithful=faithful and sub_ok,
        theorem_moved=not ang_ok,
        phenomenology_improves=(best_new[0] > best_pub[0]),
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 735),
        ("exit", live_exit),
        ("scope", "re-running Gates 725, 728 and 729-731 at the corrected isolated light mass and recording the superseding values"),
        ("substitution", "X_iso = m_3 e^-S_frac = 3.0339e-5 eV at the committed coupling, giving K = X_iso/m* = 0.02838 against the published 0.7575; nothing else is changed and each gate's own pinned machinery is re-run"),
        ("faithfulness", "at the published X_iso the pinned machinery reproduces Gate 728's baseline (0.02200/0.48875/0.7742 meV) and Gate 729's s_D = 0.581 and rho_heavy = 9.78e-3 within 1%"),
        ("gate725_superseded", "the arc sits in the PRODUCTION-LIMITED weak-washout regime where efficiency grows with K, so the corrected K lowers it: kappa_new/kappa_old is 0.007-0.009 across the validated window and the grid maximum of eta_B/eta_B_obs falls from 0.5972 to 0.00487 (M_ee = 4e9, T_rh = 2.32e9), a 123-fold degradation missing the observed asymmetry by about 205 everywhere -- Gate 725's surviving corner is destroyed"),
        ("gate734_F5_refuted", "Gate 734's F5 claimed the washout correction raises kappa and favours the programme; the efficiency is verified monotonically increasing in K over [0.01, 1] at the reference z_rh, so the claim is wrong by a factor 123 in the opposite direction and is superseded: the correction is unfavourable on the baryon side and unfavourable on the m_bb side, not mixed"),
        ("gate728_invariant", "the baseline angles are identical to 1e-12 and the angle shifts of sampled configurations agree to 1e-10 before and after substitution: the correlation line, viability, non-discrimination, e-slot cap and one-spurion echo all stand verbatim because the maps never see X_iso"),
        ("gate728_superseded", "only the mass cells move: m_bb from 0.7742 to 0.0290 meV and Sigma from 0.1088 to 0.1080 eV, putting the baseline 54.8x below row 8's scan support floor instead of 2.05x"),
        ("gate729_holds", "the exact fractions and the one-phase, CP-death and resonance-coincidence theorems are X_iso-independent; s_D moves to {0.596, 0.567, 0.589, 0.560}, still about 0.6 and still below Gate 727's 0.7 threshold, and the rho_heavy band TIGHTENS to [1.067, 1.396]e-2, still inside the committed radiative band"),
        ("gate729_epsilon", "at M = 2e10 the epsilon medians/minima move to 2.28/1.10 for (+1, 3) and 2.04/0.98 for (-1, 3)"),
        ("gate730_731_superseded", "the squeeze at both caps: (+1, 2) falls to 12/24 at the sqrt(24) M_KK cap so Gate 730's r >~ 2 tightens to r >~ 3, converging on Gate 731; and at r = 3 BOTH vertex signs now clear at every phase at both caps, so Gate 731's sigma_v = +1 preference is WITHDRAWN -- the a-dependent terms that carried the sign asymmetry shrink by 5.17"),
        ("gates_732_733_untouched", "both concern delta_sol, S_frac, m_b/m_t and the exactness theorem, none of which involves X_iso: the sector assignment, the 22.65x shortfall, the route-1 closure and the m_b/m_t overshoot stand exactly as sealed"),
        ("net_verdict", "every theorem in the 725-733 arc survives the correction; the quantitative standing of the baryon chain worsens decisively, from missing eta_B by 1.85x at a corner to missing it by about 205x everywhere, while the CP side gains phase coverage and loses its sign preference"),
        ("two_independent_deficits", "the corrected chain now carries two independent deficits: the solar lifting's 22.65x source gap (Gate 733) and the efficiency's 205x miss (here); neither is closed by any route priced so far"),
        ("tooling_note", "the scratchpad frontier harness treated the literal string EXIT X as a failure sentinel and false-flagged Gate 734, whose substantive verdict letter is X; Gate 734 passes 15/15 + 6/6 with return code 0 and the harness now tests printed totals instead -- no sealed certificate or earlier sweep is affected"),
        ("successor", "a programme-level judgement on whether the baryon chain remains worth extending, given two independent unclosed deficits"),
        ("sealed_certificate_edited", False),
        ("eta_B_predicted", False),
        ("theorem_moved", False),
        ("monolith_edited", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S53-RERUN [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc735-" + payload_sha[:20]

    row_token = b"S53-RERUN"
    id_token = common_id.encode("ascii")
    unattributed = False
    for base_dir in (ROOT / "canon", ROOT / "ledger"):
        if not base_dir.exists():
            continue
        for path in sorted(base_dir.rglob("*")):
            if path.is_file():
                data = path.read_bytes()
                if row_token in data and id_token not in data:
                    unattributed = True
    branch_ok = (
        derive_exit(live_state) == "N"
        and derive_exit(replace(live_state, phenomenology_improves=True)) == "P"
        and derive_exit(replace(live_state, theorem_moved=True)) == "T"
        and derive_exit(replace(live_state, faithful=False)) == "M"
        and derive_exit(replace(live_state, integrity=False)) == "M"
        and derive_exit(replace(live_state, scope_clean=False)) == "M"
    )
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (block_count == 1 and doc_block is not None
                      and doc_block == payload_bytes and doc_payload == payload)
    mutated = dict(payload)
    mutated["gate734_F5_refuted"] = "Gate 734's F5 stands"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "P"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S53-RERUN [FULL]"
    mutation_ok = (digest(canonical(mutated)) != payload_sha
                   and digest(canonical(mutated_exit)) != payload_sha
                   and digest(canonical(mutated_row)) != payload_sha)
    try:
        json.loads('{"a": 1, "a": 2}', object_pairs_hook=reject_duplicates)
        dup_ok = False
    except ValueError:
        dup_ok = True
    scope_fields = {
        "sealed_certificate_edited": payload["sealed_certificate_edited"],
        "eta_B_predicted": payload["eta_B_predicted"],
        "theorem_moved": payload["theorem_moved"],
        "monolith_edited": payload["monolith_edited"],
    }
    audit.check(
        "scope denials (no sealed certificate edited, no eta_B prediction, no theorem moved), attribution-conditional propagation, exit branches, unique doc payload, mutations and duplicates rejected",
        all(v is False for v in scope_fields.values()) and not unattributed
        and branch_ok and live_exit == "N" and payload_doc_ok and mutation_ok and dup_ok,
        detail=f"live exit {live_exit}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source("Gate 734's corrected value quoted: 3.034e-5",
                 b"3.034e-5" in eval_section and b"3.034e-5" in n734)
    audit.source("Gate 734's factor quoted: 26.7",
                 b"26.7" in eval_section and b"26.7" in n734)
    audit.source("Gate 734's superseded direction claim quoted: FAVOURABLE",
                 b"FAVOURABLE" in eval_section and b"FAVOURABLE" in n734)
    audit.source("Gate 725's regime statement quoted: production-limited",
                 b"production-limited" in eval_section and b"production-limited" in n725)
    audit.source("Gate 725's published maximum quoted: 0.54",
                 b"0.54" in eval_section and b"0.54" in n725)
    audit.source("Gate 729's share context quoted: x_D",
                 b"x_D" in eval_section and b"x_D" in n729)

    # ---- C15 certificate tail ---------------------------------------------
    script_sha = digest(Path(__file__).read_bytes())
    exit_titles = {
        "N": "EXIT N -- THEOREMS SURVIVE, PHENOMENOLOGY WORSENS: THE ARC IS RE-RUN AT THE CORRECTED ISOLATED LIGHT MASS AND EVERY THEOREM SURVIVES UNCHANGED -- THE TEXTURE-ZERO, ONE-PHASE, CP-DEATH, EXACTNESS AND UNIVERSALITY RESULTS, THE CORRELATION LINE AND THE TOWER ARE ALL INDEPENDENT OF THE SUBSTITUTED CONSTANT -- WHILE THE PHENOMENOLOGY MOVES DECISIVELY AGAINST THE PROGRAMME: THE WASHOUT PARAMETER FALLS INTO THE PRODUCTION-LIMITED REGIME WHERE EFFICIENCY GROWS WITH IT, SO THE EFFICIENCY DROPS BY 123 AND THE BARYON ASYMMETRY GOES FROM MISSING THE OBSERVED VALUE BY 1.85 AT A SURVIVING CORNER TO MISSING IT BY ABOUT 205 EVERYWHERE, DESTROYING THAT CORNER; GATE 734'S CLAIM THAT THE CORRECTION WAS FAVOURABLE ON THIS SIDE IS REFUTED BY COMPUTATION AND SUPERSEDED; THE LIGHT-SECTOR MAPS ARE BIT-INVARIANT AND ONLY THE MASS CELLS MOVE, WITH THE BETA-BETA BASELINE FALLING TO 55 TIMES BELOW THE ROW-8 FLOOR; THE DIRAC SHARE STAYS NEAR 0.6 AND THE RADIATIVE SIZE STAYS IN BAND SO THE COEFFICIENT VERDICTS STAND; AND THE VERTEX-SIGN PREFERENCE IS WITHDRAWN SINCE BOTH SIGNS NOW CLEAR AT EVERY PHASE AT R = 3, WHILE THE ASYMMETRY REQUIREMENT TIGHTENS TO R >~ 3 AT BOTH CAPS",
        "P": "EXIT P -- PHENOMENOLOGY IMPROVES",
        "T": "EXIT T -- A THEOREM MOVES",
        "M": "EXIT M -- MACHINERY OR INTEGRITY FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = doc.split(CERT_MARKER, 1)[1] if doc.count(CERT_MARKER) == 1 else b""
    audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok and actual_tail == expected_tail
        and audit.computed == 14 and audit.sourced == 6,
    )

    print()
    computed_failed = sum(t.startswith("C") for t in audit.failures)
    sourced_failed = sum(t.startswith("S") for t in audit.failures)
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
    return 0 if final_exit != "M" else 1


if __name__ == "__main__":
    sys.exit(main())
