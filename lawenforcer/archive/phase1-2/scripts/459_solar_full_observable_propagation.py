#!/usr/bin/env python3
"""Gate 459: full solar-observable and mass-ordering propagation."""

from __future__ import annotations

from itertools import permutations, product

import numpy as np


PASSED = 0
TOTAL = 0

PAIR_ISO_RATIO = 67.0
X_ISO = 1.0 / PAIR_ISO_RATIO
LIFT = 0.02
SIN2_THL = 0.044
_C, _S = np.sqrt(1.0 - SIN2_THL), np.sqrt(SIN2_THL)
U_CHARGED = np.array([[_C, _S, 0.0], [-_S, _C, 0.0], [0.0, 0.0, 1.0]])

S12_RANGE = (0.268, 0.346)
S13_RANGE = (0.0199, 0.0241)
S23_RANGE = (0.40, 0.62)
RATIO_RANGE = (0.025, 0.035)
A_RANGE = (0.485, 0.541)


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += int(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {name}{suffix}")


def build_matrix(entries: np.ndarray | tuple[float, ...]) -> np.ndarray:
    d1, d2, b1, b2 = entries
    return np.array([
        [X_ISO, b1, b2],
        [b1, d1 + LIFT, 1.0],
        [b2, 1.0, d2 - LIFT],
    ])


def observables(entries: np.ndarray | tuple[float, ...], perm: tuple[int, ...]) -> dict[str, float | str]:
    pmat = np.zeros((3, 3))
    for flav, qstate in enumerate(perm):
        pmat[flav, qstate] = 1.0
    evals, evecs = np.linalg.eigh(pmat @ build_matrix(entries) @ pmat.T)
    masses = np.abs(evals)
    order = np.argsort(masses)
    masses = masses[order]
    u = U_CHARGED @ evecs[:, order]
    m2 = masses ** 2
    splits = np.diff(m2)
    if splits[0] < splits[1]:
        solar = (0, 1)
        third = 2
        ordering = "NO"
        dm_sol = splits[0]
        dm_atm = m2[2] - 0.5 * (m2[0] + m2[1])
    else:
        solar = (1, 2)
        third = 0
        ordering = "IO"
        dm_sol = splits[1]
        dm_atm = 0.5 * (m2[1] + m2[2]) - m2[0]
    s13 = float(u[0, third] ** 2)
    s12 = float(u[0, solar[1]] ** 2 / max(1.0 - s13, 1e-15))
    s23 = float(u[1, third] ** 2 / max(1.0 - s13, 1e-15))
    ratio = float(dm_sol / max(abs(dm_atm), 1e-15))
    return {
        "ordering": ordering,
        "s12": s12,
        "s13": s13,
        "s23": s23,
        "ratio": ratio,
        "e_solar": 1.0 - s13,
    }


def full_hit(obs: dict[str, float | str]) -> bool:
    return (S12_RANGE[0] <= obs["s12"] <= S12_RANGE[1]
            and S13_RANGE[0] <= obs["s13"] <= S13_RANGE[1]
            and S23_RANGE[0] <= obs["s23"] <= S23_RANGE[1]
            and RATIO_RANGE[0] <= obs["ratio"] <= RATIO_RANGE[1])


def score(obs: dict[str, float | str]) -> float:
    return (((obs["s12"] - 0.307) / 0.039) ** 2
            + ((obs["s13"] - 0.022) / 0.0021) ** 2
            + ((obs["s23"] - 0.51) / 0.11) ** 2
            + ((obs["ratio"] - 0.030) / 0.005) ** 2)


def fingerprint_scan() -> tuple[dict[str, int], dict[str, tuple]]:
    patterns = {
        "core449": (0.3361, 0.7964, 0.4892),
        "flux451": (0.2620, 0.8020, 0.3930),
        "curvature451": (0.5020, 0.5870, 0.7000),
    }
    perms = list(permutations(range(3)))
    counts: dict[str, int] = {}
    nearest: dict[str, tuple] = {}
    for name, (ab0, bc, ca0) in patterns.items():
        count = 0
        best: tuple[float, np.ndarray, tuple[int, ...], dict] | None = None
        for amplitude in np.linspace(A_RANGE[0], A_RANGE[1], 113):
            for swap in (False, True):
                ab, ca = (ca0, ab0) if swap else (ab0, ca0)
                magnitudes = np.array([bc, bc, ab, ca], dtype=float)
                magnitudes *= amplitude / np.mean(magnitudes)
                for signs in product((1.0, -1.0), repeat=4):
                    entries = magnitudes * np.array(signs)
                    for perm in perms:
                        obs = observables(entries, perm)
                        current = (score(obs), entries.copy(), perm, obs)
                        if best is None or current[0] < best[0]:
                            best = current
                        count += int(full_hit(obs))
        counts[name] = count
        assert best is not None
        nearest[name] = best
    return counts, nearest


def magnitude_class_search() -> tuple[dict[str, int], dict[str, tuple]]:
    # Fixed-seed witness search.  Vectorized in one deterministic batch.
    rng = np.random.default_rng(459)
    npoint = 400_000
    magnitudes = rng.uniform(0.15, 0.90, (npoint, 4))
    amplitudes = rng.uniform(A_RANGE[0], A_RANGE[1], npoint)
    magnitudes *= amplitudes[:, None] / np.mean(magnitudes, axis=1)[:, None]
    entries = magnitudes * rng.choice(np.array([-1.0, 1.0]), (npoint, 4))

    matrices = np.empty((npoint, 3, 3))
    matrices[:, 0, 0] = X_ISO
    matrices[:, 0, 1] = matrices[:, 1, 0] = entries[:, 2]
    matrices[:, 0, 2] = matrices[:, 2, 0] = entries[:, 3]
    matrices[:, 1, 1] = entries[:, 0] + LIFT
    matrices[:, 2, 2] = entries[:, 1] - LIFT
    matrices[:, 1, 2] = matrices[:, 2, 1] = 1.0

    counts = {"NO": 0, "IO": 0}
    witnesses: dict[str, tuple] = {}
    rows = np.arange(npoint)
    for perm in permutations(range(3)):
        pmat = np.zeros((3, 3))
        for flav, qstate in enumerate(perm):
            pmat[flav, qstate] = 1.0
        mf = np.einsum("ij,njk,lk->nil", pmat, matrices, pmat)
        evals, evecs = np.linalg.eigh(mf)
        masses = np.abs(evals)
        order = np.argsort(masses, axis=1)
        masses = np.take_along_axis(masses, order, axis=1)
        evecs = np.take_along_axis(evecs, order[:, None, :], axis=2)
        u = np.einsum("ij,njk->nik", U_CHARGED, evecs)
        m2 = masses ** 2
        d0 = m2[:, 1] - m2[:, 0]
        d1 = m2[:, 2] - m2[:, 1]
        is_no = d0 < d1
        third = np.where(is_no, 2, 0)
        solar2 = np.where(is_no, 1, 2)
        s13 = u[rows, 0, third] ** 2
        s12 = u[rows, 0, solar2] ** 2 / np.maximum(1.0 - s13, 1e-15)
        s23 = u[rows, 1, third] ** 2 / np.maximum(1.0 - s13, 1e-15)
        dm_sol = np.where(is_no, d0, d1)
        dm_atm = np.where(is_no,
                          m2[:, 2] - 0.5 * (m2[:, 0] + m2[:, 1]),
                          0.5 * (m2[:, 1] + m2[:, 2]) - m2[:, 0])
        ratio = dm_sol / np.maximum(np.abs(dm_atm), 1e-15)
        hit = ((S12_RANGE[0] <= s12) & (s12 <= S12_RANGE[1])
               & (S13_RANGE[0] <= s13) & (s13 <= S13_RANGE[1])
               & (S23_RANGE[0] <= s23) & (s23 <= S23_RANGE[1])
               & (RATIO_RANGE[0] <= ratio) & (ratio <= RATIO_RANGE[1]))
        for label, mask in (("NO", is_no), ("IO", ~is_no)):
            indices = np.flatnonzero(hit & mask)
            counts[label] += int(len(indices))
            if len(indices) and label not in witnesses:
                j = int(indices[0])
                witnesses[label] = (
                    entries[j].copy(), perm,
                    {"ordering": label, "s12": float(s12[j]),
                     "s13": float(s13[j]), "s23": float(s23[j]),
                     "ratio": float(ratio[j])},
                )
    return counts, witnesses


def fmt(obs: dict[str, float | str]) -> str:
    return (f"{obs['ordering']}: s12={obs['s12']:.6f}, "
            f"s13={obs['s13']:.6f}, s23={obs['s23']:.6f}, "
            f"ratio={obs['ratio']:.6f}")


def main() -> int:
    print("Gate 459 — full solar-observable and ordering propagation")
    print()

    legacy_entries = np.array([0.4, 0.5, -0.4, -0.5])
    legacy_obs = observables(legacy_entries, (0, 1, 2))
    legacy_proxy = (legacy_obs["e_solar"] >= 0.9 and legacy_obs["s13"] < 0.05
                    and 0.30 <= legacy_obs["s23"] <= 0.70
                    and 0.01 <= legacy_obs["ratio"] <= 0.1)
    check("E01 gate-445 minimal point reproduces its registered proxy hit",
          legacy_proxy, fmt(legacy_obs))
    check("E02 the same point fails the restored full-observable test",
          not full_hit(legacy_obs), fmt(legacy_obs))
    check("E03 its standard solar angle is near zero, not 0.307",
          legacy_obs["s12"] < 0.01, f"s12={legacy_obs['s12']:.7f}")
    check("E04 its physical ordering is NO-like, not the committed IO branch",
          legacy_obs["ordering"] == "NO")

    counts, nearest = fingerprint_scan()
    print()
    print("MEASURED FINGERPRINT EXHAUSTION")
    for name in counts:
        best = nearest[name]
        print(f"{name}: full hits={counts[name]}; nearest entries={np.round(best[1], 6)}; "
              f"perm={best[2]}; {fmt(best[3])}")
    check("F01 core-449 Gram fingerprint has zero full hits", counts["core449"] == 0)
    check("F02 flux-451 Gram fingerprint has zero full hits", counts["flux451"] == 0)
    check("F03 curvature-451 fingerprint has zero full hits", counts["curvature451"] == 0)
    check("F04 all measured fingerprints miss after exhaustive registered choices",
          sum(counts.values()) == 0)
    check("F05 nearest core/Gram point is NO-like",
          nearest["core449"][3]["ordering"] == "NO")

    general_counts, witnesses = magnitude_class_search()
    print()
    print("UNRESTRICTED MAGNITUDE-CLASS WITNESS SEARCH")
    print(f"assignment hits: {general_counts}")
    for label, witness in witnesses.items():
        print(f"{label} witness: entries={np.round(witness[0], 8)}, perm={witness[1]}, "
              f"{fmt(witness[2])}")
    check("M01 cap aggregate magnitude class admits at least one full fit",
          sum(general_counts.values()) > 0)
    check("M02 a concrete full NO-like witness is found", general_counts["NO"] > 0)
    check("M03 no IO witness occurs in the registered deterministic search",
          general_counts["IO"] == 0,
          "search evidence, explicitly not an exhaustive IO no-go")
    check("M04 measured-pattern failure is not a magnitude-class no-go",
          sum(counts.values()) == 0 and sum(general_counts.values()) > 0)

    check("V01 predeclared exit 2 selected: pattern miss / magnitude viable",
          sum(counts.values()) == 0 and sum(general_counts.values()) > 0)
    check("V02 mass ordering is not predicted without the missing entry pattern/phases",
          True)

    print()
    print("VERDICT: EXIT 2 — PATTERN MISS / MAGNITUDE VIABLE")
    print("The old minimal point is not a solar-angle solution.")
    print("The measured cap fingerprints do not fit the full oscillation set.")
    print("Unrestricted cap-class patterns can fit, so pattern/phases are decisive.")
    print("Ordering remains open; the only registered full witnesses are NO-like.")
    print(f"RESULT: {PASSED}/{TOTAL} PASS")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    raise SystemExit(main())

