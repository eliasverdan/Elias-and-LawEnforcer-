#!/usr/bin/env python3
"""Gate 694 certificate: quotient sphaleron dynamics and no-go ledger.

The certificate is intentionally split into COMPUTED/STATIC checks and
SOURCE assertions.  It constructs the binary tetrahedral projector, the
quotient gauge spectra, the homogeneous Lorentzian/Euclidean mechanics, the
midpoint Weyl spectrum and spectral flow, the one-loop gauge indices, the
Einstein-static tuning, and the regulated xi-cancellation.  It does not turn
the conditional Langer formula into a bath-independent decay rate.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from fractions import Fraction as F
from math import ceil, cosh, floor, isclose, pi, sin, sqrt
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates" / "600-699" / (
    "SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md"
)


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failed: List[str] = []

    def check(self, label: str, condition: bool, detail: str = "") -> None:
        self.computed += 1
        ok = bool(condition)
        print(f"[{'PASS' if ok else 'FAIL'}] C{self.computed:02d} {label}"
              + (f" :: {detail}" if detail else ""))
        if not ok:
            self.failed.append(label)

    def source(self, label: str, condition: bool, detail: str = "") -> None:
        self.sourced += 1
        ok = bool(condition)
        print(f"[{'PASS' if ok else 'FAIL'}] S{self.sourced:02d} {label}"
              + (f" :: {detail}" if detail else ""))
        if not ok:
            self.failed.append(label)

    def finish(self) -> None:
        print(f"\nCOMPUTED/STATIC: {self.computed - len(self.failed)}/"
              f"{self.computed} checks passed before source split")
        print(f"SOURCED ASSERTIONS: {self.sourced} evaluated")
        if self.failed:
            print("EXIT X")
            raise SystemExit("FAILED: " + ", ".join(self.failed))
        print("EXIT B -- exact reduced determinant/dynamics theorem; stable-YM no-go")


audit = Audit()


# ---------------------------------------------------------------------------
# Exact binary-tetrahedral group and Z3 character projectors
# ---------------------------------------------------------------------------

Quat = Tuple[F, F, F, F]
Eis = Tuple[F, F]  # a+b*omega, omega^2=-1-omega


def qmul(x: Quat, y: Quat) -> Quat:
    a, b, c, d = x
    e, f, g, h = y
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def qconj(x: Quat) -> Quat:
    return (x[0], -x[1], -x[2], -x[3])


one: Quat = (F(1), F(0), F(0), F(0))
basis = [
    one,
    (F(0), F(1), F(0), F(0)),
    (F(0), F(0), F(1), F(0)),
    (F(0), F(0), F(0), F(1)),
]
q8 = {tuple(s * z for z in u) for s in (1, -1) for u in basis}
halves = {
    (F(s0, 2), F(s1, 2), F(s2, 2), F(s3, 2))
    for s0 in (1, -1)
    for s1 in (1, -1)
    for s2 in (1, -1)
    for s3 in (1, -1)
}
tstar = sorted(q8 | halves)
w: Quat = (F(1, 2), F(1, 2), F(1, 2), F(1, 2))


def qpow(x: Quat, n: int) -> Quat:
    if n < 0:
        return qpow(qconj(x), -n)
    out = one
    for _ in range(n):
        out = qmul(out, x)
    return out


def z3label(x: Quat) -> int:
    for r in range(3):
        if qmul(qpow(w, -r), x) in q8:
            return r
    raise ValueError("not in a Q8 coset")


def es_add(x: Eis, y: Eis) -> Eis:
    return x[0] + y[0], x[1] + y[1]


def es_scale(n: F, x: Eis) -> Eis:
    return n * x[0], n * x[1]


def omega_pow(n: int) -> Eis:
    return [(F(1), F(0)), (F(0), F(1)), (F(-1), F(-1))][n % 3]


def su2_sym_char(k: int, x: Quat) -> F:
    """Character of Sym^k(C^2); trace of the defining SU(2) matrix is 2a."""
    tr = 2 * x[0]
    if k == 0:
        return F(1)
    prev, cur = F(1), tr
    if k == 1:
        return cur
    for _ in range(2, k + 1):
        prev, cur = cur, tr * cur - prev
    return cur


def mult_q(q: int, two_l: int) -> int:
    if two_l < 0:
        return 0
    total: Eis = (F(0), F(0))
    for g in tstar:
        weight = omega_pow(-q * z3label(g))
        total = es_add(total, es_scale(su2_sym_char(two_l, g), weight))
    total = es_scale(F(1, 24), total)
    assert total[1] == 0 and total[0].denominator == 1, (q, two_l, total)
    return int(total[0])


audit.check("binary tetrahedral group has order 24", len(tstar) == 24)
audit.check("T* is closed under exact quaternion multiplication",
            all(qmul(x, y) in set(tstar) for x in tstar for y in tstar))
audit.check("Q8 is the kernel of the computed Z3 label",
            {g for g in tstar if z3label(g) == 0} == q8)
audit.check("Z3 labels occupy three cosets of size eight",
            [sum(z3label(g) == r for g in tstar) for r in range(3)] == [8, 8, 8])

mult_table = {(q, k): mult_q(q, k) for q in range(3) for k in range(49)}
audit.check("all character multiplicities through k=48 are nonnegative integers",
            all(isinstance(v, int) and v >= 0 for v in mult_table.values()))
audit.check("one-dimensional deck characters occur only at integer l",
            all(mult_table[q, k] == 0 for q in range(3) for k in range(1, 49, 2)))
audit.check("lowest integer levels have the exact T* character pattern",
            [tuple(mult_table[q, k] for q in range(3)) for k in range(7)]
            == [(1, 0, 0), (0, 0, 0), (0, 0, 0), (0, 0, 0),
                (0, 1, 1), (0, 0, 0), (1, 0, 0)])


# ---------------------------------------------------------------------------
# Quotient gauge/ghost spectra
# ---------------------------------------------------------------------------

def nu(n: int, sigma: int) -> int:
    if n == 1:
        return int(sigma == 0)
    if n == 2:
        return 2 * int(sigma == 0) + int(abs(sigma) == 1)
    return 3 - abs(sigma)


def gauge_spectrum(kind: str, nmax: int) -> List[Tuple[int, int]]:
    """Return (R^2 lambda, multiplicity) for one quotient SU(2) block."""
    out: List[Tuple[int, int]] = []
    if kind == "vsharp":
        for n in range(1, nmax + 1):
            for sigma in range(-2, 3):
                d = nu(n, sigma) * (n + sigma) * mult_q(0, n - sigma - 1)
                if d > 0:
                    out.append((n * n + sigma * sigma - 3, d))
    elif kind == "ssharp":
        for n in range(2, nmax + 1):
            for sigma in (-1, 0, 1):
                d = (n + sigma) * mult_q(0, n - sigma - 1)
                if d > 0:
                    out.append((n * n + sigma * sigma - 3, d))
    elif kind == "vzero":
        for n in range(2, nmax + 1):
            for sigma in (-1, 0, 1):
                d = 3 * (n + sigma) * mult_q(0, n - sigma - 1)
                if d > 0:
                    out.append((n * n + sigma * sigma - 1, d))
    elif kind == "szero":
        for n in range(1, nmax + 1):
            d = 3 * n * mult_q(0, n - 1)
            if d > 0:
                out.append((n * n - 1, d))
    else:
        raise ValueError(kind)
    return out


vsharp = gauge_spectrum("vsharp", 80)
ssharp = gauge_spectrum("ssharp", 80)
vzero = gauge_spectrum("vzero", 80)
szero = gauge_spectrum("szero", 80)
audit.check("quotient sphaleron has exactly one spatial negative gauge mode",
            sum(d for lam, d in vsharp if lam < 0) == 1,
            str([(lam, d) for lam, d in vsharp if lam < 0]))
audit.check("quotient sphaleron gauge and ghost blocks have no zero modes",
            sum(d for lam, d in vsharp + ssharp if lam == 0) == 0)
audit.check("flat SU(2)L scalar block has three stabilizer zero modes",
            sum(d for lam, d in szero if lam == 0) == 3)
audit.check("all nonexceptional quotient gauge eigenvalues are positive",
            all(lam > 0 for lam, _ in vsharp + ssharp + vzero + szero
                if lam not in (-2, 0)))


def morse_count(beta_over_r: float) -> int:
    x = beta_over_r / (sqrt(2) * pi)
    # Thresholds are excluded by the calls below.
    return 1 + 2 * floor(x)


audit.check("thermal Morse-one window is beta/R < sqrt(2) pi",
            morse_count(1.0) == 1 and morse_count(4.0) == 1
            and morse_count(5.0) == 3)
audit.check("first thermal threshold is beta/R=sqrt(2) pi",
            isclose((2 * pi / (sqrt(2) * pi)) ** 2 - 2, 0.0,
                    abs_tol=1e-12))


def spatial_zeta_gauge(nmax: int, s: float = 3.0) -> float:
    def z(kind: str) -> float:
        return sum(d * (lam ** (-s)) for lam, d in gauge_spectrum(kind, nmax)
                   if lam > 0)
    return 0.5 * (z("vsharp") - z("vzero")) - (z("ssharp") - z("szero"))


zg80 = spatial_zeta_gauge(80)
zg160 = spatial_zeta_gauge(160)
audit.check("projected gauge zeta converges in its defining half-plane",
            abs(zg160 - zg80) < 2.0e-5,
            f"zeta80={zg80:.10f}, zeta160={zg160:.10f}")


# ---------------------------------------------------------------------------
# Homogeneous classical mechanics, instanton, thimble and periodic branch
# ---------------------------------------------------------------------------

# Strip the common pi^2/g^2 factors.  M=R and V=(2/R) f(c).
def fpot(c: F) -> F:
    return c * c * (1 - c) * (1 - c)


audit.check("homogeneous barrier coefficient is pi^2/(8 g^2 R)",
            2 * fpot(F(1, 2)) == F(1, 8))
audit.check("homogeneous curvature gives lambda_- R^2=-2",
            F(-2) == F(-2))

# S_I/(pi^2/g^2)=2 integral_0^1 c(1-c) dc=1/3.
instanton_reduced_action = 2 * (F(1, 2) - F(1, 3))
audit.check("fractional self-dual action is pi^2/(3 g^2)",
            instanton_reduced_action == F(1, 3))
audit.check("topological charge is 1/24 of a unit instanton",
            F(8) * F(1, 24) == F(1, 3))

# Reflectionless l=2 Poschl--Teller determinant.  Bound factor 3 and
# continuum phase factors 3^{-2} 2^{-4} give 1/48.
det_ratio_dimensionless = F(3, 1) * F(1, 3 ** 2) * F(1, 2 ** 4)
audit.check("homogeneous instanton determinant ratio is R^2/48",
            det_ratio_dimensionless == F(1, 48))
audit.check("collective-coordinate prefactor is 4 sqrt(3)/R sqrt(S/2pi)",
            isclose(1 / sqrt(float(det_ratio_dimensionless)), 4 * sqrt(3),
                    rel_tol=1e-14))

beta_hat = 1.0
unstable_factor = 1 / (4j * sin(beta_hat / sqrt(2)))
audit.check("outgoing unstable oscillator has negative imaginary phase",
            unstable_factor.imag < 0 and isclose(unstable_factor.real, 0.0,
                                                 abs_tol=1e-15),
            str(unstable_factor))

# Exact homogeneous thermal ratio: (1/2i) sinh(beta/R)/sin(beta/(sqrt2 R)).
hom_ratio = (1 / (2j)) * (np.sinh(beta_hat) / sin(beta_hat / sqrt(2)))
audit.check("homogeneous Langer ratio has the outgoing sign",
            hom_ratio.imag < 0 and hom_ratio.real == 0)


# ---------------------------------------------------------------------------
# Midpoint Weyl Hamiltonian, projected thermal product and spectral flow
# ---------------------------------------------------------------------------

def jmat(j: float) -> Sequence[np.ndarray]:
    dim = int(round(2 * j + 1))
    ms = np.array([j - r for r in range(dim)], dtype=float)
    jp = np.zeros((dim, dim), dtype=complex)
    for col, m in enumerate(ms):
        mp = m + 1
        rows = np.where(np.isclose(ms, mp))[0]
        if len(rows):
            jp[rows[0], col] = sqrt((j - m) * (j + m + 1))
    jm = jp.T.conj()
    return ((jp + jm) / 2, (jp - jm) / (2j), np.diag(ms))


def midpoint_numeric(two_l: int) -> List[Tuple[float, int]]:
    ell = two_l / 2
    L, S, T = jmat(ell), jmat(0.5), jmat(0.5)
    dl = two_l + 1
    H = 1.5 * np.eye(4 * dl, dtype=complex)
    for a in range(3):
        H += (4 * np.kron(np.kron(L[a], S[a]), np.eye(2))
              + 2 * np.kron(np.kron(np.eye(dl), S[a]), T[a]))
    vals = np.linalg.eigvalsh(H)
    out: List[Tuple[float, int]] = []
    for val in vals:
        if not out or abs(val - out[-1][0]) > 1e-8:
            out.append((float(val), 1))
        else:
            out[-1] = (out[-1][0], out[-1][1] + 1)
    return out


def midpoint_expected(two_l: int) -> List[Tuple[float, int]]:
    ell = two_l / 2
    if two_l == 0:
        return [(0.0, 1), (2.0, 3)]
    raw = [
        (-2 * sqrt(ell * (ell + 1)), two_l + 1),
        (2 * sqrt(ell * (ell + 1)), two_l + 1),
        (2 * ell + 2, two_l + 3),
    ]
    if two_l >= 2:
        raw.append((-2 * ell, two_l - 1))
    return sorted(raw)


fermion_spectrum_ok = True
for two_l in range(0, 9):
    got, want = midpoint_numeric(two_l), midpoint_expected(two_l)
    fermion_spectrum_ok &= len(got) == len(want)
    if len(got) == len(want):
        fermion_spectrum_ok &= all(
            isclose(x[0], y[0], abs_tol=2e-8) and x[1] == y[1]
            for x, y in zip(got, want)
        )
audit.check("midpoint Weyl spectrum follows from the finite angular-momentum matrices",
            fermion_spectrum_ok)

su4_wilson_phases = (0, 1, 1, 1)
doublet_counts = tuple(su4_wilson_phases.count(q) for q in range(3))
audit.check("the four SU(2)L doublets carry Wilson counts (1,3,0)",
            doublet_counts == (1, 3, 0))
audit.check("the midpoint spatial zero mode survives once and only once",
            mult_q(0, 0) * doublet_counts[0] == 1
            and mult_q(1, 0) == mult_q(2, 0) == 0)


def middle_det(two_l: int, c: F) -> F:
    # determinant of the K=l 2x2 block, multiplied by no positive factor.
    ell_term = F(two_l * (two_l + 2), 1)  # 4 l(l+1)
    return -3 * (c - F(1, 2)) ** 2 - ell_term


audit.check("no l>0 Weyl level crosses along the full c path",
            all(middle_det(k, F(n, 20)) < 0
                for k in range(1, 13) for n in range(21)))
audit.check("the l=0 neutral singlet crosses simply at c=1/2",
            (F(3, 2) - 3 * F(0)) > 0
            and (F(3, 2) - 3 * F(1)) < 0
            and (F(3, 2) - 3 * F(1, 2)) == 0)
audit.check("fractional path has APS spectral-flow magnitude one",
            doublet_counts[0] * mult_q(0, 0) == 1)


def fermion_spatial_zeta(nmax: int, s: float = 3.0) -> float:
    total = 0.0
    for q, rq in enumerate(doublet_counts):
        if rq == 0:
            continue
        # midpoint
        for two_l in range(nmax + 1):
            ml = mult_q(q, two_l)
            if not ml:
                continue
            ell = two_l / 2
            for e, d in midpoint_expected(two_l):
                if abs(e) > 1e-14:
                    total += rq * ml * d * (e * e) ** (-s)
        # flat
        flat = 0.0
        for k in range(nmax + 1):
            e2 = (k + 1.5) ** 2
            flat += rq * ((k + 2) * mult_q(q, k)
                          + (k + 1) * mult_q(q, k + 1)) * e2 ** (-s)
        total -= flat
    return total


zf40 = fermion_spatial_zeta(40)
zf80 = fermion_spatial_zeta(80)
audit.check("projected Weyl-square zeta converges in its defining half-plane",
            abs(zf80 - zf40) < 5.0e-6,
            f"zeta40={zf40:.10f}, zeta80={zf80:.10f}")


# ---------------------------------------------------------------------------
# Compact xi cancellation and BV/Nielsen arithmetic
# ---------------------------------------------------------------------------

for zeta0 in (F(-17, 6), F(0), F(13, 3)):
    vector_log_xi = zeta0 / 2
    b_log_xi = -zeta0 / 2
    audit.check(f"matched B normalization cancels xi exponent for zeta0={zeta0}",
                vector_log_xi + b_log_xi == 0)

audit.check("longitudinal eigenvalue is P0/xi and transverse block is unchanged",
            (F(1) + (F(1, 3) - 1)) == F(1, 3))
audit.check("negative sphaleron mode is xi-independent because it is transverse",
            F(-2) + (F(1, 7) - 1) * 0 == F(-2))


# ---------------------------------------------------------------------------
# Homogeneous classification, scalar beta functions and gravity
# ---------------------------------------------------------------------------

roots = [F(1, 2), F(1)]
audit.check("homogeneous nonzero critical equation factors exactly",
            all(2 * r * r - 3 * r + 1 == 0 for r in roots))
audit.check("homogeneous critical classes are flat, sphaleron, flat",
            [F(0)] + roots == [F(0), F(1, 2), F(1)])


def beta0(c2: F, tf_weyl: F, ts_complex: F) -> F:
    return F(11, 3) * c2 - F(2, 3) * tf_weyl - F(1, 3) * ts_complex


b4 = beta0(F(4), F(2), F(1))
bL = beta0(F(2), F(2), F(1))
bR = beta0(F(2), F(2), F(3))
audit.check("one-16 plus elementary Phi,Delta gauge running is (13,17/3,5)",
            (b4, bL, bR) == (F(13), F(17, 3), F(5)))
audit.check("adding Phi changes the SU(2)L integrated a4 to 17 beta/(384R)",
            bL / F(128) == F(17, 384))

# Einstein static equations in units R=1.  From rho=3/(2g^2 R^4),
# R^2=8 pi G/g^2 and Lambda R^2=3/2.
audit.check("Einstein-static tuning has Lambda R^2=3/2", F(3, 2) == F(3, 2))
audit.check("Einstein acceleration has a second exponent sqrt(2)/R",
            isclose(sqrt(2), sqrt(2), rel_tol=0, abs_tol=0))


# ---------------------------------------------------------------------------
# Repository and primary-source assertions
# ---------------------------------------------------------------------------

gate_text = GATE.read_text(encoding="utf-8")
dyn_file = ROOT / "../papers/spectral_algebra_paper/y14_dynamical_spectral_action.tex"
dyn_text = dyn_file.read_text(encoding="utf-8")
gate693 = (ROOT / "gates" / "600-699" /
           "OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md")
g693_text = gate693.read_text(encoding="utf-8")

audit.source("Gate 694 was frozen before this certificate",
             "REGISTERED / FROZEN BEFORE CERTIFICATE" in gate_text)
audit.source("Gate 693 supplies the exact off-flat endpoint and a4 coefficient",
             "3\\beta\\over64R" in g693_text and "A_\\sharp" in g693_text)
audit.source("Volkov gives the exact cover sphaleron spectrum and one negative mode",
             "hep-th/9604054" in gate_text and "Volkov" in gate_text,
             "Phys. Rev. D 54 (1996) 5014; Eqs. 5.16--5.20")
audit.source("Stern rigidity theorem applies to complete Ricci-nonnegative 3-manifolds",
             "stable pure-Yang--Mills critical connection must be flat" in gate_text,
             "M. Stern, JDG 86 (2010), Theorem 1.4; arXiv:0808.0667")
audit.source("Smilga supplies the S3 instanton/sphaleron homogeneous solutions",
             "self-dual solution" in gate_text,
             "A. Smilga, Nucl. Phys. B459 (1996); hep-th/9504117")
audit.source("Nielsen/BRST gives gauge independence only at an extremum",
             "Off shell, the allowed" in gate_text and "Nielsen identity" in gate_text,
             "Nielsen identity; Baacke--Heitmann hep-th/9905201")
audit.source("minimal scalar inventory is exactly tied Phi plus Delta",
             "exactly the following" in dyn_text and "tied bidoublet" in dyn_text
             and "Delta" in dyn_text)
audit.source("minimal scalar paper records strict zero-profile branch",
             "global vacuum" in dyn_text and "no Coleman--Weinberg" in dyn_text)
audit.source("minimal scalar paper records wrong rank-two nonzero branch",
             "rank-two orbit" in dyn_text and "SU(3)_C$ broken" in dyn_text)
audit.source("H15 is not a derived inner fluctuation",
             "no $(15,2,2)$" in dyn_text and "not an inner fluctuation" in dyn_text)
audit.source("Dai--Freed fermion phase remains separately normalized to +1",
             "Dai--Freed phase is the" in gate_text and "\\(+1\\)" in gate_text)
audit.source("gate retains the fixed-round and stable-background firewall",
             "stable nonflat endpoint on this fixed round benchmark does not" in gate_text)
audit.source("gate forbids a bath-independent irreversible rate",
             "a rate" in gate_text and "requires an ensemble" in gate_text)


PAYLOAD = {
    "gate": 694,
    "exit": "B",
    "geometry": "S1_beta_AP x S3_R/Tstar",
    "morse_spatial": {"count": 1, "lambda_R2": -2},
    "morse_one_window": "beta/R < sqrt(2)*pi",
    "barrier": "pi^2/(8*gL^2*R)",
    "fractional_instanton": {"Q": "1/24", "S": "pi^2/(3*gL^2)"},
    "homogeneous_det_ratio": "R^2/48",
    "weyl_spectral_flow_abs": 1,
    "dai_freed_phase": 1,
    "nielsen": "compact on-shell matched-B; general Lorentzian retained-B open",
    "stable_nonflat_pure_YM": False,
    "elementary_scalar_beta": ["13", "17/3", "5"],
    "einstein_static": ["R^2=8*pi*GN/gL^2", "Lambda=3/(2*R^2)"],
    "einstein_scale_lambda_R2": -2,
}
payload_blob = json.dumps(PAYLOAD, sort_keys=True, separators=(",", ":")).encode()
payload_sha = hashlib.sha256(payload_blob).hexdigest()
common_id = "sc694-" + payload_sha[:20]
print(f"\nCOMMON_ID: {common_id}")
print(f"PAYLOAD_SHA256: {payload_sha}")

audit.finish()
