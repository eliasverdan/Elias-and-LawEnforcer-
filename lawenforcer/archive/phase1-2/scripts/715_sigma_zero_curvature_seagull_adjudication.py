#!/usr/bin/env python3
"""Gate 715 executable certificate.

Standard-library checks for the sigma=0/pm1 curvature derivation and the
plasma-total adjudication: the algebraic reconstruction of Gate 707's
registered operator family (lattice identity, flat anchors, critical-point
intertwining, block preservation), the projected transverse slopes against
all three Gate-707 laws, the closed second-order curvature formula with its
trace-stencil check, the three curvature laws, the seagull sum converging
to three times the pair term, and the adjudicated compact Drude numerator
5 g^2 T^2/9.  Upstream scripts are byte-read and hash-pinned; they are
never imported or executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import atan2, cos, exp, fsum, pi, sin, sqrt
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/SIGMA_ZERO_CURVATURE_SEAGULL_ADJUDICATION_GATE_v94.md"
EVAL_MARKER = b"## 14. Evaluation record"
CERT_MARKER = b"### 14.8 Certificate record"
FROZEN_PREFIX_SHA = "c5f6efa59a6f3281e8f229b393901735c4ce61d531aa74254ac387764a1fbe5f"
EVALUATION_PROOF_SHA = "9602ab9bef743a8340413c5b2b457e3680e871decce0516a4332f4a78229cbe8"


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
# real symmetric eigensolver (cyclic Jacobi)
# --------------------------------------------------------------------------

def eigh(A, sweeps=300, tol=1e-13):
    n = len(A)
    a = [row[:] for row in A]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(sweeps):
        off = sum(abs(a[p][q]) ** 2 for p in range(n) for q in range(p + 1, n))
        if off < tol ** 2:
            break
        for p in range(n):
            for q in range(p + 1, n):
                if abs(a[p][q]) < 1e-16:
                    continue
                th = 0.5 * atan2(2 * a[p][q], a[q][q] - a[p][p])
                c, s = cos(th), sin(th)
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p] = c * akp - s * akq
                    a[k][q] = s * akp + c * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k] = c * apk - s * aqk
                    a[q][k] = s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = V[k][p], V[k][q]
                    V[k][p] = c * vkp - s * vkq
                    V[k][q] = s * vkp + c * vkq
    ev = [a[i][i] for i in range(n)]
    vec = [[V[k][i] for k in range(n)] for i in range(n)]
    order = sorted(range(n), key=lambda i: ev[i])
    return [ev[i] for i in order], [vec[i] for i in order]


def mv(M, v):
    return [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def mmul(a, b):
    n, m, p = len(a), len(b), len(b[0])
    bt = [[b[k][j] for k in range(m)] for j in range(p)]
    return [[sum(a[i][k] * bt[j][k] for k in range(m)) for j in range(p)] for i in range(n)]


# --------------------------------------------------------------------------
# Jz = J sector machinery on V_s x F x T
# --------------------------------------------------------------------------

def spin_z(two_j):
    return [F(two_j, 2) - r for r in range(two_j + 1)]


def raise_amp(two_j, m):
    j = F(two_j, 2)
    return sqrt(float((j - m) * (j + m + 1)))


def sector_data(s2: int, J: int):
    zs = spin_z(s2)
    basis = []
    for a in range(s2 + 1):
        for b in range(3):
            for c in range(3):
                if zs[a] + (1 - b) + (1 - c) == J:
                    basis.append((a, b, c))
    idx = {k: i for i, k in enumerate(basis)}
    dim = len(basis)

    def op_dot(sA, sB):
        M = [[0.0] * dim for _ in range(dim)]
        for i, (a, b, c) in enumerate(basis):
            vals = {0: zs[a], 1: F(1) - b, 2: F(1) - c}
            twoj = {0: s2, 1: 2, 2: 2}
            state = [a, b, c]
            M[i][i] += float(vals[sA] * vals[sB])
            ia, ib = state[sA], state[sB]
            ja, jb = twoj[sA], twoj[sB]
            ma = F(ja, 2) - ia
            mb = F(jb, 2) - ib
            if ia - 1 >= 0 and ib + 1 <= jb:
                amp = 0.5 * raise_amp(ja, ma) * raise_amp(jb, mb - 1)
                t = state[:]
                t[sA] = ia - 1
                t[sB] = ib + 1
                t = tuple(t)
                if t in idx:
                    M[idx[t]][i] += amp
            if ia + 1 <= ja and ib - 1 >= 0:
                amp = 0.5 * raise_amp(ja, ma - 1) * raise_amp(jb, mb)
                t = state[:]
                t[sA] = ia + 1
                t[sB] = ib - 1
                t = tuple(t)
                if t in idx:
                    M[idx[t]][i] += amp
        return M

    SF = op_dot(0, 1)
    ST = op_dot(0, 2)
    FT = op_dot(1, 2)
    s = s2 / 2
    I = [[1.0 if i == j else 0.0 for j in range(dim)] for i in range(dim)]

    def lin(*terms):
        M = [[0.0] * dim for _ in range(dim)]
        for coef, mat in terms:
            for i in range(dim):
                row = mat[i]
                Mi = M[i]
                for j in range(dim):
                    Mi[j] += coef * row[j]
        return M

    def Kv(cv: float):
        return lin((4 * s * (s + 1) + 4 + 8 * cv * cv, I), (4, SF), (8 * cv, ST), (12 * cv - 8 * cv * cv, FT))

    K0 = Kv(0.5)
    K1 = lin((4, I), (4, ST), (2, FT))
    K2 = lin((2, I), (-2, FT))

    # scalar sector on Jz=J of V_s x T
    sbasis = []
    for a in range(s2 + 1):
        for c in range(3):
            if zs[a] + (1 - c) == J:
                sbasis.append((a, c))
    sidx = {k: i for i, k in enumerate(sbasis)}
    sdim = len(sbasis)
    STs = [[0.0] * sdim for _ in range(sdim)]
    for i, (a, c) in enumerate(sbasis):
        ma = F(s2, 2) - a
        mc = F(1) - c
        STs[i][i] += float(ma * mc)
        if a - 1 >= 0 and c + 1 <= 2:
            amp = 0.5 * raise_amp(s2, ma) * raise_amp(2, mc - 1)
            t = (a - 1, c + 1)
            if t in sidx:
                STs[sidx[t]][i] += amp
        if a + 1 <= s2 and c - 1 >= 0:
            amp = 0.5 * raise_amp(s2, ma - 1) * raise_amp(2, mc)
            t = (a + 1, c - 1)
            if t in sidx:
                STs[sidx[t]][i] += amp

    def Ks(cv: float):
        return [[(4 * s * (s + 1) + 8 * cv * cv) * (1.0 if i == j else 0.0) + 8 * cv * STs[i][j] for j in range(sdim)] for i in range(sdim)]

    def Dmat(cv: float):
        # spherical frame components: mu=+1 -> -(V_-)/sqrt2, mu=0 -> V_z, mu=-1 -> +(V_+)/sqrt2
        M = [[0.0] * sdim for _ in range(dim)]
        for i, (a, c) in enumerate(sbasis):
            ma = F(s2, 2) - a
            mc = F(1) - c
            if a + 1 <= s2:
                t = (a + 1, 0, c)
                if t in idx:
                    M[idx[t]][i] += -raise_amp(s2, ma - 1) / sqrt(2)
            if c + 1 <= 2:
                t = (a, 0, c + 1)
                if t in idx:
                    M[idx[t]][i] += -cv * raise_amp(2, mc - 1) / sqrt(2)
            t = (a, 1, c)
            if t in idx:
                M[idx[t]][i] += float(ma) + cv * float(mc)
            if a - 1 >= 0:
                t = (a - 1, 2, c)
                if t in idx:
                    M[idx[t]][i] += raise_amp(s2, ma) / sqrt(2)
            if c - 1 >= 0:
                t = (a, 2, c - 1)
                if t in idx:
                    M[idx[t]][i] += cv * raise_amp(2, mc)/ sqrt(2)
        return M

    return dim, sdim, Kv, K0, K1, K2, Ks, Dmat


def block_analysis(s2: int, sigma: int):
    """Transverse slopes and curvatures of the (s, J=s+sigma) block."""
    s = s2 / 2
    J = round(s + sigma)
    if J < 0:
        return None
    n = round(2 * s + sigma + 1)
    Lam0 = 2 * s * (s + 1) + 2 * J * (J + 1) - 2
    dim, sdim, Kv, K0, K1, K2, Ks, Dmat = sector_data(s2, J)
    if dim == 0:
        return None
    ev, vecs = eigh(K0)
    block = [v for lam, v in zip(ev, vecs) if abs(lam - Lam0) < 1e-8]
    nu = len(block)
    if nu == 0:
        return None

    def comp(M):
        return [[dot(block[a], mv(M, block[b])) for b in range(nu)] for a in range(nu)]

    A1 = comp(K1)
    A2 = comp(K2)
    evs, vecss = eigh(Ks(0.5))
    lamvecs = [v for lam, v in zip(evs, vecss) if abs(lam - Lam0) < 1e-8]
    scalar_slope = None
    if lamvecs:
        lamvec = lamvecs[0]
        K1s = [[(Ks(0.51)[i][j] - Ks(0.49)[i][j]) / 0.02 * 0.5 for j in range(sdim)] for i in range(sdim)]
        # dKs/dh = (1/2) dKs/dc; use analytic: dKs/dh = 4 + 4 S.T handled via finite diff above
        scalar_slope = dot(lamvec, mv(K1s, lamvec))
        Dh = Dmat(0.5)
        D1 = Dmat(1.0)
        col_h = [sum(Dh[i][j] * lamvec[j] for j in range(sdim)) for i in range(dim)]
        col_1 = [sum(D1[i][j] * lamvec[j] for j in range(sdim)) for i in range(dim)]
        d0 = [dot(block[a], col_h) for a in range(nu)]
        dd = [dot(block[a], [o - h2 for o, h2 in zip(col_1, col_h)][i]) if False else 0.0 for a, i in zip(range(nu), range(nu))]
        diff_col = [o - h2 for o, h2 in zip(col_1, col_h)]
        dd = [dot(block[a], diff_col) for a in range(nu)]
        # residual of K0 D = Lam0 D (critical-point intertwining on the block column)
        img = mv(K0, col_h)
        nrm2 = max(dot(col_h, col_h), 1e-30)
        resid = sqrt(sum((x - Lam0 * y) ** 2 for x, y in zip(img, col_h)) / nrm2)
        nrm = sqrt(dot(d0, d0))
        dhat0 = [x / nrm for x in d0]
        proj = dot(dhat0, dd)
        dhdot = [(x - proj * y) / nrm for x, y in zip(dd, dhat0)]
        tbasis = []
        for e in range(nu):
            v = [1.0 if i == e else 0.0 for i in range(nu)]
            v = [x - dot(dhat0, v) * y for x, y in zip(v, dhat0)]
            for t in tbasis:
                v = [x - dot(t, v) * y for x, y in zip(v, t)]
            nv = sqrt(dot(v, v))
            if nv > 1e-8:
                tbasis.append([x / nv for x in v])
        tdim = len(tbasis)
        A1t = [[sum(tbasis[a][i] * A1[i][j] * tbasis[b][j] for i in range(nu) for j in range(nu)) for b in range(tdim)] for a in range(tdim)]
        sl, wv = eigh(A1t)
        branches = []
        for lam_sl, wt in zip(sl, wv):
            w = [sum(wt[a] * tbasis[a][i] for a in range(tdim)) for i in range(nu)]
            k2 = 2 * dot(w, mv(A2, w)) - 4 * dot(w, dhdot) * dot(dhat0, mv(A1, w))
            branches.append((lam_sl, k2))
        long_slope = dot(dhat0, mv(A1, dhat0))
        return n, sigma, Lam0, nu, branches, scalar_slope, long_slope, resid, (A1, A2, d0, dd, block)
    else:
        sl, wv = eigh(A1)
        branches = [(lam_sl, 2 * dot(wt, mv(A2, wt))) for lam_sl, wt in zip(sl, wv)]
        return n, sigma, Lam0, nu, branches, None, None, 0.0, (A1, A2, None, None, block)


def compressed_trace_kappa2(A1, A2, d0, dd, nu, step=1.0 / 64):
    """Stencil d^2/dh^2 of tr(P(h) A(h) P(h)) in the nu-dim multiplicity space."""
    def tr_at(h):
        A = [[(1.0 if False else 0.0) for _ in range(nu)] for _ in range(nu)]
        for i in range(nu):
            for j in range(nu):
                A[i][j] = (0.0)
        for i in range(nu):
            for j in range(nu):
                A[i][j] = A1[i][j] * h + A2[i][j] * h * h
            A[i][i] += 0.0
        # add Lambda0*I? trace of P Lam0 P = Lam0*(nu-1): contributes 0 to h-derivative only
        # if P were h-independent; keep Lam0 term explicitly via P(h):
        d = [x + h * y for x, y in zip(d0, dd)]
        nrm = sqrt(dot(d, d))
        dh = [x / nrm for x in d]
        P = [[(1.0 if i == j else 0.0) - dh[i] * dh[j] for j in range(nu)] for i in range(nu)]
        # H = P (Lam0 + A) P ; tr H = Lam0*(nu-1) + tr(P A P)
        PA = mmul(P, A)
        PAP = mmul(PA, P)
        return sum(PAP[i][i] for i in range(nu))
    vals = [tr_at(h) for h in (-2 * step, -step, 0.0, step, 2 * step)]
    return (-vals[0] + 16 * vals[1] - 30 * vals[2] + 16 * vals[3] - vals[4]) / (12 * step * step)


# --------------------------------------------------------------------------
# census and sums (Gate 713 regression)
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


def kappa_sq(n: int, sigma: int) -> float:
    if abs(sigma) == 2:
        return 4.0 * n * n
    if abs(sigma) == 1:
        return 4.0 * n * n / (n * n - 2) ** 2
    return 4.0 * (n * n - 1) * (n * n - 4) / (n * n - 3)


def kappa_two(n: int, sigma: int) -> float:
    if abs(sigma) == 2:
        return 0.0
    if abs(sigma) == 1:
        return 4.0 - 16.0 / (n * n - 2) ** 2
    return 8.0 + 4.0 / (n * n - 3)


SYSTEM_MODES = {(1, 0), (3, 2)}


def tower_sums(TR: float) -> tuple[float, float]:
    beta = 1.0 / TR
    pair = []
    sea = []
    for n in range(1, int(40 * TR) + 30):
        for sigma in (-2, -1, 0, 1, 2):
            if (n, sigma) in SYSTEM_MODES:
                continue
            d = d_transverse(n, sigma)
            if d <= 0:
                continue
            L = n * n + sigma * sigma - 3
            if L <= 0:
                continue
            om = sqrt(L)
            nb = 1.0 / (exp(beta * om) - 1.0)
            pair.append(d * kappa_sq(n, sigma) / (4 * L) * nb / om)
            sea.append(d * kappa_two(n, sigma) / 2.0 * nb / om)
    return fsum(pair), fsum(sea)


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    reconstruction_ok: bool
    curvature_ok: bool
    sum_ok: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not (ev.reconstruction_ok and ev.curvature_ok):
        return "O"
    if not ev.sum_ok:
        return "N"
    return "A"


def main() -> int:
    audit = Audit()

    # ---- C01 collision freedom ------------------------------------------
    gate_notes = sorted((ROOT / "gates/700-799").glob("*SIGMA_ZERO_CURVATURE*_v94.md"))
    scripts_715 = sorted((ROOT / "scripts").glob("715_*.py"))
    witness = ROOT / "canon/sigma0_curvature_witness.json"
    audit.check(
        "collision freedom: one Gate-715 note, one 715 script, no curvature witness",
        len(gate_notes) == 1
        and gate_notes[0] == GATE
        and len(scripts_715) == 1
        and scripts_715[0].name == "715_sigma_zero_curvature_seagull_adjudication.py"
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

    # ---- C04 Gate-707 operator and slope-law strings --------------------
    note707 = (ROOT / DEPENDENCIES["g707"][0]).read_bytes()
    operator_needles = [
        rb"(2L+S+\alpha T)^2+2",
        rb"+2\alpha(2-\alpha)S\mathbin\cdot T",
        rb"K_v=\partial_hP_v(1)=4L\mathbin\cdot T",
        rb"+2S\mathbin\cdot T+4",
        rb"D=(2L+T)\mathbin\cdot a",
        rb"P_0=1-D^\dagger(DD^\dagger)^{-1}D",
        rb"(n^2-2)x-2\sigma n",
        rb"(n^2-3)x^2",
        rb"-4(n^2-1)(n^2-4)",
        rb"nm_0(n-1)",
        b"splits equally",
    ]
    audit.check(
        "Gate 707 registers the operator family, Gauss data, polynomials and split",
        all(nd in note707 for nd in operator_needles),
    )

    # ---- C05 sphaleron lattice and flat lattice identities --------------
    lattice_ok = True
    for s2 in range(0, 61):
        s = F(s2, 2)
        for sigma in (-2, -1, 0, 1, 2):
            J = s + sigma
            if J < 0:
                continue
            n = 2 * s + sigma + 1
            if 2 * s * (s + 1) + 2 * J * (J + 1) - 2 != n * n + sigma * sigma - 3:
                lattice_ok = False
        # flat identity: 2s(s+1)+2Y(Y+1) on Y = s-1,s,s+1 lands on (2s)^2, (2s+1)^2-1, (2s+2)^2
        vals = {}
        for Y in (s - 1, s, s + 1):
            if Y < 0:
                continue
            vals[Y] = 2 * s * (s + 1) + 2 * Y * (Y + 1)
        if s2 >= 2 and vals[s - 1] != (2 * s) ** 2:
            lattice_ok = False
        if vals[s] != (2 * s + 1) ** 2 - 1:
            lattice_ok = False
        if vals[s + 1] != (2 * s + 2) ** 2:
            lattice_ok = False
    audit.check(
        "sphaleron lattice n^2+sigma^2-3 and flat lattice m^2+sigma'^2-1 exact for 2s<=60",
        lattice_ok,
    )

    # ---- C06 homogeneous anchors ----------------------------------------
    dim0, sdim0, Kv0, K00, K10, K20, Ks0, Dm0 = sector_data(0, 0)
    hom_vals = {}
    for J in (0, 1, 2):
        dimJ, sdimJ, KvJ, K0J, K1J, K2J, KsJ, DmJ = sector_data(0, J)
        evJ, _ = eigh(K0J)
        hom_vals[J] = sorted(round(x, 6) for x in evJ)
    p701 = payloads.get("g701", {})
    audit.check(
        "homogeneous s=0 sphaleron block (-2, 2, 10) with the gauge triple at the ghost value",
        hom_vals[0] == [-2.0, 2.0, 10.0]
        and hom_vals[1] == [2.0, 10.0]
        and hom_vals[2] == [10.0]
        and p701.get("hessian_sharp") == "(-2/R^2)^1,0^3,(10/R^2)^5"
        and p701.get("hessian_W") == "(4/R^2)^9",
    )

    # ---- C07 critical-point intertwining and off-shell failure ----------
    inter_ok = True
    for s2 in (2, 4):
        for J in (round(s2 / 2), round(s2 / 2) + 1):
            dim, sdim, Kv, K0, K1, K2, Ks, Dmat = sector_data(s2, J)
            if dim == 0 or sdim == 0:
                continue
            for cv, should_hold in ((0.0, True), (0.5, True), (1.0, True), (0.3, False)):
                KvD = mmul(Kv(cv), Dmat(cv))
                DKs = mmul(Dmat(cv), Ks(cv))
                resid = sqrt(fsum((KvD[i][j] - DKs[i][j]) ** 2 for i in range(dim) for j in range(sdim)))
                norm = sqrt(fsum(Dmat(cv)[i][j] ** 2 for i in range(dim) for j in range(sdim))) + 1e-30
                rel = resid / norm
                if should_hold and rel > 1e-9:
                    inter_ok = False
                if not should_hold and rel < 1e-3:
                    inter_ok = False
    audit.check(
        "K_v D = D K_s exactly at c=0, 1/2, 1 and fails off-shell at c=0.3",
        inter_ok,
    )

    # ---- C08 block preservation [K1, K0] = 0 ----------------------------
    comm_ok = True
    for s2 in (2, 4, 6):
        J = round(s2 / 2)
        dim, sdim, Kv, K0, K1, K2, Ks, Dmat = sector_data(s2, J)
        C1 = mmul(K1, K0)
        C2 = mmul(K0, K1)
        resid = max(abs(C1[i][j] - C2[i][j]) for i in range(dim) for j in range(dim))
        if resid > 1e-9:
            comm_ok = False
    audit.check("frequency-block preservation [K1, K0] = 0", comm_ok)

    # ---- C09 transverse slopes reproduce all three Gate-707 laws --------
    slope_ok = True
    curvature_data = {}
    long_ok = True
    trace_pairs = []
    for s2 in range(0, 17, 2):
        for sigma in (-2, -1, 0, 1, 2):
            r = block_analysis(s2, sigma)
            if r is None:
                continue
            n, sig, Lam0, nu, branches, scalar_slope, long_slope, resid, raw = r
            if Lam0 <= 0 or n < 1:
                continue
            if resid > 1e-8:
                slope_ok = False
            slopes = sorted(x for x, _ in branches)
            if (n, sig) in ((2, 1), (2, -1)):
                if len(slopes) != 0:
                    slope_ok = False
                continue
            if sig in (2, -2):
                if len(slopes) != 1 or abs(slopes[0] - sig * n) > 1e-9:
                    slope_ok = False
            elif abs(sig) == 1 and n * n != 2:
                expect = 2 * sig * n / (n * n - 2)
                if len(slopes) != 1 or abs(slopes[0] - expect) > 1e-9:
                    slope_ok = False
            elif sig == 0 and n * n > 4:
                expect = 2 * sqrt((n * n - 1) * (n * n - 4) / (n * n - 3))
                if len(slopes) != 2 or abs(slopes[0] + expect) > 1e-8 or abs(slopes[1] - expect) > 1e-8:
                    slope_ok = False
            if long_slope is not None:
                A1_blk = raw[0]
                block_trace = fsum(A1_blk[i][i] for i in range(nu))
                if abs(long_slope + fsum(x for x, _ in branches) - block_trace) > 1e-8:
                    long_ok = False
            curvature_data[(n, sig)] = branches
            A1, A2, d0, dd, block = raw
            if d0 is not None and nu >= 2 and s2 <= 8:
                formula_sum = fsum(k2 for _, k2 in branches)
                stencil = compressed_trace_kappa2(A1, A2, d0, dd, nu)
                trace_pairs.append((formula_sum, stencil))
    audit.check(
        "projected transverse slopes match sigma*n, 2*sigma*n/(n^2-2), +-2*sqrt((n^2-1)(n^2-4)/(n^2-3))",
        slope_ok,
    )

    # ---- C10 Gauss diagonal completes the block trace of the force ------
    audit.check("Gauss diagonal plus transverse slopes equals the block trace", long_ok)

    # ---- C11 trace-stencil check of the curvature formula ---------------
    trace_ok = all(abs(a - b) < 1e-6 * max(1.0, abs(a)) for a, b in trace_pairs) and len(trace_pairs) >= 8
    audit.check(
        "sum of formula curvatures equals the stencil of tr(P A P) per block",
        trace_ok,
        detail=f"{len(trace_pairs)} blocks compared",
    )

    # ---- C12 curvature laws ---------------------------------------------
    law_ok = True
    for (n, sig), branches in curvature_data.items():
        for slope, k2 in branches:
            if abs(sig) == 2:
                expect = 0.0
            elif abs(sig) == 1:
                expect = 4.0 - 16.0 / (n * n - 2) ** 2
            elif (n, sig) == (1, 0):
                expect = 12.0
            else:
                expect = 8.0 + 4.0 / (n * n - 3)
            if abs(k2 - expect) > 1e-8 * max(1.0, abs(expect)):
                law_ok = False
    curvature_ok = audit.check(
        "kappa2 = 0, 4-16/(n^2-2)^2, 8+4/(n^2-3); reaction 12; shape 0",
        law_ok and (3, 2) in curvature_data and abs(curvature_data[(3, 2)][0][1]) < 1e-9,
    )

    # ---- C13 endpoint landing on flat integers --------------------------
    # projected family at h=-1 (c=0): transverse eigenvalues must be flat-lattice members
    endpoint_ok = True
    flat_set = {m * m for m in range(1, 40)} | {m * m - 1 for m in range(1, 40)}
    for s2 in (2, 4):
        J = round(s2 / 2)
        dim, sdim, Kv, K0, K1, K2, Ks, Dmat = sector_data(s2, J)
        Dm = Dmat(0.0)
        G = mmul([[Dm[j][i] for j in range(dim)] for i in range(sdim)], Dm)
        # P = 1 - D G^-1 D^t via solving G X = D^t
        # gaussian solve
        Xcols = []
        Dt = [[Dm[j][i] for j in range(dim)] for i in range(sdim)]
        Maug = [G[i][:] + Dt[i][:] for i in range(sdim)]
        ncol = sdim
        for col in range(ncol):
            piv = max(range(col, ncol), key=lambda r: abs(Maug[r][col]))
            Maug[col], Maug[piv] = Maug[piv], Maug[col]
            d = Maug[col][col]
            Maug[col] = [x / d for x in Maug[col]]
            for r2 in range(ncol):
                if r2 != col and abs(Maug[r2][col]) > 1e-15:
                    f2 = Maug[r2][col]
                    Maug[r2] = [x - f2 * y for x, y in zip(Maug[r2], Maug[col])]
        X = [row[ncol:] for row in Maug]
        DX = mmul(Dm, X)
        P = [[(1.0 if i == j else 0.0) - DX[i][j] for j in range(dim)] for i in range(dim)]
        H = mmul(P, mmul(Kv(0.0), P))
        evH, vecH = eigh(H)
        for lam, v in zip(evH, vecH):
            # skip longitudinal null space (P v = 0)
            pv = mv(P, v)
            if dot(pv, pv) < 0.5:
                continue
            if min(abs(lam - fv) for fv in flat_set) > 1e-6:
                endpoint_ok = False
    audit.check(
        "projected family lands on flat-lattice integers at h=-1",
        endpoint_ok,
    )

    # ---- C14 census note and pair regression ----------------------------
    p713 = payloads.get("g713", {})
    pair_ratios = []
    sea_ratios = []
    TR_GRID = (2.0, 5.0, 10.0, 20.0, 40.0, 80.0, 160.0, 320.0)
    for TR in TR_GRID:
        pair, sea = tower_sums(TR)
        tgt = pi * pi * TR * TR / 36
        pair_ratios.append(pair / tgt)
        sea_ratios.append(sea / tgt)
    pair_expected = "; ".join(f"TR={int(TR)}: {r:.5f}" for TR, r in zip(TR_GRID, pair_ratios))
    audit.check(
        "pair series reproduces Gate 713's registered digits; (2,+1) has zero transverse weight",
        str(p713.get("pair_series", "")) == pair_expected
        and d_transverse(2, 1) == 0
        and d_transverse(2, -1) == 0,
        detail=pair_expected[:60] + "...",
    )

    # ---- C15 frozen seagull series --------------------------------------
    frozen_sea = (0.58176, 1.68629, 2.28008, 2.62492, 2.80903, 2.90376, 2.95172, 2.97583)
    sea_ok = (
        all(abs(a - b) < 5e-5 for a, b in zip(sea_ratios, frozen_sea))
        and all(b > a for a, b in zip(sea_ratios, sea_ratios[1:]))
        and sea_ratios[-1] > 2.97
    )
    audit.check(
        "seagull series matches the frozen digits, monotone to 3",
        sea_ok,
        detail=f"{[f'{r:.5f}' for r in sea_ratios]}",
    )

    # ---- C16 1/(TR) law and total ---------------------------------------
    dev160 = 3.0 - sea_ratios[-2]
    dev320 = 3.0 - sea_ratios[-1]
    total_ratios = [p + s for p, s in zip(pair_ratios, sea_ratios)]
    sum_ok = audit.check(
        "seagull deviation scales like 1/(TR); total converges to 4",
        1.6 < dev160 / dev320 < 2.4
        and all(b > a for a, b in zip(total_ratios, total_ratios[1:]))
        and total_ratios[-1] > 3.96,
        detail=f"dev ratio {dev160 / dev320:.3f}, total(320) {total_ratios[-1]:.5f}",
    )

    # ---- C17 adjudication algebra ---------------------------------------
    gauge_total = 4 * F(1, 36)          # x pi^2 R T^2
    numerator = F(1, 9) + F(4, 9)       # x g^2 T^2
    flat_gauge = F(2, 9)
    flat_total = F(1, 3)
    audit.check(
        "gauge total 4 g^2 T^2/9 = twice flat; numerator 5 g^2 T^2/9 = 5/3 of flat; neither 713 scenario",
        gauge_total == F(1, 9)
        and gauge_total * 4 == F(4, 9)
        and numerator == F(5, 9)
        and F(4, 9) == 2 * flat_gauge
        and numerator == F(5, 3) * flat_total
        and numerator != flat_total
        and F(4, 9) != F(1, 9),
    )

    # ---- C18 consequence numbers (registered, not applied) --------------
    sigma_L_coeff = F(5, 9) * 2  # sigma_L = (5/9) g^2 T^2 * 2 pi/(g^2 T L) = (10/9) pi T/L
    lambda_B_coeff = 2 * F(9, 10)  # |lambda_-| = 2/R^2 over sigma_L: (2)(9/(10 pi)) = 9/(5 pi)
    ratio_709 = lambda_B_coeff / 3  # over 3/pi
    audit.check(
        "sigma_L = 10 pi T/(9 L), lambda_B = 9 L/(5 pi T R^2) = (3/5) x Gate 709",
        sigma_L_coeff == F(10, 9)
        and lambda_B_coeff == F(9, 5)
        and ratio_709 == F(3, 5),
    )

    # ---- C19 scope denials ----------------------------------------------
    scope_fields = {
        "consequences_applied": False,
        "collision_rate_derived": False,
        "nll_computed": False,
        "landau_profile_derived": False,
        "influence_functional_derived": False,
        "physical_rate_derived": False,
    }
    audit.check(
        "consequences unapplied; collision kernel, NLL, Landau profile, rate all denied",
        all(v is False for v in scope_fields.values()) and not witness.exists(),
    )

    # ---- C20 propagation attribution ------------------------------------
    row_token = b"S33-GAUGECURV"
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        reconstruction_ok=lattice_ok and inter_ok and comm_ok and slope_ok and long_ok and trace_ok and endpoint_ok,
        curvature_ok=law_ok,
        sum_ok=sea_ok and bool(sum_ok) and total_ratios[-1] > 3.96,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 715),
        ("exit", live_exit),
        ("scope", "sigma=0/pm1 curvature derivation and plasma-total adjudication of the compact sphaleron Drude numerator"),
        ("operator_family", "K_v(c)=4s(s+1)+4+8c^2+4L.F+8cL.T+(12c-8c^2)F.T == Gate 707's P_v(alpha), alpha=2c; K_s(c)=4s(s+1)+8c^2+8cL.T"),
        ("lattice_identity", "2s(s+1)+2J(J+1)-2 = n^2+sigma^2-3 with n=2s+sigma+1, J=s+sigma, exact for 2s<=60"),
        ("flat_anchor", "Y-branches land exactly on (2s)^2, (2s+1)^2-1, (2s+2)^2 = m^2+sigma'^2-1"),
        ("homogeneous_anchor", "s=0: (-2, 2, 10) with the gauge triple at the ghost value; reaction flow 2(3h^2-1); shape flow 10+6h"),
        ("intertwining", "K_v D = D K_s exactly at c=0, 1/2, 1; fails off-shell at c=0.3"),
        ("block_preservation", "[K1, K0] = 0 exactly"),
        ("slope_laws", "projected transverse slopes = sigma*n, 2*sigma*n/(n^2-2), +-2*sqrt((n^2-1)(n^2-4)/(n^2-3)): all Gate-707 laws reproduced"),
        ("longitudinal_trace", "Gauss diagonal completes the block trace of the force; the Gauss branch drifts from the scalar slope off-shell"),
        ("curvature_formula", "kappa2 = 2<w|A2|w> - 4 Re[<w|dhat_dot><dhat0|A1|w>]; all Lambda0 projector terms cancel"),
        ("trace_check", "sum of formula curvatures equals the stencil of tr(P A P) per block"),
        ("kappa2_pm2", "0 exactly (stretched state <F.T>=1)"),
        ("kappa2_pm1", "4 - 16/(n^2-2)^2"),
        ("kappa2_sigma0", "8 + 4/(n^2-3), both branches"),
        ("reaction_kappa2", "12: Lambda(h) = 2(3h^2-1) exactly"),
        ("shape_kappa2", "0: Lambda(h) = 10+6h exactly"),
        ("census_note_2pm1", "(2,+-1) is the pure-gauge homogeneous block: zero transverse weight"),
        ("pair_regression", pair_expected),
        ("seagull_series", "; ".join(f"TR={int(TR)}: {r:.5f}" for TR, r in zip(TR_GRID, sea_ratios))),
        ("seagull_limit", "3 x pi^2 R T^2/36, deviations 1/(TR)"),
        ("gauge_total", "chi_pair + chi_sea -> 4 x pi^2 R T^2/36 = pi^2 R T^2/9 = M_h * 4 g_L^2 T^2/9"),
        ("compact_numerator", "omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9 = (5/3) x flat m_D^2/3"),
        ("scenario_713_compact", "2 g_L^2 T^2/9: does not hold"),
        ("scenario_713_flat", "g_L^2 T^2/3: does not hold"),
        ("adjudication", "the sigma=0 curvature sum supplies 3 g_L^2 T^2/9, outside both registered scenarios"),
        ("nonminimal_vertex_reading", "the reaction coordinate couples through frequency-modulation and curvature vertices; HTL universality fixes minimally coupled self-energies only; the fermionic channel (linear coupling) matches its flat moment"),
        ("sigma_L_consequence", "sigma_L = omega_pl^2/gamma_1 = 10*pi*T/(9*L), registered not applied"),
        ("lambda_B_consequence", "lambda_B = 9*L/(5*pi*T*R^2) = (3/5) x Gate 709's 3*L/(pi*T*R^2), registered not applied"),
        ("rate_prefactor_factor", "3/5 on the Gate-711 prefactor, registered not applied"),
        ("consequences_applied", False),
        ("collision_rate_derived", False),
        ("nll_computed", False),
        ("landau_profile_derived", False),
        ("influence_functional_derived", False),
        ("physical_rate_derived", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S33-GAUGECURV [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc715-" + payload_sha[:20]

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
        "no unattributed S33-GAUGECURV propagation in canon/ or ledger/",
        not unattributed,
    )

    # ---- C21 exit derivation and reachable branches ---------------------
    branch_ok = (
        derive_exit(live_state) == "A"
        and derive_exit(replace(live_state, sum_ok=False)) == "N"
        and derive_exit(replace(live_state, curvature_ok=False)) == "O"
        and derive_exit(replace(live_state, reconstruction_ok=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, scope_clean=False)) == "X"
    )
    audit.check(
        "exit derived from evidence with all four branches reachable",
        branch_ok and live_exit == "A",
        detail=f"live exit {live_exit}",
    )

    # ---- sourced written assertions -------------------------------------
    audit.source(
        "Gate 707 operator family quoted: (2L+S+\\alpha T)^2+2 and 2\\alpha(2-\\alpha)S.T",
        rb"(2L+S+\alpha T)^2+2" in eval_section
        and rb"+2\alpha(2-\alpha)S\mathbin\cdot T" in eval_section
        and rb"(2L+S+\alpha T)^2+2" in note707,
    )
    audit.source(
        "Gate 707 force and Gauss data quoted: K_v, D=(2L+T).a, P_0",
        rb"K_v=\partial_hP_v(1)=4L\mathbin\cdot T" in eval_section
        and rb"D=(2L+T)\mathbin\cdot a" in eval_section
        and rb"P_0=1-D^\dagger(DD^\dagger)^{-1}D" in eval_section
        and rb"D=(2L+T)\mathbin\cdot a" in note707,
    )
    audit.source(
        "Gate 707 characteristic polynomials quoted: (n^2-2)x-2*sigma*n and (n^2-3)x^2-4(n^2-1)(n^2-4)",
        rb"(n^2-2)x-2\sigma n" in eval_section
        and rb"(n^2-3)x^2" in eval_section
        and rb"-4(n^2-1)(n^2-4)" in eval_section
        and rb"(n^2-2)x-2\sigma n" in note707,
    )
    audit.source(
        "Gate 707 sigma=0 multiplicity nm_0(n-1) with equal split quoted",
        rb"nm_0(n-1)" in eval_section
        and b"splits equally" in eval_section
        and rb"nm_0(n-1)" in note707,
    )
    audit.source(
        "Gate 713 scenarios quoted and adjudicated: 2 g_L^2 T^2/9 and g_L^2 T^2/3, single open datum",
        b"sigma0 curvature sum -> 0: omega_pl^2 = 2 g_L^2 T^2/9; sigma_L corrected by 2/3" in eval_section
        and b"sigma0 curvature sum -> g_L^2 T^2/9: omega_pl^2 = g_L^2 T^2/3; flat value recovered" in eval_section
        and b"unregistered; the single open datum of the plasma total" in eval_section
        and str(p713.get("scenario_compact", "")) == "sigma0 curvature sum -> 0: omega_pl^2 = 2 g_L^2 T^2/9; sigma_L corrected by 2/3"
        and str(p713.get("scenario_flat", "")) == "sigma0 curvature sum -> g_L^2 T^2/9: omega_pl^2 = g_L^2 T^2/3; flat value recovered",
    )
    audit.source(
        "Gate 713 pair limit and dA identity quoted",
        b"pi^2 R T^2/36 = M_h g_L^2 T^2/9" in eval_section
        and b"dA = mult*kappa^2/(4*Lambda*R^2)" in eval_section
        and str(p713.get("pair_limit", "")) == "pi^2 R T^2/36 = M_h g_L^2 T^2/9"
        and str(p713.get("dA_identity", "")) == "dA = mult*kappa^2/(4*Lambda*R^2)",
    )
    p712 = payloads.get("g712", {})
    audit.source(
        "Gate 712 fermionic term quoted: pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling",
        b"pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling" in eval_section
        and str(p712.get("plasma_prediction", "")) == "pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling",
    )
    p709 = payloads.get("g709", {})
    audit.source(
        "Gate 709 faithful data quoted: mD2 g^2*T^2, sigma_L 2*pi*T/(3*L), lambda_B 3*L/(pi*T*R^2)",
        b"g^2*T^2" in eval_section
        and b"2*pi*T/(3*L)" in eval_section
        and b"3*L/(pi*T*R^2)" in eval_section
        and p709.get("mD2_SU2L") == "g^2*T^2"
        and p709.get("sigma_L") == "2*pi*T/(3*L)"
        and p709.get("lambda_B") == "3*L/(pi*T*R^2)",
    )
    p706 = payloads.get("g706", {})
    p711 = payloads.get("g711", {})
    audit.source(
        "Gate 706 M_h and Gate 711 conditional rate quoted",
        b"pi^2*R/(4*g_L^2)" in eval_section
        and b"lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)" in eval_section
        and p706.get("scalar_barrier", {}).get("M_h") == "pi^2*R/(4*g_L^2)"
        and p711.get("growth_rate") == "lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)"
        and p711.get("physical_rate_derived") is False,
    )
    p714 = payloads.get("g714", {})
    audit.source(
        "Gate 714 fixed point quoted: gamma_1 = g^2*T*L/(2*pi) with the self-smearing window",
        b"g^2*T*L/(2*pi)" in eval_section
        and str(p714.get("gamma1_LL", "")).startswith("g^2*T*L/(2*pi)")
        and str(p714.get("self_smearing_criterion", "")).startswith("collisional width exceeds the 1/R tower spacing"),
    )

    # ---- C22 payload integrity, mutations, tail -------------------------
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1
        and doc_block is not None
        and doc_block == payload_bytes
        and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["compact_numerator"] = "omega_pl^2 = g_L^2 T^2/3"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "N"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S33-GAUGECURV [FULL]"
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
        "A": "EXIT A -- CURVATURES DERIVED AND PLASMA TOTAL ADJUDICATED: KAPPA2 IS 0, 4-16/(N^2-2)^2 AND 8+4/(N^2-3) ON THE SIGMA=+-2, +-1, 0 BRANCHES; THE SEAGULL SUM IS THREE TIMES THE PAIR TERM; THE COMPACT GAUGE TOTAL IS 4 G^2 T^2/9, TWICE THE FLAT COMPARATOR; THE COMPACT DRUDE NUMERATOR IS OMEGA_PL^2 = 5 G^2 T^2/9; NEITHER GATE-713 SCENARIO HOLDS",
        "N": "EXIT N -- SUM MISMATCH",
        "O": "EXIT O -- STRUCTURAL OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **23/23 computed/static + 10/10 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = doc.split(CERT_MARKER, 1)[1] if doc.count(CERT_MARKER) == 1 else b""
    audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok
        and actual_tail == expected_tail
        and audit.computed == 22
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
    print("  pair ratios:", [f"{r:.5f}" for r in pair_ratios])
    print("  seagull ratios:", [f"{r:.5f}" for r in sea_ratios])
    print("  total ratios:", [f"{r:.5f}" for r in total_ratios])
    print("  curvature spot:", {k: [f"{k2:.6f}" for _, k2 in v] for k, v in sorted(curvature_data.items())[:6]})
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
