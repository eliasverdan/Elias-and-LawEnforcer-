"""
Script 223 -- post-GHP charge conjugation and complete collar naturality.

The missing point after sc.222 is not another scalar DtN expansion.  It is
whether charge conjugation survives the seven-direction Wick/GHP rotation on
the complete Clifford module and therefore intertwines the conformal and
fibre-spin collar blocks.

The script constructs the final Euclidean Cl(14) representation used by
script 206, exhibits both antiunitary Clifford intertwiners, checks all five
Dirac channels, derives the boundary tangential and squared collar identities,
and records the mandatory cotangent reversal in full symbols.
"""

from pathlib import Path
import sys

import numpy as np
from scipy.linalg import sqrtm


TOL = 2e-10
PASS = []


def check(label, ok, detail=""):
    PASS.append(bool(ok))
    status = "PASS" if ok else "FAIL"
    suffix = f"  --  {detail}" if detail else ""
    print(f"  [{status}] {label}{suffix}")


def kron_all(*ms):
    out = np.array([[1.0 + 0j]])
    for matrix in ms:
        out = np.kron(out, matrix)
    return out


sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
i2 = np.eye(2, dtype=complex)


def euclid_gammas(dimension):
    result = []
    for k in range(dimension // 2):
        result.append(kron_all(*([sz] * k), sx,
                               *([i2] * (dimension // 2 - k - 1))))
        result.append(kron_all(*([sz] * k), sy,
                               *([i2] * (dimension // 2 - k - 1))))
    return result


gx = euclid_gammas(4)
gf = euclid_gammas(10)
I32 = np.eye(32, dtype=complex)
I128 = np.eye(128, dtype=complex)
g5 = gx[0] @ gx[1] @ gx[2] @ gx[3]
GX = [np.kron(g, I32) for g in gx]
GF = [np.kron(g5, g) for g in gf]
GAM = GX + GF


def anti_transport(U, matrix):
    return U @ matrix.conj() @ U.conj().T


def hermitian_sqrt(matrix):
    values, vectors = np.linalg.eigh(0.5 * (matrix + matrix.conj().T))
    if np.min(values) < -1e-9:
        raise ValueError("positive matrix expected")
    values = np.maximum(values, 0.0)
    return (vectors * np.sqrt(values)) @ vectors.conj().T


print("=" * 78)
print("PART 1 -- POST-GHP EUCLIDEAN CLIFFORD REAL STRUCTURES")
print("=" * 78)

clifford_ok = all(np.linalg.norm(GAM[a] @ GAM[b] + GAM[b] @ GAM[a]
                                - 2.0 * (a == b) * I128) < TOL
                  for a in range(14) for b in range(14))
check("the sc206 final-stage matrices realise Cl(14,0)", clifford_ok)
check("the conformal direction is included as the fourteenth gamma",
      np.linalg.norm(GAM[13] - GF[9]) < TOL)

real_ids = [a for a, G in enumerate(GAM)
            if np.linalg.norm(G.conj() - G) < TOL]
imag_ids = [a for a, G in enumerate(GAM)
            if np.linalg.norm(G.conj() + G) < TOL]
check("the representation has seven real and seven imaginary generators",
      len(real_ids) == len(imag_ids) == 7,
      f"real={real_ids}, imaginary={imag_ids}")

U_plus = I128.copy()
for a in real_ids:
    U_plus = U_plus @ GAM[a]
U_minus = I128.copy()
for a in imag_ids:
    U_minus = U_minus @ GAM[a]

check("J_+ Gamma_A J_+^{-1}=+Gamma_A for all fourteen directions",
      all(np.linalg.norm(anti_transport(U_plus, G) - G) < TOL for G in GAM))
check("J_- Gamma_A J_-^{-1}=-Gamma_A for all fourteen directions",
      all(np.linalg.norm(anti_transport(U_minus, G) + G) < TOL for G in GAM))
check("the post-GHP charge conjugation J_+ is quaternionic: J_+^2=-1",
      np.linalg.norm(U_plus @ U_plus.conj() + I128) < TOL)
check("the alternative Clifford intertwiner has J_-^2=+1",
      np.linalg.norm(U_minus @ U_minus.conj() - I128) < TOL)

chirality = 1j * I128
for G in GAM:
    chirality = chirality @ G
check("the Euclidean fourteen-dimensional chirality is a Hermitian involution",
      np.linalg.norm(chirality @ chirality - I128) < TOL
      and np.linalg.norm(chirality - chirality.conj().T) < TOL)
check("J_+ exchanges the two Euclidean chiralities",
      np.linalg.norm(anti_transport(U_plus, chirality) + chirality) < TOL)

print("\n" + "=" * 78)
print("PART 2 -- ALL FIVE DIRAC CHANNELS ARE CHARGE-CONJUGATION NATURAL")
print("=" * 78)


def bivector(A, B, factor=0.25):
    return factor * (A @ B - B @ A)


g5_full = np.kron(g5, I32)


def channel_a(mu, a, b):
    return GX[mu] @ bivector(GF[a], GF[b])


def channel_c(mu, nu, a):
    return bivector(GX[mu], GX[nu]) @ g5_full @ GF[a]


def channel_d(mu, a, b):
    return 0.5 * g5_full @ GX[mu] @ bivector(GF[a], GF[b], factor=0.5)


def channel_e(mu):
    return -1.25 * GX[mu]


components = {
    "(a)": [channel_a(0, 0, 1), channel_a(1, 0, 6),
            channel_a(2, 6, 9)],
    "(b)": [GF[a] for a in (0, 5, 9)],
    "(c)": [channel_c(0, 1, 2), channel_c(1, 2, 9)],
    "(d)": [channel_d(0, 0, 1), channel_d(3, 6, 9)],
    "(e)": [channel_e(0), channel_e(1)],
}

for name, matrices in components.items():
    worst = max(np.linalg.norm(anti_transport(U_plus, W) - W)
                for W in matrices)
    check(f"channel {name} is J_+-natural for real geometric coefficients",
          worst < TOL, f"worst defect={worst:.1e}")

check("the fibre-spin connection generators are J_+-natural",
      all(np.linalg.norm(anti_transport(U_plus, bivector(GF[a], GF[b]))
                         - bivector(GF[a], GF[b])) < TOL
          for a, b in ((0, 1), (0, 6), (6, 9))))
check("the conformal Clifford generator is J_+-natural",
      np.linalg.norm(anti_transport(U_plus, GF[9]) - GF[9]) < TOL)

z = 0.37 + 0.21j
W = channel_d(3, 6, 9)
check("a complex coefficient is sent to the conjugate-sector coefficient",
      np.linalg.norm(anti_transport(U_plus, z * W) - z.conjugate() * W) < TOL)

W_real = (0.31 * components["(a)"][0]
          - 0.17 * components["(b)"][2]
          + 0.23 * components["(c)"][1]
          + 0.11 * components["(d)"][0]
          - 0.07 * components["(e)"][1])
check("the assembled real five-term zeroth-order operator is J_+-natural",
      np.linalg.norm(anti_transport(U_plus, W_real) - W_real) < TOL)

print("\n" + "=" * 78)
print("PART 3 -- COLLAR TANGENTIAL, SQUARE, DTN AND ROBIN IDENTITIES")
print("=" * 78)

normal_index = 3
normal_gamma = GAM[normal_index]
tangential = [a for a in range(14) if a != normal_index]
check("charge conjugation intertwines the chosen collar normal Clifford action",
      np.linalg.norm(anti_transport(U_plus, normal_gamma) - normal_gamma) < TOL)

rng = np.random.default_rng(223)
worst_D = worst_B = worst_L = worst_Q = worst_S = 0.0
worst_D2 = worst_sector_Q = 0.0
same_xi_defects = []
for sample in range(5):
    xi = rng.normal(size=13)
    tangential_symbol = sum(1j * xi[j] * GAM[a]
                            for j, a in enumerate(tangential))
    D_minus = tangential_symbol + W_real
    # The plus sector is the charge-conjugate geometric sector.  Since the
    # chosen coefficients are real here, W_plus=W_real; the antiunitarity is
    # visible as xi -> -xi in the full symbol.
    D_plus_at_minus_xi = sum(-1j * xi[j] * GAM[a]
                             for j, a in enumerate(tangential)) + W_real
    transported_D = anti_transport(U_plus, D_minus)
    worst_D = max(worst_D, np.linalg.norm(transported_D - D_plus_at_minus_xi))

    B_minus = normal_gamma @ D_minus
    B_plus_at_minus_xi = normal_gamma @ D_plus_at_minus_xi
    transported_B = anti_transport(U_plus, B_minus)
    worst_B = max(worst_B, np.linalg.norm(transported_B - B_plus_at_minus_xi))
    same_xi_defects.append(np.linalg.norm(transported_B
                                         - normal_gamma @ D_minus))

    L_minus = D_minus.conj().T @ D_minus + 1.3 * I128
    L_plus_at_minus_xi = (D_plus_at_minus_xi.conj().T
                          @ D_plus_at_minus_xi + 1.3 * I128)
    transported_L = anti_transport(U_plus, L_minus)
    worst_L = max(worst_L, np.linalg.norm(transported_L - L_plus_at_minus_xi))

    # The transported-Wick object uses a sectorial square rather than replacing
    # it by D^dagger D.  A large common scalar shift keeps this frozen model
    # away from the principal square-root cut while preserving conjugation.
    sector_shift = 2.0 * float(xi @ xi) + 10.0
    A_minus = D_minus @ D_minus + sector_shift * I128
    A_plus_at_minus_xi = (D_plus_at_minus_xi @ D_plus_at_minus_xi
                          + sector_shift * I128)
    transported_D2 = anti_transport(U_plus, A_minus)
    worst_D2 = max(worst_D2,
                   np.linalg.norm(transported_D2 - A_plus_at_minus_xi))
    if sample == 0:
        sector_Q_minus = np.asarray(sqrtm(A_minus), dtype=np.complex128)
        sector_Q_plus = np.asarray(sqrtm(A_plus_at_minus_xi),
                                   dtype=np.complex128)
        worst_sector_Q = np.linalg.norm(
            anti_transport(U_plus, sector_Q_minus) - sector_Q_plus)

    Q_minus = hermitian_sqrt(L_minus)
    Q_plus_at_minus_xi = hermitian_sqrt(L_plus_at_minus_xi)
    transported_Q = anti_transport(U_plus, Q_minus)
    worst_Q = max(worst_Q, np.linalg.norm(transported_Q - Q_plus_at_minus_xi))

    S_minus = hermitian_sqrt(B_minus.conj().T @ B_minus + 0.4 * I128)
    S_plus_at_minus_xi = hermitian_sqrt(
        B_plus_at_minus_xi.conj().T @ B_plus_at_minus_xi + 0.4 * I128)
    transported_S = anti_transport(U_plus, S_minus)
    worst_S = max(worst_S, np.linalg.norm(transported_S - S_plus_at_minus_xi))

check("the full tangential Dirac symbol intertwines with xi reversal",
      worst_D < 2e-9, f"worst={worst_D:.2e}")
check("the collar boundary operator intertwines with xi reversal",
      worst_B < 2e-9, f"worst={worst_B:.2e}")
check("omitting xi reversal gives a genuinely wrong symbol identity",
      min(same_xi_defects) > 1.0)
check("the positive squared collar symbol intertwines exactly",
      worst_L < 2e-8, f"worst={worst_L:.2e}")
check("the actual shifted sectorial D^2 symbol intertwines exactly",
      worst_D2 < 2e-8, f"worst={worst_D2:.2e}")
check("functional calculus transports the frozen DtN square root",
      worst_Q < 2e-8, f"worst={worst_Q:.2e}")
check("principal functional calculus transports the sectorial D^2 square root",
      worst_sector_Q < 2e-7, f"defect={worst_sector_Q:.2e}")
check("functional calculus transports the Robin/absolute-value block",
      worst_S < 2e-8, f"worst={worst_S:.2e}")

q_principal = np.sqrt(np.sum(xi * xi) + 1.3)
check("the common DtN principal symbol is scalar and even in xi",
      abs(q_principal - np.sqrt(np.sum((-xi) * (-xi)) + 1.3)) < TOL)

print("\n" + "=" * 78)
print("PART 4 -- CHIRAL EXCHANGE AND THE FULL CONJUGATE PAIR")
print("=" * 78)

Pplus = 0.5 * (I128 + chirality)
Pminus = 0.5 * (I128 - chirality)
check("J_+ transports the positive-chirality projector to the negative one",
      np.linalg.norm(anti_transport(U_plus, Pplus) - Pminus) < TOL)
check("the assembled five-term Dirac perturbation is chirality odd",
      np.linalg.norm(chirality @ W_real + W_real @ chirality) < TOL)

xi = rng.normal(size=13)
D_minus = sum(1j * xi[j] * GAM[a] for j, a in enumerate(tangential)) + W_real
D_plus = anti_transport(U_plus, D_minus)
L_minus = D_minus.conj().T @ D_minus + I128
L_plus = D_plus.conj().T @ D_plus + I128
check("the squared operators preserve their respective chiral subspaces",
      np.linalg.norm(Pplus @ L_minus - L_minus @ Pplus) < 2e-8
      and np.linalg.norm(Pminus @ L_plus - L_plus @ Pminus) < 2e-8)

vals_chi, vecs_chi = np.linalg.eigh(chirality)
Vminus = vecs_chi[:, vals_chi < 0]
Vplus = vecs_chi[:, vals_chi > 0]
spec_plus = np.linalg.eigvalsh(Vplus.conj().T @ L_minus @ Vplus)
spec_conjugate = np.linalg.eigvalsh(Vminus.conj().T @ L_plus @ Vminus)
check("charge-conjugate opposite-chirality squared spectra agree",
      np.max(np.abs(spec_plus - spec_conjugate)) < 2e-9)
check("J_+^2=-1 is compatible with a quaternionic conjugate-sector pair",
      np.linalg.norm(U_plus @ U_plus.conj() + I128) < TOL)

print("\n" + "=" * 78)
print("PART 5 -- MANUSCRIPT SCOPE AND CORRECTED SYMBOL GUARDS")
print("=" * 78)

root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8"
)
flat = " ".join(tex.split())
check("the manuscript contains the post-GHP collar proposition",
      "prop:post-ghp-collar-charge-conjugation" in tex)
check("the symbol formula records the mandatory cotangent reversal",
      "eq:charge-conjugate-full-symbol" in tex and "-\\xi" in tex)
check("the sc222 twelve-layer formula has been corrected to include xi reversal",
      "eq:dtn-twelve-layer-condition" in tex
      and "q_{j,-}(y,-\\xi)" in tex)
check("the manuscript records J_+^2=-1 and chirality exchange",
      "eq:post-ghp-real-structure" in tex)
check("the conformal gamma and fibre-spin generators are explicitly covered",
      "conformal Clifford generator" in flat and "fibre-spin connection" in flat)
check("the remaining obstacle is stated as domain/low-energy rather than high-energy",
      "low-energy" in flat and "compact resolvent" in flat
      and "crossing packet" in flat)
check("the full five-term Dirac decomposition remains the source operator",
      "eq:Dirac-5terms" in tex)

print("\n" + "=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 223 -- post-GHP collar charge conjugation):
  * The final Euclidean Cl(14) module has an explicit antiunitary J_+ with
    J_+ Gamma_A J_+^{-1}=Gamma_A, J_+^2=-1, and J_+ exchanging the two
    fourteen-dimensional chiralities.  It covers the conformal gamma and all
    fibre-spin connection generators.
  * Every term (a)--(e) of the displayed Dirac decomposition is natural under
    J_+ for real geometric data; complex coefficients are carried to the
    conjugate sector.  Hence the complete formal collar differential
    expressions, conormal traces, squares, DtN maps and Robin/APS-shadow
    functions intertwine, with the mandatory symbol rule xi -> -xi.
  * This closes the sc222 HIGH-ENERGY symbol question for any collar actually
    constructed from the charge-conjugate five-term geometry.  It does not
    manufacture the missing global domain data: the explicit compactified
    self-adjoint tangential family, compact resolvent, full crossing census,
    and holomorphic finite-packet trivialization remain the next obstacle.
""")
sys.exit(0 if n_pass == len(PASS) else 1)
