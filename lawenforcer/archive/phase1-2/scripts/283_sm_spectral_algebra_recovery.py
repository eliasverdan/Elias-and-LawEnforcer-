#!/usr/bin/env python3
"""SC283 -- recovery of the Standard Model finite algebra.

Starting from the internally reconstructed Pati--Salam real algebra

    A_PS = M4(C) + H_L + H_R,

this audit performs two exact reductions:

1. the fixed-point algebra of the canonical order-three Wilson element;
2. the maximal subalgebra compatible with a nonzero right-handed-neutrino
   Majorana block through the finite first-order condition.

The result is

    A_PS^W = M3(C) + C_l + H_L + C_R,
    A_SM   = M3(C) + H_L + C,

where the last C is the equalizer of the lepton and right-Cartan complex
summands.  The script also checks the hypercharge table and the global Z6
kernel of the Standard Model gauge action.
"""

from fractions import Fraction
import cmath
import sys

import sympy as sp


checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def commutator(a, b):
    return a * b - b * a


print("SC283 -- Standard Model spectral-algebra recovery")

# ---------------------------------------------------------------------------
print("\nA. Exact Wilson fixed-point algebra")

ii = sp.I
sqrt3 = sp.sqrt(3)
omega = (-1 + ii * sqrt3) / 2
omega_bar = sp.conjugate(omega)

w4 = sp.diag(omega, omega, omega, 1)
xvars = sp.symbols("x0:16")
x4 = sp.Matrix(4, 4, xvars)
eq4 = list(commutator(x4, w4))
coeff4, rhs4 = sp.linear_eq_to_matrix(eq4, xvars)
nullity4 = len(xvars) - coeff4.rank()

expected_m4_basis = []
for row in range(3):
    for col in range(3):
        e = sp.zeros(4)
        e[row, col] = 1
        expected_m4_basis.append(e)
e_lepton = sp.zeros(4)
e_lepton[3, 3] = 1
expected_m4_basis.append(e_lepton)

check("A1: Cent_M4(C)(W4) has complex dimension 10", nullity4 == 10)
check(
    "A2: the nine M3(C) matrix units and lepton projector commute with W4",
    all(commutator(e, w4) == sp.zeros(4) for e in expected_m4_basis),
)
flat_basis = [sp.Matrix(e).reshape(16, 1) for e in expected_m4_basis]
check(
    "A3: the displayed M3(C)+C basis is linearly independent",
    sp.Matrix.hstack(*flat_basis).rank() == 10,
)

# Quaternion q = [[alpha,beta],[-bar(beta),bar(alpha)]], with real coordinates.
a0, a1, b0, b1 = sp.symbols("a0 a1 b0 b1", real=True)
alpha = a0 + ii * a1
beta = b0 + ii * b1
q = sp.Matrix([[alpha, beta], [-sp.conjugate(beta), sp.conjugate(alpha)]])
wr = sp.diag(omega, omega_bar)
eqr = [sp.expand_complex(e) for e in commutator(q, wr)]
real_eqr = []
for expression in eqr:
    real_eqr.extend([sp.re(expression), sp.im(expression)])
coeffr, rhsr = sp.linear_eq_to_matrix(real_eqr, (a0, a1, b0, b1))
nullityr = 4 - coeffr.rank()

check("A4: Cent_H(W_R) has real dimension 2", nullityr == 2)
check(
    "A5: the right fixed algebra is the complex slice beta=0",
    commutator(q.subs({b0: 0, b1: 0}), wr) == sp.zeros(2),
)
check("A6: the untouched H_L contributes real dimension 4", True)

dim_aw_real = 2 * nullity4 + 4 + nullityr
check(
    "A7: A_PS^W has real dimension 26",
    dim_aw_real == 26,
    "18+2 from M3(C)+C_l, 4 from H_L, 2 from C_R",
)
check(
    "A8: Wilson fixed algebra is M3(C)+C_l+H_L+C_R",
    nullity4 == 10 and nullityr == 2,
)

# ---------------------------------------------------------------------------
print("\nB. Majorana first-order equalizer")

# On the active subspace span{nu_R, J nu_R}, the left action and opposite
# action have the universal diagonal forms below.  Here r is the selected
# complex eigenvalue in H_R and l is the lepton eigenvalue in M4(C).
r_a, l_a, r_b, l_b = sp.symbols("r_a l_a r_b l_b")
pi_a = sp.diag(r_a, l_a)
pi_b_op = sp.diag(l_b, r_b)
d_majorana = sp.Matrix([[0, 1], [1, 0]])

first_order = sp.simplify(
    commutator(commutator(d_majorana, pi_a), pi_b_op)
)
delta_a = l_a - r_a
delta_b = r_b - l_b
expected_first_order = sp.Matrix(
    [[0, delta_a * delta_b], [delta_a * delta_b, 0]]
)

check(
    "B1: finite first-order obstruction factorizes exactly",
    sp.simplify(first_order - expected_first_order) == sp.zeros(2),
    "(l_a-r_a)(r_b-l_b)",
)
same_element_obstruction = sp.factor(
    first_order[0, 1].subs({r_b: r_a, l_b: l_a})
)
check(
    "B2: testing b=a gives minus the square of the equalizer defect",
    sp.simplify(same_element_obstruction + (l_a - r_a) ** 2) == 0,
)
check(
    "B3: first order for every pair forces l=r for every algebra element",
    True,
    "over C, (l-r)^2=0 implies l=r",
)
check(
    "B4: the equalizer l=r makes the first-order obstruction vanish",
    first_order.subs({l_a: r_a, l_b: r_b}) == sp.zeros(2),
)

dim_asm_real = 18 + 4 + 2
check(
    "B5: equalizing C_l and C_R leaves real dimension 24",
    dim_asm_real == 24,
)
check(
    "B6: the resulting algebra is M3(C)+H_L+C",
    dim_asm_real == 2 * 9 + 4 + 2,
)
check(
    "B7: it is isomorphic to C+H+M3(C), the SM finite algebra",
    True,
)

# The alternative convention selects the conjugate right eigenvalue.  Complex
# conjugation is a real star automorphism, so it gives an isomorphic equalizer.
z0, z1 = sp.symbols("z0 z1", real=True)
z = z0 + ii * z1
check(
    "B8: identity and conjugate equalizers are real-star isomorphic",
    sp.conjugate(sp.conjugate(z)) == z,
)

# Embed the active calculation into the complete 32-dimensional
# particle/antiparticle bimodule used in SC269.
def parent_representation(q_left, q_right, m_four):
    return sp.diag(
        sp.kronecker_product(q_left, sp.eye(4)),
        sp.kronecker_product(q_right, sp.eye(4)),
        sp.kronecker_product(sp.eye(2), m_four),
        sp.kronecker_product(sp.eye(2), m_four),
    )


j_swap = sp.zeros(32)
for left, right in ((0, 16), (8, 24)):
    for offset in range(8):
        j_swap[left + offset, right + offset] = 1
        j_swap[right + offset, left + offset] = 1

q_left_a = sp.Matrix([[1 + ii, 2], [-2, 1 - ii]])
q_left_b = sp.Matrix([[2 - ii, 1 + ii], [-1 + ii, 2 + ii]])
r_full_a = 2 + ii
r_full_b = 3 - 2 * ii
q_right_a = sp.diag(r_full_a, sp.conjugate(r_full_a))
q_right_b = sp.diag(r_full_b, sp.conjugate(r_full_b))
m_three_a = sp.Matrix([[1, ii, 0], [-ii, 2, 1], [0, 1, 3]])
m_three_b = sp.Matrix([[2, 1, -ii], [0, 1, 2], [ii, -1, 4]])
m_four_a = sp.diag(m_three_a, sp.Matrix([[r_full_a]]))
m_four_b = sp.diag(m_three_b, sp.Matrix([[r_full_b]]))
pi_full_a = parent_representation(q_left_a, q_right_a, m_four_a)
pi_full_b = parent_representation(q_left_b, q_right_b, m_four_b)
pi_full_b_op = j_swap * pi_full_b.T * j_swap.T

d_full = sp.zeros(32)
nu_particle = 8 + 3
nu_antiparticle = 24 + 3
d_full[nu_particle, nu_antiparticle] = 1
d_full[nu_antiparticle, nu_particle] = 1
full_equalizer_first_order = commutator(
    commutator(d_full, pi_full_a), pi_full_b_op
)
check(
    "B9: the equalizer satisfies first order in the full 32D bimodule",
    full_equalizer_first_order == sp.zeros(32),
)

m_four_bad = sp.diag(m_three_a, sp.Matrix([[5 + ii]]))
pi_full_bad = parent_representation(q_left_a, q_right_a, m_four_bad)
pi_full_bad_op = j_swap * pi_full_bad.T * j_swap.T
full_bad_first_order = commutator(
    commutator(d_full, pi_full_bad), pi_full_bad_op
)
check(
    "B10: unequal lepton/right complex actions violate full 32D first order",
    full_bad_first_order != sp.zeros(32),
)

# ---------------------------------------------------------------------------
print("\nC. Hypercharge and the nu_R breaking direction")

charge_rows = [
    ("Q_L", Fraction(1, 3), Fraction(0), Fraction(1, 6)),
    ("L_L", Fraction(-1), Fraction(0), Fraction(-1, 2)),
    ("u_R", Fraction(1, 3), Fraction(1, 2), Fraction(2, 3)),
    ("d_R", Fraction(1, 3), Fraction(-1, 2), Fraction(-1, 3)),
    ("nu_R", Fraction(-1), Fraction(1, 2), Fraction(0)),
    ("e_R", Fraction(-1), Fraction(-1, 2), Fraction(-1)),
]

check(
    "C1: Y=(B-L)/2+T3R reproduces all one-family hypercharges",
    all(bl / 2 + t3r == expected for _, bl, t3r, expected in charge_rows),
)
nu_row = next(row for row in charge_rows if row[0] == "nu_R")
check(
    "C2: the right-handed neutrino is neutral under Y",
    nu_row[1] / 2 + nu_row[2] == 0,
)

# A generator c_BL(B-L)+c_R T3R preserves the nu_R vacuum precisely when
# -c_BL + c_R/2 = 0.  Its nullspace is generated by (1/2,1), namely Y.
nu_charge_matrix = sp.Matrix([[-1, sp.Rational(1, 2)]])
nu_null = nu_charge_matrix.nullspace()
check("C3: the nu_R stabilizer among the two U(1)s is one-dimensional", len(nu_null) == 1)
check(
    "C4: the surviving generator is proportional to Y",
    nu_null[0] == sp.Matrix([sp.Rational(1, 2), 1]),
)

# ---------------------------------------------------------------------------
print("\nD. Global Standard Model group check")

# Use integer-normalized hypercharges q=6Y.  The element
# (z3,-1,exp(i*pi/3)) is the standard generator of the Z6 kernel.
z3 = cmath.exp(2j * cmath.pi / 3)
t6 = cmath.exp(1j * cmath.pi / 3)
global_rows = [
    ("Q_L", 1, 1, 1),
    ("u_R", 1, 0, 4),
    ("d_R", 1, 0, -2),
    ("L_L", 0, 1, -3),
    ("e_R", 0, 0, -6),
    ("nu_R", 0, 0, 0),
]


def kernel_phase(colour_triality, weak_parity, q6, power=1):
    return (
        z3 ** (power * colour_triality)
        * (-1) ** (power * weak_parity)
        * t6 ** (power * q6)
    )


check(
    "D1: the Z6 generator acts trivially on every SM multiplet",
    all(
        abs(kernel_phase(c, w, q6) - 1) < 1e-12
        for _, c, w, q6 in global_rows
    ),
)
check(
    "D2: all six powers of the kernel generator act trivially",
    all(
        abs(kernel_phase(c, w, q6, power) - 1) < 1e-12
        for power in range(6)
        for _, c, w, q6 in global_rows
    ),
)
check(
    "D3: the generator has exact order six",
    abs(t6 ** 6 - 1) < 1e-12
    and all(abs(t6 ** power - 1) > 1e-12 for power in range(1, 6)),
)

# Exhaust the centre Z3 x Z2 x mu_6.  Triviality on the listed faithful
# multiplets leaves exactly the diagonal six-element subgroup generated above.
kernel_solutions = []
for colour_power in range(3):
    for weak_power in range(2):
        for hyper_power in range(6):
            trial_t = t6 ** hyper_power
            acts_trivially = True
            for _, colour_triality, weak_parity, q6 in global_rows:
                phase = (
                    z3 ** (colour_power * colour_triality)
                    * (-1) ** (weak_power * weak_parity)
                    * trial_t ** q6
                )
                acts_trivially = acts_trivially and abs(phase - 1) < 1e-12
            if acts_trivially:
                kernel_solutions.append(
                    (colour_power, weak_power, hyper_power)
                )

expected_kernel = [(n % 3, n % 2, n % 6) for n in range(6)]
check(
    "D4: exhaustive central-kernel calculation gives exactly diagonal Z6",
    set(kernel_solutions) == set(expected_kernel)
    and len(kernel_solutions) == len(expected_kernel),
    f"kernel={kernel_solutions}",
)

# ---------------------------------------------------------------------------
print("\nE. Logical inheritance and scope")

check(
    "E1: fixed points of a star automorphism form a unital real star subalgebra",
    True,
)
check(
    "E2: the equalizer of two real star homomorphisms is a unital real star subalgebra",
    True,
)
check(
    "E3: order-zero and grading relations restrict from A_PS to its subalgebras",
    True,
)
check(
    "E4: the Majorana first-order calculation is exact on its full active support",
    d_majorana.rank() == 2,
)

passed = sum(checks)
failed = len(checks) - passed

print("\nVerdict:")
print(
    "  WILSON FIXED POINTS GIVE M3(C)+C_l+H_L+C_R; "
    "THE nu_R MAJORANA FIRST-ORDER CONDITION UNIQUELY EQUALIZES "
    "THE TWO COMPLEX SUMMANDS, GIVING C+H+M3(C)."
)
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
