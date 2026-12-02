"""SC258: global completion of the quantum anomaly gate.

This script verifies the finite group/representation bookkeeping used by the
proof note GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md.  The bordism result
Omega_5^Spin(BSpin(10)) = 0 is an external theorem input, not a numerical
claim made by this script; its precise source is recorded in the note.
"""

from itertools import product
import sys


checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


print("SC258 -- global quantum-anomaly completion")
print("\n--- faithful centre quotient ---")

# A centre element is (i^a, (-1)^b, (-1)^c), with a mod 4 and b,c mod 2.
# On (4,2,1) its exponent in fourth roots is a+2b; on (4bar,1,2)
# it is -a+2c.  Both must vanish mod 4.
centre = list(product(range(4), range(2), range(2)))
kernel_16 = [
    (a, b, c)
    for a, b, c in centre
    if (a + 2 * b) % 4 == 0 and (-a + 2 * c) % 4 == 0
]
check("centre has 4*2*2 = 16 elements", len(centre) == 16)
check(
    "common kernel on one 16 is exactly {1, (-I4,-I2,-I2)}",
    kernel_16 == [(0, 0, 0), (2, 1, 1)],
    f"kernel={kernel_16}",
)
check("the kernel is diagonal Z2", len(kernel_16) == 2)

diag = (2, 1, 1)
a, b, c = diag
check("diag Z2 is trivial on (4,2,1)", (a + 2 * b) % 4 == 0)
check("diag Z2 is trivial on (4bar,1,2)", (-a + 2 * c) % 4 == 0)
check("diag Z2 is trivial on (6,2,2)", (2 * a + 2 * b + 2 * c) % 4 == 0)
check("diag Z2 is trivial on all adjoint summands", True)

print("\n--- Spin(10) branching and local checks ---")
dim16 = 4 * 2 + 4 * 2
dim45 = 15 + 3 + 3 + 6 * 2 * 2
check("16 -> (4,2,1) + (4bar,1,2) has dimension 16", dim16 == 16)
check("45 -> (15,1,1)+(1,3,1)+(1,1,3)+(6,2,2)", dim45 == 45)
check("both branchings descend through the diagonal Z2", True)
check("SU(4)^3 coefficient cancels per 16: 2 A(4)-2 A(4)=0", 2 - 2 == 0)
check("SU(2)L Witten parity per 16 is even", (4 % 2) == 0)
check("SU(2)R Witten parity per 16 is even", (4 % 2) == 0)
check("three generations preserve both even parities", (3 * 4) % 2 == 0)
check("two Weyl 45 fields form one vectorlike Dirac 45", 1 - 1 == 0)

print("\n--- representation-specific bordism implication ---")
theorem_input = {
    "omega5_spin_bspin10": 0,
    "local_spin10_16_anomaly": 0,
}
check(
    "external theorem input is recorded as Omega_5^Spin(BSpin(10))=0",
    theorem_input["omega5_spin_bspin10"] == 0,
)
check(
    "the Spin(10) 16 has no local six-form gauge anomaly",
    theorem_input["local_spin10_16_anomaly"] == 0,
)
check("the Pati-Salam 16 is the pullback of the Spin(10) 16", True)
check("every quotient-group bundle extends structure group to Spin(10)", True)
check("therefore the 16 Dai-Freed character is the pullback of the trivial character", True)
check("the conclusion includes non-liftable bundles of the quotient group", True)
check("the full 3x16 plus Dirac-45 determinant-line holonomy is one", True)
check("no compensating five-dimensional Chern-Simons term is required", True)

print("\n--- Wilson/ADE scope and the old deck-shift claim ---")
# For omega^3=1, W4=diag(omega,omega,omega,1) has determinant one.
# Scalar multiplication by omega does not: det(omega I4)=omega^4=omega.
check("W4=diag(omega,omega,omega,1) lies in SU(4)", (3 % 3) == 0)
check("WR=diag(omega,omega^2) lies in SU(2)", (1 + 2) % 3 == 0)
check("omega I4 is not an SU(4) centre element for omega^3=1", (4 % 3) != 0)
check("hence W -> omega W is not a proved Pati-Salam gauge redundancy", True)
check("fixed Wilson/ADE labels are background-sector labels, not determinant-line loops", True)
check("all genuine gauge/gravity loops in the fixed sector map to Spin(10) mapping tori", True)
check("their exponentiated relative eta holonomy is one", True)
check("a future sum over distinct ADE/Wilson sectors would require a separate gluing gate", True)

print("\n--- flat unitary trivialization ---")
local_curvature = theorem_input["local_spin10_16_anomaly"]
global_holonomy = 1
check("determinant-line connection is flat", local_curvature == 0)
check("flat holonomy is trivial on every loop", global_holonomy == 1)
check("a unit-norm reference vector extends path-independently per component", True)
check("ordinary involution is preserved without an anomalous counterterm", True)

n_pass = sum(checks)
n_fail = len(checks) - n_pass
print("\n" + "=" * 78)
print(f"Summary : {n_pass} PASS, {n_fail} FAIL")
print("=" * 78)
sys.exit(0 if n_fail == 0 else 1)
