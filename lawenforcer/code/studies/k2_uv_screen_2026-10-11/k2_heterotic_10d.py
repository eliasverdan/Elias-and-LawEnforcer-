"""C2 of the global-form screen (NOTE.md in this folder; 11 Oct 2026): in which ten-dimensional heterotic strings is
spacetime fermion number (-1)^F a central element of the gauge group, on every state at every mass level?

Method (exact, integers only).
  - Each torus partition function is a sum of terms  sign * X8 * (internal classes),  with X8 in {O8, V8, S8, C8}
    the light-cone SO(8) class of the spacetime (right-moving) side and one level-one class per gauge factor on the
    internal (left-moving) side. Every state of the theory, massless or massive, lies in exactly one term.
  - (-1)^F is +1 on O8, V8 (bosons) and -1 on S8, C8 (fermions). The sign of each term must equal (-1)^F (spin-
    statistics check).
  - A central element z of the simply connected gauge group acts on a level-one class by a character. For Spin(2n),
    n even, the centre is Z2 x Z2 = {1, eps, om, eps*om} with characters
        O: (+,+,+,+)   V: (+,+,-,-)   S: (+,-,+,-)   C: (+,-,-,+)      [order: 1, eps, om, eps*om]
    (eps = -1 in Spin(2n); om = the chirality element, +1 on S). E8 has trivial centre and one class.
  - SOLUTIONS = central z with character(z, internal classes) == (-1)^F on every term.
    KERNEL    = central z acting trivially on every term (the gauge group is the cover modulo KERNEL).
    If SOLUTIONS is non-empty it is a coset of KERNEL, and (-1)^F is the gauge element z: the full symmetry group is
    (Spin(1,9) x G~)/<(-1, z)> modulo KERNEL.
  - 4D restriction (for the SO(16) factors): Spin(10) x Spin(6) -> Spin(16) has kernel (-1,-1), so eps = -1 in Spin(16)
    restricts to (-1_{Spin(10)}, 1), and -1 in Spin(10) restricts on Pati-Salam to c = exp(3 pi i (B-L)) (restatement
    prop:spinps). The script reports, for each solution, the character it puts on each gauge factor, so the visible
    factor can be read off.

Partition functions (characters; the overall (sqrt(tau2) eta etabar)^-8 prefactor dropped):
  SUSY E8 x E8         (V8 - S8) E8 E8                                   [standard]
  SUSY Spin(32)/Z2     (V8 - S8)(O32 + S32)                              [standard]
  SO(16) x SO(16)      V8(O O + S S) - S8(O S + S O) + O8(V C + C V) - C8(V V + C C)
                       [arXiv:2509.24703 eq. (98); Blaszczyk et al. 1407.6362]
  SO(16) x E8 (tach.)  (O8 V16 + V8 O16 - S8 S16 - C8 C16) E8          [arXiv:2509.24703 eq. (60)]
  SO(32) (tach.)       O8 V32 + V8 O32 - S8 S32 - C8 C32                 [written from memory, then confirmed via a
                                                                          search summary of arXiv:2010.10521 /
                                                                          2301.13702 (32 tachyons, no massless
                                                                          fermions)]
"""
import itertools
import sys

sys.stdout.reconfigure(newline="\n")

FERMION_PARITY = {"O8": +1, "V8": +1, "S8": -1, "C8": -1}

# characters of the centre of Spin(2n), n even, on the four level-one classes
SPIN_CENTRE = ["1", "eps", "om", "eps*om"]
SPIN_CHAR = {
    "O": {"1": +1, "eps": +1, "om": +1, "eps*om": +1},
    "V": {"1": +1, "eps": +1, "om": -1, "eps*om": -1},
    "S": {"1": +1, "eps": -1, "om": +1, "eps*om": -1},
    "C": {"1": +1, "eps": -1, "om": -1, "eps*om": +1},
}
E8_CENTRE = ["1"]
E8_CHAR = {"E8": {"1": +1}}


def factor(kind):
    """Return (centre elements, character table) for a gauge factor."""
    if kind == "E8":
        return E8_CENTRE, E8_CHAR
    return SPIN_CENTRE, SPIN_CHAR


def check_centre_group_law():
    """Characters must be homomorphisms Z2 x Z2 -> {+-1}: char(eps)*char(om) == char(eps*om)."""
    ok = True
    for cls, ch in SPIN_CHAR.items():
        if ch["eps"] * ch["om"] != ch["eps*om"] or ch["1"] != 1:
            ok = False
            print(f"  group-law FAIL on class {cls}")
    print(f"  centre characters are homomorphisms on all four classes: {'PASS' if ok else 'FAIL'}")
    return ok


THEORIES = {
    "SUSY E8 x E8": dict(
        factors=["E8", "E8"],
        terms=[(+1, "V8", ("E8", "E8")), (-1, "S8", ("E8", "E8"))],
    ),
    "SUSY Spin(32)/Z2": dict(
        factors=["Spin32"],
        terms=[(+1, "V8", ("O",)), (+1, "V8", ("S",)), (-1, "S8", ("O",)), (-1, "S8", ("S",))],
    ),
    "SO(16) x SO(16) (tachyon-free)": dict(
        factors=["Spin16", "Spin16"],
        terms=[(+1, "V8", ("O", "O")), (+1, "V8", ("S", "S")),
               (-1, "S8", ("O", "S")), (-1, "S8", ("S", "O")),
               (+1, "O8", ("V", "C")), (+1, "O8", ("C", "V")),
               (-1, "C8", ("V", "V")), (-1, "C8", ("C", "C"))],
    ),
    "SO(16) x E8 (tachyonic)": dict(
        factors=["Spin16", "E8"],
        terms=[(+1, "O8", ("V", "E8")), (+1, "V8", ("O", "E8")),
               (-1, "S8", ("S", "E8")), (-1, "C8", ("C", "E8"))],
    ),
    "SO(32) (tachyonic)": dict(
        factors=["Spin32"],
        terms=[(+1, "O8", ("V",)), (+1, "V8", ("O",)), (-1, "S8", ("S",)), (-1, "C8", ("C",))],
    ),
}


def analyse(name, th):
    print("=" * 110)
    print(name)
    facs = th["factors"]
    tabs = [factor("E8" if f == "E8" else "Spin") for f in facs]
    # spin-statistics sanity
    ss_ok = all(sign == FERMION_PARITY[x8] for sign, x8, _ in th["terms"])
    print(f"  spin-statistics (term sign == (-1)^F of its SO(8) class): {'PASS' if ss_ok else 'FAIL'}")
    sols, kern = [], []
    for z in itertools.product(*[t[0] for t in tabs]):
        acts = []
        for _, x8, cls in th["terms"]:
            val = 1
            for (cen, tab), zi, ci in zip(tabs, z, cls):
                val *= tab[ci][zi]
            acts.append(val)
        if all(a == FERMION_PARITY[x8] for a, (_, x8, _) in zip(acts, th["terms"])):
            sols.append(z)
        if all(a == 1 for a in acts):
            kern.append(z)
    print(f"  kernel (acts trivially on every state): {kern}")
    if sols:
        print(f"  (-1)^F IS a central gauge element; solutions (a coset of the kernel): {sols}")
    else:
        print("  (-1)^F is NOT a central gauge element: no solution")
        # name the obstruction: a boson and a fermion with the same internal classes
        bos = {cls for s, x8, cls in th["terms"] if FERMION_PARITY[x8] == 1}
        fer = {cls for s, x8, cls in th["terms"] if FERMION_PARITY[x8] == -1}
        shared = sorted(bos & fer)
        if shared:
            print(f"  obstruction: boson and fermion terms share internal classes {shared}")
    return sols, kern


def restriction_note(sols):
    """For SO(16) factors: eps restricts to (-1 in Spin(10), 1) -> c on Pati-Salam; eps*om and om do not restrict to
    a Pati-Salam central element acting as c (they act as the order-4 generator of Z(Spin(10)) on the 16)."""
    for z in sols:
        roles = []
        for i, zi in enumerate(z):
            if zi == "eps":
                roles.append(f"factor {i+1}: eps -> restricts to c on a PS inside this factor (K2 on its neutral states)")
            elif zi == "1":
                roles.append(f"factor {i+1}: 1 (neutral)")
            else:
                roles.append(f"factor {i+1}: {zi} -> a hidden factor h if PS sits in another factor")
        print("   ", z, "|", "; ".join(roles))


if __name__ == "__main__":
    print("k2_heterotic_10d.py -- global-form screen C2 (11 Oct 2026)")
    print("centre-character table check:")
    check_centre_group_law()
    results = {}
    for name, th in THEORIES.items():
        results[name] = analyse(name, th)
    print("=" * 110)
    print("SO(16) x SO(16): restriction of each solution to a Pati-Salam subgroup of one factor")
    restriction_note(results["SO(16) x SO(16) (tachyon-free)"][0])
    print("Cross-check against Basile-Debray-Delgado-Montero (gauge group = Spin(16)^2 / diagonal Z2):")
    kern = results["SO(16) x SO(16) (tachyon-free)"][1]
    diag = [z for z in kern if z[0] == z[1] and z[0] != "1"]
    print(f"  non-trivial kernel elements: {[z for z in kern if z != ('1', '1')]} ; diagonal: {diag} -> "
          f"{'PASS' if len(kern) == 2 and diag else 'CHECK'}")
    print("SUMMARY")
    for name, (sols, kern) in results.items():
        print(f"  {name:40s} (-1)^F central gauge element: {'YES' if sols else 'NO '}   |kernel| = {len(kern)}")
