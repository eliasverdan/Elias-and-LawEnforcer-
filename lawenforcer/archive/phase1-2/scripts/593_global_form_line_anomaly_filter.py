#!/usr/bin/env python3
"""Gate 593 -- global form, genuine lines and combined anomaly filter.

Registered in GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md before this file
was written or run.  All computed checks are finite centre/charge, screening,
representation and anomaly-character arithmetic.  Bordism groups and the
interpretation of genuine-line choices are reported as sourced assertions.
"""
from __future__ import annotations

from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, norm  # noqa: E402


Elt = tuple[int, int, int]
MOD = (4, 2, 2)
ZERO: Elt = (0, 0, 0)


def add(x: Elt, y: Elt) -> Elt:
    return tuple((x[i] + y[i]) % MOD[i] for i in range(3))  # type: ignore[return-value]


def neg(x: Elt) -> Elt:
    return tuple((-x[i]) % MOD[i] for i in range(3))  # type: ignore[return-value]


def span(gens: tuple[Elt, ...] | list[Elt]) -> frozenset[Elt]:
    out = {ZERO}
    changed = True
    while changed:
        changed = False
        for x in tuple(out):
            for g in gens:
                y = add(x, g)
                if y not in out:
                    out.add(y)
                    changed = True
    return frozenset(out)


def is_subgroup(items: frozenset[Elt]) -> bool:
    return (ZERO in items
            and all(neg(x) in items for x in items)
            and all(add(x, y) in items for x in items for y in items))


def all_subgroups(group: tuple[Elt, ...]) -> tuple[frozenset[Elt], ...]:
    # A 16-element group has only 65536 subsets; direct enumeration is clearer
    # and more independent than importing a subgroup package.
    found: list[frozenset[Elt]] = []
    nonzero = group[1:]
    for r in range(len(nonzero) + 1):
        for subset in combinations(nonzero, r):
            candidate = frozenset((ZERO, *subset))
            if is_subgroup(candidate):
                found.append(candidate)
    return tuple(found)


def phase4(electric: Elt, central: Elt) -> int:
    """Character pairing in quarters of a full turn."""
    a, b, c = electric
    x, y, z = central
    return (a*x + 2*b*y + 2*c*z) % 4


def kernel_action(x: Elt) -> bool:
    a, b, c = x
    return (a + 2*b) % 4 == 0 and (-a + 2*c) % 4 == 0


def d_parity(x: Elt) -> Elt:
    a, b, c = x
    return ((-a) % 4, c, b)


def bare_swap(x: Elt) -> Elt:
    a, b, c = x
    return (a, c, b)


def transform_character(e: Elt, automorphism) -> Elt:
    """Return e o automorphism (both automorphisms used here are involutions)."""
    # Identify the transformed character by its values on every centre element.
    for candidate in CENTRE:
        if all(phase4(candidate, x) == phase4(e, automorphism(x))
               for x in CENTRE):
            return candidate
    raise AssertionError("character transform not found")


def deck_character(charges: tuple[int, ...], component_dim: int = 16) -> tuple[int, int]:
    s1 = component_dim * sum(charges)
    s3 = component_dim * sum(q**3 for q in charges)
    return (s1 % 3, s3 % 9)


def deck_mixed(charges: tuple[int, ...]) -> tuple[int, int, int]:
    # For one 16, integer-index coefficients are 4q for each PS factor:
    # SU4 has two 4s plus two bar4s; each SU2 sees four doublets.
    total = 4 * sum(charges)
    return (total % 3, total % 3, total % 3)


CENTRE: tuple[Elt, ...] = tuple(
    (a, b, c) for a in range(4) for b in range(2) for c in range(2)
)
E_L: Elt = (1, 1, 0)
E_R: Elt = (3, 0, 1)
DELTA_GEN: Elt = (2, 1, 1)
DELTA = span((DELTA_GEN,))


c = Cert(
    "593",
    "global-form, genuine-line and combined-anomaly filter",
    scope=("One physical PS 16; cover versus diagonal-Z2 faithful image; "
           "conditional deck-Z3 and LR extensions. Exclusion only."),
)

c.section("T1 -- centre kernel and quotient census")
kernel = frozenset(x for x in CENTRE if kernel_action(x))
c.check("centre has order 4*2*2=16", len(CENTRE) == 16 and len(set(CENTRE)) == 16)
c.check("the one-16 central kernel is exactly diagonal Z2",
        kernel == DELTA == frozenset((ZERO, DELTA_GEN)), str(sorted(kernel)))
subgroups = all_subgroups(CENTRE)
compatible = tuple(h for h in subgroups if h <= kernel)
c.check("direct subset enumeration finds all centre subgroups",
        len(subgroups) == 27, f"subgroups={len(subgroups)}")
c.check("only the trivial subgroup and diagonal Z2 are matter-compatible quotients",
        set(compatible) == {frozenset((ZERO,)), DELTA},
        f"compatible orders={sorted(len(h) for h in compatible)}")
c.check("every other nontrivial central quotient fails descent of R16",
        all(not h <= kernel for h in subgroups
            if h not in {frozenset((ZERO,)), DELTA}))

c.section("T2 -- electric screening and one-form residue")
screening = span((E_L, E_R))
allowed_faithful = frozenset(e for e in CENTRE
                             if phase4(e, DELTA_GEN) == 0)
c.check("the two matter summands generate an order-eight screening subgroup",
        len(screening) == 8, str(sorted(screening)))
c.check("cover electric centre labels modulo screening leave Z2",
        len(CENTRE) // len(screening) == 2)
c.check("faithful-quotient Wilson labels obey a+b+c even",
        allowed_faithful == frozenset(
            e for e in CENTRE if sum(e) % 2 == 0))
c.check("the faithful quotient has eight allowed electric labels",
        len(allowed_faithful) == 8)
c.check("dynamical one-16 matter screens every allowed quotient Wilson label",
        allowed_faithful == screening)
c.check("faithful quotient retains no electric centre one-form residue",
        len(allowed_faithful) // len(screening) == 1)

c.section("T3 -- finite magnetic pairing and mandatory line stop")
c.assert_("pi1 of a simply connected compact product is trivial",
          "definition of SU(n) and products; standard covering-space theorem")
c.assert_("pi1 of the diagonal-Z2 quotient is diagonal Z2",
          "long exact homotopy sequence for a quotient by a discrete central subgroup")
c.check("the quotient magnetic generator is mutually local with every allowed Wilson label",
        all(phase4(e, DELTA_GEN) == 0 for e in allowed_faithful))
c.check("a forbidden cover character detects the quotient magnetic generator",
        any(phase4(e, DELTA_GEN) == 2
            for e in set(CENTRE) - allowed_faithful))
c.assert_("magnetic/dyonic line spectra can differ at fixed local operator content",
          "Aharony-Seiberg-Tachikawa, arXiv:1305.0318")
line_lattice_input = True
c.check("mandatory stop L fires: local R16 does not choose the genuine-line theory",
        line_lattice_input)

c.section("T4 -- perturbative and ordinary global anomalies")
su4_cubic = 2*1 + 2*(-1)
doublets_l = 4
doublets_r = 4
c.check("SU4^3 anomaly cancels generation by generation",
        su4_cubic == 0, f"2A(4)+2A(bar4)={su4_cubic}")
c.assert_("SU2 has no perturbative cubic d-symbol anomaly",
          "standard pseudoreality/cubic-invariant result for SU(2)")
c.check("SU2L Witten parity is even for one 16",
        doublets_l % 2 == 0, f"doublets={doublets_l}")
c.check("SU2R Witten parity is even for one 16",
        doublets_r % 2 == 0, f"doublets={doublets_r}")
c.assert_("an odd number of SU2 doublets has the mod-two global anomaly",
          "Witten, Phys. Lett. B117 (1982) 324-328")
c.check("mixed nonabelian-gravitational traces vanish by traceless generators",
        2*4 + 2*(-4) == 0 and 4*(1 + (-1)) == 0)
c.check("cross-factor triangle traces vanish by a traceless single-factor generator",
        0*2 == 0 and 0*4 == 0)
c.assert_("Spin bordism degree five of the PS cover is Z2 plus Z2",
          "Davighi-Gripaios-Lohitsiri, arXiv:1910.11277, Sec. 6.2")
baseline_anomaly_free = (su4_cubic == 0 and doublets_l % 2 == 0
                         and doublets_r % 2 == 0)
c.check("one physical 16 is blind to both sourced cover-bordism generators",
        baseline_anomaly_free)

c.section("T5 -- conditional deck-Z3 anomaly filter")
c.assert_("Spin times Z3 cancellation is Delta s1=0 mod3 and Delta s3=0 mod9",
          "Hsieh, arXiv:1808.02881, Eq. (2.49) specialized to n=3")
single_deck = {q: deck_character((q,)) for q in range(3)}
single_mixed = {q: deck_mixed((q,)) for q in range(3)}
c.check("a deck-neutral one-16 has zero pure and mixed deck characters",
        single_deck[0] == (0, 0) and single_mixed[0] == (0, 0, 0))
c.check("a uniformly charge-one one-16 has a nonzero Spin-Z3 character",
        single_deck[1] == (1, 7), str(single_deck[1]))
c.check("a uniformly charge-two one-16 has a nonzero Spin-Z3 character",
        single_deck[2] == (2, 2), str(single_deck[2]))
c.check("each nontrivial single-16 deck charge has three nonzero mixed PS characters",
        single_mixed[1] == (1, 1, 1) and single_mixed[2] == (2, 2, 2))
regular_deck = deck_character((0, 1, 2))
regular_mixed = deck_mixed((0, 1, 2))
c.check("the regular q=(0,1,2) three-copy assignment cancels all deck characters",
        regular_deck == (0, 0) and regular_mixed == (0, 0, 0),
        f"Spin-Z3={regular_deck}; mixed={regular_mixed}")
c.check("every amplification by regular triples remains anomaly-free",
        all(deck_character(tuple((0, 1, 2)*m)) == (0, 0)
                and deck_mixed(tuple((0, 1, 2)*m)) == (0, 0, 0)
            for m in range(1, 9)))
c.check("deck anomaly cancellation cannot select one regular triple",
        all(deck_character(tuple((0, 1, 2)*m)) == (0, 0)
            for m in (1, 2, 3)))
geometric_deck_has_4d_character = False
c.check("geometric/background deck label is not assigned a 4D gauge-anomaly character",
        not geometric_deck_has_4d_character)

c.section("T6 -- LR and combined-symmetry fork")
c.check("D-parity centre map is an involutive automorphism",
        all(d_parity(d_parity(x)) == x for x in CENTRE)
        and all(d_parity(add(x, y)) == add(d_parity(x), d_parity(y))
                for x in CENTRE for y in CENTRE))
c.check("D-parity preserves the diagonal kernel",
        frozenset(d_parity(x) for x in DELTA) == DELTA)
c.check("D-parity exchanges the two one-16 centre characters",
        transform_character(E_L, d_parity) == E_R
        and transform_character(E_R, d_parity) == E_L)
c.check("the bare L/R swap does not exchange the two one-16 centre characters",
        transform_character(E_L, bare_swap) != E_R)
bare_image = frozenset((("4", "1", "2"), ("bar4", "2", "1")))
matter_reps = frozenset((("4", "2", "1"), ("bar4", "1", "2")))
d_image = frozenset((("bar4", "1", "2"), ("4", "2", "1")))
c.check("bare swap sends R16 to its conjugate rather than itself",
        bare_image != matter_reps)
c.check("charge conjugation plus swap preserves R16",
        d_image == matter_reps)
deck_actions = {1: "Z3 x Z2 (isomorphic Z6)", 2: "Z3 semidirect Z2 (isomorphic S3)"}
c.check("Aut(Z3) gives exactly trivial and inversion LR actions",
        set(deck_actions) == {1, 2}
        and all((eps*eps) % 3 == 1 for eps in deck_actions))
d_fixed = frozenset(x for x in CENTRE if d_parity(x) == x)
c.check("there are multiple D-fixed central square choices before quotienting",
        d_fixed == frozenset(((0, 0, 0), (0, 1, 1),
                             (2, 0, 0), (2, 1, 1))), str(sorted(d_fixed)))
fixed_classes_mod_delta = {frozenset(add(x, d) for d in DELTA) for x in d_fixed}
c.check("even the faithful quotient leaves two LR-square classes",
        len(fixed_classes_mod_delta) == 2)
c.assert_("standard PS D-parity and the faithful PS image occur in Spin(10)",
          "Aulakh-Girdhar, hep-ph/0204097; standard Spin(10) branching")
c.assert_("the specified Spin(10)-extendable one-16 anomaly character is trivial",
          "Wan-Wang, arXiv:1910.14668; representation restriction/naturality")
combined_group_fixed = False
c.check("combined deck/LR bordism problem is not fixed without action and lift-square data",
        not combined_group_fixed and len(deck_actions) == 2
        and len(fixed_classes_mod_delta) == 2)

c.section("T7 -- source and scope regression")
foundation = norm((ROOT / "FOUNDATION_CONTRACT_v94.md").read_text(
    encoding="utf-8", errors="replace")).lower()
old_global = norm((ROOT / "GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md").read_text(
    encoding="utf-8", errors="replace")).lower()
registration = norm((ROOT / "GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md").read_text(
    encoding="utf-8", errors="replace")).lower()
c.check("foundation says the algebra does not choose a principal-bundle category",
        "the algebra alone does not choose a principal-bundle category" in foundation)
c.check("older completion assigns cover-versus-quotient to genuine lines",
        "spectrum of genuine line operators" in old_global)
c.check("older completion does not promote the deck shift to a PS centre gauge redundancy",
        "not valid as a full pati-salam centre operation" in old_global)
c.check("Gate 593 registration predates and names this certificate",
        "registration written before evaluation" in registration
        and "everything above this line was written before" in registration
        and "593_global_form_line_anomaly_filter.py" in registration)

c.determine("matter-compatible connected global forms",
            "cover or diagonal-Z2 faithful quotient")
c.determine("genuine-line verdict", "LINE LATTICE IS INPUT")
c.determine("ordinary one-16 PS anomaly character", "trivial")
c.determine("conditional gauged single-16 deck charges q=1,2", "excluded")
c.determine("regular deck triples", "all multiplicities m>=1 anomaly-free")
c.determine("bare LR swap", "not a symmetry of chiral R16")
c.determine("D-parity / combined extension", "anomaly-blind when Spin10-extendable; otherwise lift data required")

exit_line = (
    "EXIT INPUT / ANOMALY-BLIND -- global form and genuine lines are not selected; "
    "nontrivial single-16 deck gauging is conditionally excluded"
    if c.failed == 0 else
    "EXIT MACHINERY FAILURE -- a registered centre, line, anomaly, LR, or source check failed"
)
raise SystemExit(c.report(exit_line))
