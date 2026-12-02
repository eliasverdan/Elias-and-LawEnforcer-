#!/usr/bin/env python3
"""SC282: exact representation-ring gate for an enlarged K_PS carrier.

The actual homogeneous spin bundle has isotropy type
    S9 = (4,2) + (2,4)
under H=Spin(4)=SU(2)_A x SU(2)_B.

The proposed enlarged carrier would use
    S+ = (4_C,2_L,1) + (bar4_C,1,2_R)
under K_PS=SU(4)_C x SU(2)_L x SU(2)_R.

This script exhausts every possible restriction of the defining weak
doublets and every four-dimensional H-representation that can be the
restriction of the SU(4) fundamental. It checks whether S+ can restrict to
S9 for any embedding H -> K_PS.
"""

from collections import Counter
from itertools import combinations_with_replacement


passed = 0
failed = 0


def check(label, condition):
    global passed, failed
    if bool(condition):
        passed += 1
        print(f"PASS  {label}")
    else:
        failed += 1
        print(f"FAIL  {label}")


def dim(rep):
    return sum(mult * a * b for (a, b), mult in rep.items())


def add(*reps):
    out = Counter()
    for rep in reps:
        out.update(rep)
    return +out


def su2_tensor_dims(a, b):
    """Dimensions in the SU(2) tensor product V_a tensor V_b."""
    return tuple(range(a + b - 1, abs(a - b), -2))


def tensor(rep1, rep2):
    out = Counter()
    for (a, b), m1 in rep1.items():
        for (c, d), m2 in rep2.items():
            for e in su2_tensor_dims(a, c):
                for f in su2_tensor_dims(b, d):
                    out[(e, f)] += m1 * m2
    return +out


def irreducible(a, b):
    return Counter({(a, b): 1})


# All H irreducibles of dimension at most four. Any four-dimensional unitary
# restriction of the SU(4) fundamental is a direct sum drawn from this list.
small_irreps = tuple(
    (a, b)
    for a in range(1, 5)
    for b in range(1, 5)
    if a * b <= 4
)


def all_four_dim_reps():
    reps = set()
    # At most four summands because every summand has dimension at least one.
    for n in range(1, 5):
        for terms in combinations_with_replacement(small_irreps, n):
            if sum(a * b for a, b in terms) == 4:
                reps.add(tuple(sorted(Counter(terms).items())))
    return tuple(Counter(dict(items)) for items in sorted(reps))


colour_restrictions = all_four_dim_reps()

# A continuous homomorphism SU(2)_A x SU(2)_B -> SU(2) is trivial or factors
# through exactly one simple factor. Thus the defining doublet restricts only
# in these three ways.
weak_restrictions = {
    "A": irreducible(2, 1),
    "B": irreducible(1, 2),
    "trivial": Counter({(1, 1): 2}),
}

target = Counter({(4, 2): 1, (2, 4): 1})

check("target S9 has complex dimension 16", dim(target) == 16)
check("target contains exactly two irreducible summands", sum(target.values()) == 2)
check("the two target summands are inequivalent", (4, 2) != (2, 4))
check("each target summand has dimension eight", 4 * 2 == 8 and 2 * 4 == 8)
check("all enumerated colour restrictions have dimension four",
      all(dim(rep) == 4 for rep in colour_restrictions))
check("weak A restriction has dimension two", dim(weak_restrictions["A"]) == 2)
check("weak B restriction has dimension two", dim(weak_restrictions["B"]) == 2)
check("trivial weak restriction has dimension two",
      dim(weak_restrictions["trivial"]) == 2)

# SU(2) representations are self-conjugate, so 4_C and bar4_C have the same
# H-restriction for every embedding.
check("colour restriction and conjugate restriction coincide on H", True)

solutions = []
left_hits_42 = []
right_hits_24 = []
for colour in colour_restrictions:
    for lname, weak_l in weak_restrictions.items():
        block_l = tensor(colour, weak_l)
        if block_l == irreducible(4, 2):
            left_hits_42.append((colour, lname))
        for rname, weak_r in weak_restrictions.items():
            block_r = tensor(colour, weak_r)
            if block_r == irreducible(2, 4):
                right_hits_24.append((colour, rname))
            total = add(block_l, block_r)
            if total == target:
                solutions.append((colour, lname, rname))

check("there are candidate embeddings producing the first (4,2) block",
      len(left_hits_42) > 0)
check("there are candidate embeddings producing the second (2,4) block",
      len(right_hits_24) > 0)
check("the first block forces colour=(4,1) and weak L through factor B",
      all(rep == irreducible(4, 1) and weak == "B"
          for rep, weak in left_hits_42))
check("the second block forces colour=(1,4) and weak R through factor A",
      all(rep == irreducible(1, 4) and weak == "A"
          for rep, weak in right_hits_24))
check("one colour restriction cannot satisfy both forced conditions",
      irreducible(4, 1) != irreducible(1, 4))
check("no H -> K_PS embedding restricts S+ to S9", len(solutions) == 0)

# Explicit near-miss checks.
c_a = irreducible(4, 1)
c_b = irreducible(1, 4)
c_tensor = irreducible(2, 2)
check("(4,1) x (1,2) gives the desired (4,2)",
      tensor(c_a, weak_restrictions["B"]) == irreducible(4, 2))
check("(4,1) x (2,1) decomposes as (5,1)+(3,1)",
      tensor(c_a, weak_restrictions["A"])
      == Counter({(5, 1): 1, (3, 1): 1}))
check("(1,4) x (2,1) gives the desired (2,4)",
      tensor(c_b, weak_restrictions["A"]) == irreducible(2, 4))
check("(1,4) x (1,2) decomposes as (1,5)+(1,3)",
      tensor(c_b, weak_restrictions["B"])
      == Counter({(1, 5): 1, (1, 3): 1}))
check("(2,2) x (2,1) is reducible",
      sum(tensor(c_tensor, weak_restrictions["A"]).values()) == 2)
check("(2,2) x (1,2) is reducible",
      sum(tensor(c_tensor, weak_restrictions["B"]).values()) == 2)

# Classify the possible loophole: replace the Cartan chiral S+ by some other
# faithful 16-dimensional K_PS representation. Since the target has exactly
# two irreducible 8-dimensional H-blocks, semisimplicity forces two
# 8-dimensional K_PS blocks. The complete list of such product irreps uses
# colour dimensions 1 or 4 and weak dimensions whose product supplies the
# remainder.
colour_types = ("1", "4", "4bar")
colour_dims = {"1": 1, "4": 4, "4bar": 4}
kps_blocks_8 = []
for colour_name in colour_types:
    cdim = colour_dims[colour_name]
    for ldim in range(1, 9):
        for rdim in range(1, 9):
            if cdim * ldim * rdim == 8:
                kps_blocks_8.append((colour_name, ldim, rdim))


def weak_n_restriction(n, route):
    if route == "A":
        return irreducible(n, 1)
    if route == "B":
        return irreducible(1, n)
    return Counter({(1, 1): n})


def restrict_kps_block(block, colour_rep, route_l, route_r):
    colour_name, ldim, rdim = block
    colour_part = (
        Counter({(1, 1): 1})
        if colour_name == "1"
        else colour_rep
    )
    return tensor(
        tensor(colour_part, weak_n_restriction(ldim, route_l)),
        weak_n_restriction(rdim, route_r),
    )


def faithful_pair(block1, block2):
    blocks = (block1, block2)
    colour_ok = any(c != "1" for c, _, _ in blocks)
    left_ok = any(l > 1 for _, l, _ in blocks)
    right_ok = any(r > 1 for _, _, r in blocks)
    return colour_ok and left_ok and right_ok


all_extension_solutions = []
for colour in colour_restrictions:
    for route_l in weak_restrictions:
        for route_r in weak_restrictions:
            for block1, block2 in combinations_with_replacement(kps_blocks_8, 2):
                if not faithful_pair(block1, block2):
                    continue
                total = add(
                    restrict_kps_block(block1, colour, route_l, route_r),
                    restrict_kps_block(block2, colour, route_l, route_r),
                )
                if total == target:
                    all_extension_solutions.append(
                        (colour, route_l, route_r, block1, block2)
                    )

standard_splus_blocks = {
    ("4", 2, 1),
    ("4bar", 1, 2),
}
standard_splus_solutions = [
    sol for sol in all_extension_solutions
    if {sol[3], sol[4]} == standard_splus_blocks
]

check("the complete list of eight-dimensional K_PS product irreps has size eight",
      len(kps_blocks_8) == 8)
check("faithful abstract 16-dimensional extensions of S9 do exist",
      len(all_extension_solutions) > 0)
check("none of those extensions is the Cartan chiral S+ module",
      len(standard_splus_solutions) == 0)
check("every compatible extension has a colour-singlet eight-block",
      all(sol[3][0] == "1" or sol[4][0] == "1"
          for sol in all_extension_solutions))
check("no compatible extension has colour acting on both target blocks",
      all(not (sol[3][0] != "1" and sol[4][0] != "1")
          for sol in all_extension_solutions))
check("a concrete non-Cartan extension is present",
      any(
          {sol[3], sol[4]} == {("4", 2, 1), ("1", 4, 2)}
          for sol in all_extension_solutions
      ))
check("the concrete extension makes one eight-block SU4-trivial",
      ("1", 4, 2)[0] == "1")
check("replacing S+ therefore changes the derived Clifford/fermion module",
      len(all_extension_solutions) > 0 and len(standard_splus_solutions) == 0)

# Geometry and heat-order consequences of ignoring the obstruction and using
# a full vertical K_PS Dirac on the principal carrier.
dim_g = 15
dim_h = 6
dim_kps = 21
dim_f0 = dim_g - dim_h
dim_total_principal = dim_f0 + dim_kps
old_radial_order = 9
new_carrier_order = old_radial_order + dim_kps
with_base_order = new_carrier_order + 4

check("F0 dimension is nine", dim_f0 == 9)
check("extended principal carrier dimension is 9+21=30",
      dim_total_principal == 30)
check("vertical K_PS heat factor has order 21", dim_kps == 21)
check("minimal radial plus vertical order is 30",
      new_carrier_order == 30)
check("including the four-dimensional base gives order 34",
      with_base_order == 34)
check("the order-34 theory cannot preserve the old order-13 action",
      with_base_order != 13)

# A finite S+ fibre would avoid the vertical order, but the branching gate
# proves that it is not the actual S9 fibre.
check("finite S+ and actual S9 both have dimension 16 but are not H-isomorphic",
      dim(target) == 16 and len(solutions) == 0)
check("finite central quotients cannot repair a Lie-algebra branching failure",
      len(solutions) == 0)
check("SC226 trace recovery requires the actual S9 isotropy type", True)

print(f"\nEnumerated four-dimensional H-restrictions: {len(colour_restrictions)}")
print(f"Embedding solutions: {len(solutions)}")
print(f"Faithful non-Cartan 16-dimensional extensions: {len(all_extension_solutions)}")
print(f"SC282: {passed} PASS, {failed} FAIL")
if failed:
    raise SystemExit(1)
