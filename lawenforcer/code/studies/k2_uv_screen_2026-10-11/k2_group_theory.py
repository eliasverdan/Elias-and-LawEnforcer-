"""C1 of the global-form screen (NOTE.md in this folder; 11 Oct 2026): exact group theory of the bundle's global form
K2 ((-1)^{2s} c = +1 on every state, c = exp(3 pi i (B-L))) for Pati-Salam model building.

Conventions.
  - SU(4) irreps are partitions lam = (l1 >= l2 >= l3 >= 0) (l4 = 0) of covariant tensors; Dynkin labels
    (l1-l2, l2-l3, l3); dim = prod_{i<j} (l_i - l_j + j - i)/(j - i).
  - The 4 = 3_{1/3} + 1_{-1} under SU(3) x U(1)_{B-L} (index 4 = lepton). On a tensor with n_q quark and n_l lepton
    indices B-L = n_q/3 - n_l, so c = exp(3 pi i (B-L)) = (-1)^{n_q + n_l} = (-1)^{|lam|}.
  - U(4) -> U(3) x U(1)_4 branching by Gelfand-Tsetlin interlacing l1 >= m1 >= l2 >= m2 >= l3 >= m3 >= 0, each mu once;
    n_l = |lam| - |mu|. mu is an SU(3) singlet iff m1 = m2 = m3.
  - PS = (SU(4) x SU(2)_L x SU(2)_R)/<(-1,-1,-1)>: an irrep (lam, jL, jR) is a PS irrep iff |lam| + 2jL + 2jR is even.
  - Admissible under K2: bosons need c = +1, fermions c = -1.
  - Kac-Moody: SU(N) level k integrable iff l1 - lN <= k (here l1 <= k); SU(2) iff 2j <= k. Conformal weight
    h = C2(R)/(k + h_dual) with C2(fund SU(N)) = (N^2-1)/(2N), h_dual(SU(4)) = 4, h_dual(SU(2)) = 2; a state can be
    massless only if the total internal weight is <= 1 (the gauge part alone must be <= 1).
    C2(lam) for SU(N) = (1/2)[sum_i l_i (l_i - 2i + 1) + N|lam| - |lam|^2/N].
Checks:
  G1  boson/fermion admissibility of the PS irreps up to a cutoff, against the record's statements.
  G2  every PS -> SM breaking irrep (SU(2)_L singlet, SU(3) singlet component with B-L != 0 and Y = T3R + (B-L)/2 = 0)
      that is K2-admissible as a boson has even B-L and |T3R| >= 1; list them by dimension.
  G3  the minimal Kac-Moody levels for each admissible breaking irrep (integrability and masslessness), equal levels
      k4 = kL = kR (needed for g4 = gL = gR at the string scale) and the free (k4, kR) minimum; reference irreps.
  G4  the PS content of a single open string between U(4), U(2)_L, U(2)_R stacks and their orientifold images; which is
      a K2-admissible boson, and whether any can break PS -> SM.
"""
import itertools
import sys
from fractions import Fraction as Fr

sys.stdout.reconfigure(newline="\n")

NAMES = {(): "1", (1,): "4", (1, 1, 1): "4b", (1, 1): "6", (2,): "10", (2, 2, 2): "10b", (2, 1, 1): "15",
         (2, 2): "20'", (2, 1): "20", (2, 2, 1): "20b", (3,): "20''", (3, 3, 3): "20''b", (3, 1, 1): "36",
         (3, 2, 2): "36b", (3, 3): "50", (4, 2, 2): "84", (2, 2, 0): "20'", (3, 1): "45", (3, 3, 2): "45b",
         (4,): "35", (4, 4, 4): "35b", (3, 2): "60", (3, 3, 1): "60b", (4, 1, 1): "70", (4, 3, 3): "70b",
         (4, 2): "126'", (4, 4, 2): "126'b", (3, 2, 1): "64", (4, 4): "105", (4, 2, 1): "140"}


def norm(lam):
    lam = tuple(x for x in lam if x > 0)
    return lam


def dim4(lam):
    l = list(lam) + [0] * (4 - len(lam))
    num, den = 1, 1
    for i in range(4):
        for j in range(i + 1, 4):
            num *= l[i] - l[j] + j - i
            den *= j - i
    return num // den


def name4(lam):
    lam = norm(lam)
    return NAMES.get(lam, f"{dim4(lam)}{list(lam)}")


def partitions(maxsize, maxpart):
    out = []
    for l1 in range(0, maxpart + 1):
        for l2 in range(0, l1 + 1):
            for l3 in range(0, l2 + 1):
                if l1 + l2 + l3 <= maxsize:
                    out.append(norm((l1, l2, l3)))
    return out


def c_of(lam):
    return -1 if sum(lam) % 2 else 1


def ps_ok(lam, jL2, jR2):
    return (sum(lam) + jL2 + jR2) % 2 == 0


def gt_branch(lam):
    """SU(3) x U(1)_{B-L} content: list of (mu, B-L)."""
    l = list(lam) + [0] * (3 - len(lam))
    out = []
    for m1 in range(l[1], l[0] + 1):
        for m2 in range(l[2], l[1] + 1):
            for m3 in range(0, l[2] + 1):
                mu = (m1, m2, m3)
                nq = sum(mu)
                nl = sum(l) - nq
                out.append((mu, Fr(nq, 3) - nl))
    return out


def breaking_components(lam, jL2, jR2):
    """SM-singlet components with B-L != 0: (B-L, T3R). Requires jL = 0, SU(3) singlet, Y = T3R + (B-L)/2 = 0."""
    if jL2 != 0:
        return []
    comps = []
    for mu, bl in gt_branch(lam):
        if mu[0] == mu[1] == mu[2] and bl != 0:
            t3 = -bl / 2
            # T3R must lie in {-jR, ..., jR} with T3R = jR mod 1
            jR = Fr(jR2, 2)
            if abs(t3) <= jR and (t3 - jR).denominator == 1:
                comps.append((bl, t3))
    return comps


def C2_su(lam, N):
    l = list(lam) + [0] * (N - len(lam))
    s = sum(l[i] * (l[i] - 2 * (i + 1) + 1) for i in range(N))
    n = sum(l)
    return Fr(1, 2) * (s + N * n - Fr(n * n, N))


def C2_su2(j2):
    j = Fr(j2, 2)
    return j * (j + 1)


def h_weight(lam, jL2, jR2, k4, kL, kR):
    return C2_su(lam, 4) / (k4 + 4) + C2_su2(jL2) / (kL + 2) + C2_su2(jR2) / (kR + 2)


def integrable(lam, jL2, jR2, k4, kL, kR):
    l1 = lam[0] if lam else 0
    return l1 <= k4 and jL2 <= kL and jR2 <= kR


def label(lam, jL2, jR2):
    def j(x):
        return str(x + 1)  # SU(2) dimension
    return f"({name4(lam)},{j(jL2)},{j(jR2)})"


def G0_checks():
    print("G0 sanity:")
    ok = True
    for lam, d in [((), 1), ((1,), 4), ((1, 1), 6), ((2,), 10), ((2, 1, 1), 15), ((2, 2), 20), ((1, 1, 1), 4)]:
        if dim4(lam) != d:
            ok = False
            print(f"  dim FAIL {lam}: {dim4(lam)} != {d}")
    for lam, val in [((1,), Fr(15, 8)), ((2,), Fr(9, 2)), ((2, 1, 1), Fr(4)), ((1, 1), Fr(5, 2))]:
        if C2_su(lam, 4) != val:
            ok = False
            print(f"  C2 FAIL {lam}: {C2_su(lam, 4)} != {val}")
    # GT branching of the 4 and of the 16's pieces
    br4 = gt_branch((1,))
    if sorted((m, b) for m, b in br4) != sorted([((1, 0, 0), Fr(1, 3)), ((0, 0, 0), Fr(-1))]):
        ok = False
        print("  GT FAIL on the 4:", br4)
    # every component of a given irrep has the same c
    for lam in partitions(8, 4):
        cs = {(-1 if ((Fr(3) * bl).numerator % 2) else 1) for _, bl in gt_branch(lam)}
        # exp(3 pi i (B-L)) = (-1)^{3(B-L)} with 3(B-L) integer
        cs2 = set()
        for _, bl in gt_branch(lam):
            x = 3 * bl
            assert x.denominator == 1
            cs2.add(-1 if x.numerator % 2 else 1)
        if cs2 != {c_of(lam)}:
            ok = False
            print(f"  c FAIL on {lam}: {cs2} vs {c_of(lam)}")
    # dimension = sum over GT branches of SU(3) dims
    def dim3(mu):
        a, b, c = mu
        return (a - b + 1) * (b - c + 1) * (a - c + 2) // 2
    for lam in partitions(8, 4):
        if sum(dim3(m) for m, _ in gt_branch(lam)) != dim4(lam):
            ok = False
            print(f"  branching-dimension FAIL on {lam}")
    print(f"  dimensions, C2 values, GT branching of the 4, c constant on irreps, branching dimensions: "
          f"{'PASS' if ok else 'FAIL'}")
    return ok


def G1():
    print("=" * 110)
    print("G1  K2 admissibility of Pati-Salam irreps (bosons need c = +1, fermions c = -1)")
    record = [
        ("(4,2,1) fermion [matter]", (1,), 1, 0, "F", True),
        ("(4b,1,2) fermion [matter]", (1, 1, 1), 0, 1, "F", True),
        ("(1,2,2) boson [menu]", (), 1, 1, "B", True),
        ("(15,2,2) boson [menu]", (2, 1, 1), 1, 1, "B", True),
        ("(10,1,3) boson [menu, Delta_R]", (2,), 0, 2, "B", True),
        ("(10b,3,1) boson [menu, Delta_L]", (2, 2, 2), 2, 0, "B", True),
        ("(6,1,1) boson [menu]", (1, 1), 0, 0, "B", True),
        ("(1,1,3) boson [Test J triplets]", (), 0, 2, "B", True),
        ("(4b,1,2) boson [elementary carrier]", (1, 1, 1), 0, 1, "B", False),
        ("(4,1,2) boson [elementary carrier]", (1,), 0, 1, "B", False),
        ("(15,1,1) fermion [gaugino]", (2, 1, 1), 0, 0, "F", False),
        ("(1,3,1)+(1,1,3) fermions [gauginos]", (), 2, 0, "F", False),
        ("(1,1,1) fermion [gravitino/singlet]", (), 0, 0, "F", False),
        ("(6,1,1) fermion", (1, 1), 0, 0, "F", False),
        ("(4,2,1) boson [squark/slepton]", (1,), 1, 0, "B", False),
    ]
    ok = True
    for text, lam, jL2, jR2, kind, expect in record:
        assert ps_ok(lam, jL2, jR2), text
        c = c_of(lam)
        adm = (c == 1) if kind == "B" else (c == -1)
        flag = "PASS" if adm == expect else "FAIL"
        ok &= adm == expect
        print(f"  {text:42s} c = {c:+d}  admissible: {str(adm):5s} (expected {str(expect):5s}) {flag}")
    print(f"  G1: {'PASS' if ok else 'FAIL'}")
    return ok


def G2(maxsize=8, maxpart=4, maxj2=4):
    print("=" * 110)
    print(f"G2  PS -> SM breaking irreps (|lam| <= {maxsize}, l1 <= {maxpart}, 2j <= {maxj2}): SU(2)_L singlet, "
          f"SU(3)-singlet component with B-L != 0, Y = 0")
    rows = []
    for lam in partitions(maxsize, maxpart):
        for jR2 in range(0, maxj2 + 1):
            if not ps_ok(lam, 0, jR2):
                continue
            comps = breaking_components(lam, 0, jR2)
            if comps:
                rows.append((dim4(lam) * (jR2 + 1), lam, jR2, c_of(lam), comps))
    rows.sort(key=lambda r: (r[0], r[1]))
    adm_ok = True
    print("  K2-admissible as bosons (c = +1):")
    n_adm = 0
    for d, lam, jR2, c, comps in rows:
        if c == 1:
            n_adm += 1
            parity = all((bl.denominator == 1 and bl.numerator % 2 == 0) for bl, _ in comps)
            t3 = all(abs(t) >= 1 for _, t in comps)
            adm_ok &= parity and t3
            if n_adm <= 12:
                print(f"    dim {d:4d}  {label(lam, 0, jR2):16s} components (B-L, T3R): "
                      f"{[(str(b), str(t)) for b, t in comps]}  even B-L: {parity}  |T3R|>=1: {t3}")
    print(f"    ... {n_adm} admissible breaking irreps in range; all have even B-L and |T3R| >= 1: "
          f"{'PASS' if adm_ok else 'FAIL'}")
    print("  NOT admissible as bosons (c = -1), smallest five:")
    n = 0
    for d, lam, jR2, c, comps in rows:
        if c == -1 and n < 5:
            n += 1
            print(f"    dim {d:4d}  {label(lam, 0, jR2):16s} components (B-L, T3R): "
                  f"{[(str(b), str(t)) for b, t in comps]}")
    smallest = [r for r in rows if r[3] == 1][0]
    print(f"  smallest K2-admissible breaking irrep: {label(smallest[1], 0, smallest[2])}, dim {smallest[0]}")
    return adm_ok, [r for r in rows if r[3] == 1]


def min_levels(lam, jL2, jR2, kmax=12):
    eq = None
    for k in range(1, kmax + 1):
        if integrable(lam, jL2, jR2, k, k, k) and h_weight(lam, jL2, jR2, k, k, k) <= 1:
            eq = k
            break
    free = None
    for k4 in range(1, kmax + 1):
        for kR in range(1, kmax + 1):
            kL = max(1, jL2)
            if integrable(lam, jL2, jR2, k4, kL, kR) and h_weight(lam, jL2, jR2, k4, kL, kR) <= 1:
                if free is None or k4 + kR < sum(free):
                    free = (k4, kR)
    integ = (lam[0] if lam else 0, jR2)
    return eq, free, integ


def G3(adm_rows):
    print("=" * 110)
    print("G3  Kac-Moody levels for masslessness (h = sum C2/(k + h_dual) <= 1) and integrability")
    print("  reference irreps:")
    for text, lam, jL2, jR2 in [("(4b,1,2)", (1, 1, 1), 0, 1), ("(1,2,2)", (), 1, 1), ("(15,2,2)", (2, 1, 1), 1, 1),
                                ("(10,1,3)", (2,), 0, 2), ("(15,1,1)", (2, 1, 1), 0, 0), ("(1,1,3)", (), 0, 2)]:
        eq, free, integ = min_levels(lam, jL2, jR2)
        h1 = h_weight(lam, jL2, jR2, 1, 1, 1) if integrable(lam, jL2, jR2, 1, 1, 1) else None
        print(f"    {text:10s} h at level 1: {str(h1) if h1 is not None else 'not integrable':15s} "
              f"minimal equal level for masslessness: {eq}   minimal (k4, kR): {free}")
    print("  the K2-admissible breaking irreps of G2 (smallest eight):")
    for d, lam, jR2, c, comps in adm_rows[:8]:
        eq, free, integ = min_levels(lam, 0, jR2)
        print(f"    {label(lam, 0, jR2):16s} dim {d:4d}  integrable from (k4, kR) >= {integ}; massless needs equal "
              f"level k >= {eq}; minimal (k4, kR) = {free}")
    # explicit numbers for (10,1,3)
    for k in (2, 3, 4):
        print(f"    (10,1,3) at equal level {k}: h = {h_weight((2,), 0, 2, k, k, k)} = "
              f"{float(h_weight((2,), 0, 2, k, k, k)):.4f}")
    # SO(10) 126 for comparison: C2(Lambda^5 of SO(10)) = 5*5/2 = 25/2, h_dual = 8
    for k in range(1, 7):
        h = Fr(25, 2) / (k + 8)
        if h <= 1:
            print(f"    SO(10) 126: C2 = 25/2, massless needs level k >= {k} (h = {h})")
            break
    # central charges at the minimal equal level for (10,1,3)
    eq, _, _ = min_levels((2,), 0, 2)
    c4 = Fr(15 * eq, eq + 4)
    c2 = Fr(3 * eq, eq + 2)
    print(f"    central charge of SU(4)_k x SU(2)_k x SU(2)_k at k = {eq}: {c4} + 2*{c2} = {c4 + 2 * c2} "
          f"(= {float(c4 + 2 * c2):.2f}; budget 22 for the internal left movers)")


def G4():
    print("=" * 110)
    print("G4  single open strings between stacks a = U(4), b = U(2)_L, c = U(2)_R and images: PS content")
    reps = [
        ("aa  adjoint", (2, 1, 1), 0, 0), ("bb  adjoint", (), 2, 0), ("cc  adjoint", (), 0, 2),
        ("ab, ab'", (1,), 1, 0), ("ac, ac'", (1,), 0, 1), ("bc, bc'", (), 1, 1),
        ("aa' antisym", (1, 1), 0, 0), ("aa' sym", (2,), 0, 0),
        ("bb' antisym", (), 0, 0), ("bb' sym", (), 2, 0), ("cc' antisym", (), 0, 0), ("cc' sym", (), 0, 2),
    ]
    any_break = False
    for text, lam, jL2, jR2 in reps:
        c = c_of(lam)
        comps = breaking_components(lam, jL2, jR2)
        any_break |= (c == 1 and bool(comps))
        print(f"    {text:12s} {label(lam, jL2, jR2):12s} c = {c:+d}  boson admissible: {str(c == 1):5s} "
              f"PS->SM breaking component: {[(str(b), str(t)) for b, t in comps] if comps else 'none'}")
    print(f"  any single open string that is a K2-admissible boson AND can break PS -> SM: {any_break}")
    print("  (with c = -1 the (4,1,2) from ac/ac' can carry the standard breaking vev, but only as a boson that K2 "
          "forbids. A string has two ends, so an a-c string cannot also carry a hidden charge: the K2' loophole of a "
          "hidden-charged (4b,1,2) is not available to a single open string.)")


if __name__ == "__main__":
    print("k2_group_theory.py -- global-form screen C1 (11 Oct 2026)")
    ok0 = G0_checks()
    ok1 = G1()
    ok2, adm_rows = G2()
    G3(adm_rows)
    G4()
    print("=" * 110)
    print(f"SUMMARY: G0 {'PASS' if ok0 else 'FAIL'}, G1 {'PASS' if ok1 else 'FAIL'}, "
          f"G2 parity/|T3R| theorem {'PASS' if ok2 else 'FAIL'}")
