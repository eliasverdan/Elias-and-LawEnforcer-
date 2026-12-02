"""Referee check rc1: representation theory and level bounds, by a method independent of hg_checks.py.

hg_checks.py identifies irreps by joint Casimir eigenspaces. Here:
  * Casimirs come from highest weights (Dynkin labels) with the inverse Cartan matrix, exact fractions;
  * decompositions of 10 x 10, Sym^2(10), Lambda^2(10) and 10 x 10bar come from WEIGHT MULTISETS (characters), with
    each irrep's character built from an explicit construction (Sym^k, Lambda^k, tensor products) and checked by
    peeling dominant weights;
  * Sugawara bounds h >= C2/(k + h_vee) are evaluated exactly for every channel and every level set of HLC Sec. 5 R6,
    plus hypothetical k4 = 7 sets, to locate where the "level-forbidden" conclusion would fail.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, combinations, product
from collections import Counter

# ---------------------------------------------------------------- SU(4) data, exact
G4 = [[F(3, 4), F(1, 2), F(1, 4)], [F(1, 2), F(1, 1), F(1, 2)], [F(1, 4), F(1, 2), F(3, 4)]]  # inverse Cartan


def c2_su4(lab):
    lam = [F(x) for x in lab]
    lp = [x + 2 for x in lam]
    return F(1, 2) * sum(lam[i] * G4[i][j] * lp[j] for i in range(3) for j in range(3))


def dim_su4(lab):
    a, b, c = lab
    return (a + 1) * (b + 1) * (c + 1) * (a + b + 2) * (b + c + 2) * (a + b + c + 3) // 12


IRREPS = {"1": (0, 0, 0), "4": (1, 0, 0), "6": (0, 1, 0), "10": (2, 0, 0), "10b": (0, 0, 2), "15": (1, 0, 1),
          "20'": (0, 2, 0), "45": (2, 1, 0), "35": (4, 0, 0), "84": (2, 0, 2)}
print("rc1  SU(4) Casimirs from highest weights (normalisation C2(4) = 15/8, C2(adj) = 4)")
for n, lab in IRREPS.items():
    print(f"     {n:4s} {str(lab):10s} dim {dim_su4(lab):3d}  C2 = {c2_su4(lab)}")
assert c2_su4((1, 0, 0)) == F(15, 8) and c2_su4((1, 0, 1)) == 4
assert [c2_su4(IRREPS[x]) for x in ("10", "15", "20'", "45", "35", "84")] == [F(9, 2), 4, 6, 8, 12, 10]

# ---------------------------------------------------------------- characters as weight multisets (epsilon basis mod sum)
# weights of the 4: e_i (i=0..3); a weight is a 4-tuple of integers modulo the all-ones vector -> normalise to sum-free
def norm(w):
    m = min(w)
    return tuple(x - m for x in w)


def add(*ws):
    return norm(tuple(sum(x) for x in zip(*ws)))


E = [tuple(1 if j == i else 0 for j in range(4)) for i in range(4)]
NEG = [norm(tuple(-x for x in e)) for e in E]
ch4 = Counter(norm(e) for e in E)
ch4b = Counter(NEG)
ch10 = Counter(add(E[i], E[j]) for i, j in combinations_with_replacement(range(4), 2))
ch10b = Counter(add(NEG[i], NEG[j]) for i, j in combinations_with_replacement(range(4), 2))
ch6 = Counter(add(E[i], E[j]) for i, j in combinations(range(4), 2))


def tensor(a, b):
    out = Counter()
    for wa, ma in a.items():
        for wb, mb in b.items():
            out[add(wa, wb)] += ma * mb
    return out


def sym2(a):
    """weights of Sym^2 of a rep given its weight multiset (expand the multiset into a list of basis weights)."""
    lst = [w for w, m in a.items() for _ in range(m)]
    return Counter(add(lst[i], lst[j]) for i, j in combinations_with_replacement(range(len(lst)), 2))


def alt2(a):
    lst = [w for w, m in a.items() for _ in range(m)]
    return Counter(add(lst[i], lst[j]) for i, j in combinations(range(len(lst)), 2))


def sub(a, *bs):
    out = Counter(a)
    for b in bs:
        out.subtract(b)
    assert all(v >= 0 for v in out.values()), "negative multiplicity"
    return +out


ch1 = Counter({(0, 0, 0, 0): 1})
ch15 = sub(tensor(ch4, ch4b), ch1)
ch20p = sub(sym2(ch6), ch1)                  # Sym^2(6) = 1 + 20'
ch35 = Counter()
for idx in combinations_with_replacement(range(4), 4):
    ch35[add(*[E[i] for i in idx])] += 1    # Sym^4(4)
ch45 = sub(tensor(ch10, ch6), ch15)          # 10 x 6 = 45 + 15
ch84 = sub(tensor(ch10, ch10b), ch1, ch15)   # 10 x 10bar = 1 + 15 + 84
for n, ch in (("15", ch15), ("20'", ch20p), ("35", ch35), ("45", ch45), ("84", ch84)):
    assert sum(ch.values()) == dim_su4(IRREPS[n]), n


def dynkin_of(w):
    """Dynkin labels of an epsilon-basis weight w (4-tuple): a_i = w_i - w_{i+1}."""
    return tuple(w[i] - w[i + 1] for i in range(3))


CH = {"1": ch1, "15": ch15, "20'": ch20p, "35": ch35, "45": ch45, "84": ch84}


def peel(ch):
    """Decompose a character into irreps from the list CH by repeatedly removing the highest dominant weight."""
    rest = Counter(ch)
    found = Counter()
    while sum(rest.values()):
        dom = [w for w in rest if rest[w] > 0 and all(x >= 0 for x in dynkin_of(w))]
        # height in simple roots: (G a) summed = (3/2, 2, 3/2).a, positive on every positive root
        top = max(dom, key=lambda w: (sum(i * x for i, x in zip((3, 4, 3), dynkin_of(w))), dynkin_of(w)))
        lab = dynkin_of(top)
        name = [n for n, l in IRREPS.items() if l == lab]
        assert name and name[0] in CH, f"unexpected highest weight {lab}"
        found[name[0]] += 1
        rest = sub(rest, CH[name[0]])
    return dict(found)


dec_sym = peel(sym2(ch10))
dec_alt = peel(alt2(ch10))
dec_mix = peel(tensor(ch10, ch10b))
print("\nrc1  decompositions by characters (independent of Casimir eigenspaces):")
print(f"     Sym^2(10)      = {dec_sym}")
print(f"     Lambda^2(10)   = {dec_alt}")
print(f"     10 x 10bar     = {dec_mix}")
assert dec_sym == {"35": 1, "20'": 1} and dec_alt == {"45": 1} and dec_mix == {"84": 1, "15": 1, "1": 1}
# SU(2)_R: 3 x 3 = Sym^2 (1 + 5) + Lambda^2 (3); so Sym^2(10 x 3) = Sym2(10)Sym2(3) + Alt2(10)Alt2(3)
SYM_CHANNELS = [("20'", 0), ("20'", 2), ("35", 0), ("35", 2), ("45", 1)]
MIX_CHANNELS = [(r, j) for r in ("1", "15", "84") for j in (0, 1, 2)]
print("     Sym^2(10,1,3)  = (20',1,1)+(20',1,5)+(35,1,1)+(35,1,5)+(45,1,3)   [dims 20+100+35+175+135 = 465 = 30*31/2]")
assert 20 + 100 + 35 + 175 + 135 == 30 * 31 // 2


# ---------------------------------------------------------------- Sugawara bounds
def h_bound(r4, j, k4, kR):
    return c2_su4(IRREPS[r4]) / (k4 + 4) + F(j * (j + 1), kR + 2)


print("\nrc1  Sugawara lower bounds at (5;5,5): h >= C2/9 + j(j+1)/7 (a LOWER bound: > 1 excludes, <= 1 does not include)")
for (r4, j) in SYM_CHANNELS:
    h = h_bound(r4, j, 5, 5)
    print(f"     DD    ({r4},1,{2*j+1})   h >= {str(h):7s} = {float(h):.4f}   {'excluded' if h > 1 else 'not excluded'}")
for (r4, j) in MIX_CHANNELS:
    h = h_bound(r4, j, 5, 5)
    print(f"     DDbar ({r4},1,{2*j+1})   h >= {str(h):7s} = {float(h):.4f}   {'excluded' if h > 1 else 'not excluded'}")
print(f"     the (10,1,3) itself: primary {h_bound('10', 1, 5, 5)} (HLC 11/14); realised minimum in family H 5/8 + 1/3 = "
      f"{F(5, 8) + F(1, 3)} (HLC 23/24)")

# HLC Sec. 5 R6 table (LR-symmetric strict-K2 sets, c <= 22), with HLC's realised h(10,1,3)
HLC = [((3, 9), F(15, 16)), ((3, 11), F(15, 16)), ((3, 13), F(15, 16)), ((5, 7), F(15, 16)), ((5, 5), F(23, 24)),
       ((3, 7), F(1)), ((3, 5), F(49, 48)), ((5, 3), F(17, 16)), ((3, 3), F(9, 8))]
print("\nrc1  K9 recomputed over EVERY row of HLC Sec. 5 R6 (c <= 22); the note uses the six rows with h(10,1,3) <= 1")
print("     set        h(10,1,3)  | min over channels that favour rank-one colour: (84,1,1) (84,1,3) (84,1,5) (20',1,5)"
      " | (45,1,3) | all other channels")
for (k4, kR), h10 in HLC:
    fav = {f"({r},1,{2*j+1})": h_bound(r, j, k4, kR) for r, j in (("84", 0), ("84", 1), ("84", 2), ("20'", 2))}
    h45 = h_bound("45", 1, k4, kR)
    others = {f"({r},1,{2*j+1})": h_bound(r, j, k4, kR) for r, j in
              [("20'", 0), ("35", 0), ("35", 2)] + [(r, j) for r in ("1", "15") for j in (0, 1, 2)]}
    allowed_others = [k for k, v in others.items() if v <= 1]
    print(f"     ({k4};{kR},{kR})  {str(h10):6s} {'(Delta massless possible)' if h10 <= 1 else '(Delta too heavy)     '}"
          f" | " + " ".join(f"{float(v):.3f}" for v in fav.values()) + f" | {float(h45):.3f} | allowed: {allowed_others}")
    if h10 <= 1:
        assert all(v > 1 for v in fav.values()) and h45 > 1

print("\nrc1  where the level bound stops forbidding the rank-one-favouring colour channels (kL = kR = k):")
for k4 in (3, 5, 7, 9):
    for kR in (3, 5, 7, 9, 13):
        h84 = h_bound("84", 0, k4, kR)
        h20 = h_bound("20'", 2, k4, kR)
        if h84 <= 1 or h20 <= 1:
            print(f"     ({k4};{kR},{kR}): (84,1,1) {float(h84):.3f}  (20',1,5) {float(h20):.3f}  -> a rank-one-favouring "
                  "channel is NOT excluded by the bound")
            break
print("     => (84,1,1) passes the bound iff k4 >= 6, i.e. k4 >= 7 under strict K2; (20',1,5) needs 6/(k4+4)+6/(kR+2) <= 1.")
print("        HLC finds no LR-symmetric k4 = 7 set with c <= 22 in the families it covers, so the conclusion is tied to")
print("        HLC's family coverage (HLC Sec. 9: uncovered constructions 'could only widen the window').")

# ---------------------------------------------------------------- anomaly coefficients
def anomaly_sym2(n):
    return n + 4


A10 = anomaly_sym2(4)
print("\nrc1  SU(4)^3 anomaly: A(10) =", A10, "; (10,1,3):", 3 * A10, "; (10bar,3,1):", -3 * A10,
      "; (10,1,3)+(10bar,3,1) total:", 3 * A10 - 3 * A10)
print("     -> the record's LR pair (10,1,3) + (10bar,3,1) (HLC Sec. 6 item 3) is SU(4)^3-anomaly-free by itself.")
print("        PS has no other perturbative gauge anomaly (SU(2) has no cubic invariant; mixed SU(2)^2 SU(4) needs Tr T = 0).")
print("        So anomaly cancellation does NOT require a (10bar,1,3).")
print("\nrc1  DONE")
