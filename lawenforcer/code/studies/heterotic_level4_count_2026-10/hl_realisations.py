"""The higher-level heterotic count, part 2 (16 Oct 2026; NOTE.md in this folder): realisations. Exact arithmetic.

A level-k factor G_k must be the fixed subalgebra of a group Gamma of automorphisms of a level-one parent H_1 (the
orbifold keeps only Gamma-invariant currents). This file checks, for the levels strict K2 allows (part 1, C4), the
lowest conformal weight that the realisation families give to the 10 of SU(4) and the triplet of SU(2), hence to the
(10,1,3), and compares with the bare primary weights the record used (K2N G3).

  R0  the fixed-algebra lemma on the record's two named embeddings:
        SU(4)_4 in SO(15)_1: the commutant of ad(su(4)) on R^15 is the scalars, so no automorphism of so(15) other than
        the identity fixes su(4) pointwise, and SO(15) cannot be broken to SU(4)_4 by any orbifold. Its modules carry
        only even-quadrality SU(4) irreps (1, 15, 45, 45b, 64): no 4 and no 10 at all.
        SU(2)_4 in SU(3)_1 (control): complex conjugation fixes so(3) = spin 1 pointwise and acts as -1 on the 5.
  R1  permutation family P: k copies of a level-one block, permuted by Gamma (transitively). In a sector where Gamma
      acts with cycles n_i, a cycle is one copy of the block on an n_i-fold cover: h = H/n + (c/24)(n - 1/n).
      Blocks: SU(4)_1 (A3 lattice, index 1), SU(2)_1 (A1, index 1), SO(3)_1 (3 Majorana fermions; SU(2) index 2),
      SU(3)_1 (A2 with its Chevalley involution; SU(2) index 4), SU(6)_1 (A5 with its Chevalley involution; SU(4)
      index 2). Minimum weight with diagonal weight = the 10's (resp. the triplet's) highest weight.
  R2  inner family I: SU(N)_k in SU(Nk)_1 via C^N (x) C^k, Gamma inside SU(k) (irreducible). Twisted sectors are
      shifts theta; exact lower bound 3/4 (10 of SU(4)) and 1/2 (triplet of SU(2)), checked on a theta grid.
  R3  fermionic family F: SO(6)_k in SO(6k)_1 via 6 (x) R^k, Gamma inside O(k). Lower bound 3/4 for the 10.
  R4  the (10,1,3) bound at every level set allowed by strict K2 with the Pati-Salam quotient, with and without
      left-right parity (kL = kR), and the budget (central charge of the parents) of the best realisation.
  R5  K2' (secondary): the same bound at even k4.
Run:  python -I hl_realisations.py > hl_realisations_run1_output.txt
"""
import itertools
import os
import sys
from fractions import Fraction as Fr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hl_common import h_su2, hN
from hl_lie import (Counter, commutant_dim, coords, cmul, csub, decompose, gt_weights, su4_adjoint_basis,
                    su_multiset, to_su)

sys.stdout.reconfigure(newline="\n")
FAILS = []
CAP = Fr(5, 4)


def check(label, ok):
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}")
    if not ok:
        FAILS.append(label)
    return ok


# ---------------------------------------------------------------------------------------------------------------
def R0():
    print("R0  the fixed-algebra lemma on the record's embeddings")
    basis = su4_adjoint_basis()
    ad = []
    for X in basis:
        cols = [coords(csub(cmul(X, Y), cmul(Y, X)), basis) for Y in basis]
        ad.append([[cols[j][i] for j in range(15)] for i in range(15)])
    d = commutant_dim(ad)
    check(f"commutant of ad(su(4)) in gl(15, R) has dimension {d} (scalars only)", d == 1)
    print("  => an automorphism of so(15) fixing su(4) pointwise lies in SO(15) and commutes with ad(su(4)): it is +-1,")
    print("     and -1 is not in SO(15). Aut(so(15)) = SO(15) (B7 has no outer automorphism). So no orbifold breaks")
    print("     SO(15)_1 to SU(4)_4: the 45 + 45b currents always survive.")
    adj = su_multiset(gt_weights((2, 1, 1), 4))
    lam2 = Counter()
    ws = [w for w, m in adj.items() for _ in range(m)]
    for i, j in itertools.combinations(range(15), 2):
        lam2[to_su(tuple(a + b for a, b in zip(ws[i], ws[j])))] += 1
    dec = decompose(lam2, 4)
    check(f"Lambda^2(15) = {dict(dec)} = 15 + 45 + 45b (the so(15) adjoint under su(4))",
          dec == Counter({(2, 1, 1): 1, (3, 1): 1, (3, 3, 2): 1}))
    pos = [to_su(tuple((1 if t == i else 0) - (1 if t == j else 0) for t in range(4)))
           for i, j in itertools.combinations(range(4), 2)]
    check("six positive roots found", len(pos) == 6)
    spin = Counter()
    for signs in itertools.product((1, -1), repeat=6):
        w = [Fr(0)] * 4
        for s, r in zip(signs, pos):
            w = [a + Fr(s, 2) * b for a, b in zip(w, r)]
        spin[tuple(x - w[-1] for x in w)] += 2                     # e7 restricts to 0: multiplicity 2
    rho = su_multiset(gt_weights((3, 2, 1), 4))
    check("SO(15) spinor 128 restricts to 2 x 64 (64 = the rho irrep (3,2,1); Kostant)",
          spin == Counter({w: 2 * m for w, m in rho.items()}))
    quads = {lam: sum(lam) % 4 for lam in [(), (2, 1, 1), (3, 1), (3, 3, 2), (3, 2, 1)]}
    check(f"grade <= 1 content of the SO(15)_1 modules has even quadrality only {quads}",
          all(q % 2 == 0 for q in quads.values()))
    # Full branching (Coquereaux-Schieber 0710.1397 Sec. 3.1, eq. (9); working/LIT_B_cft.txt item 5), Dynkin labels:
    # vacuum -> 000 + 210 + 012 + 040; vector -> 101 + 400 + 121 + 004; spinor -> 111 (twice).
    def part(d):
        a1, a2, a3 = d
        return (a1 + a2 + a3, a2 + a3, a3)
    cs = {"vacuum": ([(0, 0, 0), (2, 1, 0), (0, 1, 2), (0, 4, 0)], Fr(0)),
          "vector": ([(1, 0, 1), (4, 0, 0), (1, 2, 1), (0, 0, 4)], Fr(1, 2)),
          "spinor": ([(1, 1, 1)], Fr(15, 16))}
    ok_w, ok_q, ok_no = True, True, True
    for mod, (irs, h0) in cs.items():
        for d in irs:
            lam = part(d)
            ok_w &= (hN(lam, 4, 4) - h0) % 1 == 0
            ok_q &= sum(lam) % 2 == 0
            ok_no &= lam not in [(1,), (2,), (1, 1, 1), (2, 2, 2)]
        print(f"    {mod:7s} -> " + ", ".join(f"{list(d)} (h = {hN(part(d), 4, 4)})" for d in irs))
    check("Coquereaux-Schieber branching: every irrep has the weight of its SO(15)_1 module mod 1", ok_w)
    check("every irrep in the full SO(15)_1 -> SU(4)_4 branching has even quadrality: c = +1 on all states", ok_q)
    check("no 4, 4b, 10 or 10b occurs in any SO(15)_1 module", ok_no)
    check("weights at SU(4)_4: h(15) = 1/2 (vector), h(45) = h(45b) = 1, h(64) = 15/16 (spinor)",
          [hN(l, 4, 4) for l in [(2, 1, 1), (3, 1), (3, 3, 2), (3, 2, 1)]] == [Fr(1, 2), 1, 1, Fr(15, 16)])
    # control: SU(2)_4 in SU(3)_1. Complex conjugation on su(3) fixes the real antisymmetric matrices so(3).
    so3 = [[[0, 1, 0], [-1, 0, 0], [0, 0, 0]], [[0, 0, 1], [0, 0, 0], [-1, 0, 0]], [[0, 0, 0], [0, 0, 1], [0, -1, 0]]]
    d3 = commutant_dim([[[Fr(x) for x in r] for r in M] for M in so3])
    check(f"(control) commutant of spin-1 so(3) in gl(3) has dimension {d3}; complex conjugation fixes so(3)"
          " and acts as -1 on i*(symmetric traceless) = the 5: the Chevalley orbifold leaves SU(2)_4", d3 == 1)
    # SU(2)_10 in SO(5)_1 (spin 2 on the symmetric traceless 3x3 matrices): commutant of the spin-2 action.
    def E(i, j):
        return [[Fr(1) if (a, b) == (i, j) else Fr(0) for b in range(3)] for a in range(3)]

    def lin(*terms):
        out = [[Fr(0)] * 3 for _ in range(3)]
        for c, M in terms:
            out = [[x + c * y for x, y in zip(r, s)] for r, s in zip(out, M)]
        return out
    sym = [lin((1, E(0, 0)), (-1, E(1, 1))), lin((1, E(1, 1)), (-1, E(2, 2))), lin((1, E(0, 1)), (1, E(1, 0))),
           lin((1, E(0, 2)), (1, E(2, 0))), lin((1, E(1, 2)), (1, E(2, 1)))]
    flat = [[x for r in S for x in r] for S in sym]
    from hl_lie import solve_exact
    spin2 = []
    for L in so3:
        Lq = [[Fr(x) for x in r] for r in L]
        cols = []
        for S in sym:
            LS = [[sum(Lq[a][c] * S[c][b] for c in range(3)) - sum(S[a][c] * Lq[c][b] for c in range(3))
                   for b in range(3)] for a in range(3)]
            cols.append(solve_exact(flat, [x for r in LS for x in r]))
        spin2.append([[cols[j][i] for j in range(5)] for i in range(5)])
    d5 = commutant_dim(spin2)
    check(f"commutant of spin-2 so(3) in gl(5, R) has dimension {d5}: SO(5)_1 cannot be reduced to SU(2)_10 "
          "(B2 has no outer automorphism, -1 is not in SO(5))", d5 == 1)


# ---------------------------------------------------------------------------------------------------------------
def lattice_states(N, box):
    """A_{N-1} weight lattice (all classes): (U(N) weight, H = projected norm / 2)."""
    out = []
    for m in itertools.product(range(-box, box + 1), repeat=N):
        s = sum(m)
        H = Fr(sum(x * x for x in m), 2) - Fr(s * s, 2 * N)
        out.append((m, H))
    return out


def so3_states():
    """SO(3)_1 = three Majorana fermions psi^+, psi^-, psi^0; (J3, H) of low-lying states, NS and R."""
    out = set()
    ns_modes = [Fr(1, 2), Fr(3, 2), Fr(5, 2)]
    for occ in itertools.product((0, 1), repeat=9):
        H, J = Fr(0), 0
        for idx, o in enumerate(occ):
            if o:
                kind, r = divmod(idx, 3)
                H += ns_modes[r]
                J += (1, -1, 0)[kind]
        out.add((Fr(J), H))
    for occ in itertools.product((0, 1), repeat=6):            # R: ground j = 1/2 at 3/16; modes 1, 2
        H, J = Fr(3, 16), 0
        for idx, o in enumerate(occ):
            if o:
                kind, r = divmod(idx, 2)
                H += r + 1
                J += (1, -1, 0)[kind]
        for j0 in (Fr(1, 2), Fr(-1, 2)):
            out.add((J + j0, H))
    return sorted(out)


A2_TWISTED = [(Fr(s, 2), Fr(1, 8)) for s in (1, -1)] + \
             [(Fr(s, 2), Fr(5, 8)) for s in (3, 1, -1, -3)] + \
             [(Fr(s, 2), Fr(9, 8)) for s in (3, 1, -1, -3)]    # Chevalley-twisted SU(3)_1 = SU(2)_4 j=1/2 + j=3/2


def so6_of(m):
    """SU(4) weight in U(4) coordinates -> SO(6) orthonormal weight: e1 -> (1/2,1/2,1/2), 2 e1 -> (1,1,1)."""
    m1, m2, m3, m4 = (list(m) + [0, 0, 0, 0])[:4]
    return (Fr(m1 + m2 - m3 - m4, 2), Fr(m1 - m2 + m3 - m4, 2), Fr(m1 - m2 - m3 + m4, 2))


def a5_twisted():
    """Chevalley-twisted SU(6)_1 (referee F12). SO(6)_2 in SU(6)_1 is conformal, so the twisted module is a sum of
    SO(6)_2 modules of odd quadrality: 4, 4b at h = 5/16 (= rank/16) and 20, 20b at 13/16. Grade-1 descendants lie at
    21/16 and above, beyond the cap."""
    out = []
    for lam, H in (((1,), Fr(5, 16)), ((1, 1, 1), Fr(5, 16)), ((2, 1), Fr(13, 16)), ((2, 2, 1), Fr(13, 16))):
        assert hN(lam, 4, 2) == H
        for w in gt_weights(lam, 4):
            out.append((so6_of(w), H))
    return out


def blocks():
    """Block type -> (central charge, index, untwisted states, twisted states, weight map, rank/c cost)."""
    a3 = [(to_su(m), H) for m, H in lattice_states(4, 2)]
    a1 = [(Fr(m[0] - m[1], 2), H) for m, H in lattice_states(2, 4)]
    a2 = [(Fr(m[0] - m[2]), H) for m, H in lattice_states(3, 2)]
    a5 = [((m[0] - m[1], m[2] - m[3], m[4] - m[5]), H) for m, H in lattice_states(6, 1)]
    return {
        "SU(4)_1": dict(c=Fr(3), index=1, unt=a3, tw=[], group="SU4"),
        "SU(6)_1>SO(6)_2": dict(c=Fr(5), index=2, unt=a5, tw=a5_twisted(), group="SO6"),
        "SU(2)_1": dict(c=Fr(1), index=1, unt=a1, tw=[], group="SU2"),
        "SO(3)_1": dict(c=Fr(3, 2), index=2, unt=so3_states(), tw=[], group="SU2"),
        "SU(3)_1>SU(2)_4": dict(c=Fr(2), index=4, unt=a2, tw=A2_TWISTED, group="SU2"),
    }


def cycle_partitions(m):
    def rec(m, maxp):
        if m == 0:
            yield ()
            return
        for p in range(min(m, maxp), 0, -1):
            for rest in rec(m - p, p):
                yield (p,) + rest
    return list(rec(m, m))


def add_w(a, b, group):
    if group == "SU2":
        return a + b
    s = tuple(x + y for x, y in zip(a, b))
    return to_su(s) if group == "SU4" else s


def zero_w(group):
    return Fr(0) if group == "SU2" else ((0, 0, 0, 0) if group == "SU4" else (0, 0, 0))


def min_weight(btype, m, target, cap=CAP):
    """Minimum h over all cycle types of m permuted blocks, of a state with diagonal weight `target`."""
    B = blocks()[btype]
    best, arg = None, None
    for parts in cycle_partitions(m):
        dp = {zero_w(B["group"]): (Fr(0), ())}
        for n in parts:
            gnd = B["c"] * (n - Fr(1, n)) / 24
            opts = {}
            for w, H in B["unt"] + B["tw"]:
                v = H / n + gnd
                if v <= cap and (w not in opts or v < opts[w]):
                    opts[w] = v
            new = {}
            for w, (h, how) in dp.items():
                for w2, v in opts.items():
                    t = h + v
                    if t <= cap:
                        key = add_w(w, w2, B["group"])
                        if key not in new or t < new[key][0]:
                            new[key] = (t, how + ((n, w2, v),))
            dp = new
        if target in dp and (best is None or dp[target][0] < best):
            best, arg = dp[target][0], (parts, dp[target][1])
    return best, arg


T10 = to_su((2, 0, 0, 0))
T4 = to_su((1, 0, 0, 0))


def R1():
    print("R1  permutation family: minimum weight of the 10 (SU(4)) and of the triplet / doublet (SU(2))")
    res = {}
    for k in range(1, 8):
        h10, a10 = min_weight("SU(4)_1", k, T10)
        h4, _ = min_weight("SU(4)_1", k, T4)
        prim10, prim4 = (hN((2,), 4, k) if k >= 2 else None), hN((1,), 4, k)
        res[("SU4", k, "SU(4)_1")] = (h10, h4)
        print(f"  SU(4)_{k} from {k} x SU(4)_1: min h(10) = {h10} (primary {prim10}), min h(4) = {h4} (primary {prim4});"
              f" c(parent) = {3 * k}")
    for m in range(1, 5):
        h10, a10 = min_weight("SU(6)_1>SO(6)_2", m, (1, 1, 1))
        h4, _ = min_weight("SU(6)_1>SO(6)_2", m, (Fr(1, 2), Fr(1, 2), Fr(1, 2)))
        res[("SU4", 2 * m, "SU(6)_1")] = (h10, h4)
        print(f"  SU(4)_{2 * m} from {m} x SU(6)_1 (Chevalley): min h(10) = {h10} (primary {hN((2,), 4, 2 * m)}),"
              f" min h(4) = {h4}; c(parent) = {5 * m}   [Chevalley-twisted 4, 4b at 5/16 included]")
    for bt in ("SU(2)_1", "SO(3)_1", "SU(3)_1>SU(2)_4"):
        B = blocks()[bt]
        for m in range(1, 14 if B["index"] == 1 else 5):
            k = m * B["index"]
            if k > 16:
                continue
            h3, a3 = min_weight(bt, m, Fr(1))
            h2, _ = min_weight(bt, m, Fr(1, 2))
            res[("SU2", k, bt)] = (h3, h2)
            print(f"  SU(2)_{k} from {m} x {bt}: min h(triplet) = {h3} (primary {h_su2(2, k)}), min h(doublet) = {h2}"
                  f" (primary {h_su2(1, k)}); c(parent) = {B['c'] * m}")
    odd10 = [res[("SU4", k, "SU(4)_1")][0] for k in (3, 5, 7)]
    check("min h(10) = 3/4 for SU(4)_k from k x SU(4)_1, k = 3, 5, 7 (above the primaries 9/14, 1/2, 9/22)",
          odd10 == [Fr(3, 4)] * 3)
    check("min h(4) = 3/8 for k = 3, 5, 7 (families are not weight-obstructed)",
          [res[("SU4", k, "SU(4)_1")][1] for k in (3, 5, 7)] == [Fr(3, 8)] * 3)
    check("min h(triplet) for SU(2)_k from SU(2)_1 blocks: 7/16 at k = 3, 3/8 at k = 5, 7",
          [res[("SU2", k, "SU(2)_1")][0] for k in (3, 5, 7)] == [Fr(7, 16), Fr(3, 8), Fr(3, 8)])
    check("SU(4)_4 from 2 x SU(6)_1: min h(10) = 5/8 ((C,C)-twisted 4 x 4; the swap-twisted Lambda^3 gives 11/16)",
          res[("SU4", 4, "SU(6)_1")][0] == Fr(5, 8))
    check("SU(4)_2 from one SU(6)_1: min h(10) = 3/4 (a single twisted block has odd quadrality), min h(4) = 5/16",
          res[("SU4", 2, "SU(6)_1")] == (Fr(3, 4), Fr(5, 16)))
    check("SU(2)_k from SU(2)_1 blocks: triplet 3/8 also at k = 9, 11, 13 (referee F15)",
          [res[("SU2", k, "SU(2)_1")][0] for k in (9, 11, 13)] == [Fr(3, 8)] * 3)
    check("SU(2)_4 from SU(3)_1: triplet 1/3 = primary, doublet 1/8 = primary (DMR's embedding is efficient)",
          res[("SU2", 4, "SU(3)_1>SU(2)_4")] == (Fr(1, 3), Fr(1, 8)))
    check("SU(2)_8 from 2 x SU(3)_1: triplet 1/4 (two Chevalley-twisted doublets)",
          res[("SU2", 8, "SU(3)_1>SU(2)_4")][0] == Fr(1, 4))
    return res


# ---------------------------------------------------------------------------------------------------------------
def minnorm_class(r, k):
    """Minimal norm of class r of the weight lattice A_{k-1}^* (r = 0..k-1): r(k-r)/k."""
    r %= k
    return Fr(r * (k - r), k)


def V_table(theta, k, box=1):
    """V_r(theta) = min over n in Z^k, sum(n) = r mod k, of the variance sum (theta + n - mean)^2."""
    best = {}
    for n in itertools.product(range(-box, box + 1), repeat=k):
        y = [t + x for t, x in zip(theta, n)]
        mean = sum(y) / k
        v = sum((a - mean) ** 2 for a in y)
        r = sum(n) % k
        if r not in best or v < best[r]:
            best[r] = v
    return best


def R2():
    print("R2  inner family: SU(N)_k in SU(Nk)_1 via C^N (x) C^k, Gamma in SU(k); twisted sectors = shifts theta")
    print("  h = |w|^2/(2k) + (1/2) sum_rows V_{s_a}(theta); for the 10 the rows are 3 x class t and 1 x class t+2,")
    print("  for the triplet 1 x class t and 1 x class t+2. Lower bound: min_theta [a d^2(P) + b d^2(Q)]")
    print("  = ab/(a+b) |P-Q|^2 >= ab/(a+b) minnorm(class 2) = ab/(a+b) 2(k-2)/k.")
    for (N, k, lab, a, b, w2, grid) in [(4, 3, "10", 3, 1, Fr(3), 12), (4, 5, "10", 3, 1, Fr(3), 5),
                                        (2, 3, "triplet", 1, 1, Fr(2), 12), (2, 5, "triplet", 1, 1, Fr(2), 5)]:
        bound = w2 / (2 * k) + Fr(1, 2) * Fr(a * b, a + b) * minnorm_class(2, k)
        best = None
        for th in itertools.product(range(grid), repeat=k - 1):
            theta = [Fr(t, grid) for t in th] + [Fr(0)]
            V = V_table(theta, k)
            for t in range(k):
                if t in V and (t + 2) % k in V:
                    h = w2 / (2 * k) + Fr(1, 2) * (a * V[t] + b * V[(t + 2) % k])
                    if best is None or h < best:
                        best = h
        prim = hN((2,), 4, k) if N == 4 else h_su2(2, k)
        check(f"SU({N})_{k} in SU({N * k})_1: analytic bound h({lab}) >= {bound}; grid minimum (step 1/{grid}) = {best};"
              f" primary {prim}", best is not None and best >= bound and bound > prim)


def R3():
    print("R3  fermionic family: SO(6)_k in SO(6k)_1 via 6 (x) R^k, Gamma in O(k); the 10 has SO(6) weight (1,1,1)")
    print("  An element of O(k) has eigenvalues +1 (m+), -1 (m-) and pairs exp(+-2 pi i beta). Ground energy above NS:")
    print("  (3/8) m- + sum 3 beta^2. Weight (1,1,1): from the zero modes of an even number m- >= 2 of periodic 6-plets,")
    print("  or from three excitations of cost >= 1/2 - beta (twisted) or 1/2 (NS). Odd m-: spinorial weights only.")
    best = None
    betas = [Fr(j, 48) for j in range(1, 24)]
    for k in range(3, 6):
        for mminus in range(0, k + 1):
            if mminus % 2 == 1:
                continue
            for p in range(0, (k - mminus) // 2 + 1):
                for bs in itertools.combinations_with_replacement(betas, p):
                    E0 = Fr(3, 8) * mminus + sum((3 * b * b for b in bs), Fr(0))
                    if mminus >= 2:
                        cost = E0
                    else:
                        cheapest = min([Fr(1, 2) - b for b in bs] + [Fr(1, 2)])
                        cost = E0 + 3 * cheapest
                    if best is None or cost < best:
                        best = cost
    check(f"fermionic family: min h(10) over k = 3..5, all eigenvalue patterns (beta grid 1/48) = {best} = 3/4",
          best == Fr(3, 4))
    # R3b: SU(2)_k in SO(4k)_1 (conformal with Sp(2k)_1) via C^2 (x) C^2k with a real structure; Gamma in Sp(2k).
    # An element has eigenvalue pairs exp(+-2 pi i beta_j), j = 1..k: two complex fermions psi^{+-}_j of twist
    # beta_j, ground shift beta_j^2. J3 = +1/2 creations cost 1/2 - beta_j (psi^+_j), 1/2 + beta_j (conjugate of
    # psi^-_j), 3/2 - beta_j, ...; a periodic pair (beta = 1/2) has zero modes with J3 in {1/2, 0, 0, -1/2}.
    print("  R3b fermionic family for SU(2)_k: SO(4k)_1 = SU(2)_k x Sp(2k)_1 (conformal), Gamma in Sp(2k)")
    best2 = None
    betas = [Fr(j, 48) for j in range(0, 24)]
    for k in range(3, 6):
        for nper in range(0, k + 1):
            for bs in itertools.combinations_with_replacement(betas, k - nper):
                E0 = Fr(1, 4) * nper + sum((b * b for b in bs), Fr(0))
                # J3 available at no extra cost from periodic pairs: up to nper/2
                need = Fr(1) - Fr(nper, 2) if nper < 2 else Fr(0)
                costs = sorted([Fr(1, 2) - b for b in bs] + [Fr(1, 2) + b for b in bs] + [Fr(3, 2) - b for b in bs])
                nexc = int(need * 2)
                if nexc > len(costs):
                    continue
                tot = E0 + sum(costs[:nexc], Fr(0))
                if best2 is None or tot < best2:
                    best2 = tot
    check(f"fermionic family: min h(triplet of SU(2)_k), k = 3..5, beta grid 1/48 = {best2} = 1/2 (above P's 3/8)",
          best2 == Fr(1, 2))


def R4(res):
    print("R4  the (10,1,3) in every level set allowed by strict K2 with the Pati-Salam quotient (part 1, C4)")

    def min10(k4):
        opts = []
        if ("SU4", k4, "SU(4)_1") in res:
            opts.append((res[("SU4", k4, "SU(4)_1")][0], Fr(3 * k4), f"{k4} x SU(4)_1"))
        if k4 % 2 == 0 and ("SU4", k4, "SU(6)_1") in res:
            opts.append((res[("SU4", k4, "SU(6)_1")][0], Fr(5 * (k4 // 2)), f"{k4 // 2} x SU(6)_1"))
        if k4 >= 2:
            opts.append((Fr(3, 4), Fr(3 * k4), f"SO({6 * k4})_1 fermions"))
        opts = [o for o in opts if o[0] is not None]
        return min(opts, key=lambda o: (o[0], o[1])) if opts else None

    def mintrip(k):
        opts = []
        for bt, idx, cc in (("SU(2)_1", 1, Fr(1)), ("SO(3)_1", 2, Fr(3, 2)), ("SU(3)_1>SU(2)_4", 4, Fr(2))):
            if k % idx == 0 and ("SU2", k, bt) in res:
                opts.append((res[("SU2", k, bt)][0], cc * (k // idx), f"{k // idx} x {bt}"))
        if k >= 3:
            opts.append((Fr(1, 2), Fr(2 * k - 1), f"SU({2 * k})_1 inner"))
        if k == 3:   # family T: SU(2)_3 in SU(3)_3 in SO(8)_1 (triality; Kakushadze-Tye). Bound used: the primary.
            opts.append((h_su2(2, 3), Fr(4), "SO(8)_1 triality (primary bound)"))
        return min(opts, key=lambda o: (o[0], o[1])) if opts else None

    def vac(k):
        """cheapest realisation of SU(2)_k for the SU(2)_L factor: central charge of the parent."""
        cs = [Fr(k)] + ([Fr(3, 2) * (k // 2)] if k % 2 == 0 else []) + ([Fr(2) * (k // 4)] if k % 4 == 0 else [])
        return min(cs)

    rows = []
    for k4 in range(3, 8, 2):
        for kL in range(1, 17):
            for kR in range(2, 17):
                if (Fr(k4, 2) + Fr(kL, 4) + Fr(kR, 4)) % 1 != 0:
                    continue
                prim = hN((2,), 4, k4) + h_su2(2, kR)
                if prim > 1:
                    continue
                a, t = min10(k4), mintrip(kR)
                if a is None or t is None:
                    continue
                cc = a[1] + 2 * t[1] if kL == kR else a[1] + t[1] + vac(kL)
                rows.append((k4, kL, kR, prim, a[0] + t[0], cc, a[2], t[2]))
    lr = [r for r in rows if r[1] == r[2]]
    print("  left-right symmetric (kL = kR, the specification's K1):")
    for r in sorted(lr)[:12]:
        print(f"    ({r[0]}; {r[1]}, {r[2]}): primary h = {r[3]}, realisation bound = {r[4]} [{r[6]}; {r[7]}],"
              f" parent c = {r[5]}")
    check("with kL = kR every strict-K2 level set has a (10,1,3) bound > 1 (minimum 9/8)",
          all(r[4] > 1 for r in lr) and min(r[4] for r in lr) == Fr(9, 8))
    reach = [r for r in rows if r[4] <= 1]
    print("  level sets with bound <= 1 (all have kL != kR, outside K1):")
    for r in sorted(reach, key=lambda r: (r[5], r))[:10]:
        print(f"    ({r[0]}; {r[1]}, {r[2]}): primary h = {r[3]}, bound = {r[4]} [{r[6]}; {r[7]}], parent c = {r[5]}")
    check("every level set reaching h(10,1,3) <= 1 has kL != kR and the bound exactly 1",
          len(reach) > 0 and all(r[1] != r[2] and r[4] == 1 for r in reach))
    char = {r[:3] for r in rows if r[2] % 4 == 0 and r[2] >= 8}
    check("the sets reaching <= 1 are exactly those with kR = 0 mod 4, kR >= 8 (then kL = 2 mod 4)",
          {r[:3] for r in reach} == char and all(r[1] % 4 == 2 for r in reach))
    return rows


def R5(res):
    print("R5  K2' (secondary): even k4 is allowed by level matching with a hidden current of weight 1/2 mod 1")
    cases = [((4, 4, 4), res[("SU4", 4, "SU(6)_1")][0], res[("SU2", 4, "SU(3)_1>SU(2)_4")][0], Fr(10 + 2 + 2),
              "2 x SU(6)_1; SU(3)_1 each"),
             ((4, 4, 4), res[("SU4", 4, "SU(4)_1")][0], res[("SU2", 4, "SU(2)_1")][0], Fr(12 + 4 + 4), "diagonal"),
             ((4, 8, 8), res[("SU4", 4, "SU(6)_1")][0], res[("SU2", 8, "SU(3)_1>SU(2)_4")][0], Fr(10 + 4 + 4),
              "2 x SU(6)_1; 2 x SU(3)_1 each"),
             ((2, 8, 8), res[("SU4", 2, "SU(6)_1")][0], res[("SU2", 8, "SU(3)_1>SU(2)_4")][0], Fr(5 + 4 + 4),
              "SU(6)_1; 2 x SU(3)_1 each")]
    for lv, a, t, cc, lab in cases:
        psq = (Fr(lv[0], 2) + Fr(lv[1], 4) + Fr(lv[2], 4)) % 1 == 0
        verdict = "<= 1" if a + t <= 1 else "> 1"
        print(f"  {lv} [{lab}]: PS quotient {psq}; h(10) >= {a}, h(1,1,3) >= {t}, (10,1,3) >= {a + t} {verdict};"
              f" parent c = {cc}, left for the hidden current: {22 - cc}")
    check("K2': the record's equal level 4 reaches 23/24 <= 1 with 2 x SU(6)_1 and SU(3)_1 (9/8 diagonally)",
          cases[0][1] + cases[0][2] == Fr(23, 24) and cases[1][1] + cases[1][2] == Fr(9, 8))
    check("K2': (4; 8, 8) reaches 7/8, (2; 8, 8) exactly 1", cases[2][1] + cases[2][2] == Fr(7, 8)
          and cases[3][1] + cases[3][2] == 1)


# ---------------------------------------------------------------------------------------------------------------
def weight_table(btype, m, cap=CAP):
    """weight -> min h over all cycle types of m permuted blocks of type btype (vacuum included)."""
    B = blocks()[btype]
    table = {}
    for parts in cycle_partitions(m):
        dp = {zero_w(B["group"]): Fr(0)}
        for n in parts:
            gnd = B["c"] * (n - Fr(1, n)) / 24
            opts = {}
            for w, H in B["unt"] + B["tw"]:
                v = H / n + gnd
                if v <= cap and (w not in opts or v < opts[w]):
                    opts[w] = v
            new = {}
            for w, h in dp.items():
                for w2, v in opts.items():
                    t = h + v
                    if t <= cap:
                        key = add_w(w, w2, B["group"])
                        if key not in new or t < new[key]:
                            new[key] = t
            dp = new
        for w, h in dp.items():
            if w not in table or h < table[w]:
                table[w] = h
    if B["group"] == "SU4":
        table = {so6_of(w): h for w, h in table.items()}
    return table


def convolve(a, b, cap=CAP):
    out = {}
    for w1, h1 in a.items():
        for w2, h2 in b.items():
            t = h1 + h2
            if t <= cap:
                key = w1 + w2 if not isinstance(w1, tuple) else tuple(x + y for x, y in zip(w1, w2))
                if key not in out or t < out[key]:
                    out[key] = t
    return out


def R6():
    print("R6  diagonal breaking (referee F13): G_k1 x G_k2 x ... -> G_(k1+k2+...) by c-even bifundamental vevs")
    print("  Unbroken diagonal level = sum of the levels. Its states are those of the product, so a diagonal weight is a")
    print("  sum of factor weights. The bound is the min-plus convolution of the factor tables (each with its vacuum).")
    print("  The parity theorem applies to the total: z = (c, c, ...) is measured by the product of the J4^2, of weight")
    print("  (sum k)/2. The factors themselves may have even levels.")
    t2 = {Fr(j, 2): h_su2(abs(j), 3) for j in range(-3, 4)}          # family T: primary bound at SU(2)_3
    U4 = [("SU(4)_1", 1, Fr(3), weight_table("SU(4)_1", 1)),
          ("SU(6)_1/C = SU(4)_2", 2, Fr(5), weight_table("SU(6)_1>SO(6)_2", 1)),
          ("3 x SU(4)_1 perm = SU(4)_3", 3, Fr(9), weight_table("SU(4)_1", 3)),
          ("2 x SU(6)_1 orb = SU(4)_4", 4, Fr(10), weight_table("SU(6)_1>SO(6)_2", 2))]
    U2 = [("SU(2)_1", 1, Fr(1), weight_table("SU(2)_1", 1)),
          ("SO(3)_1 = SU(2)_2", 2, Fr(3, 2), weight_table("SO(3)_1", 1)),
          ("3 x SU(2)_1 perm = SU(2)_3", 3, Fr(3), weight_table("SU(2)_1", 3)),
          ("SO(8)_1 triality = SU(2)_3 (primary bound)", 3, Fr(4), t2),
          ("SU(3)_1/C = SU(2)_4", 4, Fr(2), weight_table("SU(3)_1>SU(2)_4", 1)),
          ("2 x SU(3)_1 orb = SU(2)_8", 8, Fr(4), weight_table("SU(3)_1>SU(2)_4", 2))]

    def best_for(units, K, target, zero):
        """Pareto list of (bound, c, description) over multisets of units with levels summing to K."""
        found = []

        def rec(i, left, table, cc, desc):
            if left == 0:
                if target in table:
                    found.append((table[target], cc, " x ".join(desc)))
                return
            for j in range(i, len(units)):
                name, lev, c, tab = units[j]
                if lev <= left:
                    rec(j, left - lev, convolve(table, tab), cc + c, desc + [name])
        rec(0, K, {zero: Fr(0)}, Fr(0), [])
        pareto = []
        for b, cc, d in sorted(found, key=lambda r: (r[0], r[1])):
            if not pareto or cc < pareto[-1][1]:
                pareto.append((b, cc, d))
        return pareto

    T10so6 = (Fr(1), Fr(1), Fr(1))
    p4 = {K: best_for(U4, K, T10so6, (Fr(0), Fr(0), Fr(0))) for K in (3, 5, 7)}
    U2real = [u for u in U2 if "primary bound" not in u[0]]
    p2 = {K: best_for(U2real, K, Fr(1), Fr(0)) for K in (3, 5, 7, 9, 11, 13)}
    p2T = {K: best_for(U2, K, Fr(1), Fr(0)) for K in (3, 5, 7, 9, 11, 13)}
    print("  (SU(2) fronts use realised blocks only; the triality block enters only at its primary-weight bound and is")
    print("   reported separately below, as a lower bound that may not be reached.)")
    for K, lst in p4.items():
        print(f"  diagonal SU(4)_{K}: (min h(10), c) Pareto front: " +
              "; ".join(f"{b} at c = {cc} [{d}]" for b, cc, d in lst))
    for K, lst in p2.items():
        print(f"  diagonal SU(2)_{K}: (min h(3), c) Pareto front: " +
              "; ".join(f"{b} at c = {cc} [{d}]" for b, cc, d in lst))
    rows = []
    for k4, l4 in p4.items():
        for k2, l2 in p2.items():
            if (Fr(k4, 2) + Fr(k2, 2)) % 1 != 0:
                continue
            best = None
            for b4, c4, d4 in l4:
                for b2, c2, d2 in l2:
                    cc = c4 + 2 * c2
                    if cc <= 22 and (best is None or (b4 + b2, cc) < best[:2]):
                        best = (b4 + b2, cc, d4, d2)
            if best:
                rows.append((k4, k2) + best)
    print("  left-right symmetric strict-K2 level sets (k4; k2, k2), the same SU(2) realisation for L and R, c <= 22:")
    for r in sorted(rows, key=lambda r: (r[2], r[3])):
        flag = "<= 1" if r[2] <= 1 else "> 1"
        print(f"    ({r[0]}; {r[1]}, {r[1]}): h(10,1,3) >= {r[2]} {flag}, c = {r[3]}  [SU(4): {r[4]}; SU(2): {r[5]}]")
    get = {(r[0], r[1]): (r[2], r[3]) for r in rows}
    print("  with the triality block at its primary bound (lower bounds only):")
    for k4, l4 in p4.items():
        for k2, l2 in p2T.items():
            if (Fr(k4, 2) + Fr(k2, 2)) % 1 != 0:
                continue
            cand = [(b4 + b2, c4 + 2 * c2, d2) for b4, c4, d4 in l4 for b2, c2, d2 in l2 if c4 + 2 * c2 <= 22]
            if cand:
                b, cc, d2 = min(cand)
                if b < get.get((k4, k2), (99,))[0]:
                    print(f"    ({k4}; {k2}, {k2}): >= {b} at c = {cc} [SU(2): {d2}] -- below the realised value"
                          f" {get.get((k4, k2), ('none',))[0]}")
    check("diagonal breaking: (5; 5, 5) reaches 23/24 at c = 19", get.get((5, 5)) == (Fr(23, 24), Fr(19)))
    check("diagonal breaking: (3; 9, 9) reaches 15/16 at c = 18", get.get((3, 9)) == (Fr(15, 16), Fr(18)))
    check("diagonal breaking: (3; 7, 7) reaches exactly 1 at c = 17", get.get((3, 7)) == (Fr(1), Fr(17)))
    check("diagonal breaking: (3; 5, 5) stays above 1 (49/48)", get.get((3, 5), (None,))[0] == Fr(49, 48))
    return rows


if __name__ == "__main__":
    print("hl_realisations.py -- higher-level heterotic count, part 2: realisations (16 Oct 2026; revised after referee)")
    print("=" * 112)
    R0()
    print("=" * 112)
    RES = R1()
    print("=" * 112)
    R2()
    print("=" * 112)
    R3()
    print("=" * 112)
    R4(RES)
    print("=" * 112)
    R5(RES)
    print("=" * 112)
    R6()
    print("=" * 112)
    print(f"SUMMARY: {'ALL PASS' if not FAILS else 'FAILURES: ' + '; '.join(FAILS)}")
