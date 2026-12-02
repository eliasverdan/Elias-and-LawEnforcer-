"""V8: for which SU(4) irreps is W_B = B the maximal twist among the order-3 classes, and which are allowed as strict-K2
fermions (odd n-ality) or bosons (even n-ality)?

Classes of order dividing 3 in SU(4) (DN l.124-126): A = (1,1,1,1), B = (w,w,w,1), C = (1,1,w,wbar), D = (w,w,wbar,wbar).
Exponent vectors: A (0,0,0,0), B (1,1,1,0), C (0,0,1,2), D (1,1,2,2). t_g(R) = number of weights c of R with <e_g, c> != 0 mod 3.
Also the full sector count with SU(2) holonomies: an SU(2) factor with holonomy omega = diag(w, wbar) twists the components
of an SU(2) irrep of spin j whose weight m has 2m != 0 mod 3 ... computed directly from the weights m = -j..j: twisted iff
(2m) mod 3 != 0 (exponent of w^{2m} with diag(w, wbar) acting as w^{2m} on weight m).
A sector (g4, gL, gR) twists a component iff the TOTAL exponent <e_g4, c> + 2 mL eL + 2 mR eR != 0 mod 3 (eL, eR in {0,1}).
"""
from itertools import product


def ssyt(shape, n=4):
    cells = [(r, c) for r, L in enumerate(shape) for c in range(L)]
    filling = {}

    def rec(i):
        if i == len(cells):
            cnt = [0] * n
            for v in filling.values():
                cnt[v - 1] += 1
            yield tuple(cnt)
            return
        r, c = cells[i]
        lo = 1
        if c > 0:
            lo = max(lo, filling[(r, c - 1)])
        if r > 0:
            lo = max(lo, filling[(r - 1, c)] + 1)
        for v in range(lo, n + 1):
            filling[(r, c)] = v
            yield from rec(i + 1)
        filling.pop((r, c), None)

    yield from rec(0)


E = {"A": (0, 0, 0, 0), "B": (1, 1, 1, 0), "C": (0, 0, 1, 2), "D": (1, 1, 2, 2)}


def weights(shape):
    return list(ssyt(shape)) if shape else [(0, 0, 0, 0)]


def su4_twists(shape):
    W = weights(shape)
    return {k: sum(1 for c in W if sum(a * b for a, b in zip(e, c)) % 3) for k, e in E.items()}, len(W)


print("SU(4) part only (trivial SU(2) holonomies):")
print("shape       dim  n-al  c    t_A t_B t_C t_D   B strict max?")
cands = []
for size in range(0, 9):
    for l1 in range(size, -1, -1):
        for l2 in range(min(l1, size - l1), -1, -1):
            l3 = size - l1 - l2
            if l3 < 0 or l3 > l2:
                continue
            shape = tuple(x for x in (l1, l2, l3) if x > 0)
            if size > 0 and not shape:
                continue
            t, dim = su4_twists(shape)
            nal = size % 4
            c = "+1" if nal % 2 == 0 else "-1"
            bmax = t["B"] > max(t["A"], t["C"], t["D"])
            if bmax:
                cands.append((shape, dim, c))
            print(f"{str(shape):11s} {dim:4d}   {nal}   {c}   {t['A']:3d} {t['B']:3d} {t['C']:3d} {t['D']:3d}   {'YES' if bmax else ''}")
print()
print("irreps (|lam| <= 8) where W_B is the strict maximal SU(4) twist:", cands)
print("  of these, odd n-ality (strict-K2 fermions allowed):", [x for x in cands if x[2] == "-1"])


# Full 16-sector counts for a PS field (shape, jL, jR): sectors (g4, eL, eR), B and B^-1 merged.
def sector_twists(shape, jL, jR):
    W = weights(shape)
    mL = [jL - k for k in range(int(2 * jL) + 1)]
    mR = [jR - k for k in range(int(2 * jR) + 1)]
    out = {}
    for g4, e in E.items():
        for eL in (0, 1):
            for eR in (0, 1):
                tw = 0
                for c in W:
                    base = sum(a * b for a, b in zip(e, c))
                    for a in mL:
                        for b in mR:
                            if (base + int(round(2 * a)) * eL + int(round(2 * b)) * eR) % 3:
                                tw += 1
                out[f"{g4}-{'w' if eL else 'I'}-{'w' if eR else 'I'}"] = tw
    return out


print()
print("Full 16-sector twist counts (B-I-I versus the rest) for some strict-K2-allowed fields:")
for label, shape, jL, jR in [("(4bar,1,2) X_R / 16 half", (1, 1, 1), 0, 0.5), ("(10,1,3)", (2,), 0, 1),
                             ("(6,1,1)", (1, 1), 0, 0), ("(15,1,1)", (2, 1, 1), 0, 0),
                             ("(20,1,2)", (2, 1), 0, 0.5), ("(36,1,2)", (3, 1, 1), 0, 0.5), ("(36,2,1)", (3, 1, 1), 0.5, 0),
                             ("(20'',1,2)", (3,), 0, 0.5), ("(56,1,2)", (5,), 0, 0.5), ("(60,1,2)", (3, 2), 0, 0.5)]:
    st = sector_twists(shape, jL, jR)
    bii = st["B-I-I"]
    others = {k: v for k, v in st.items() if k != "B-I-I"}
    mx = max(others.values()); mn = min(others.values())
    print(f"  {label:26s} B-I-I = {bii:4d}; others in [{mn}, {mx}]; B-I-I strict max: {bii > mx}; strict min: {bii < mn}")
