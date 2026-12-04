# Referee A: within the note's own (moment-map) portal, does "a colourless neutral lightest state" fix every
# portal sign?  E(b,t) = -(3/8) lA b + (1/2) lB t - (3/16) lAB b t at D5 (w = 1), all multiplets.
# For each sign pattern we ask whether SOME magnitudes (not all magnitudes in [0.2, 2]) make the DM block the
# unique lightest level.
import sys
sys.stdout.reconfigure(encoding="utf-8")
import itertools
import numpy as np

def su2(dim):
    j = (dim - 1) / 2
    return [j - k for k in range(dim)]

q, l = 1 / 3, -1.0
SU4 = {
    "10": [(2 * q, False), (q + l, False), (2 * l, True)],
    "35": [(n * q + (4 - n) * l, n == 0) for n in range(5)],
}
def blocks(r4, dL, dR):
    out = []
    for (b, cs) in SU4[r4]:
        for t in su2(dR):
            hn = any(abs(T3L + t + b / 2) < 1e-9 for T3L in su2(dL))
            out.append((b, t, cs, hn))
    return out

def ok(bl, lA, lB, lAB, tol=1e-9):
    E = np.array([-3 / 8 * lA * b + 0.5 * lB * t - 3 / 16 * lAB * b * t for (b, t, cs, hn) in bl])
    m = E.min()
    low = [w for w, x in zip(bl, E) if x < m + tol]
    return all(w[2] and w[3] for w in low)

rng = np.random.default_rng(1)
for rep in (("10", 1, 3), ("10", 2, 2), ("35", 1, 5)):
    bl = blocks(*rep)
    print("(%s,%d,%d):" % rep)
    for sg in itertools.product([-1, 1], repeat=3):
        hits = 0; ex = None
        for _ in range(20000):
            mags = np.exp(rng.uniform(np.log(0.01), np.log(10), 3))
            lam = np.array(sg) * mags
            if ok(bl, *lam):
                hits += 1
                if ex is None or abs(lam[2]) < abs(ex[2]):
                    ex = lam
        print("   signs (sA,sB,sAB)=%s: works for %5.1f%% of log-uniform magnitudes in [0.01,10]%s" % (
            sg, 100 * hits / 20000, ("; e.g. lam=(%.2f, %.2f, %.2f)" % tuple(ex)) if ex is not None else ""))
# explicit example in the text
lam = (0.2, 0.2, -2.0)
bl = blocks("10", 1, 3)
E = sorted(((-3 / 8 * lam[0] * b + 0.5 * lam[1] * t - 3 / 16 * lam[2] * b * t), b, t) for (b, t, cs, hn) in bl)
print("\nexample (10,1,3), (lA,lB,lAB)=(+0.2,+0.2,-2): lowest levels", [(round(e, 3), round(b, 3), t) for e, b, t in E[:3]])
