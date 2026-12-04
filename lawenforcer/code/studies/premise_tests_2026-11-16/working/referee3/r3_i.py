"""Referee 3: the valley. chi2c along straight segments between neighbouring exact charged solutions, and between the
known full-fit point and its exact charged solution."""
import r3_common as C
import numpy as np, json
P, R, A, T = C.P, C.R, C.A, C.T
np.set_printoptions(linewidth=220, precision=4)
data, dch = C.datas()
SA = C.jl('pta3_stageA.jsonl'); sols = [q for q in SA if q['sig'] == 1 and not q.get('summary')]
model = R.mk(1)
known = np.asarray(json.loads(open(C.W / 'pta2_posthoc.jsonl').readline())['x'], float)
xk = np.asarray(json.load(open(C.HERE / 'r3_b_polished.json'))['xk'])
def gauge(x, ref):
    """bring x to the family order / sign gauge of ref (swap 0<->1, sign flips, te sign), charged coords only"""
    best = None
    x = np.asarray(x, float)
    for swap in (False, True):
        for p1 in (1, -1):
            for p2 in (1, -1):
                for st in (1, -1):
                    y = x.copy(); h, f, g = y[C.IH].copy(), y[C.IF].copy(), y[C.IG].copy()
                    if swap:
                        h[[0, 1]] = h[[1, 0]]; f[[0, 1]] = f[[1, 0]]; g = np.array([-g[0], g[2], g[1]])
                    g = g * np.array([p1, p2, p1 * p2])
                    y[C.IH], y[C.IF], y[C.IG] = h, f, g; y[C.ITE] *= st
                    d = np.abs(y[C.C13] - ref[C.C13]).max()
                    if best is None or d < best[0]:
                        best = (d, y)
    return best
def c2(x, dat=dch):
    r = T.residuals_batch(model, x[None], dat)[0]; return float(np.sum(r[:13] ** 2))
ref = xk
print('chi2 of the 13 charged pulls along straight segments (t = 0 .. 1 in 10 steps), all in the gauge of the known charged solution')
for k in (15, 6, 34, 59, 120):
    d, y = gauge(sols[k]['x'], ref)
    z = y.copy(); z[C.NU3] = ref[C.NU3]
    seg = [c2(ref + t * (z - ref)) for t in np.linspace(0, 1, 11)]
    print(f'  known charged solution -> kept entry {k} (distance {d:.4f}): {np.array(seg)}')
seg = [c2(xk + t * (known - xk)) for t in np.linspace(0, 1, 11)]
print(f'  known charged solution -> known full-fit point (distance {np.abs(known[C.C13]-xk[C.C13]).max():.3f}): {np.array(seg)}')
# along the two softest singular directions
J13, J = C.jac13(model, xk, dch); U, S, Vt = np.linalg.svd(J13)
for j in (-1, -2, -3):
    row = []
    for a in (-0.5, -0.2, -0.1, -0.03, 0.03, 0.1, 0.2, 0.5):
        y = xk.copy(); y[C.C13] += a * Vt[j]; row.append(c2(y))
    print(f'  along singular direction with s.v. {S[j]:.2f}, steps (-0.5,-0.2,-0.1,-0.03,0.03,0.1,0.2,0.5): {np.array(row)}')
print('  projection of (known - xk) on the singular directions (last = softest):', np.round(Vt @ (known[C.C13] - xk[C.C13]), 3))
