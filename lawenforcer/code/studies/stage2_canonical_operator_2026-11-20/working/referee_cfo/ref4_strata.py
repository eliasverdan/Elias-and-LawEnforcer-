# Referee CFO, script 4: the degenerate Hermitian strata with machine-precision points.
# Script 3's least-squares points were only 1e-9 on the strata and gave tolerance artefacts (odd dimensions); here each
# stratum point is polished (Levenberg-Marquardt to ~1e-15) and kept only if every class of the support has weight
# > 0.03 (points near a smaller support belong to that support's own run).
# EXPECTATION (before running): script 3 reported candidates with a semidefinite charge form in the b+c sector
# (support bp/cs, bs, cp) and with aq/dr, bq/ds added.  Either they survive here with stable even dimensions (then
# "nothing admissible from the metric alone" is NOT closed on the degenerate stratum), or they disappear as artefacts.
# I do not know which; the b+c sector has one invariant rho = beta*gamma/|z3|^2, so it can be settled exactly (part A).
import numpy as np, itertools, sys
from scipy.optimize import least_squares
from ref_common import *
import ref3_reduced as R3   # reuses the referee's own tools (wong, analyse, HB, BLK); prints its output again

np.set_printoptions(precision=5, suppress=True, linewidth=170)
rng = np.random.default_rng(23)
HB, BLK, NAMES, CLS_OF = R3.HB, R3.BLK, R3.NAMES, R3.CLS_OF
member, analyse, admissible = R3.member, R3.analyse, R3.admissible
print("\n================ SCRIPT 4 ================")
ix = {n: i for i, n in enumerate(R3.HBname)}

# helicity of physical modes
CA_, CB_, CJ_, J_, K_ = casimirs(W)
J3h = 1j * J_[2]
kw, _ = null(symbol(SBAR, np.array([-1.0, 0, 0, 1.0])))
h0 = (np.linalg.pinv(kw) @ (1j * SP[3]) @ kw)[0, 0].real
HSGN = -0.5 / h0


def physical(K):
    K = K / np.abs(K).max()
    Em, Am = K[0], K[3]
    Vs, Ws, dV, dW, dVW = R3.wong(Em, Am)
    # V* n W*
    if dVW > 0:
        Nn = R3.kernel(np.hstack([Vs, -Ws]))
        G = R3.orth(Vs @ Nn[:Vs.shape[1], :])
    else:
        G = np.zeros((32, 0), dtype=complex)
    P = np.eye(32) - G @ G.conj().T
    Q = R3.orth(P @ Vs)   # complement of gauge part inside V*
    if Q.shape[1] == 0:
        return [], [], G.shape[1]
    # induced helicity and frequency on the quotient
    def induced(Op):
        X = np.linalg.lstsq(np.hstack([Q, G]), Op @ Q, rcond=None)[0]
        return X[:Q.shape[1], :]
    hel = np.sort(np.round((HSGN * np.linalg.eigvals(induced(J3h))).real, 3))
    # frequency: E psi_dot = -i A psi ; on the quotient E is invertible on Q modulo ...: solve E Q w = A Q
    Eq = Q.conj().T @ Em @ Q; Aq = Q.conj().T @ Am @ Q
    try:
        om = np.sort(np.round(np.linalg.eigvals(np.linalg.solve(Eq, Aq)).real, 3))
    except np.linalg.LinAlgError:
        om = []
    return list(hel), list(om), G.shape[1]


print("A. the b+c sector exactly: K = t*H(bp/cs) + beta*H(bs) + gamma*H(cp)")
B12, B32, B52 = BLK[0.5], BLK[1.5], BLK[2.5]
def blk(x, j):
    return np.tensordot(x, BLK[j], axes=1)
def vec(**kw):
    x = np.zeros(10)
    for k, v in kw.items():
        x[ix[k]] = v
    return x
for beta in (1.0, -1.0, 0.0):
    for gamma in (1.0, -1.0, 0.0):
        if beta == 0 and gamma == 0: continue
        # special t from the 2x2 blocks: det(M(t)) = d0 + d2 t^2
        specials = []
        for j in (0.5, 1.5):
            f = lambda t: np.linalg.det(blk(vec(bp_re=t, bs=beta, cp=gamma), j)).real
            d0 = f(0.0); d2 = f(1.0) - d0
            if abs(d2) > 1e-12 and -d0 / d2 > 1e-12:
                specials.append((j, np.sqrt(-d0 / d2)))
        pts = [("generic t=0.777", 0.777), ("t=0", 0.0)] + [("spin-%s block degenerate, t=%.6f" % (j, t), t) for j, t in specials]
        for name, t in pts:
            K = member(vec(bp_re=t, bs=beta, cp=gamma))
            res = analyse(K)
            hel, om, g = physical(K)
            flag = "  <-- SEMIDEFINITE" if admissible(res) else ""
            print("   beta=%+.0f gamma=%+.0f %-44s -> (phys, sig, gauge) = %s%s" % (beta, gamma, name, res, flag))
            if admissible(res):
                print("        helicities of the physical modes:", hel, " frequencies omega/|k|:", om)
# locate the Dirac-type member of the sector: t where M = E^-1 A squares to 1 on b+c
print("   Dirac-type member in the sector (scan of t for beta*gamma sign combos): residual of M^2 = 1 on the physical space")
for beta, gamma in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
    best = (1e9, None)
    for t in np.linspace(0.05, 6, 1200):
        K = member(vec(bp_re=t, bs=beta, cp=gamma)); K = K / np.abs(K).max()
        Vs, Ws, dV, dW, dVW = R3.wong(K[0], K[3])
        if dV - dVW != 18: continue
        # restrict to b+c: complement of kernel of both
        Q = R3.orth(K[0])   # range of E = b+c directions (E nondegenerate on b+c)
        Eq = Q.conj().T @ K[0] @ Q; Aq = Q.conj().T @ K[3] @ Q
        M = np.linalg.solve(Eq, Aq)
        r = np.abs(M @ M - np.eye(18)).max()
        if r < best[0]: best = (r, t)
    if best[1] is not None:
        K = member(vec(bp_re=best[1], bs=beta, cp=gamma))
        print("      beta=%+d gamma=%+d: min residual %.2e at t=%.4f ; analyse: %s" % (beta, gamma, best[0], best[1], analyse(K)))

print("B. all supports, polished stratum points")
def minors3(M):
    return [np.linalg.det(M[np.ix_(r, c)]) for r in itertools.combinations(range(4), 3) for c in itertools.combinations(range(4), 3)]
def resid(xm, target, mask_idx):
    x = np.zeros(10); x[mask_idx] = xm
    M12, M32, M52 = blk(x, 0.5), blk(x, 1.5), blk(x, 2.5)
    r = []
    if 'h' in target: r.append(np.linalg.det(M12))
    if 'H' in target: r += list(M12.flatten())
    if 't' in target: r.append(np.linalg.det(M32))
    if 'T' in target: r += minors3(M32)
    if 'f' in target: r.append(np.linalg.det(M52))
    r = np.array(r)
    return np.concatenate([r.real, r.imag, [np.linalg.norm(x) - 1.0]])
def classmag(x):
    return [np.linalg.norm([x[i] for i in range(10) if CLS_OF[i] == c]) for c in range(6)]
tally = {}
admiss = {}
for target in ['h', 't', 'ht', 'T', 'hT', 'Ht', 'HT', 'f', 'fh', 'ft']:
    for r in range(1, 7):
        for supp in itertools.combinations(range(6), r):
            mask_idx = [i for i in range(10) if CLS_OF[i] in supp]
            got = 0
            for trial in range(25):
                if got >= 6: break
                x0 = rng.normal(size=len(mask_idx)); x0 /= np.linalg.norm(x0)
                try:
                    sol = least_squares(resid, x0, args=(target, mask_idx), method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
                except Exception:
                    continue
                if np.abs(sol.fun).max() > 1e-12: continue
                x = np.zeros(10); x[mask_idx] = sol.x
                mags = classmag(x)
                if min(mags[c] for c in supp) < 0.03: continue
                # generic rank check: is this target already satisfied by the generic member of the support? then skip (script 3 Y2a covers it)
                xg = np.zeros(10); xg[mask_idx] = rng.normal(size=len(mask_idx)); xg /= np.linalg.norm(xg)
                if np.abs(resid(xg[mask_idx], target, mask_idx)[:-1]).max() < 1e-10: break
                res = analyse(member(x)); got += 1
                key = (tuple(NAMES[i] for i in supp), target, res)
                tally[key] = tally.get(key, 0) + 1
                if admissible(res):
                    admiss.setdefault(key, x.copy())
print("   distinct (support, target, outcome):", len(tally))
odd = [k for k in tally if k[2][0] % 2 == 1]
print("   outcomes with odd physical dimension (would signal residual tolerance artefacts):", len(odd))
bysupp = {}
for (supp, target, res), n in sorted(tally.items()):
    bysupp.setdefault(supp, []).append((target, res, n))
for supp in sorted(bysupp, key=lambda s: (len(s), s)):
    print("   ", list(supp))
    for target, res, n in bysupp[supp]:
        print("        %-3s %s x%d%s" % (target, res, n, "   <-- SEMIDEFINITE" if admissible(res) else ""))
print("C. semidefinite candidates in detail:", len(admiss))
for key, x in admiss.items():
    K = member(x)
    hel, om, g = physical(K)
    print("   support", list(key[0]), "target", key[1], "outcome", key[2])
    print("      coefficients", dict(zip(R3.HBname, np.round(x, 5))))
    print("      helicities", hel, " omega/|k|", om)
np.save("candidates.npy", np.array(list(admiss.values())) if admiss else np.zeros((0, 10)))
