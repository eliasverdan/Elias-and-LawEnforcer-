"""Extra adversarial check (rg_report.txt weakness 7 at two loops): depth of the one-loop radiative minimum along
fixed directions at mu* (the D5 first-flat scale), with one-loop and with two-loop running.
Along a unit direction n: V_eff = phi^4 [V4(n; mu*) + A(n) + B(n) ln(phi^2/mu*^2)], radial minimum of depth
(B/2) mu*^4 exp(-1 - 2 (V4 + A)/B) (B > 0). The one-loop CW functions A, B are the same assembly as GL-C's cw_AB.
Directions: the library plus 39 structured random directions (59 in all) -- a finite list, not a search.
Usage: py -3.11 depth2L.py > depth2L_run2.log   (depth2L.log is run 1, whose runner-up column listed near-D5 random
directions; run 2 restricts the runner-up to the named symmetric directions)"""
import sys, math, time
import numpy as np
import tl_paths
import tl_common as T

sys.stdout.reconfigure(encoding='utf-8')
m = T.model(); poly = T.Poly(); w = m.w; C = m.C; B = w.M.B
lib = T.library(C)
rng = np.random.default_rng(99)
for nm, x in T.structured_starts(C, rng, 3):
    lib[f's:{nm}#{len(lib)}'] = x
names = list(lib); X = np.array([lib[k] for k in names]); IV = np.array([B.val(x) for x in X])
HESS = [np.array(B.hess(x)) for x in X]
PI = math.pi

def AB(c, g, fam, i):
    x = X[i]
    ms = np.linalg.eigvalsh(np.tensordot(c, HESS[i], axes=1))
    MV = np.linalg.eigvalsh(C.mass2(x, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        MF = cp['f'] * w.M.ys['f'](x) + cp['y'] * w.M.ys['y'](x)
        mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
    mf = np.array(mf)
    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-14]
        return mult * np.sum(m2 ** 2), mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
    bS, aS = part(ms, 1.5, 1); bV, aV = part(MV, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
    Kc = 1 / (64 * PI * PI)
    return Kc * (aS + aV + aF), Kc * (bS + bV + bF), float(ms.min())

POINTS = [(Lb, lam, pat, fm) for Lb in (1e16, 1e17) for lam in (1.0, 0.3, 0.1, 0.03, 0.01)
          for (pat, fm) in (('D', 0.3), ('D', 0.5681), ('S', 1e-5))]
print(f"{'Lambda_b':>8s} {'lamN':>5s} {'pat':>9s} {'mode':>4s} | {'mu*':>10s} {'B(D5)':>9s} | deepest direction on the list (depth / depth(D5)) | runner-up among non-D5")
iD5 = names.index('D5 (R rank-1)')
for (Lb, lam, pat, fm) in POINTS:
    for mode in ('1L', '2L'):
        tb = math.log(Lb); tlo = math.log(T.MR) - 3
        gy = T.GY(m, T.fam0_of(fm, pat), loops=(2 if mode == '2L' else 1), t_hi=tb + 1e-9, t_lo=tlo)
        fl = T.Flow(m, gy, lam * w.cN, tb, tlo, two=(mode == '2L'), poly=poly)
        ts, name = T.first_flat(fl, IV, names)
        cs = fl.c(ts); g, fam = gy.at(ts)
        A5, B5, _ = AB(cs, g, fam, iD5)
        out = []
        for i in range(len(names)):
            A_, B_, msmin = AB(cs, g, fam, i)
            v4 = IV[i] @ cs
            if B_ <= 0:
                continue
            lnr = math.log(B_ / B5) - 2 * (v4 + A_) / B_ + 2 * A5 / B5
            out.append((lnr, names[i], T.is_D5(C, X[i])))
        out.sort(reverse=True)
        best = out[0]
        # runner-up among the NAMED (symmetric) directions only: random structured directions close to the D5 orbit are
        # trivially almost as deep as D5 and are not competitors (run 1 listed them; see t2_depthdebug.py)
        non = [o for o in out if not o[2] and not o[1].startswith('s:')]
        print(f'{Lb:8.0e} {lam:5.2f} {pat + " " + format(fm, "g"):>9s} {mode:>4s} | {math.exp(ts):10.4e} {B5:9.3e} | '
              f'{"D5" if best[2] else best[1][:46]:46s} ({math.exp(min(best[0], 50)):.3g}) | {non[0][1][:40]} ({math.exp(min(non[0][0], 50)):.3g})'
              f'{"; first-flat on the list: " + name if not T.is_D5(C, lib[name]) else ""}', flush=True)
