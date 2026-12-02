"""Task B break tests at (Lambda_b = 1e16, lambda_N = 1 and 0.1, pattern D), one loop (control against rg_report.txt
T4a / T4b) and two loops:
 (i)  critical Majorana coupling f_max(m_R) (three equal families) above which D5 is no longer the first flat direction;
 (ii) critical size of a negative Delta.Delta-type quartic, V4(Lambda_b) = lambda_N N^2 - eps P9,
      P9 = sum_{a,b} |tr_colour(R_a R_b^+)|^2-type invariant of rg_report T4b (rg basis elements 2 + 7: vanishes on
      D5, equals N^2 on colour-rank-1 x SU(2) identity), pattern D f = 0.3.
Method (as rg_report): first-flat detection on a ~60-direction library, D5 tangent Hessian at its crossing; bisection;
global-search verification at the last good and first bad value (library enlarged and bisection repeated if the
search finds something lower at the last good value).
Usage: py -3.11 taskB_break.py <f|p9> <lamN> <1L|2L>  -> taskB_break_<...>.json"""
import sys, math, time, json
import numpy as np
import tl_paths
import glc_common as G
import tl_common as T

sys.stdout.reconfigure(encoding='utf-8')
kind = sys.argv[1]; lamN = float(sys.argv[2]); mode = sys.argv[3]
Lb = 1e16
t0 = time.time()
m = T.model(); poly = T.Poly(); w = m.w; C = m.C; B = w.M.B
EPS = np.array([[0.0, 1.0], [-1.0, 0.0]])

def P9(p):
    tot = 0.0
    for X in ('R', 'L'):
        H = C.tensor(p, X)
        Hp = np.einsum('aEbF,eE,fF->aebf', H, EPS, EPS)
        tot += np.real(np.einsum('aebf,agbh,cedf,cgdh->', H, H.conj(), Hp, Hp.conj()))
    return tot

cP9 = w.expand(P9)
chk = max(abs(cP9 @ B.val(p) - P9(p)) for p in w._pts[:5])
lib = T.library(C)
rng = np.random.default_rng(99)
for nm, x in T.structured_starts(C, rng, 3):
    lib[f's:{nm}#{len(lib)}'] = x
print(f'P9 expansion check {chk:.1e}; in 13-dim subspace: {np.linalg.norm(cP9 - poly.U @ (poly.U.T @ cP9)):.1e}; '
      f'P9/N^2 on D5 {P9(lib["D5 (R rank-1)"]) * 4:.3e}, on colour-rank1 x identity {P9(lib["R colour-rank1 x su2 identity"]) * 4:.6f}; '
      f'library {len(lib)} directions', flush=True)


def probe(fm, eps, lib):
    names = list(lib); IV = np.array([B.val(lib[k]) for k in names])
    fam0 = T.fam0_of(fm, 'D'); tb = math.log(Lb); tlo = math.log(T.MR) - 14.0
    gy = T.GY(m, fam0, loops=(2 if mode == '2L' else 1), t_hi=tb + 1e-9, t_lo=tlo)
    if not gy.ok:
        return dict(status='gauge/Yukawa run failed')
    c0 = lamN * w.cN - eps * cP9
    v0 = IV @ c0
    if v0.min() <= 0:
        return dict(status='start not positive', first=names[int(np.argmin(v0))])
    fl = T.Flow(m, gy, c0, tb, tlo, two=(mode == '2L'), poly=poly)
    ts, name = T.first_flat(fl, IV, names)
    if ts is None:
        return dict(status=f'no crossing down to mu = {math.exp(fl.t_end):.2e} (blew up: {fl.blew})')
    d5 = bool(T.is_D5(C, lib[name]))
    r = dict(status='ok', t=ts, mu=math.exp(ts), first=name, d5=d5, saddle=False, fl=fl, gy=gy, desc=T.fmt(C, lib[name]))
    if d5:
        wt, v = T.tangent_hessian(m, fl.c(ts), lib[name])
        hs = T.hess_summary(wt); r['hess'] = hs
        if hs['nneg'] > 0 and hs['min'] < -1e-7 * max(1.0, np.abs(wt).max()):
            r['saddle'] = True
    return r

def good(r):
    return r['status'] == 'ok' and r['d5'] and not r['saddle']

def verify(r, lib, seed=0):
    cs = r['fl'].c(r['t'])
    res = T.global_search(m, cs, lib, n_random=14, n_each=1, seed=seed)
    if res[0][0] < -1e-7 * max(np.abs(cs).max(), 1e-6):
        key = f'found#{len(lib)}({res[0][1]})'; lib[key] = res[0][2]
        return key, res
    return None, res

def strip(r):
    return {k: v for k, v in r.items() if k not in ('fl', 'gy')}

def bisect(fn, lo, hi, rel, linear=False):
    rlo = fn(lo); rhi = fn(hi)
    print(f'   bracket ends: lo {lo:.5f} -> {"good" if good(rlo) else "BAD"} ({rlo["status"]} {rlo.get("first", "")}); '
          f'hi {hi:.5f} -> {"good" if good(rhi) else "BAD"} ({rhi["status"]} {rhi.get("first", "")})', flush=True)
    if not good(rlo) or good(rhi):
        return lo, hi, rlo, rhi, False
    while (hi - lo) / hi > rel:
        mid = 0.5 * (lo + hi)
        r = fn(mid)
        print(f'   {mid:.5f}: {"good" if good(r) else "BAD"}; {r["status"]} mu* {r.get("mu", float("nan")):.3e} first {r.get("first", "")}'
              f'{" SADDLE" if r.get("saddle") else ""}', flush=True)
        if good(r): lo, rlo = mid, r
        else: hi, rhi = mid, r
    return lo, hi, rlo, rhi, True

out = dict(kind=kind, lamN=lamN, mode=mode, Lb=Lb)
for attempt in range(4):
    if kind == 'f':
        lo, hi, rlo, rhi, ok = bisect(lambda f: probe(f, 0.0, lib), 0.80, 1.15, 0.008)
    else:
        lo, hi, rlo, rhi, ok = bisect(lambda e: probe(0.3, e, lib), 0.0, 0.08 if lamN >= 0.5 else 0.06, 0.02)
    if not ok:
        out['fail'] = 'bracket not valid'; break
    key, res = verify(rlo, lib, seed=attempt)
    if key is None:
        out['verified_last_good'] = True
        out['last_good_frac_D5'] = float(np.mean([T.is_D5(C, x) for _, _, x, _ in res]))
        non = [(v, T.fmt(C, x)) for v, _, x, gn in res if not T.is_D5(C, x) and gn < 1e-6]
        out['last_good_best_nonD5'] = non[0] if non else None
        break
    print(f'   global search at the last good value found a lower direction ({T.fmt(C, lib[key])}); library enlarged, repeating', flush=True)
out.update(lo=lo, hi=hi, last_good=strip(rlo), first_bad=strip(rhi))
if rhi.get('status') == 'ok':
    # what is lowest just below the bad crossing
    resb = T.global_search(m, rhi['fl'].c(rhi['t'] - 0.02), lib, n_random=14, n_each=1, seed=7)
    out['first_bad_below'] = dict(V=float(resb[0][0]), desc=T.fmt(C, resb[0][2]), D5=bool(T.is_D5(C, resb[0][2])))
print(f'RESULT {kind} lamN {lamN} {mode}: critical in [{lo:.5f}, {hi:.5f}]' + (f' (|eps|/lamN in [{lo / lamN:.4f}, {hi / lamN:.4f}])' if kind == 'p9' else '')
      + f'; last good: mu* {rlo.get("mu", float("nan")):.3e}; first bad: {rhi.get("status")} first {rhi.get("first", "")} '
      f'{"SADDLE " if rhi.get("saddle") else ""}{rhi.get("desc", "")}; below bad crossing: {out.get("first_bad_below")}; '
      f'verified {out.get("verified_last_good", False)}; {time.time() - t0:.0f} s', flush=True)
json.dump(out, open(tl_paths.HERE / f'taskB_break_{kind}_lam{lamN:g}_{mode}.json', 'w'), indent=1,
          default=lambda o_: o_.tolist() if hasattr(o_, 'tolist') else str(o_))
