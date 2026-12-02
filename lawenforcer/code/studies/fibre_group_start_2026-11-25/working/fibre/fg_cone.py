"""Test FG, item 2: START F1 on the null cone at Lambda_b.
V4(Lambda_b) = lam Q2^2 + lamP |P|^4, Q2 = |R|^2 + |L|^2 + |X|^2 - |S|^2 (engine |.|^2 = sum |z|^2).
Tree-flat set: Q2 = 0 and P = 0. On it grad V = 0, V'' = 2 lam (eta n)(eta n)^T (n unit in real coordinates), so
  16 pi^2 beta(n) = 2 lam^2 + 3/2 tr M_V^4(n) - sum_fam tr (M_F M_F^dag)^2(n),   beta = 2 B (GW).
Max/min of beta over the cone (random, structured, L-BFGS with analytic gradient); one-loop depth
-(B/2) exp(-2A/B - 1) Lambda_b^4 maximised (finite-difference L-BFGS from the best starts); unbroken subalgebra.
Usage: py -3.11 -u fg_cone.py [quick]   -> cone_F1.jsonl"""
import sys, json, math, time, hashlib, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import minimize
HERE = pathlib.Path(__file__).resolve().parent
assert hashlib.sha256((HERE / 'PROTOCOL_FG.txt').read_bytes()).hexdigest() == 'd59f177ff9eb49ee55bbabe76134a535d7ef95d70c4e7d264c0c901f86eaf3b2'
sys.path.insert(0, str(HERE))
import fg_rg as R
PI = math.pi; K16 = 16 * PI * PI
QUICK = 'quick' in sys.argv
fo = R.FG('RLPSX', load_fit=False); C = fo.C
mp = np.zeros(C.n, bool)
for nm in ('R', 'L', 'X'): mp |= C.mask(nm)
mm = C.mask('S'); mP = C.mask('P')
ip = np.where(mp)[0]; im = np.where(mm)[0]
Yfull = {s: fo.M.Ya[s] for s in fo.ysn}                        # (n, 16, 16) unit structures

def make(g, fam):
    gv = np.array([g[{0: '4', 1: 'L', 2: 'R'}[f]] for f in C.factor])
    YF = [sum(cp[s] * Yfull[s] for s in fo.ysn) for cp in fam]  # per family (n,16,16)
    def beta_grad(n, lam):
        U = C.t @ n                                            # 21 x n
        M2 = (gv[:, None] * gv[None, :]) * (U @ U.T)
        val = 2 * lam**2 + 1.5 * np.sum(M2 * M2)
        W = M2 * (gv[:, None] * gv[None, :])
        grad = 1.5 * 4 * np.einsum('Aji,Aj->i', C.t, W @ U)
        for Y in YF:
            MF = np.tensordot(n, Y, axes=1); A = MF @ MF.conj().T
            val -= np.real(np.trace(A @ A))
            Z = MF.conj().T @ A                                # M^dag M M^dag
            grad -= 4 * np.real(np.einsum('aij,ji->a', Y, Z))
        return val, grad
    return beta_grad

def cone_point(p, q):
    n = np.zeros(C.n); n[ip] = p / (np.sqrt(2) * np.linalg.norm(p)); n[im] = q / (np.sqrt(2) * np.linalg.norm(q))
    return n

def optimise(bg, lam, sign, p0, q0):
    """maximise (sign=+1) or minimise (sign=-1) beta over the cone."""
    def obj(z):
        p, q = z[:len(ip)], z[len(ip):]
        npn, nqn = np.linalg.norm(p), np.linalg.norm(q)
        n = cone_point(p, q)
        v, gr = bg(n, lam)
        gp = gr[ip]; gq = gr[im]
        ph, qh = p / npn, q / nqn
        dp = (gp - (gp @ ph) * ph) / (np.sqrt(2) * npn); dq = (gq - (gq @ qh) * qh) / (np.sqrt(2) * nqn)
        pen = (npn**2 - 1)**2 + (nqn**2 - 1)**2
        return -sign * v + pen, np.concatenate([-sign * dp + 4 * (npn**2 - 1) * p, -sign * dq + 4 * (nqn**2 - 1) * q])
    z0 = np.concatenate([p0 / np.linalg.norm(p0), q0 / np.linalg.norm(q0)])
    r = minimize(obj, z0, jac=True, method='L-BFGS-B', options=dict(maxiter=5000, gtol=1e-11, ftol=1e-15))
    n = cone_point(r.x[:len(ip)], r.x[len(ip):])
    return bg(n, lam)[0], n

def depth(n, g, fam, lam):
    """one-loop depth at mu = Lambda_b along the cone direction n: returns (A, B, v/Lambda_b, depth/Lambda_b^4)."""
    MV = np.linalg.eigvalsh(C.mass2(n, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        MF = sum(cp[s] * fo.M.ys[s](n) for s in fo.ysn); mf += list(np.linalg.svd(MF, compute_uv=False)**2)
    ms = np.array([2 * lam * (n[mp | mm] @ n[mp | mm])])      # the single massive scalar (radial-to-cone)
    def part(m2, cst, mult):
        m2 = np.asarray(m2); m2 = m2[np.abs(m2) > 1e-14]
        return mult * np.sum(m2**2), mult * np.sum(m2**2 * (np.log(np.abs(m2)) - cst))
    bS, aS = part(ms, 1.5, 1); bV, aV = part(MV, 5 / 6, 3); bF, aF = part(np.array(mf), 1.5, -2)
    Kc = 1 / (64 * PI * PI); A = Kc * (aS + aV + aF); B = Kc * (bS + bV + bF)
    if B <= 0: return A, B, None, 0.0
    return A, B, math.exp(-A / (2 * B) - 0.25), -0.5 * B * math.exp(-2 * A / B - 1)

def make_depth_grad(g, fam, lam):
    """analytic depth and gradient along the cone (scalar part constant for |n| = 1 on the cone)."""
    gv = np.array([g[{0: '4', 1: 'L', 2: 'R'}[f]] for f in C.factor])
    YF = [sum(cp[s] * Yfull[s] for s in fo.ysn) for cp in fam]
    Kc = 1 / (64 * PI * PI)
    def f_parts(m2, cst):
        m2 = np.where(np.abs(m2) > 1e-14, m2, 0.0)
        lg = np.where(m2 > 0, np.log(np.where(m2 > 0, m2, 1.0)), 0.0)
        return m2**2, m2**2 * (lg - cst), 2 * m2, 2 * m2 * (lg - cst) + m2
    def dg(n):
        U = C.t @ n
        M2 = (gv[:, None] * gv[None, :]) * (U @ U.T)
        w, Vv = np.linalg.eigh(M2)
        b, a, db, da = f_parts(w, 5 / 6)
        B = 3 * b.sum(); A = 3 * a.sum(); gB = np.zeros(C.n); gA = np.zeros(C.n)
        # d m_k^2 / dn = 2 (sum_A v_kA g_A t_A)^T (sum_B v_kB g_B t_B n)
        Wk = Vv * gv[:, None]                                     # (A, k)
        TU = np.einsum('Ak,Ai->ki', Wk, U)                        # (k, n): sum_B v_kB g_B (t_B n)
        dm = 2 * np.einsum('Ak,Aji,kj->ki', Wk, C.t, TU)          # (k, n)
        gB += 3 * db @ dm; gA += 3 * da @ dm
        for Y in YF:
            MF = np.tensordot(n, Y, axes=1); H = MF @ MF.conj().T
            w, Uu = np.linalg.eigh(H)
            b, a, db, da = f_parts(w, 1.5)
            B -= 2 * b.sum(); A -= 2 * a.sum()
            # d lam_k = 2 Re u_k^dag Y_a M^dag u_k
            X = MF.conj().T @ Uu                                   # (16, k)
            dl = 2 * np.real(np.einsum('ik,aij,jk->ka', Uu.conj(), Y, X))
            gB -= 2 * db @ dl; gA -= 2 * da @ dl
        ms = 2 * lam
        B += ms**2; A += ms**2 * (math.log(ms) - 1.5)
        A *= Kc; B *= Kc; gA *= Kc; gB *= Kc
        if B <= 0: return 0.0, np.zeros(C.n)
        D = -0.5 * B * math.exp(-2 * A / B - 1)
        gD = D * (gB / B - 2 * gA / B + 2 * A * gB / B**2)
        return D, gD
    return dg

def optimise_depth(dg, p0, q0):
    def obj(z):
        p, q = z[:len(ip)], z[len(ip):]
        npn, nqn = np.linalg.norm(p), np.linalg.norm(q)
        v, gr = dg(cone_point(p, q))
        gp = gr[ip]; gq = gr[im]; ph, qh = p / npn, q / nqn
        dp = (gp - (gp @ ph) * ph) / (np.sqrt(2) * npn); dq = (gq - (gq @ qh) * qh) / (np.sqrt(2) * nqn)
        pen = (npn**2 - 1)**2 + (nqn**2 - 1)**2
        return v * 1e3 + pen, np.concatenate([dp * 1e3 + 4 * (npn**2 - 1) * p, dq * 1e3 + 4 * (nqn**2 - 1) * q])
    z0 = np.concatenate([p0 / np.linalg.norm(p0), q0 / np.linalg.norm(q0)])
    r = minimize(obj, z0, jac=True, method='L-BFGS-B', options=dict(maxiter=4000, gtol=1e-12, ftol=1e-16))
    return cone_point(r.x[:len(ip)], r.x[len(ip):])

def structured(fo):
    lib = R.library(fo); xs = R.sextet_dirs(C); ss = R.sigma_dirs(C)
    plus = {k: v for k, v in list(lib.items()) + list(xs.items()) if np.allclose(v[mm | mP], 0) and np.linalg.norm(v[mp]) > 0.5}
    out = {}
    for a, u in plus.items():
        for b, w in ss.items():
            out[f'{a}(+){b}'] = (u + w) / np.sqrt(2)
    return out

out = open(HERE / 'cone_F1.jsonl', 'a', encoding='utf-8')
F05 = R.gr.fit_F(0.5); NOY = dict(family='noY', sin2=None, y=R.gr.YT, s=0.0)
PATTERNS = [(0.5681, 'D'), (0.3, 'D'), (1e-5, 'S')]
T0 = time.time()
for lam in ((1.0,) if QUICK else (1.0, 0.1)):
    for fmax, pat in (PATTERNS[:1] if QUICK else PATTERNS):
        for fit in ((F05,) if QUICK else (F05, NOY)):
            t0 = time.time()
            fam0 = [{'f': fmax * R.PATS[pat][i], 'y': fit['y'] if i == 2 else 0.0, 's': fit['s'] if i == 2 else 0.0} for i in range(3)]
            su = fo.run_up(R.G0, fam0, 1e16)
            g, fam = fo.unpack(su.sol(math.log(1e16)))
            bg = make(g, fam)
            rec = dict(lam=lam, fmax=fmax, pattern=pat, fit=fit['family'], admissible=bool(su.admissible), g=g, fam3=fam[2])
            rng = np.random.default_rng(5)
            x = rng.normal(size=C.n); d = rng.normal(size=C.n); h = 1e-5
            fd = (bg(x + h * d, lam)[0] - bg(x - h * d, lam)[0]) / (2 * h)
            rec['grad_check'] = float(abs(fd - bg(x, lam)[1] @ d) / abs(fd))    # (scalar term is constant: excluded by design)
            # (i) random cone directions
            vals = []
            for _ in range(300 if QUICK else 3000):
                n = cone_point(rng.normal(size=len(ip)), rng.normal(size=len(im))); vals.append(bg(n, lam)[0])
            vals = np.array(vals) / K16
            rec['random'] = dict(n=len(vals), max=float(vals.max()), min=float(vals.min()), frac_positive=float((vals > 0).mean()))
            # (ii) structured
            st = {k: bg(n, lam)[0] / K16 for k, n in structured(fo).items()}
            rec['structured_max'] = max(st.items(), key=lambda z: z[1]); rec['structured_min'] = min(st.items(), key=lambda z: z[1])
            rec['structured_D5'] = {k: v for k, v in st.items() if k.startswith('D5_R(+)')}
            rec['structured_X'] = {k: v for k, v in st.items() if k.startswith('X_')}
            # (iii) L-BFGS max and min
            starts = [(rng.normal(size=len(ip)), rng.normal(size=len(im))) for _ in range(8 if QUICK else 30)]
            for k, n in list(structured(fo).items())[:: (6 if QUICK else 2)]:
                starts.append((n[ip] + 1e-3 * rng.normal(size=len(ip)), n[im] + 1e-3 * rng.normal(size=len(im))))
            mx = []; mn = []
            for p0, q0 in starts:
                mx.append(optimise(bg, lam, +1, p0, q0)); mn.append(optimise(bg, lam, -1, p0, q0))
            mx.sort(key=lambda z: -z[0]); mn.sort(key=lambda z: z[0])
            bmax, nmax = mx[0]; bmin, nmin = mn[0]
            rec['beta_max'] = bmax / K16; rec['beta_min'] = bmin / K16; rec['n_starts'] = len(starts)
            rec['beta_max_top5'] = [float(z[0] / K16) for z in mx[:5]]
            rec['argmax_info'] = R.orbit_info(fo, nmax); rec['argmin_info'] = R.orbit_info(fo, nmin)
            A, B, vrat, dep = depth(nmax, g, fam, lam)
            rec['argmax_AB'] = dict(A=A, B=B, beta_over_2B=bmax / K16 / (2 * B), v_over_Lb=vrat, depth=dep)
            # (iv) one-loop depth maximised (finite-difference L-BFGS) from the best max-beta solutions
            dgf = make_depth_grad(g, fam, lam)
            nt = mx[0][1]; dtest = rng.normal(size=C.n); dtest[~(mp | mm)] = 0; h = 1e-6
            fdd = (dgf(nt + h * dtest)[0] - dgf(nt - h * dtest)[0]) / (2 * h)
            rec['depth_checks'] = dict(analytic_vs_depth=float(abs(dgf(nt)[0] - depth(nt, g, fam, lam)[3]) / abs(depth(nt, g, fam, lam)[3])),
                                       grad_rel=float(abs(fdd - dgf(nt)[1] @ dtest) / max(abs(fdd), 1e-300)))
            best = None
            dstarts = [(nn[ip], nn[im]) for _, nn in mx[: (2 if QUICK else 6)]] + \
                      [(rng.normal(size=len(ip)), rng.normal(size=len(im))) for _ in range(2 if QUICK else 6)]
            for p0, q0 in dstarts:
                nd = optimise_depth(dgf, p0, q0); dd = depth(nd, g, fam, lam)
                if best is None or dd[3] < best[1][3]: best = (nd, dd)
            nd, (A2, B2, v2, d2) = best
            rec['deepest'] = dict(A=A2, B=B2, v_over_Lb=v2, depth=d2, beta=float(bg(nd, lam)[0] / K16), info=R.orbit_info(fo, nd),
                                  MV_over_Lb=(np.sqrt(np.clip(np.linalg.eigvalsh(C.mass2(nd, {0: g['4'], 1: g['L'], 2: g['R']})), 0, None)) * (v2 or 0)).tolist())
            np.save(HERE / f'cone_dir_{lam}_{pat}{fmax}_{fit["family"]}.npy', np.stack([nmax, nmin, nd]))
            rec['sec'] = round(time.time() - t0, 1)
            out.write(json.dumps(rec, default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o)) + '\n'); out.flush()
            print(f"F1 lam {lam} {pat} {fmax} {fit['family']}: beta on cone [{rec['beta_min']:+.4e}, {rec['beta_max']:+.4e}] "
                  f"(random [{rec['random']['min']:+.3e}, {rec['random']['max']:+.3e}], positive {rec['random']['frac_positive']:.3f}); "
                  f"argmax {rec['argmax_info']}; deepest v/Lb {v2} depth {d2:.3e} info {rec['deepest']['info']} ({rec['sec']} s)", flush=True)
print(f'done in {time.time() - T0:.0f} s')
