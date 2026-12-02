"""Referee checks 2 and 4: my own zero search (Levenberg-Marquardt on the reduced system, Newton polish) and flow
search (BDF), on the engine's quartic beta function. Not QFP's solver (hybr + lm, LSODA) and not its start law alone.
Usage: python ref_solve.py P1            Part A cross-check at P1, K-pos and a positive control for the flows
       python ref_solve.py reach <json>  zero search at the coupling sets listed in <json>"""
import sys, json, time, math
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import solve_ivp
from scipy.linalg import null_space
from ref_lib import Ref, G0, Y3, fam_of, margin
sys.stdout.reconfigure(encoding='utf-8')
r = Ref(); K = r.K; n = r.n
P = lambda *a: print(*a, flush=True)
PT = np.array(r.w.Pm).T
Q = {'E': null_space(PT - np.eye(K), rcond=1e-9), 'F': np.eye(K)}
pq = np.array(r.w.pq)
Q['E0'] = null_space(np.vstack([PT - np.eye(K), np.diag((pq != 0).astype(float))]), rcond=1e-9)
_rng = np.random.default_rng(3); _pts = [_rng.normal(size=n) for _ in range(90)]
cN = np.linalg.lstsq(np.array([r.p(x) for x in _pts]), np.array([(x @ x) ** 2 / 4 for x in _pts]), rcond=None)[0]
nN = float(np.linalg.norm(cN))


def reduced(W, s, d):
    Qw = Q[W]; GW = np.einsum('mkl,mi,kj,lh->ijh', r.Gs, Qw, Qw, Qw, optimize=True)
    DW = Qw.T @ (d[:, None] * Qw); sW = Qw.T @ s
    FW = lambda x: 0.5 * np.einsum('ijh,j,h->i', GW, x, x) + DW @ x + sW
    JW = lambda x: np.einsum('ijh,h->ij', GW, x) + DW
    res_s = np.linalg.norm(s - Qw @ sW) / max(np.linalg.norm(s), 1e-300)
    Xd = d[:, None] * Qw; res_d = np.linalg.norm(Xd - Qw @ (Qw.T @ Xd)) / max(np.linalg.norm(Xd), 1e-300)
    # invariance of the quadratic part: Gm(Qx, Qy) stays in W
    x = np.random.default_rng(1).normal(size=Qw.shape[1]); v = np.einsum('mkl,k,l->m', r.Gs, Qw @ x, Qw @ x)
    res_q = np.linalg.norm(v - Qw @ (Qw.T @ v)) / np.linalg.norm(v)
    return FW, JW, max(res_s, res_d, res_q)


def search(W, s, d, nstarts, seed, wide=True):
    FW, JW, inv = reduced(W, s, d); dim = Q[W].shape[1]; ns = float(np.linalg.norm(s))
    rng = np.random.default_rng(seed); zeros = []; nconv = 0; best_res = np.inf; finals = []
    for k in range(nstarts):
        v = rng.normal(size=dim); v /= np.linalg.norm(v)
        if wide and k % 2:
            x0 = 10 ** rng.uniform(-3.0, 1.5) * v                 # absolute scale, wider than QFP's law
        else:
            x0 = nN * 10 ** rng.uniform(-3.0, 0.5) * v            # QFP's law
        sol = least_squares(FW, x0, jac=JW, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
        x = sol.x
        for _ in range(6):                                        # Newton polish
            try:
                x2 = x - np.linalg.solve(JW(x), FW(x))
            except np.linalg.LinAlgError:
                break
            if np.linalg.norm(FW(x2)) < np.linalg.norm(FW(x)): x = x2
            else: break
        res = np.linalg.norm(FW(x)); finals.append(res); best_res = min(best_res, res)
        if res <= 1e-10 * (ns + np.linalg.norm(x)):
            nconv += 1
            if not any(np.linalg.norm(x - z) <= 1e-6 * (np.linalg.norm(x) + np.linalg.norm(z)) for z in zeros):
                zeros.append(x)
    return zeros, nconv, best_res, inv, np.array(finals)


def stab(c, d, W):
    Qw = Q[W]; ev = np.linalg.eigvals(Qw.T @ (np.einsum('mkl,l->mk', r.Gs, c) + np.diag(d)) @ Qw)
    tol = 1e-8 * np.abs(ev).max()
    return int((ev.real <= tol).sum()), float(ev.real.min()), float(ev.real.max())


def flows(W, s, d, nflows, seed, sign=-1.0, starts=None, smax=20.0):
    FW, JW, _ = reduced(W, s, d); dim = Q[W].shape[1]; ns = float(np.linalg.norm(s))
    rng = np.random.default_rng(seed); cnt = {'CONVERGED': 0, 'RUNAWAY': 0, 'UNCONVERGED': 0}; ends = []; recs = []
    cap = lambda sg, x: np.linalg.norm(x) - 1e3 * nN
    cap.terminal = True
    for k in range(nflows):
        if starts is None:
            v = rng.normal(size=dim); v /= np.linalg.norm(v); x0 = nN * 10 ** rng.uniform(-3.0, 0.5) * v
        else:
            x0 = starts[k]
        sol = solve_ivp(lambda sg, x: sign * FW(x), (0.0, smax), x0, method='BDF', rtol=1e-8, atol=1e-11 * nN, events=cap,
                        jac=lambda sg, x: sign * JW(x))
        xe = sol.y[:, -1]
        if sol.status == 1: word = 'RUNAWAY'
        elif np.linalg.norm(FW(xe)) <= 1e-7 * (ns + np.linalg.norm(xe)): word = 'CONVERGED'
        else: word = 'UNCONVERGED'
        cnt[word] += 1; ends.append(xe); recs.append((x0, xe, float(sol.t[-1]), word))
    return cnt, ends, recs


def report_zeros(tag, W, zeros, d):
    rows = []
    for x in zeros:
        c = Q[W] @ x; nu, lo, hi = stab(c, d, W)
        inE = np.linalg.norm(PT @ c - c) <= 1e-8 * np.linalg.norm(c)
        nuE = stab(c, d, 'E')[0] if inE else None
        rows.append(dict(c=c.tolist(), norm=float(np.linalg.norm(c)), n_unstable=nu, min_re=lo, max_re=hi, in_E=bool(inE), n_unstable_E=nuE))
    rows.sort(key=lambda z: (z['n_unstable'], z['norm']))
    hist = {}
    for z in rows: hist[z['n_unstable']] = hist.get(z['n_unstable'], 0) + 1
    P(f'   {tag} {W}: distinct zeros {len(rows)}; by number of unstable directions (0 = infrared-stable) {dict(sorted(hist.items()))}')
    return rows


if sys.argv[1] == 'P1':
    t0 = time.time(); out = {}
    g, fam = dict(G0), fam_of(0.5, 'D'); s, d = r.sd(g, fam)
    P(f'|cN| = {nN:.4f}; |s| = {np.linalg.norm(s):.4f}; d in [{d.min():.3f}, {d.max():.3f}]; dims E0 {Q["E0"].shape[1]}, E {Q["E"].shape[1]}')
    # certificate lower bound on |F|: |F(c)| >= m / |p| for the best direction of ref_scan (recomputed here for a fresh direction)
    rngd = np.random.default_rng(777); bestb = 0.0
    for i in range(300):
        x = rngd.normal(size=n); x /= np.linalg.norm(x); pp = r.p(x); m, _, _ = margin(r.A_fit(pp), pp * d, float(pp @ s))
        if m is not None: bestb = max(bestb, m / np.linalg.norm(pp))
    P(f'certificate bound from 300 fresh directions: |F(c)| >= max m/|p| = {bestb:.4f} for every real c')
    for W, ns_ in (('E0', 400), ('E', 800), ('F', 300)):
        zeros, nconv, best_res, inv, finals = search(W, s, d, ns_, 4242 + len(W))
        P(f'P1 {W}: invariance residual {inv:.1e}; {ns_} starts: converged {nconv}, distinct zeros {len(zeros)}; lowest |F| reached {best_res:.4f} '
          f'(median {np.median(finals):.4f}); certificate bound {bestb:.4f}')
        out[f'P1_{W}'] = dict(starts=ns_, converged=nconv, zeros=len(zeros), best_res=float(best_res))
    # flows towards the infrared, and the certificate's rate along them
    rngd = np.random.default_rng(778); x = rngd.normal(size=n); x /= np.linalg.norm(x); pp = r.p(x)
    mdir, _, _ = margin(r.A_fit(pp), pp * d, float(pp @ s))
    cnt, ends, recs = flows('E', s, d, 300, 99)
    viol = 0; slow = np.inf
    for x0, xe, sg, word in recs:
        drop = pp @ (Q['E'] @ (x0 - xe)); slow = min(slow, drop / sg / mdir); viol += drop < mdir * sg * (1 - 1e-6)
    P(f'P1 E: 300 flows towards the infrared (BDF): {cnt}; drop of V(phi) per unit sigma over the bound m = {mdir:.4f}: lowest ratio {slow:.3f}, violations {viol}')
    sg_end = np.array([x_[2] for x_ in recs])
    P(f'    sigma at the cap |c| = 1e3 |cN|: median {np.median(sg_end):.3f}, largest {sg_end.max():.3f} (in e-folds: x 16 pi^2 = {np.median(sg_end) * 157.9:.0f}, {sg_end.max() * 157.9:.0f})')
    out['P1_flows'] = dict(cnt=cnt, slow=float(slow), viol=int(viol))
    # K-pos: source 1e-3 s
    s1 = 1e-3 * s
    for W, ns_ in (('E0', 300), ('E', 300), ('F', 300)):
        zeros, nconv, best_res, inv, finals = search(W, s1, d, ns_, 5151 + len(W))
        xp = Q[W].T @ (-s1 / d); near = min(np.linalg.norm(z - xp) / np.linalg.norm(xp) for z in zeros) if zeros else None
        rows = report_zeros('K-pos (source 1e-3 s)', W, zeros, d)
        P(f'      converged {nconv} of {ns_}; nearest to -s/d at relative distance {near}; infrared-stable {sum(z["n_unstable"] == 0 for z in rows)}; '
          f'ultraviolet-stable (all eigenvalues negative) {sum(z["n_unstable"] == Q[W].shape[1] for z in rows)}')
        out[f'Kpos_{W}'] = dict(converged=nconv, zeros=len(rows), near=near, stable=sum(z['n_unstable'] == 0 for z in rows))
        if W == 'E':
            # positive control for the flow classifier: the zero near -s/d is ultraviolet-stable; the reversed flow must converge to it
            z0 = min(zeros, key=lambda z: np.linalg.norm(z - xp)); rngc = np.random.default_rng(8)
            st = [z0 * (1 + 0.3 * rngc.normal(size=len(z0))) for _ in range(40)]
            cnt, ends, recs = flows('E', s1, d, 40, 0, sign=+1.0, starts=st, smax=20.0)
            hit = sum(np.linalg.norm(e - z0) <= 1e-5 * np.linalg.norm(z0) for e in ends)
            cnt2, _, _ = flows('E', s1, d, 40, 0, sign=-1.0, starts=st, smax=20.0)
            P(f'      flow control: from 40 starts within 30 % of the zero near -s/d, the reversed (ultraviolet) flow gives {cnt}, {hit} ending on that zero; '
              f'the infrared flow gives {cnt2}')
            out['flow_control'] = dict(uv=cnt, hit=int(hit), ir=cnt2)
    json.dump(out, open('ref_solve_P1.json', 'w'))
    P('sec', round(time.time() - t0, 1))

elif sys.argv[1] == 'reach':
    t0 = time.time(); sets = json.load(open(sys.argv[2])); out = []
    D = np.load('ref_scan_dirs.npz', allow_pickle=True); Pm = D['Pm']; kind = D['kind']
    for it in sets:
        g = it['g']; fam = it['fam']; shift = it.get('shift', 0.0)
        s, d = r.sd(g, fam); d = d + shift
        rec = dict(tag=it['tag'], g=g, fam=fam, shift=shift, W={})
        P(f"{it['tag']}: g {g}; f {[round(x['f'], 3) for x in fam]}; y {[round(x['y'], 3) for x in fam]}; shift {shift}; |s| {np.linalg.norm(s):.3f}; d in [{d.min():.2f}, {d.max():.2f}]")
        for W, ns_ in (('E', it.get('nE', 600)), ('F', it.get('nF', 200))):
            if ns_ == 0: continue
            zeros, nconv, best_res, inv, finals = search(W, s, d, ns_, 777 + len(W))
            rows = report_zeros(it['tag'], W, zeros, d)
            P(f'      invariance {inv:.1e}; converged {nconv} of {ns_}; lowest |F| reached {best_res:.3e}')
            for z in rows[:3]:
                c = np.array(z['c']); V = Pm @ c
                P(f"      zero: |c| {z['norm']:.4f} (|c|/|cN| {z['norm'] / nN:.3f}); unstable {z['n_unstable']} (in E: {z['n_unstable_E']}); Re eigenvalues {z['min_re']:.3f} to {z['max_re']:.3f}; "
                  f"V on my {len(Pm)} directions: min {V.min():+.4f} ({kind[int(np.argmin(V))]}), max {V.max():+.4f}")
            if rows and W == 'E':
                cnt, ends, recs = flows('E', s, d, 60, 5)
                P(f'      60 infrared flows in E: {cnt}')
                rec['flows'] = cnt
            rec['W'][W] = dict(starts=ns_, converged=nconv, best_res=float(best_res), zeros=rows)
        out.append(rec)
    json.dump(out, open(sys.argv[2].replace('.json', '_out.json'), 'w'))
    P('sec', round(time.time() - t0, 1))
