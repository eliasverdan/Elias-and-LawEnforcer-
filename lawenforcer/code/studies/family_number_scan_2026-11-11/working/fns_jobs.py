"""Scoping FNS: the engine jobs (run inside fns_server.py by small stubs in jobs/)."""
import sys, math, json, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
import fns_sm as FS
import fns_eng as FE

EN = FE.EN; HE = FE.HE; G = FE.G
PI = math.pi; K16 = 16 * PI * PI


def _out(OUT, stem):
    n = 1
    while (OUT / f'{stem}_run{n}.json').exists():
        n += 1
    return OUT / f'{stem}_run{n}.json'


# ------------------------------------------------------------------------------------------------ F1, two loop above m_R
def f1_twoloop(R, log, OUT, Ns=range(1, 9)):
    """gauge couplings above m_R(N) with the engine's two-loop gauge terms (GL-C's twoloop.gauge_two_loop_coeffs
    with nfam = N, as glw_lib.Gauge2L), Yukawas at one loop (GL-HS's polynomial form) from C1's values. For each N:
    1/alpha at 1.5e15 and 2.5e15 GeV at one and two loops, and the scale where a gauge coupling reaches sqrt(4 pi)
    (the engine's admissibility line)."""
    W = G.W; TL = W.TL
    S = R.S; C = R.C; hs = R.hs
    tF = np.array([Gm for _, Gm in S.M.fg])
    C1 = FE.c1_boundary()
    res = []
    b3 = dict(FE._ORIG['b']) if FE._ORIG else dict(hs.b)
    for N in Ns:
        p = FS.point(N)
        if not p['ok']:
            res.append(dict(N=N, ok=False)); log(f'N {N}: no SM matching point'); continue
        gd = TL.GaugeData(C.t, C.factor, tF, {0: 4.0, 1: 2.0, 2: 2.0}, nfam=N)
        b, Bm, _ = TL.gauge_two_loop_coeffs(gd, [np.zeros_like(S.M.Ya['f'])])
        bv = np.array([b[f] for f in gd.factors])
        bexp = np.array([b3[k] - 4 / 3 * (N - 3) for k in ('4', 'L', 'R')])
        Y4u = {}
        for s in S.names:
            _, _, y4 = TL.gauge_two_loop_coeffs(gd, [S.M.Ya[s]])
            Y4u[s] = np.array([y4[f] for f in gd.factors])
        f = list(C1['f'])
        if N <= 2:
            f[0] = 0.0
        if N == 1:
            f[1] = 0.0
        fams0 = np.array([[f[i], (C1['y'] if i == 2 else 0.0), (C1['s'] if i == 2 else 0.0)] for i in range(3)])
        v0 = np.concatenate([[p['g0']['4'], p['g0']['L'], p['g0']['R']], fams0.reshape(-1)])
        PY = hs.PY

        def rhs(t, v, loops):
            g = v[:3]; fams = v[3:].reshape(3, 3)
            dg = -bv * g ** 3 / K16
            if loops == 2:
                y4 = sum(Y4u[s] * float((fams[:, j] ** 2).sum()) for j, s in enumerate(S.names))
                dg = dg + g ** 3 * (Bm @ (g * g) - y4) / K16 ** 2
            return np.concatenate([dg, (PY.beta16(fams, g * g) / K16).reshape(-1)])

        def blow(t, v, loops):
            return math.sqrt(4 * PI) - np.abs(v[:3]).max()
        blow.terminal = True
        row = dict(N=N, ok=True, mR=p['mR'], g0=p['g0'], b=bv.tolist(), b_expected=bexp.tolist(), Bm=Bm.tolist())
        for loops in (1, 2):
            sol = solve_ivp(rhs, (math.log(p['mR']), math.log(1e19)), v0, args=(loops,), method='RK45', rtol=1e-9,
                            atol=1e-12, dense_output=True, events=blow)
            tp = float(sol.t_events[0][0]) if len(sol.t_events[0]) else None
            at = {}
            for Lb in (1.5e15, 2.5e15):
                t = math.log(Lb)
                at['%.1e' % Lb] = None if (tp is not None and t >= tp) or t > sol.t[-1] else \
                    [round(float(4 * PI / x ** 2), 3) for x in sol.sol(t)[:3]]
            row[f'loops{loops}'] = dict(mu_alpha1=None if tp is None else math.exp(tp), ainv_at=at)
        res.append(row)
        log(f'N {N}: m_R {p["mR"]:.4e} b {np.round(bv, 4).tolist()} (expected {np.round(bexp, 4).tolist()}) | 1 loop: '
            f'alpha=1 at {row["loops1"]["mu_alpha1"]} 1/a {row["loops1"]["ainv_at"]} | '
            f'2 loop: alpha=1 at {row["loops2"]["mu_alpha1"]} 1/a {row["loops2"]["ainv_at"]}')
        if N == 3:
            g2l = W.Gauge2L(hs.GW)
            log(f'   control: Bm equals glw_lib.Gauge2L at N = 3 to {np.abs(Bm - g2l.Bm).max():.1e}; Bm = '
                f'{np.round(Bm, 4).tolist()}')
    FE.dump(_out(OUT, 'f1_twoloop'), res)
    return res


# ------------------------------------------------------------------------------------------------ F2 / F3 at one N
def amp_scan(R, C1, log, fac=(0.2, 0.4, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0)):
    """RG(a) on a wide grid (used only when GL-HE's own brackets find no root)."""
    rows = []; st = (C1['y'], C1['s'])
    for x in fac:
        a = x * C1['a']
        lf, r = HE.fixed_point(R, HE.c0_L1(R, C1['p'], a * C1['bhat']), 1, *st)
        if lf is None:
            lf, r = HE.fixed_point(R, HE.c0_L1(R, C1['p'], a * C1['bhat']), 1, C1['y'], C1['s'])
        if lf is None:
            rows.append(dict(a=a, fail=str(r))); log(f'    a {a:.5f}: {r}'); continue
        st = (lf['y'], lf['s'])
        rows.append(dict(a=a, RG=lf['RG'], y=lf['y'], s=lf['s'], tb=lf['tb'], Enorm=lf['Enorm']))
        log(f'    a {a:.5f}: RG {lf["RG"]:+.4e} y {lf["y"]:.5f} s {lf["s"]:.5f} tb {lf["tb"]:.4f} |E| {lf["Enorm"]:.5f}')
    return rows


def quick(R, N, log, OUT, Lb=1.5e15, tag='', order=False, base=None, do_untouched=True):
    """N families at C1's boundary. (1) nothing re-tuned: C1's (a, y, s), Lambda_b, Majorana couplings. (2) GL-JN's
    S2a-solved step: (y, s) and the amplitude a re-solved for the third-family Yukawas at m_R(N). GL-JN's record at
    both (ORDER only if order = True)."""
    C1 = FE.c1_boundary() if base is None else base
    st, p = FE.setup(R, N, C1['f'], Lb=Lb)
    out = dict(N=N, Lb=Lb, point={k: p[k] for k in ('mR', 'g0', 'yt', 'yb', 'ytau')}, b=dict(R.hs.b),
               f=[st.fm * x for x in FE.gr.PATS[st.pat]], base={k: C1[k] for k in ('a', 'y', 's')})
    log(f'N {N}: m_R {p["mR"]:.4e} g0 {p["g0"]} yt {p["yt"]:.5f} yb {p["yb"]:.6f} ytau {p["ytau"]:.6f} b {dict(R.hs.b)} '
        f'f {out["f"]} Lambda_b {Lb:.4e}')
    try:
        if do_untouched:
            c0 = HE.c0_L1(R, C1['p'], C1['a'] * C1['bhat'])
            log(' untouched (a, y, s as C1):')
            ru = EN.record(R, c0, 1, C1['y'], C1['s'], do_order=order, log=log)
            out['untouched'] = FE.brief(ru); out['untouched_full'] = ru
            if ru.get('adm'):
                ce = HE.evaluate(R, c0, C1['y'], C1['s'])['gw']['c_e']
                out['untouched']['sph_hess_min'] = FE.sph(R, ce)
            log('   ' + json.dumps(FE.CM.clean({k: v for k, v in out['untouched'].items() if k != 'M'})))
        log(' solved ((y, s) and a for the third-family fit):')
        sol = EN.solve(R, C1['p'], C1['bhat'], 1, C1['a'], C1['y'], C1['s'])
        out['solve'] = {k: v for k, v in sol.items() if k != 'c0'}
        log('   ' + str(out['solve']))
        if 'a' not in sol:
            log('   no root in the brackets of GL-HE; RG(a) on a wide grid:')
            out['amp_scan'] = amp_scan(R, C1, log)
            ok = [q for q in out['amp_scan'] if 'RG' in q]
            for q1, q2 in zip(ok[:-1], ok[1:]):
                if q1['RG'] * q2['RG'] < 0:
                    try:
                        a, ys = HE.solve_amp(R, C1['p'], C1['bhat'], 1, q1['a'], q2['a'], q1['y'], q1['s'])
                    except ValueError as e:
                        log(f'   bracket {q1["a"]:.4f}-{q2["a"]:.4f}: {e}'); continue
                    if a is not None:
                        c0s = HE.c0_L1(R, C1['p'], a * C1['bhat'])
                        lf, r = HE.fixed_point(R, c0s, 1, *ys, tol=1e-11)
                        if lf is not None:
                            sol = dict(a=float(a), y=float(lf['y']), s=float(lf['s']), c0=c0s, RG=float(lf['RG']),
                                       bracket='wide')
                            out['solve_wide'] = {k: v for k, v in sol.items() if k != 'c0'}
                            log('   wide: ' + str(out['solve_wide'])); break
        if 'a' in sol:
            rs = EN.record(R, sol['c0'], 1, sol['y'], sol['s'], do_order=order, log=log)
            out['solved'] = FE.brief(rs); out['solved_full'] = rs
            if rs.get('adm'):
                ce = HE.evaluate(R, sol['c0'], sol['y'], sol['s'])['gw']['c_e']
                out['solved']['sph_hess_min'] = FE.sph(R, ce)
                out['solved']['a'] = sol['a']
            log('   ' + json.dumps(FE.CM.clean({k: v for k, v in out['solved'].items() if k != 'M'})))
    finally:
        FE.restore(R)
    FE.dump(_out(OUT, f'quick_N{N}{tag}'), out)
    return out


# ------------------------------------------------------------------------------------------------ Lambda_b alone
def _solved_base(OUT, N):
    """C1's boundary with (a, y, s) replaced by the solved values of quick_N<N> (latest run)."""
    fs = sorted(OUT.glob(f'quick_N{N}_run*.json'))
    C1 = FE.c1_boundary()
    if not fs:                                            # N = 3: C1 itself
        return C1
    d = json.loads(fs[-1].read_text(encoding='utf-8'))
    s = d.get('solved')
    if s and s.get('adm'):
        C1.update(a=float(s['a']), y=float(s['y']), s=float(s['s']))
    return C1


def lbscan(R, N, log, OUT, lnfac=(-1.5, -1.0, -0.5, 0.5, 1.0, 1.5), tag=''):
    """Lambda_b alone moved, (a, y, s) held at the N-family solved values (so the third-family fit is slightly off;
    a reading to locate the point): k, B, M_h with dK1 at each Lambda_b = 1.5e15 exp(lnfac)."""
    base = _solved_base(OUT, N)
    rows = []
    try:
        for x in lnfac:
            Lb = 1.5e15 * math.exp(x)
            st, p = FE.setup(R, N, base['f'], Lb=Lb)
            c0 = HE.c0_L1(R, base['p'], base['a'] * base['bhat'])
            rec = EN.record(R, c0, 1, base['y'], base['s'], do_order=False, do_iv=False, do_t2=False)
            b = FE.brief(rec); b['Lb'] = Lb; b['lnfac'] = x
            rows.append(b)
            if b.get('adm'):
                log(f'N {N} Lambda_b {Lb:.4e} (ln {x:+.2f}): conv {b["conv"]} k {b["k"]} B {b["B"]:.5e} RG {b["RG"]:+.3e} '
                    f'M_h {b["Mh"]} with dK1 {b["Mh_dK1"]} long-lived {b["long_lived"]} N1 {b["N1"]}')
            else:
                log(f'N {N} Lambda_b {Lb:.4e} (ln {x:+.2f}): inadmissible')
    finally:
        FE.restore(R)
    FE.dump(_out(OUT, f'lbscan_N{N}{tag}'), dict(N=N, base={k: base[k] for k in ('a', 'y', 's')}, rows=rows))
    return rows


def final(R, N, Lb, log, OUT, order=True, sAF=None, tag='_final'):
    """the full GL-JN record (ORDER with 16 random starts and the local-minimum check, dK1, (iv)) at N families with
    Lambda_b = Lb (and, if given, L1's sAF), after GL-JN's S2a-solved step ((y, s) and a re-solved)."""
    base = _solved_base(OUT, N)
    if sAF is not None:
        base['p'] = dict(base['p']); base['p']['sAF'] = float(sAF)
    return quick(R, N, log, OUT, Lb=Lb, tag=tag, order=order, base=base, do_untouched=False)


# ------------------------------------------------------------------------------------------------ GL-JN's S2b (sAF alone)
def s2b(R, N, Lb, log, OUT, order=True, ntrials=10, tag='_s2b'):
    """GL-JN's own S2b step at N families and Lambda_b = Lb: gljn_s2.retune_sAF (imported, not copied) moves L1's sAF
    alone until |M_h (with dK1) - 125| <= 1 GeV with the third-family fit closed, a and (y, s) re-solved at every
    trial; then GL-JN's full record there."""
    import gljn_s2 as S2
    base = _solved_base(OUT, N)
    st, p = FE.setup(R, N, base['f'], Lb=Lb)
    out = dict(N=N, Lb=Lb, point={k: p[k] for k in ('mR', 'g0', 'yt', 'yb', 'ytau')}, b=dict(R.hs.b),
               base={k: base[k] for k in ('a', 'y', 's')}, extra='sAF')
    log(f'N {N}: S2b at Lambda_b {Lb:.5e}; m_R {p["mR"]:.4e}; start a {base["a"]:.6f} y {base["y"]:.6f} s {base["s"]:.6f}')
    try:
        budget = dict(n=ntrials, t_end=time.time() + 5400.0)
        pt, trials = S2.retune_sAF(R, base, 1, log, budget)
        out['sAF_trials'] = [S2._pub(t) for t in trials]
        if pt is None:
            log('  S2b: no sAF in [0.90, 1.10] found within the budget')
            out['success'] = False
        else:
            out['success'] = True; out['sAF'] = pt['sAF']
            sol = pt['_sol']
            rec = EN.record(R, sol['c0'], 1, sol['y'], sol['s'], do_order=order, log=log)
            out['solved'] = FE.brief(rec); out['solved_full'] = rec
            ce = HE.evaluate(R, sol['c0'], sol['y'], sol['s'])['gw']['c_e']
            out['solved']['sph_hess_min'] = FE.sph(R, ce); out['solved']['a'] = sol['a']
            out['solved']['sAF'] = pt['sAF']
            log('   ' + json.dumps(FE.CM.clean({k: v for k, v in out['solved'].items() if k != 'M'})))
            log('   ' + EN.summary(rec))
    finally:
        FE.restore(R)
    FE.dump(_out(OUT, f'final_N{N}{tag}'), out)
    return out


def probe(R, N, Lb, sAFs, start, log, OUT, tag='_probe'):
    """single trials of sAF (post-hoc, chosen by hand from the S2b trend): fit re-solved from 'start' = (a, y, s),
    then GL-JN's record without ORDER."""
    base = _solved_base(OUT, N)
    st, p = FE.setup(R, N, base['f'], Lb=Lb)
    rows = []; cur = dict(start)
    try:
        for x in sAFs:
            pp = dict(base['p']); pp['sAF'] = float(x)
            sol = EN.solve(R, pp, base['bhat'], 1, cur['a'], cur['y'], cur['s'])
            if 'a' not in sol:
                rows.append(dict(sAF=x, fail=str(sol.get('fail')))); log(f'N {N} sAF {x}: no solution {sol.get("fail")}')
                continue
            cur = dict(a=sol['a'], y=sol['y'], s=sol['s'])
            rec = EN.record(R, sol['c0'], 1, sol['y'], sol['s'], do_order=False)
            b = FE.brief(rec); b['sAF'] = x; b['a'] = sol['a']
            ce = HE.evaluate(R, sol['c0'], sol['y'], sol['s'])['gw']['c_e']; b['sph_hess_min'] = FE.sph(R, ce)
            rows.append(b)
            log(f'N {N} Lb {Lb:.3e} sAF {x}: a {sol["a"]:.5f} conv {b["conv"]} k {b["k"]:.4f} M_h {b["Mh"]} dK1 '
                f'{b["Mh_dK1"]} LL {b["long_lived"]} dK1/K {b["dK1_over_K"]} (iv) {b["iv_CW"]} sph {b["sph_hess_min"]:+.4f} '
                f'N1 {b["N1"]} N3 {b["N3"]} N4 {b["N4"]}')
    finally:
        FE.restore(R)
    FE.dump(_out(OUT, f'probe_N{N}{tag}'), dict(N=N, Lb=Lb, rows=rows))
