"""Test GL-C, C2 (decisive; protocol working/GLC_PROTOCOL.txt s.3.3-3.6): higher orders at a strong-coupling limit point.
Usage: python c2_higher.py <label> > c2_higher_<label>_run<N>_output.txt ; writes c2_out/<label>.json.
Labels: D_c, S_c, H_c (R3 cases at their M1-window centre), D_hi ((0.5681, D) at L_hi): runs R0, Rb, Rac (+ attribution),
Rabc (iterated), Rabc3, (d). D_c_l05, D_c_l2: (0.5681, D) at its centre with lambda_1 = 0.5 or 2, Rabc first order.
Windows are read from c1_scan_out/worker*.json (C1)."""
import sys, math, json, time, glob
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
import glc_common as G
import twoloop as TL

H = G.assert_frozen()
print('frozen protocol prefix sha256', H, flush=True)
label = sys.argv[1]
CASE = {'D': (0.5681, 'D'), 'S': (0.5681, 'S'), 'H': (1e-5, 'H')}[label[0]]
lam1 = {'D_c_l05': 0.5, 'D_c_l2': 2.0}.get(label, 1.0)
variant = label in ('D_c_l05', 'D_c_l2')
NNODE = 10
FIT = 'sym'             # deviation D1 (GLC_PROTOCOL.txt below the marker): subspace fit, equal to the full fit (d1_check)
B3 = 0.1874223          # three-loop O(128) coefficient in W1's normalisation (c2_boundary_run1: b_3)
A1 = 2 * (128 + 8) / G.K16
t0 = time.time()
m = G.Model(npts=44)
w = m.w
tR = math.log(G.MR)

# ---- limit point from C1
wins = {}
for f in glob.glob(str(G.HERE / 'c1_scan_out' / 'worker*.json')):
    for c in json.load(open(f))['cases']:
        wins[(c['fmax'], c['pattern'])] = c
cw = wins[CASE]['window']
if cw['L_c'] is not None:
    Lb = cw['L_hi'] if label == 'D_hi' else cw['L_c']
else:
    pts = [p for p in wins[CASE]['points'] if p['10000.0']['crossing']]
    Lb = min(pts, key=lambda p: abs(math.log(p['10000.0']['MWR'] / (1.3 * G.MR))))['Lb']
print(f'label {label}: case {CASE}, Lambda_b = {Lb:.6e} GeV (window {cw}), lambda_1 = {lam1}', flush=True)
t1 = math.log(Lb) - 1 / (A1 * lam1)
fam0 = G.fam0_of(*CASE)
su1 = m.run_up(fam0, 2.435e18, loops=1)
su2 = m.run_up(fam0, 2.435e18, loops=2)
out = dict(protocol_sha256=H, label=label, case=CASE, Lb=Lb, lam1=lam1, t1=t1, mu1=math.exp(t1))


def gw_any(sd, su):
    r = m.gw_method1(sd, su)
    if r is not None and 'MWR' in r:
        return dict(crossing=True, MWR=r['MWR'], mustar=r['mustar'], v=r['v'], A=r['A'], B=r['B'], bparts=r['bparts'])
    r2 = m.gw_method2(sd, su, tR)
    return dict(crossing=False, MWR=r2['MWR'], mustar=None, v=r2['v'], A=r2['A'], B=r2['B'])


def scale_scan(sd, su, rec, W1range=False):
    if rec['crossing']:
        ms = rec['mustar']
        mus = [ms * math.e ** x for x in np.linspace(-0.5, 1.0, 7)] if W1range else [ms * 2 ** (j / 4) for j in range(-4, 5)]
    else:
        mus = [G.MR * 2 ** (j / 4) for j in range(0, 5)]
    vals = []
    for mu in mus:
        if mu < G.MR * (1 - 1e-12) or math.log(mu) > sd.t[0]:
            continue
        r = m.gw_method2(sd, su, math.log(mu))
        vals.append((mu, r['MWR']))
    u = max(abs(math.log(M / rec['MWR'])) for _, M in vals)
    return u, vals


def singlet_lambda(c):
    """lambda_N := sum_ab lambda_aabb / (2 n (n+2)), via probes (Schur: the trace is constant within each group)."""
    V3E = G.V3Eval(w, c); n = m.C.n
    tot = 0.0; spread = 0.0
    for X in m.groups:
        idx = m.probe[X]
        V3 = V3E.v3(np.eye(n)[idx])
        tr = np.array([np.trace(V3[i][idx[i]]) for i in range(len(idx))])      # sum_b lambda_{a b b a}, a = probe
        spread = max(spread, np.ptp(tr) / max(abs(tr.mean()), 1e-300))
        nX = m.gslices[X].stop - m.gslices[X].start
        tot += nX * tr.mean()
    return tot / (2 * n * (n + 2)), spread


def cheb_nodes(a, b, N):
    k = np.arange(N)
    x = np.cos(np.pi * (2 * k + 1) / (2 * N))
    return 0.5 * (a + b) + 0.5 * (b - a) * x, (-1.0) ** k * np.sin((2 * k + 1) * np.pi / (2 * N))


def interpolant(tn, wts, S):
    S = np.asarray(S)
    def f(t):
        d = t - tn
        j = np.where(np.abs(d) < 1e-14)[0]
        if len(j):
            return S[j[0]]
        q = wts / d
        return (q @ S) / q.sum()
    return f


def eval_source(sd, su, tn, parts=False, singlet=False):
    S = []; Sa = []; diags = []; lamN = []
    for t in tn:
        c = sd.sol(t); g, fam = su.unpack(su.sol(t))
        b2, dg = m.beta2(c, g, fam, return_parts=parts, fit=FIT)
        S.append(b2)
        d = dict(fit_res=dg['fit_res'], pq_leak=dg['pq_leak'], parity_leak=dg['parity_leak'], lam2_spread=dg['lam2_spread'],
                 Q_offdiag=dg['Q_offdiag'])
        if parts:
            pa = dg['parts']['Lbar3'] + (w.deg @ (0.5 * np.array(dg['Lam2']))) * c / G.K16 ** 2
            pa = pa.copy(); pa[w.pq != 0] = 0.0; pa = 0.5 * (pa + w.Pm.T @ pa)
            Sa.append(pa)
        if singlet:
            l, sp = singlet_lambda(c); lamN.append(l); d['singlet_spread'] = sp
        diags.append(d)
    return np.array(S), (np.array(Sa) if parts else None), diags, (np.array(lamN) if singlet else None)


tn, wts = cheb_nodes(tR, t1, NNODE)
# ---------------------------------------------------------------- R0, Rb (full one-loop quartic limit)
sd0 = m.run_down_1L(su1, 1e4 * w.cN, Lb, tR)
R0 = gw_any(sd0, su1); u_d0, sc0 = scale_scan(sd0, su1, R0)
out['R0'] = dict(R0, u_d=u_d0, scale_scan=sc0)
print(f'R0 (one loop): M_0 = {R0["MWR"]:.5e} (crossing {R0["crossing"]}, mu* {R0["mustar"]}); (d) on R0: u_d = {u_d0:.4f}; '
      f'{time.time() - t0:.0f} s', flush=True)
sdb = m.run_down_1L(su2, 1e4 * w.cN, Lb, tR)
Rb = gw_any(sdb, su2)
out['Rb'] = Rb
print(f'Rb (two-loop gauge): M_b = {Rb["MWR"]:.5e}; ratio to M_0 {Rb["MWR"] / R0["MWR"]:.5f}', flush=True)
# one-loop limit trajectories down to t_1 (matched start)
up1 = m.run_down_1L(su1, 1e4 * w.cN, Lb, t1); c1_start = up1.y[:, -1]
up2 = m.run_down_1L(su2, 1e4 * w.cN, Lb, t1); c2_start = up2.y[:, -1]
lN1, sp1 = singlet_lambda(c2_start)
out['lambdaN_at_t1'] = lN1
print(f'matched start t_1 = ln Lambda_b - {1 / (A1 * lam1):.5f}: mu_1 = {math.exp(t1):.5e}; singlet lambda_N(t_1) = {lN1:.5f} '
      f'(probe spread {sp1:.1e})', flush=True)
# consistency: zero source from t_1 reproduces R0 / Rb
chk0 = gw_any(m.run_down_src(su1, c1_start, t1, tR, None), su1)['MWR'] / R0['MWR'] - 1
chkb = gw_any(m.run_down_src(su2, c2_start, t1, tR, None), su2)['MWR'] / Rb['MWR'] - 1
print(f'   restart check (zero source from t_1): R0 {chk0:+.1e}, Rb {chkb:+.1e}', flush=True)
out['restart_check'] = [chk0, chkb]

if not variant:
    # ---------------------------------------------------------------- Rac (first order) + attribution
    traj1 = m.run_down_src(su1, c1_start, t1, tR, None)
    S, Sa, dg, _ = eval_source(traj1, su1, tn, parts=True)
    f_all = interpolant(tn, wts, S); f_a = interpolant(tn, wts, Sa); f_c = interpolant(tn, wts, S - Sa)
    Rac = gw_any(m.run_down_src(su1, c1_start, t1, tR, f_all), su1)
    Ra = gw_any(m.run_down_src(su1, c1_start, t1, tR, f_a), su1)
    Rc = gw_any(m.run_down_src(su1, c1_start, t1, tR, f_c), su1)
    out['Rac'] = dict(Rac, diag=dg); out['Ra_only'] = Ra; out['Rc_only'] = Rc
    print(f'Rac (one-loop gauge, two-loop quartics below t_1, first order): M_ac = {Rac["MWR"]:.5e} ({Rac["MWR"] / R0["MWR"]:.5f} x M_0); '
          f'(a) only {Ra["MWR"] / R0["MWR"]:.5f}; (c) only {Rc["MWR"] / R0["MWR"]:.5f}; max fit residual {max(d["fit_res"] for d in dg):.1e}; '
          f'{time.time() - t0:.0f} s', flush=True)

# ---------------------------------------------------------------- Rabc (iterated) and Rabc3
traj = m.run_down_src(su2, c2_start, t1, tR, None)
hist = []
nit = 1 if variant else 3
src = None
for it in range(nit):
    S, _, dg, lamN = eval_source(traj, su2, tn, singlet=True)
    src = interpolant(tn, wts, S)
    traj = m.run_down_src(su2, c2_start, t1, tR, src)
    r = gw_any(traj, su2)
    hist.append(r['MWR'])
    print(f'Rabc iteration {it + 1}: M_abc = {r["MWR"]:.6e} ({r["MWR"] / R0["MWR"]:.5f} x M_0), crossing {r["crossing"]}; '
          f'max fit residual {max(d["fit_res"] for d in dg):.1e}, max PQ/parity leak {max(d["pq_leak"] for d in dg):.1e}/'
          f'{max(d["parity_leak"] for d in dg):.1e}; {time.time() - t0:.0f} s', flush=True)
    if it == 1 and abs(hist[1] / hist[0] - 1) <= 0.005:
        break
Rabc = r
out['Rabc'] = dict(Rabc, iterations=hist, diag_last=dg)
# off-node interpolation check on the final trajectory (3 points between nodes)
toff = sorted(tn)
chk_pts = [0.5 * (toff[i] + toff[i + 1]) for i in (0, len(toff) // 2, len(toff) - 2)]
errs = []
for t in chk_pts:
    c = traj.sol(t); g, fam = su2.unpack(su2.sol(t))
    b2, _ = m.beta2(c, g, fam, fit=FIT)
    errs.append(float(np.abs(src(t) - b2).max() / np.abs(b2).max()))
out['interp_check'] = errs
print(f'   interpolation check at 3 off-node points: max relative error {max(errs):.2e}', flush=True)
# Rabc3: add the O(n) three-loop singlet term (lambda_N at the nodes of the last evaluation)
lam_int = interpolant(tn, wts, lamN)
src3 = lambda t: src(t) + B3 * lam_int(t) ** 4 * w.cN
traj3 = m.run_down_src(su2, c2_start, t1, tR, src3)
Rabc3 = gw_any(traj3, su2)
u3 = abs(math.log(Rabc3['MWR'] / Rabc['MWR']))
out['Rabc3'] = dict(Rabc3, lamN_nodes=lamN.tolist(), u3=u3)
print(f'Rabc3 (plus O(n) three-loop singlet term): M = {Rabc3["MWR"]:.5e}; u_3 = {u3:.4f}; singlet lambda_N at the nodes '
      f'{np.round(lamN, 4).tolist()}', flush=True)
# (d)
u_d, sc = scale_scan(traj, su2, Rabc)
u_dW1, scW1 = scale_scan(traj, su2, Rabc, W1range=True)
out['d'] = dict(u_d=u_d, scan=sc, u_d_W1range=u_dW1, scan_W1=scW1)
print(f'(d) on Rabc: u_d = {u_d:.4f} (range {min(M for _, M in sc):.4e} .. {max(M for _, M in sc):.4e}); W1 range: {u_dW1:.4f}', flush=True)
lnF = abs(math.log(Rabc['MWR'] / R0['MWR'])) + u3 + u_d
F = math.exp(lnF)
lnFq = abs(math.log(Rabc['MWR'] / R0['MWR'])) + math.sqrt(u3 ** 2 + u_d ** 2)
out['F'] = F; out['F_quadrature'] = math.exp(lnFq)
print(f'C2 at {label}: ln F = |ln(M_abc/M_0)| {abs(math.log(Rabc["MWR"] / R0["MWR"])):.4f} + u_3 {u3:.4f} + u_d {u_d:.4f} = {lnF:.4f}; '
      f'F = {F:.4f} (quadrature variant {math.exp(lnFq):.4f}); Lambda_b/M_abc = {Lb / Rabc["MWR"]:.1f} (one loop {Lb / R0["MWR"]:.1f})', flush=True)
(G.HERE / 'c2_out').mkdir(exist_ok=True)
json.dump(out, open(G.HERE / 'c2_out' / f'{label}.json', 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
print(f'done in {time.time() - t0:.0f} s')
