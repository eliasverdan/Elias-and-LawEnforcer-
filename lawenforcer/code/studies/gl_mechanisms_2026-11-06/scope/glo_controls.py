"""GL-O pre-freeze controls (machinery only; none computes the light quartic or M_h from W1's flow).

C-SM1  verbatim copies in glo_sm.py agree with spectral_route_2026-09/scripts/pt_engine.py (random inputs).
C-SM2  record control K-PL1: M_h[lambda(1.22e19 GeV) = 0] = 128.770544 GeV (two-loop SM) within 0.01 GeV.
C-SM3  y_t(m_R) from the two-loop SM at the record's inputs, against W1's matching value 0.458480.
C-SM4  the target in lambda units: lambda_SM(mu) for M_h = 125.20 and for the pass-band edges 125.20 -+ 3 GeV, at
       mu = m_R and at a few scales up to 2.6e14 GeV (pure SM; no W1 input).  Also the SM-alone near-criticality data.
C-W1a  W1 engine import; Goldstone count at D5 (expect 9) and heavy-subspace dimension (expect 128 - 9 - 8 = 111).
C-W1b  boundary values for c = lambda_N N: Lam_h = lambda_N/4, lambda_D5 = lambda_N/4, D3 = 2 lambda_N n, K = lambda_N/2.
C-W1c  analytic O(n) control: with the tree radial mass 8 lambda_D5 (declared Delta mass) the tuned light doublet of the
       norm potential is a pseudo-Goldstone, Lam_eff = 0.
C-W1d  invariance and selection rules on random PQ-symmetric PS-invariant c: Lam_h, K, T_t independent of the unit
       vector chosen in the up column; D3 has no Goldstone or Phi component; Phi does not mix with H at D5; n_h is an
       eigenvector of V_4''(n).
C-W1e  reproduction of W1's GW numbers at one published in-band point (f 0.5681 D, lambda_N 1, Lambda_b 1e16):
       mu*, B, v, M_WR ~ 6.5535e13, 0.00764, 1.7272e14, 6.6211e13, compared at full precision with
       w1/gw_check_output.json (tolerance 1e-6 relative); timing.  (Run 1 compared with values typed to 3-5 digits and
       printed FAIL on the rounding of B alone; kept as glo_controls_run1_output_FAIL-typed-reference.txt.)
       Only W1's published GW quantities are printed; no light-doublet quantity is evaluated on W1's flow.
"""
import sys, math, time, json, pathlib, importlib.util
sys.dont_write_bytecode = True
import numpy as np
import scipy.integrate, scipy.optimize          # noqa: F401  (loaded before pt_engine; see C-SM1)
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glo_sm as S
t0 = time.time()
out = {}

# ---------------- C-SM1 ----------------
ENG = HERE.parents[2] / 'scripts' / 'pt_engine.py'
spec = importlib.util.spec_from_file_location('pt_engine_ref', ENG)
E = importlib.util.module_from_spec(spec)
before = list(sys.path)
spec.loader.exec_module(E)
sys.path[:] = [p for p in sys.path if not p.endswith('_deps')]
rng = np.random.default_rng(2026)
worst = 0.0
for _ in range(200):
    G1, G2, G3, T, L, Bb, TA = rng.uniform(0.05, 1.5, 7) * np.array([0.3, 0.4, 1.0, 0.8, 0.2, 0.01, 0.01])
    L = rng.uniform(-0.3, 0.5)
    for loops in (1, 2, 3):
        a = S.sm_beta_sq(G1, G2, G3, T, L, Bb, TA, loops, False)
        b = E.sm_beta_sq(G1, G2, G3, T, L, Bb, TA, loops, False)
        worst = max(worst, max(abs(x - y) / max(abs(y), 1e-30) for x, y in zip(a, b)))
for _ in range(50):
    Mt, Mh, als, MW = 170 + 5 * rng.random(), 120 + 10 * rng.random(), 0.115 + 0.006 * rng.random(), 80.3 + 0.1 * rng.random()
    a = S.buttazzo_couplings(Mt, Mh, als, MW); b = E.buttazzo_couplings(Mt, Mh, als, MW)
    worst = max(worst, max(abs(a[k] - b[k]) for k in a))
    lam_, yt_ = 0.1 + 0.05 * rng.random(), 0.9 + 0.05 * rng.random()
    a = S.invert_pole(lam_, yt_, als); b = E.invert_pole(lam_, yt_, als)
    worst = max(worst, abs(a[0] - b[0]), abs(a[1] - b[1]))
    a = S.buttazzo_61(Mt, Mh, als, MW); b = E.buttazzo_61(Mt, Mh, als, MW)
    worst = max(worst, max(abs(a[k] - b[k]) for k in a))
S_sha = GC_sha = None
import hashlib
S_sha = hashlib.sha256(ENG.read_bytes()).hexdigest()
print(f'C-SM1 copies vs pt_engine.py (sha256 {S_sha}): '
      f'max relative/absolute deviation {worst:.1e} -> {"PASS" if worst < 1e-14 else "FAIL"}', flush=True)
out['C-SM1'] = dict(worst=worst, engine_sha=S_sha, ok=worst < 1e-14)

# ---------------- C-SM2 ----------------
r = S.Mh_from_lambda_match(1.22e19, 0.0, loops=2, lam_lo=0.05, lam_hi=0.3)
print(f"C-SM2 M_h[lambda(1.22e19) = 0], two-loop SM: {r['Mh']:.6f} GeV (record K-PL1 128.770544) -> "
      f"{'PASS' if abs(r['Mh'] - 128.770544) < 0.01 else 'FAIL'}", flush=True)
out['C-SM2'] = dict(Mh=r['Mh'], ok=abs(r['Mh'] - 128.770544) < 0.01)

# ---------------- C-SM3 ----------------
lam_obs = S.buttazzo_couplings(S.INPUTS['Mt'], S.INPUTS['Mh'], S.INPUTS['alphas'], S.INPUTS['MW'])['lam']
_, yR = S.lam_at(4.518e13, lam_obs)
print(f'C-SM3 two-loop SM at m_R = 4.518e13: g1 {yR[0]:.6f} g2 {yR[1]:.6f} g3 {yR[2]:.6f} y_t {yR[3]:.6f} '
      f'(W1: g2 0.540755, g3 0.568090 [two-loop gauge, one-loop y_t]; y3 = 0.458480 record two-loop)', flush=True)
out['C-SM3'] = dict(state_mR=yR.tolist())

# ---------------- C-SM4 ----------------
tab = {}
for mu in (4.518e13, 7.0e13, 1.0e14, 2.0e14, 2.6e14):
    row = {}
    for Mh in (122.20, 125.20, 128.20):
        lm = S.buttazzo_couplings(S.INPUTS['Mt'], Mh, S.INPUTS['alphas'], S.INPUTS['MW'])['lam']
        row[Mh] = S.lam_at(mu, lm)[0]
    tab[mu] = row
    print(f'C-SM4 lambda_SM({mu:.3e}) for M_h = 122.2 / 125.2 / 128.2 GeV: {row[122.20]:+.5f} / {row[125.20]:+.5f} / '
          f'{row[128.20]:+.5f}  (dlambda/dM_h = {(row[128.20] - row[122.20]) / 6:.5f} per GeV)', flush=True)
out['C-SM4'] = {f'{k:.3e}': v for k, v in tab.items()}
s = S.run_sm(S.sm_state_at_Mt(lam=lam_obs), S.INPUTS['Mt'], 1.22e19, 2, dense=True)
ts = np.linspace(math.log(1e9), math.log(1.22e19), 2001); ls = np.array([s.sol(t)[4] for t in ts])
k = int(np.argmin(ls)); zero = None
sgn = np.where(np.diff(np.sign(ls)))[0]
if len(sgn):
    zero = math.exp(ts[sgn[0]])
print(f'C-SM4 SM alone (M_t 172.57, M_h 125.20, two loops): lambda = 0 at {zero:.3e} GeV; minimum {ls[k]:+.5f} at '
      f'{math.exp(ts[k]):.3e} GeV; lambda(1.22e19) = {ls[-1]:+.5f}', flush=True)
out['C-SM4_SM_alone'] = dict(zero=zero, lam_min=float(ls[k]), mu_min=math.exp(ts[k]), lam_MPl=float(ls[-1]))

# ---------------- W1 machinery ----------------
import glo_common as GC
t1 = time.time()
g = GC.GLO()
print(f'C-W1a W1 engine loaded in {time.time() - t1:.0f} s; Goldstones at D5: {g.nG} (expect 9); dim H = {g.QH.shape[1]} '
      f'(expect 111); |n_H| = {np.linalg.norm(g.nH):.12f}', flush=True)
out['C-W1a'] = dict(nG=g.nG, dimH=int(g.QH.shape[1]), ok=(g.nG == 9 and g.QH.shape[1] == 111))

# C-W1b
lN = 0.7
c = lN * g.w.cN
D3 = c @ g.D3m
lamD5 = float(c @ g.vD5); Lh = float(c @ g.Ih)
dev = np.linalg.norm(D3 - 2 * lN * g.n)
print(f'C-W1b norm boundary (lambda_N = {lN}): lambda_D5 = {lamD5:.12f} (expect {lN / 4}), Lam_h = {Lh:.12f} (expect {lN / 4}), '
      f'|D3 - 2 lambda_N n| = {dev:.1e}, K = {float(D3 @ g.n) / 4:.12f} (expect {lN / 2})', flush=True)
okb = abs(lamD5 - lN / 4) < 1e-10 and abs(Lh - lN / 4) < 1e-10 and dev < 1e-9
out['C-W1b'] = dict(lamD5=lamD5, Lam_h=Lh, dev=float(dev), ok=okb)

# C-W1c
M2H = np.eye(g.QH.shape[1]) + (8 * lamD5 - 1.0) * np.outer(g.nH, g.nH)
m = g.match(c, M2H)
print(f"C-W1c O(n) pseudo-Goldstone: Lam_h = {m['Lam_h']:.12f}, T_s = {m['T_s']:.12f}, T_t = {m['T_t']:.2e}, "
      f"Lam_eff = {m['Lam_eff']:.2e} (expect 0)", flush=True)
out['C-W1c'] = dict(m={k: v for k, v in m.items()}, ok=abs(m['Lam_eff']) < 1e-10)

# C-W1d
pq = g.w.pq
worst_inv = 0.0; sel = 0.0; mix = 0.0; eig = 0.0
for trial in range(3):
    cr = rng.normal(size=g.w.K); cr[pq != 0] = 0.0
    Vpp = np.tensordot(cr, g.H_D5, axes=1)
    MH = g.QH.T @ Vpp @ g.QH
    shift = max(0.0, -np.linalg.eigvalsh(MH).min()) + 1.0
    MH = MH + shift * np.eye(MH.shape[0])
    vals = []
    o = g.C.off['P']
    dirs = [np.eye(g.C.n)[o + 0], np.eye(g.C.n)[o + 2], np.eye(g.C.n)[o + 4], np.eye(g.C.n)[o + 6]]
    for _ in range(3):
        v = np.zeros(g.C.n); v[g.up] = rng.normal(size=4); dirs.append(v)
    for d in dirs:
        g.set_light(d)
        mm = g.match(cr, MH)
        vals.append((mm['Lam_h'], mm['K'], mm['T_t'], mm['T_s']))
        sel = max(sel, mm['D3_G'] / mm['D3_norm'], mm['D3_P'] / mm['D3_norm'])
        Vh = Vpp @ g.nh
        eig = max(eig, np.linalg.norm(Vh - (g.nh @ Vh) * g.nh) / max(np.linalg.norm(Vh), 1e-30))
    vals = np.array(vals)
    worst_inv = max(worst_inv, float(np.abs(vals - vals[0]).max() / np.abs(vals[0]).max()))
    E8 = np.zeros((g.C.n, 8)); E8[g.Pidx, np.arange(8)] = 1.0
    mix = max(mix, float(np.abs(g.QH.T @ Vpp @ E8).max() / np.abs(Vpp).max()))
g.set_light(np.eye(g.C.n)[g.C.off['P']])
okd = worst_inv < 1e-9 and sel < 1e-9 and mix < 1e-12 and eig < 1e-9
print(f'C-W1d invariance over 7 up-column vectors x 3 random PQ-symmetric potentials: max rel. spread {worst_inv:.1e}; '
      f'D3 Goldstone/Phi share {sel:.1e}; H-Phi mixing {mix:.1e}; n_h eigenvector defect {eig:.1e} -> '
      f'{"PASS" if okd else "FAIL"}', flush=True)
out['C-W1d'] = dict(worst_inv=worst_inv, sel=sel, mix=mix, eig=eig, ok=okd)

# C-W1e: reproduce W1's published GW numbers at one in-band point (no light-doublet quantity evaluated)
t2 = time.time()
su = g.up_run(0.5681, 'D')
t3 = time.time()
sd = g.down_run(su, 1.0, 1.0e16)
t4 = time.time()
r = g.gw(su, sd)
t5 = time.time()
gwc = json.load(open(GC.W1DIR / 'gw_check_output.json'))
rr = [x for x in gwc if x['fmax'] == 0.5681 and x['pattern'] == 'D' and x['lambdaN'] == 1.0][0]
ref = dict(mustar=rr['mustar'], B=rr['B'], v=rr['v_method1'], MWR=rr['MWR_method1'])
dv = {k: r[k] / ref[k] - 1 for k in ref}
oke = all(abs(x) < 1e-6 for x in dv.values())
print(f"C-W1e (0.5681 D, lambda_N 1, Lambda_b 1e16): mu* {r['mustar']:.4e} B {r['B']:.5f} v {r['v']:.4e} M_WR {r['MWR']:.4e}; "
      f"rel. dev from W1's gw_check {', '.join(f'{k} {x:+.1e}' for k, x in dv.items())} -> {'PASS' if oke else 'FAIL'}; "
      f"B parts S/V/F {r['Bparts']['B_S']:.5f}/{r['Bparts']['B_V']:.5f}/{r['Bparts']['B_F']:.5f}", flush=True)
print(f'      timing: up-run {t3 - t2:.1f} s, down-run {t4 - t3:.1f} s, GW {t5 - t4:.2f} s', flush=True)
out['C-W1e'] = dict(mustar=r['mustar'], B=r['B'], v=r['v'], MWR=r['MWR'], dev=dv, ok=oke,
                    timing=dict(up=t3 - t2, down=t4 - t3, gw=t5 - t4))
allok = all(v.get('ok', True) for v in out.values() if isinstance(v, dict))
print(f'controls: {"ALL PASS" if allok else "SOME FAIL"}; total {time.time() - t0:.0f} s', flush=True)
json.dump(out, open(HERE / 'glo_controls_output.json', 'w'), indent=1, default=float)
