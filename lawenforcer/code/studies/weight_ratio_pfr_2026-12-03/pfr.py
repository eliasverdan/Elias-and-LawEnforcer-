"""Scoping PFR: fermion-induced kinetic constants and the bidoublet weight pF/lambda_N (protocol PROTOCOL_PFR.txt).
Engine read-only: benchmark_sextet_bs_2026-11-25/working/bs_model.py (content R, L, P, S, X) inside gls_rg.GLS, patched
as bs_eng.make_R does (gm.build -> bs_model.build, gr.HERE -> bs m_x fit folder). Run: py -3.11 pfr.py [--dry] > out."""
import sys, os, math, json, time, pathlib, hashlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '1')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parent
BSW = NOTES / 'benchmark_sextet_bs_2026-11-25' / 'working'
J4OUT = NOTES / 'gl_joint_nt4_2026-11-11' / 'gljn4' / 'out'
sys.path.insert(0, str(BSW))
import numpy as np                       # noqa: E402
import bs_model as bm                    # noqa: E402 (read-only; appends FIB, GLS, W1 to sys.path)
import gls_model as gm                   # noqa: E402
import gls_rg as gr                      # noqa: E402
import fg_fields as ff                   # noqa: E402

DRY = '--dry' in sys.argv
PI = math.pi; K16 = 16 * PI * PI
MR = gr.MR; G0 = gr.G0
MPL = 2.435e18
STRIP = (0.18, 0.33); PS_STRIP = (0.90, 1.45)
FLAGS = (0.14, 0.44); PS_FLAGS = (0.55, 1.45)
OUT = {}


def P(*a):
    print(*a, flush=True)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


P('Scoping PFR run', time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'dry' if DRY else 'SCORED')
P('pfr.py sha256', sha(__file__))
P('bs_model.py sha256', sha(BSW / 'bs_model.py'))

# ---------------------------------------------------------------- engine
t0 = time.time()
gm.build = lambda with_sigma=True, basis_file=None: bm.build(names=bm.NAMES, basis_file=bm.BASIS_X)
gr.HERE = bm.MX
S = gr.GLS('sigma')
C = S.C
P(f'engine built in {time.time() - t0:.1f} s; fields {[n for n, _ in C.fields]}; K = {S.K}; gauge b = {S.b}')
T = {'f': S.Y2[('R', 'f')], 'y': S.Y2[('P', 'y')], 's': S.Y2[('S', 's')]}
P('Y2 (T_x):', T, '; L|f', S.Y2[('L', 'f')], '; X row', [S.Y2[('X', x)] for x in 'fys'])
OUT['T'] = T; OUT['gauge_b'] = S.b

# ---------------------------------------------------------------- C1: H_b boundary
hb = json.loads((BSW / 'out' / 'S2H_H_b.json').read_text(encoding='utf-8'))
p = hb['s2']['final_boundary']['p']; fin = hb['s2']['final']
LB = float(hb['Lb']); F_IN = list(hb['f_in']); Y3 = float(fin['y']); S3 = float(fin['s'])
LN = 1.0
pF0 = p['pF'] / LN; pS0 = p['q'] * p['pF'] / LN
c1 = abs(pF0 - 0.3) < 1e-12 and abs(pS0 - 0.9) < 1e-12 and p['sAF'] == p['sAS'] == p['sFS'] == 1.0
P(f'C1 H_b: Lambda_b {LB:.6e}, pF/lN {pF0}, pS/lN {pS0:.6g}, portals {p["sAF"]},{p["sAS"]},{p["sFS"]}; '
  f'f_in {F_IN}, y3 {Y3}, s3 {S3} -> {"PASS" if c1 else "FAIL"}')
OUT['C1'] = dict(pass_=c1, Lb=LB, pF=pF0, pS=pS0, f_in=F_IN, y3=Y3, s3=S3)

# ---------------------------------------------------------------- C2: uniform counting / Clebsch
M = S.M
blocks = {'f': ('R', 'L'), 'y': ('P',), 's': ('S',)}
tr = {}
for x, gs in blocks.items():
    vals = []
    for g in gs:
        for k in range(C.off[g], C.off[g] + 2 * C.nc[g]):
            e = np.zeros(C.n); e[k] = 1.0
            Mx = M.ys[x](e)
            vals.append(float(np.real(np.trace(Mx @ Mx.conj().T))))
    vals = np.array(vals)
    tr[x] = (float(vals.mean()), float(vals.std() / max(vals.mean(), 1e-300)))
ratio = {x: tr[x][0] / T[x] for x in tr}
r0 = ratio['f']
c2dev = max(abs(ratio[x] / r0 - 1) for x in ratio)
cl = {x: (1 / T[x]) / (1 / T['y']) for x in T}
c2 = c2dev < 1e-9 and max(tr[x][1] for x in tr) < 1e-9
P('C2 per-component Tr(M M^dag) mean (rel. spread):', {x: (round(tr[x][0], 12), tr[x][1]) for x in tr})
P('   Tr/T_x:', ratio, f'max rel. deviation {c2dev:.2e}; Clebsch c_x^2 (per c_y^2) = {cl} ->',
  'PASS (uniform coupling: equal gamma, Z ratio 1, pF/lN = 1)' if c2 else 'FAIL/RECORDED')
OUT['C2'] = dict(pass_=c2, traces=tr, ratio=ratio, dev=c2dev, clebsch=cl, uniform_pF=1.0)


def fam_from(f, y3, s3):
    return [{'f': f[i], 'y': (y3 if i == 2 else 0.0), 's': (s3 if i == 2 else 0.0)} for i in range(3)]


def run(fam0, top, g0=None, mR=MR):
    su = S.run_up(g0 or G0, fam0, top, mR=mR)
    return su


def at(su, mu):
    g, fam = S.unpack(su.sol(math.log(mu)))
    return g, fam


def gammas(fam):
    return {'D': T['f'] * sum(c['f'] ** 2 for c in fam), 'P': T['y'] * sum(c['y'] ** 2 for c in fam),
            'S': T['s'] * sum(c['s'] ** 2 for c in fam)}


# ---------------------------------------------------------------- C3: reproduce K1 at mu_e
k1 = json.loads((J4OUT / 'S2_c1_it1.json').read_text(encoding='utf-8'))
kf = k1['final']; mj = kf['majorana']
mue = float(kf['base']['GW']['mu_e'])
su3 = run(fam_from(list(k1['f_in']), float(kf['y']), float(kf['s'])), mue * 1.001)
g3, fam3 = at(su3, mue)
dev3 = max(abs(fam3[2]['f'] / mj['f_mu_e'][2] - 1), abs(fam3[2]['y'] / mj['y_mu_e'] - 1),
           abs(fam3[2]['s'] / mj['s_mu_e'] - 1), abs(g3['R'] / mj['gR_mu_e'] - 1))
c3 = dev3 < 1e-6
P(f'C3 K1 at mu_e {mue:.6e}: f3 {fam3[2]["f"]:.9f} (rec {mj["f_mu_e"][2]:.9f}), y {fam3[2]["y"]:.9f} '
  f'(rec {mj["y_mu_e"]:.9f}), s {fam3[2]["s"]:.9f} (rec {mj["s_mu_e"]:.9f}), gR {g3["R"]:.9f} (rec {mj["gR_mu_e"]:.9f}); '
  f'max rel dev {dev3:.2e} -> {"PASS" if c3 else "FAIL"}')
OUT['C3'] = dict(pass_=c3, dev=dev3)
if DRY:
    P('DRY: controls only; stop.')
    sys.exit(0)
if not (c1 and c3):
    P('A control failed: candidates not scored (protocol s.4).')
    json.dump(OUT, open(HERE / 'pfr_output.json', 'w'), indent=1, default=float)
    sys.exit(1)

# ---------------------------------------------------------------- up-run H_b to M_Pl-bar
su = run(fam_from(F_IN, Y3, S3), MPL)
t_ok = float(su.t_events[0][0]) if len(su.t_events[0]) else float(su.t[-1])
top = math.exp(t_ok)
P(f'Up-run H_b from m_R to M_Pl-bar: status {su.status}, events {[list(e) for e in su.t_events]}, top reached '
  f'{top:.4e} GeV, max coupling {su.maxcoupling:.4f}')
rows = {}
for name, mu in (('m_R', MR), ('Lambda_b', LB), ('M_Pl', min(MPL, top))):
    g, fam = at(su, mu)
    gm_ = gammas(fam)
    rows[name] = dict(mu=mu, g=g, f=[c['f'] for c in fam], y3=fam[2]['y'], s3=fam[2]['s'], gam=gm_)
    P(f'  {name:9s} mu {mu:.4e}: g4 {g["4"]:.5f} gL {g["L"]:.5f} gR {g["R"]:.5f} | f3 {fam[2]["f"]:.6f} '
      f'y3 {fam[2]["y"]:.6f} s3 {fam[2]["s"]:.7f} | gamma D {gm_["D"]:.6e} P {gm_["P"]:.6e} S {gm_["S"]:.6e}')
OUT['couplings'] = rows
lb = rows['Lambda_b']
P2 = 0.40 <= lb['f'][2] <= 0.50 and 0.48 <= lb['y3'] <= 0.62 and 0.005 <= lb['s3'] <= 0.008 and top >= LB

# integrated gammas over the window [Lambda_b, top]
ts = np.linspace(math.log(LB), t_ok, 2001)
G = np.array([[gammas(S.unpack(su.sol(t))[1])[k] for k in 'DPS'] for t in ts])
Iw = (0.5 * (G[1:] + G[:-1]) * np.diff(ts)[:, None]).sum(axis=0)
win = dict(L=t_ok - math.log(LB), I_D=Iw[0], I_P=Iw[1], I_S=Iw[2])
P(f'  window [Lambda_b, {top:.3e}]: {win["L"]:.4f} e-folds; integrated gamma D {Iw[0]:.6e} P {Iw[1]:.6e} S {Iw[2]:.6e}')
OUT['window'] = win

# ---------------------------------------------------------------- candidates
V = {}


def cand(key, label, pF, pS=None, note=''):
    V[key] = dict(label=label, pF=pF, pS=pS, note=note)


for key, row in (('V1', 'm_R'), ('V2', 'Lambda_b')):
    gmm = rows[row]['gam']
    cand(key, f'B-a naive (canonical gamma) at {row}', (gmm['D'] / gmm['P']) ** 2, (gmm['D'] / gmm['S']) ** 2)
cand('V3', 'B-a naive, integrated gamma over the window', (Iw[0] / Iw[1]) ** 2, (Iw[0] / Iw[2]) ** 2,
     f'window {win["L"]:.3f} e-folds')
for key, row in (('V4', 'm_R'), ('V5', 'Lambda_b')):
    gmm = rows[row]['gam']
    cand(key, f'B-b one geometric Yukawa, fully induced, at {row}', (gmm['P'] / gmm['D']) ** 2,
         (gmm['S'] / gmm['D']) ** 2)
# per-family alignment for B-b
alig = []
for i in range(3):
    fi = lb['f'][i]; yi = (lb['y3'] if i == 2 else 0.0)
    alig.append(None if fi == 0 else (T['y'] * yi ** 2) / (T['f'] * fi ** 2))
OUT['Bb_family_Zratio'] = alig
# B-c irrep projected (canonical gamma at Lambda_b; real dimensions)
gl = lb['gam']
Z10 = (8 * gl['P'] + 12 * 0.0) / 20
Z126 = (60 * gl['D'] + 60 * gl['D'] + 120 * gl['S'] + 12 * 0.0) / 252
cand('V6', 'B-c irrep-projected (canonical gamma at Lambda_b)', (Z126 / Z10) ** 2, 1.0, 'pS = lN by construction')
# C5 gauge-Casimir
C2t = {grp: {a: S.C2[(grp, a)] for a in ('4', 'L', 'R')} for grp in ('R', 'P', 'S')}
gg = lb['g']
Zg = {grp: sum(C2t[grp][a] * gg[a] ** 2 for a in ('4', 'L', 'R')) for grp in C2t}
cand('V7', 'C5 gauge-Casimir induced, (Z_D/Z_P)^+2', (Zg['R'] / Zg['P']) ** 2, (Zg['R'] / Zg['S']) ** 2)
cand('V8', 'C5 gauge-Casimir induced, (Z_D/Z_P)^-2', (Zg['P'] / Zg['R']) ** 2, (Zg['S'] / Zg['R']) ** 2)
OUT['C5_Z'] = Zg


def grade(v):
    pF, pS = v['pF'], v['pS']
    inS = STRIP[0] <= pF <= STRIP[1] and (pS is None or PS_STRIP[0] <= pS <= PS_STRIP[1])
    inF = FLAGS[0] <= pF <= FLAGS[1] and (pS is None or PS_FLAGS[0] <= pS <= PS_FLAGS[1])
    pFonly = STRIP[0] <= pF <= STRIP[1]
    return 'LANDS' if inS else ('NEAR' if inF else ('pF-only-in-strip' if pFonly else 'MISS'))


P('\nCANDIDATES (pF/lN, pS/lN, grade)')
for k, v in V.items():
    v['grade'] = grade(v)
    P(f'  {k}: {v["label"]:55s} pF/lN = {v["pF"]:.6g}   pS/lN = {v["pS"] if v["pS"] is None else format(v["pS"], ".6g")}'
      f'   -> {v["grade"]} {v["note"]}')
P('  B-b per-family Z_D/Z_P at Lambda_b (must be family-independent):', alig)
OUT['candidates'] = V

# ---------------------------------------------------------------- diagnostics
Lw = math.log(MPL / LB)
frac = {k: 2 * lb['gam'][k] * Lw / K16 for k in 'DPS'}
Lfull = {k: (K16 / (2 * lb['gam'][k]) if lb['gam'][k] > 0 else float('inf')) for k in 'DPS'}
P(f'\nInduced fractions over ln(M_Pl/Lambda_b) = {Lw:.4f}: dZ/Z = {frac}')
P(f'Log for full induction (e-folds): {Lfull}')
OUT['induced_fraction'] = frac; OUT['L_full'] = Lfull; OUT['L_window'] = Lw
eqg = dict(P_over_D=lb['gam']['P'] / lb['gam']['D'], S_over_D=lb['gam']['S'] / lb['gam']['D'],
           D_over_g4sq=lb['gam']['D'] / lb['g']['4'] ** 2)
P('Equal-gamma test at Lambda_b (spectral action / compositeness need 1, 1):', eqg)
OUT['equal_gamma'] = eqg

# box
fam_lb = [{'f': lb['f'][i], 'y': (lb['y3'] if i == 2 else 0.0), 's': (lb['s3'] if i == 2 else 0.0)} for i in range(3)]
rate = -np.array(S.beta_c(np.zeros(S.K), {'4': 0.0, 'L': 0.0, 'R': 0.0}, fam_lb))   # dc per e-fold downward


def unit(v):
    v = np.asarray(v, float); return v / np.linalg.norm(v)


dirs = {k: unit(S.sp[k]) for k in ('D5_R', 'S8_R', 'Phi_up', 'Phi_diag')}
vals = {k: float(rate @ np.array(S.M.B.val(d))) for k, d in dirs.items()}
LD = Lfull['D']
box = {k: LD * v for k, v in vals.items()}
sq_D5 = LN / 4.0
P(f'Box rate per e-fold (V per unit norm^4): {vals}')
P(f'Box at full induction of Delta (L = {LD:.1f}): {box}; against the square at D5 lN/4 = {sq_D5}: '
  f'ratio {box["D5_R"] / sq_D5:.4g}; D5/S8_R = {vals["D5_R"] / vals["S8_R"] if vals["S8_R"] else float("nan"):.4g}')
Lwin_box = {k: Lw * v / sq_D5 for k, v in vals.items()}
P(f'Box over the window ({Lw:.3f} e-folds) relative to lN/4: {Lwin_box}')
OUT['box'] = dict(rate=vals, full=box, ratio_D5=box['D5_R'] / sq_D5, window_rel=Lwin_box)
terms = S.M.B.terms
pqc = np.array([ff.pq_charge(t[0]) for t in terms])
neut = np.abs(rate[pqc == 0]).max(); chg = np.abs(rate[pqc != 0]).max() if (pqc != 0).any() else 0.0
pq_named = {str(i): float(rate[i]) for i in (84, 86) if i < len(rate)}
P(f'Box PQ: max |rate| neutral {neut:.4e}, PQ-charged {chg:.4e} (n charged terms {(pqc != 0).sum()}); '
  f'entries 84, 86: {pq_named} (charges {[int(pqc[i]) for i in (84, 86) if i < len(rate)]})')
P(f'  b86-type from the box at full induction of Delta: {LD * pq_named.get("86", 0.0):.4e}; over the window: '
  f'{Lw * pq_named.get("86", 0.0):.4e} (H_b b86 = -0.092 [R: SQO s.3 (ii)])')
OUT['box_pq'] = dict(neutral_max=neut, charged_max=chg, named=pq_named, n_charged=int((pqc != 0).sum()))
P('Sextets: T_x row of Y2 for X:', [S.Y2[('X', x)] for x in 'fys'], '-> induced Z_T = 0 (P10)')

# ---------------------------------------------------------------- look-elsewhere
pv = np.array([V[k]['pF'] for k in V])
span = math.log(pv.max() / pv.min())
pS_ = math.log(STRIP[1] / STRIP[0]) / span; pFl = math.log(FLAGS[1] / FLAGS[0]) / span
hitsS = sum(STRIP[0] <= x <= STRIP[1] for x in pv); hitsF = sum(FLAGS[0] <= x <= FLAGS[1] for x in pv)


def pois_ge(k, lam):
    return 1.0 - sum(math.exp(-lam) * lam ** j / math.factorial(j) for j in range(k))


le = dict(n=len(pv), span_ln=span, p_strip=min(pS_, 1), p_flags=min(pFl, 1), exp_strip=len(pv) * min(pS_, 1),
          exp_flags=len(pv) * min(pFl, 1), hits_strip=int(hitsS), hits_flags=int(hitsF),
          P_strip=pois_ge(int(hitsS), len(pv) * min(pS_, 1)), P_flags=pois_ge(int(hitsF), len(pv) * min(pFl, 1)),
          indep_magnitudes=5)
P(f'\nLOOK-ELSEWHERE: {le}')
OUT['look_elsewhere'] = le

# ---------------------------------------------------------------- predictions
pr = {}
pr['P1'] = bool(c1 and c2 and c3)
pr['P2'] = bool(P2)
pr['P3'] = all(0.002 <= V[k]['pF'] <= 0.02 for k in ('V1', 'V2', 'V3')) and all(V[k]['pS'] > 1e5 for k in ('V1', 'V2', 'V3'))
pr['P4'] = all(50 <= V[k]['pF'] <= 500 for k in ('V4', 'V5')) and all(V[k]['pS'] < 1e-5 for k in ('V4', 'V5')) and \
    alig[0] is not None and alig[0] == 0.0
pr['P5'] = 0.003 <= V['V6']['pF'] <= 0.03
pr['P6'] = (max(V['V7']['pF'], V['V8']['pF']) > 5) and (min(V['V7']['pF'], V['V8']['pF']) < 0.1)
pr['P7'] = frac['P'] <= 0.15 and frac['D'] <= 0.02 and frac['S'] <= 1e-4 and Lfull['P'] >= 50 and Lfull['D'] >= 500 \
    and Lfull['S'] >= 1e5
pr['P8'] = 0.05 <= box['D5_R'] / sq_D5 <= 20 and vals['D5_R'] > vals['S8_R']
pr['P9'] = eqg['P_over_D'] > 5 and eqg['S_over_D'] < 1e-2
pr['P10'] = all(S.Y2[('X', x)] == 0 for x in 'fys')
lands = [k for k in V if V[k]['grade'] == 'LANDS']
pr['P11_CLOSED_numeric'] = len(lands) == 0
P('\nPREDICTIONS (numeric part):', pr)
P('Landings:', lands, '(P11 is decided in the report with the conditions; numeric part: no landing -> CLOSED)')
OUT['predictions'] = pr; OUT['lands'] = lands
json.dump(OUT, open(HERE / 'pfr_output.json', 'w'), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
P('done', time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
