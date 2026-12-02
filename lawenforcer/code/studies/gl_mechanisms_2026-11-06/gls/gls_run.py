"""GL-S decisive and variant runs (protocol working/GLS_PROTOCOL.txt, frozen prefix sha256 0ae8e0c8...2684).
Usage: python gls_run.py E1 | E2 | E3 | VOUT | VNOY | VLL | X1   -> gls_run_<set>.jsonl (one JSON record per point and fit)
(X1 is an exploratory set added after the freeze, outside the protocol: Lambda_b = 1-3e15 GeV, where the band may lie
with Sigma inside the norm; reported only.)
E1: W1's in-band points (decisive). E2: the band with Sigma. E3: grid sample. VOUT: Sigma outside the norm at E1.
VNOY: s = 0, y = W1's at E1. VLL: first-order leading log at m_R at E1 (all one-loop terms; and W1's gauge-box-only LL).
Each record: the up-run admissibility, the GW step, and the sector analysis (GLS.analyze) at mu*, m_R, min(v, Lambda_b)
and min(2 mu*, Lambda_b), with the spherical Hessian minima (all directions; outside the colour-singlet doublets)."""
import sys, json, math, time, hashlib, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'working' / 'GLS_PROTOCOL.txt'
FROZEN = '0ae8e0c8f0176f2e9e22ad7e67ade6c6d54ea494deb883e41def9aa843d82684'
_b = PROTO.read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
assert hashlib.sha256(_b[:_b.index(_mk) + len(_mk)]).hexdigest() == FROZEN, 'protocol prefix changed'
sys.path.insert(0, str(HERE))
import gls_rg as gr

SET = sys.argv[1]
S = gr.GLS('sigma'); C = S.C
LB_E1 = 1.0e16
E1_PATS = [(0.4, 'D', 0.9761), (0.5, 'D', 0.7762), (0.5681, 'S', 0.9211110535), (0.5681, 'H', 0.9210431502),
           (0.5681, 'D', 0.6219327719)]
FITS = gr.all_fits()
for F in FITS:
    assert F['fit_residual'] < 1e-12, 'C-fit-data'

# doublet real coordinates (Phi: all 8; Sigma's B-L component A = 14: complex indices 56..59)
oP, oS = C.off['P'], C.off['S']
DOUBLET = list(range(oP, oP + 8)) + [oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)]
COMP = [i for i in range(C.n) if i not in set(DOUBLET)]

def sph_mins(c):
    n = S.nD5
    Vpp = np.tensordot(c, S.H_D5, axes=1); g = c @ S.gD5
    Pp = np.eye(C.n) - np.outer(n, n)
    Hs = Pp @ (Vpp - (g @ n) * np.eye(C.n)) @ Pp
    def mn(M):
        ev = np.linalg.eigvalsh(M)
        ev = ev[np.abs(ev) > 1e-12 * max(1.0, np.abs(ev).max())]
        return float(ev.min()) if len(ev) else 0.0
    dc = float(np.abs(Hs[np.ix_(DOUBLET, COMP)]).max())
    return mn(Hs), mn(Hs[np.ix_(COMP, COMP)]), dc

def fam_for(fm, pat, fit):
    return [{'f': fm * gr.PATS[pat][i], 'y': (fit['y'] if i == 2 else 0.0), 's': (fit['s'] if i == 2 else 0.0)}
            for i in range(3)]

def analysis_at(c):
    A = S.analyze(c)
    smin, smin_nd, dcoup = sph_mins(c)
    scale = float(np.abs(np.tensordot(c, S.H_D5, axes=1)).max())
    A.update(sph_min=smin, sph_min_nondoublet=smin_nd, doublet_complement_coupling=dcoup,
             parity_rel=float(np.abs(S.Pm.T @ c - c).max() / np.abs(c).max()), block_scale=scale)
    return A

def evaluate(Lb, lN, fm, pat, fit, inside=True, extra=None):
    rec = dict(set=SET, Lb=Lb, lambdaN=lN, fmax=fm, pattern=pat, fit=fit, sigma_inside_norm=inside)
    if extra: rec.update(extra)
    t0 = time.time()
    fam0 = fam_for(fm, pat, fit)
    su = S.run_up(gr.G0, fam0, Lb)
    rec['admissible'] = bool(su.admissible and S.maxres < 1e-8)
    rec['yuk_proj_res'] = S.maxres; rec['max_coupling_uprun'] = su.maxcoupling
    if not rec['admissible']:
        rec['sec'] = round(time.time() - t0, 1)
        return rec, None, None
    g_b, fam_b = S.unpack(su.sol(math.log(Lb)))
    rec['couplings_at_Lb'] = dict(g=g_b, fam3=fam_b[2])
    c0 = lN * (S.cN if inside else S.cN_RLP)
    sd = S.run_down(su, c0, Lb)
    G = S.gw(sd, su)
    rec['VD5_mR'] = float(sd.y[:, -1] @ S.vD5)
    if G is None:
        rec['GW'] = None
    else:
        rec['GW'] = {k: G[k] for k in ('mustar', 'A', 'B', 'Bparts') if k in G}
        for k in ('v', 'MWR'):
            if k in G: rec['GW'][k] = G[k]
        rec['GW']['vacuum'] = bool(G['B'] > 0)
        if 'MWR' in G:
            rec['GW']['MWR_in_band'] = bool(gr.BAND[0] <= G['MWR'] <= gr.BAND[1])
    scales = {'mR': gr.MR}
    if G is not None:
        scales['mustar'] = G['mustar']
        scales['2mustar'] = min(2 * G['mustar'], Lb)
        if 'v' in G:
            scales['v'] = min(G['v'], Lb)
    rec['analysis'] = {}
    for nm, mu in scales.items():
        c = sd.sol(math.log(mu)) if mu < Lb else sd.y[:, 0]
        rec['analysis'][nm] = dict(mu=mu, **analysis_at(c))
    rec['sec'] = round(time.time() - t0, 1)
    return rec, su, sd

def jdump(fout, rec):
    fout.write(json.dumps(rec, default=float) + '\n'); fout.flush()

def short(rec):
    if not rec['admissible']:
        return 'inadmissible'
    a = rec['analysis'].get('mustar', rec['analysis']['mR'])
    gw = rec['GW'] or {}
    return (f"M_WR {gw.get('MWR', float('nan')):.3e} mu* {gw.get('mustar', float('nan')):.3e} | Delta_ii {a['Delta_ii']:+.3e} "
            f"Delta_iv {a['Delta_iv']:+.3e} ({a['lam_col_sector']}) lam_up {a['lam_up']:+.4f} lam_dn {a['lam_dn']:+.4f} "
            f"lam_col {a['lam_col']:+.4f} sph_nd {a['sph_min_nondoublet']:+.4f}")

# D5 (performance): "python gls_run.py E3 k m" resumes E3 in part k of m, skipping records already complete in
# gls_run_E3.jsonl or any gls_run_E3_part*.jsonl, and appending to gls_run_E3_part<k>.jsonl.
E3PART = (int(sys.argv[2]), int(sys.argv[3])) if (SET == 'E3' and len(sys.argv) > 3) else None
E3DONE = set()
if E3PART:
    for f in [HERE / 'gls_run_E3.jsonl'] + sorted(HERE.glob('gls_run_E3_part*.jsonl')):
        if f.exists():
            for l in open(f, encoding='utf-8'):
                try:
                    r = json.loads(l)
                except json.JSONDecodeError:
                    continue
                E3DONE.add((r['Lb'], r['lambdaN'], r['fmax'], r['pattern'], r['fit']['family'], r['fit']['sin2']))
    out = open(HERE / f'gls_run_E3_part{E3PART[0]}.jsonl', 'a', encoding='utf-8')
else:
    out = open(HERE / f'gls_run_{SET}.jsonl', 'w', encoding='utf-8')
T0 = time.time()
if SET in ('E1', 'VOUT', 'VNOY'):
    fits = FITS if SET != 'VNOY' else [dict(family='noY', sin2=None, y=gr.YT, s=0.0, tanb=None, ynu=gr.YT, fit_residual=0.0)]
    for fm, pat, lent in E1_PATS:
        for lN in (lent, 1.0):
            for F in fits:
                rec, _, _ = evaluate(LB_E1, lN, fm, pat, F, inside=(SET != 'VOUT'))
                jdump(out, rec)
                print(f"{SET} f {fm} {pat} lN {lN:.4f} {F['family']} {F['sin2']}: {short(rec)}", flush=True)
elif SET == 'VLL':
    L = math.log(LB_E1 / gr.MR)
    for fm, pat, lent in E1_PATS:
        for lN in (lent, 1.0):
            for F in FITS:
                fam0 = fam_for(fm, pat, F)
                c0 = lN * S.cN
                cLL = S.leading_log(c0, gr.G0, fam0, L)
                bg = np.zeros(S.K)
                for (f1, f2), T in S.Tm.items():
                    bg += 1.5 * gr.G0[f1]**2 * gr.G0[f2]**2 * T
                cW1 = c0 - L * bg / gr.K16
                rec = dict(set=SET, Lb=LB_E1, lambdaN=lN, fmax=fm, pattern=pat, fit=F, L=L,
                           LL_full=analysis_at(cLL), LL_W1style=analysis_at(cW1))
                jdump(out, rec)
                a = rec['LL_full']; b = rec['LL_W1style']
                print(f"VLL f {fm} {pat} lN {lN:.4f} {F['family']} {F['sin2']}: full LL Delta_ii {a['Delta_ii']:+.3e} Delta_iv "
                      f"{a['Delta_iv']:+.3e} ({a['lam_col_sector']}); W1-style LL Delta_ii {b['Delta_ii']:+.3e} Delta_iv "
                      f"{b['Delta_iv']:+.3e} ({b['lam_col_sector']}) lam_light {b['lam_light']:+.4f}", flush=True)
elif SET == 'E2':
    central = gr.fit_F(0.5)
    grid = np.exp(np.linspace(math.log(0.1), math.log(30.0), 25))
    target = gr.BAND[1]
    for fm, pat, _ in E1_PATS:
        fam0 = fam_for(fm, pat, central)
        su = S.run_up(gr.G0, fam0, LB_E1)
        def mwr(l):
            sd = S.run_down(su, l * S.cN, LB_E1); G = S.gw(sd, su)
            return G.get('MWR') if G else None
        curve = [(float(l), mwr(float(l))) for l in grid]
        print(f"E2 {fm} {pat}: M_WR(lambda_N) = " + ', '.join(f'{l:.3g}:{(m if m else float("nan")):.3e}' for l, m in curve), flush=True)
        xs = [(l, m) for l, m in curve if m is not None]
        br = [(xs[i][0], xs[i + 1][0]) for i in range(len(xs) - 1) if (xs[i][1] - target) * (xs[i + 1][1] - target) <= 0]
        entry = None
        if br:
            entry = brentq(lambda l: math.log(mwr(l)) - math.log(target), br[0][0], br[0][1], xtol=1e-6)
        jdump(out, dict(set='E2curve', fmax=fm, pattern=pat, curve=curve, band_entry=entry))
        lams = ([entry] if entry else []) + ([1.0] if (mwr(1.0) or 0) and gr.BAND[0] <= mwr(1.0) <= gr.BAND[1] else [])
        print(f"E2 {fm} {pat}: band entry lambda_N = {entry}; evaluation lambda_N = {lams}", flush=True)
        for lN in lams:
            for F in FITS:
                rec, _, _ = evaluate(LB_E1, lN, fm, pat, F, extra=dict(E2_entry=entry))
                jdump(out, rec)
                print(f"E2 f {fm} {pat} lN {lN:.4f} {F['family']} {F['sin2']}: {short(rec)}", flush=True)
elif SET == 'X1':
    # EXPLORATORY (added after the freeze; not in the protocol; reported only, cannot change a verdict): with Sigma
    # inside the norm the band is not entered at Lambda_b = 1e16 (E2); the strong-coupling ratio M_WR/Lambda_b ~ 1/27
    # suggests Lambda_b ~ 1-2e15 GeV, below W1's grid. Same quantities as E1 there.
    for Lb in (1.0e15, 1.5e15, 2.0e15, 3.0e15):
        for lN in (0.3, 1.0, 3.0):
            for fm, pat in ((0.4, 'D'), (0.5681, 'D')):
                for F in (gr.fit_F(0.5), gr.fit_F(0.7), gr.fit_Fp(0.5)):
                    rec, _, _ = evaluate(Lb, lN, fm, pat, F)
                    jdump(out, rec)
                    print(f"X1 Lb {Lb:.2e} lN {lN} f {fm} {pat} {F['family']}({F['sin2']}): {short(rec)}", flush=True)
elif SET == 'E3':
    jj = -1
    for Lb in (1.0e16, 1.0e17, 2.435e18):
        for lN in (0.01, 0.1, 1.0):
            for fm, pat in ((1e-3, 'H'), (0.3, 'H'), (0.5681, 'D')):
                for F in FITS:
                    jj += 1
                    if E3PART and (jj % E3PART[1] != E3PART[0] or (Lb, lN, fm, pat, F['family'], F['sin2']) in E3DONE):
                        continue
                    rec, _, _ = evaluate(Lb, lN, fm, pat, F)
                    jdump(out, rec)
                    print(f"E3 Lb {Lb:.3e} lN {lN} f {fm} {pat} {F['family']} {F['sin2']}: {short(rec)}", flush=True)
print(f'{SET} done in {time.time() - T0:.0f} s')
