"""Test FG runs (protocol PROTOCOL_FG.txt, frozen sha256 d59f177f...f3b2).
Usage: py -3.11 -u fg_run.py SET   with SET in CTRL_W1, CTRL_GLS, F2, F3, F3W, GLSW  -> run_SET.jsonl
  CTRL_W1  : content RLP, W1's start, (1e16, 1, D 0.5681)                      [control: M_WR 6.621148e13]
  CTRL_GLS : content RLPS, GL-S start (Sigma inside), (1e16, 1, D 0.5681, F(0.5)) [control: gls_run_E1.jsonl]
  F2       : content RLPX, F2a (P inside) and F2b (P outside, lamP = lam), Lb 1e16, lam {1, 0.1}, 3 patterns
  F3       : content RLPSX, compact norm on everything, Lb 1e16, lam {1, 0.1}, 3 patterns, fit F(0.5)
  F3W/GLSW : Lb {1.5, 2, 2.5}e15, lam 1, D 0.5681, F(0.5), with (RLPSX) and without (RLPS) the sextet."""
import sys, json, math, time, hashlib, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
_b = (HERE / 'PROTOCOL_FG.txt').read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
assert hashlib.sha256(_b).hexdigest() == 'd59f177ff9eb49ee55bbabe76134a535d7ef95d70c4e7d264c0c901f86eaf3b2' or \
    hashlib.sha256(_b[:_b.index(_mk) + len(_mk)] + b'\n').hexdigest() == 'd59f177ff9eb49ee55bbabe76134a535d7ef95d70c4e7d264c0c901f86eaf3b2', 'protocol changed'
sys.path.insert(0, str(HERE))
import fg_rg as R

SET = sys.argv[1]
PATTERNS = [(0.5681, 'D'), (0.3, 'D'), (1e-5, 'S')]

def fam_for(fo, fmax, pat, fit):
    out = []
    for i in range(3):
        d = {'f': fmax * R.PATS[pat][i], 'y': (fit['y'] if i == 2 else 0.0)}
        if 's' in fo.ysn: d['s'] = fit['s'] if i == 2 else 0.0
        out.append(d)
    return out

def evaluate(fo, Lb, lam, fmax, pat, fit, c0, label, do_global=True):
    rec = dict(set=SET, label=label, tag=fo.tag, Lb=Lb, lam=lam, fmax=fmax, pattern=pat, fit=fit)
    t0 = time.time()
    su = fo.run_up(R.G0, fam_for(fo, fmax, pat, fit), Lb)
    rec['admissible'] = bool(su.admissible and fo.maxres < 1e-8)
    if not rec['admissible']:
        return rec
    g_b, fam_b = fo.unpack(su.sol(math.log(Lb))); rec['couplings_at_Lb'] = dict(g=g_b, fam3=fam_b[2])
    sd = fo.run_down(su, c0, Lb)
    rec['VD5_mR'] = float(sd.y[:, -1] @ fo.M.B.val(fo.nD5))
    lib = R.library(fo)
    nm, tstar = fo.first_flat_library(sd, lib)
    rec['lib_first'] = nm
    if nm is None:
        rec['GW'] = None; rec['sec'] = round(time.time() - t0, 1); return rec
    rec['lib_mustar'] = math.exp(tstar)
    vals_at = {k: float(sd.sol(tstar) @ fo.M.B.val(n)) for k, n in lib.items()}
    rec['lib_values_at_mustar'] = dict(sorted(vals_at.items(), key=lambda z: z[1])[:6])
    nstar = lib[nm]
    if do_global:
        cs = sd.sol(tstar)
        pol = R.flat_first(fo, cs)
        v, x = pol[0]
        scale = abs(sd.y[:, 0] @ fo.M.B.val(fo.nD5))
        rec['global_min_at_lib_mustar'] = float(v); rec['global_min_rel'] = float(v / scale)
        rec['global_minimiser'] = R.orbit_info(fo, x)
        rec['global_second'] = float(pol[1][0]) if len(pol) > 1 else None
        if v < -1e-9 * scale:
            # something else went flat earlier: bisect the global minimum in t
            def gmin(t):
                p = R.flat_first(fo, sd.sol(t), nrand=8)
                return p[0][0], p[0][1]
            ta, tb = math.log(Lb), tstar
            for _ in range(14):
                tm = 0.5 * (ta + tb); vm, xm = gmin(tm)
                if vm < -1e-9 * scale: tb = tm
                else: ta = tm
            vt, xt = gmin(tb)
            rec['true_first_mustar'] = math.exp(tb); rec['true_first_info'] = R.orbit_info(fo, xt)
            tstar = tb; nstar = xt
    rec['GW'] = fo.gw_at(sd, su, tstar, nstar)
    rec['GW'].pop('MV_spectrum', None)
    rec['flat_dir_info'] = R.orbit_info(fo, nstar)
    if rec['lib_first'] == 'D5_R' and 'true_first_mustar' not in rec:
        rec['sph_hess_D5'] = fo.sph_hess_min(sd.sol(tstar), fo.nD5)
    rec['sec'] = round(time.time() - t0, 1)
    return rec

def short(r):
    if not r['admissible']: return 'inadmissible'
    gw = r.get('GW') or {}
    s = (f"lib_first {r['lib_first']} mu*_lib {r.get('lib_mustar', float('nan')):.5e} | M_WR {gw.get('MWR', float('nan')):.5e} "
         f"v {gw.get('v', float('nan')):.4e} B {gw.get('B', float('nan')):.4e} | global {r.get('global_min_rel', float('nan')):+.1e} ")
    if 'global_minimiser' in r: s += f"stab {r['global_minimiser']['stab']} "
    if 'true_first_mustar' in r: s += f"| TRUE FIRST at {r['true_first_mustar']:.4e}: {r['true_first_info']}"
    return s + f" ({r.get('sec')} s)"

out = open(HERE / f'run_{SET}.jsonl', 'a', encoding='utf-8')
def dump(r):
    out.write(json.dumps(r, default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o)) + '\n'); out.flush()
T0 = time.time()
F05 = R.gr.fit_F(0.5)
NOY = dict(family='noY', sin2=None, y=R.gr.YT, s=0.0)
if SET == 'CTRL_W1':
    fo = R.FG('RLP')
    r = evaluate(fo, 1e16, 1.0, 0.5681, 'D', NOY, fo.norm_start(1.0, 'RLP'), 'W1'); dump(r); print('CTRL_W1', short(r), flush=True)
elif SET == 'CTRL_GLS':
    fo = R.FG('RLPS')
    r = evaluate(fo, 1e16, 1.0, 0.5681, 'D', F05, fo.norm_start(1.0, 'RLPS'), 'GLS'); dump(r); print('CTRL_GLS', short(r), flush=True)
elif SET == 'F2':
    fo = R.FG('RLPX')
    for lam in (1.0, 0.1):
        for fmax, pat in PATTERNS:
            for var in ('F2a', 'F2b'):
                c0 = fo.norm_start(lam, 'RLPX') if var == 'F2a' else fo.norm_start(lam, 'RLX', lamP=lam)
                r = evaluate(fo, 1e16, lam, fmax, pat, NOY, c0, var); dump(r)
                print(f'{var} lam {lam} {pat} {fmax}:', short(r), flush=True)
elif SET == 'F3':
    fo = R.FG('RLPSX')
    for lam in (1.0, 0.1):
        for fmax, pat in PATTERNS:
            r = evaluate(fo, 1e16, lam, fmax, pat, F05, fo.norm_start(lam, 'RLPSX'), 'F3'); dump(r)
            print(f'F3 lam {lam} {pat} {fmax}:', short(r), flush=True)
elif SET in ('F3W', 'GLSW'):
    tag = 'RLPSX' if SET == 'F3W' else 'RLPS'
    fo = R.FG(tag)
    for Lb in (1.5e15, 2.0e15, 2.5e15):
        r = evaluate(fo, Lb, 1.0, 0.5681, 'D', F05, fo.norm_start(1.0, tag), SET); dump(r)
        print(f'{SET} Lb {Lb:.2e}:', short(r), flush=True)
print(f'{SET} done in {time.time() - T0:.0f} s', flush=True)
