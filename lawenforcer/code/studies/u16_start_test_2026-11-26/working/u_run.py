"""U16 test runs (protocol ../PROTOCOL_U16.txt, frozen sha256 6f659818...3bec).
Usage: py -3.11 -u u_run.py OUT JOB [JOB ...]
  JOB = TAG:Lb:lam:fmax:pat:r:glob:sig   e.g. RLPSXY:1e16:1:0.5681:D:-0.1:1:1
  TAG RLP (W1 control, noY, norm start), RLPSX (F3 control, F(0.5), norm start), RLPSXY (U16 start, F(0.5)).
  glob 1 = global multistart at the library mu*; sig = sign of Sigma in the map (I2 vs I2m).
Appends one JSON line per job to OUT."""
import sys, json, math, time, hashlib, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
assert hashlib.sha256((HERE.parent / 'PROTOCOL_U16.txt').read_bytes()).hexdigest() == \
    '6f659818649164f9e49f178b1d3542153345ffc9653ff34a9e8dc76cf8f13bec', 'protocol changed'
sys.path.insert(0, str(HERE))
import fg_rg as R
import u16map as um

def ydirs(C):
    out = {}
    def X(i, j):
        T = np.zeros((4, 4), complex); T[i, j] = 1; T[j, i] = -1; return T
    out['Y_cl'] = C.assemble({'Y': X(0, 3)}); out['Y_cc'] = C.assemble({'Y': X(0, 1)})
    out['Y_symp'] = C.assemble({'Y': X(0, 1) + X(2, 3)}); out['Y_symp_c'] = C.assemble({'Y': X(0, 1) + 1j * X(2, 3)})
    return {k: v / np.linalg.norm(v) for k, v in out.items()}

_orig_library = R.library
def library(fgo):
    lib = _orig_library(fgo)
    C = fgo.C
    if 'Y' in C.nc:
        lib.update(ydirs(C))
        E = np.eye(16); iL, iC = um.iL, um.iC
        sig = getattr(fgo, 'sig', 1.0)
        def r1(nm, e): lib['r1_' + nm] = um.rank_one(C, e, sig)
        r1('uc', E[iC(0, 0)])                                    # same PS orbit as D5_R (sanity tie)
        for th in (0.15, 0.4, math.pi / 4, 1.2):
            r1(f'LRlep_{th:.2f}', math.cos(th) * E[iC(3, 0)] + math.sin(th) * E[iL(3, 0)])
            r1(f'LRlepx_{th:.2f}', math.cos(th) * E[iC(3, 0)] + math.sin(th) * E[iL(3, 1)])
        r1('LRLQ', E[iC(3, 0)] + E[iL(0, 0)])
        r1('LRLQx', E[iC(3, 0)] + E[iL(0, 1)])
        r1('LRquark', E[iC(0, 0)] + E[iL(0, 0)])
        r1('schmidt2_R', E[iC(3, 0)] + E[iC(0, 1)]); r1('schmidt2_L', E[iL(3, 0)] + E[iL(0, 1)])
        rng = np.random.default_rng(2611)
        for k in range(2):
            z = np.zeros(16, complex); z[8:] = rng.normal(size=8) + 1j * rng.normal(size=8); r1(f'genR{k}', z)
            z = np.zeros(16, complex); z[:8] = rng.normal(size=8) + 1j * rng.normal(size=8); r1(f'genL{k}', z)
        for k in range(6):
            r1(f'rand{k}', rng.normal(size=16) + 1j * rng.normal(size=16))
        def full(nm, S):
            p = um.phi_of(C, S, sig); lib['full_' + nm] = p / np.linalg.norm(p)
        full('id16', np.eye(16, dtype=complex))
        full('idR', np.diag([0] * 8 + [1] * 8).astype(complex))
        full('idL', np.diag([1] * 8 + [0] * 8).astype(complex))
        J = np.zeros((16, 16), complex); J[:8, 8:] = np.eye(8); J[8:, :8] = np.eye(8); full('offdiag', J)   # = Phi_diag
        Jl = np.zeros((16, 16), complex); Jl[iL(3, 0), iC(3, 0)] = Jl[iC(3, 0), iL(3, 0)] = 1
        Jl[iL(3, 1), iC(3, 1)] = Jl[iC(3, 1), iL(3, 1)] = 1; full('LRlep_rank2', Jl)
        full('rank2_R', np.diag([0] * 14 + [1, 1]).astype(complex))           # nu^c, e^c: Sinv-type
        full('rank2_nuc_nuL', np.diag([0] * 6 + [1, 0] + [0] * 6 + [1, 0]).astype(complex))  # Delta_R = Delta_L type
    return lib
R.library = library

PATSET = {'D': 'D', 'S': 'S'}
def fam_for(fo, fmax, pat, fit):
    out = []
    for i in range(3):
        d = {'f': fmax * R.PATS[pat][i], 'y': (fit['y'] if i == 2 else 0.0)}
        if 's' in fo.ysn: d['s'] = fit['s'] if i == 2 else 0.0
        out.append(d)
    return out

def tangent(fo, c, n):
    return fo.sph_hess_min(c, n)

def evaluate(fo, Lb, lam, fmax, pat, fit, c0, rec, do_global):
    t0 = time.time()
    su = fo.run_up(R.G0, fam_for(fo, fmax, pat, fit), Lb)
    rec['admissible'] = bool(su.admissible and fo.maxres < 1e-8)
    if not rec['admissible']:
        return rec
    lib = R.library(fo)
    vals0 = {k: float(c0 @ fo.M.B.val(n)) for k, n in lib.items()}
    rec['tree_lowest'] = dict(sorted(vals0.items(), key=lambda z: z[1])[:5])
    sd = fo.run_down(su, c0, Lb)
    nm, tstar = fo.first_flat_library(sd, lib)
    rec['lib_first'] = nm
    if nm is None:
        rec['sec'] = round(time.time() - t0, 1); return rec
    rec['lib_mustar'] = math.exp(tstar)
    vals_at = {k: float(sd.sol(tstar) @ fo.M.B.val(n)) for k, n in lib.items()}
    rec['lib_values_at_mustar'] = dict(sorted(vals_at.items(), key=lambda z: z[1])[:8])
    for k in ('D5_R', 'D5_L', 'Phi_diag', 'full_id16', 'r1_LRlep_0.79', 'Sinv_R', 'S8_R', 'Sig15_up', 'X_cl', 'Y_cl'):
        if k in vals_at: rec.setdefault('named_values_at_mustar', {})[k] = vals_at[k]
    nstar = lib[nm]
    if do_global:
        cs = sd.sol(tstar)
        pol = R.flat_first(fo, cs)
        v, x = pol[0]
        scale = abs(sd.y[:, 0] @ fo.M.B.val(fo.nD5))
        rec['global_min_rel'] = float(v / scale); rec['global_minimiser'] = R.orbit_info(fo, x)
        if v < -1e-9 * scale:
            def gmin(t):
                p = R.flat_first(fo, sd.sol(t), nrand=8); return p[0][0], p[0][1]
            ta, tb = math.log(Lb), tstar
            for _ in range(12):
                tm = 0.5 * (ta + tb); vm, xm = gmin(tm)
                if vm < -1e-9 * scale: tb = tm
                else: ta = tm
            vt, xt = gmin(tb)
            rec['true_first_mustar'] = math.exp(tb); rec['true_first_info'] = R.orbit_info(fo, xt)
            tstar = tb; nstar = xt
    gw = fo.gw_at(sd, su, tstar, nstar); gw.pop('MV_spectrum', None); rec['GW'] = gw
    rec['flat_dir_info'] = R.orbit_info(fo, nstar)
    if nm in ('D5_R', 'D5_L') and 'true_first_mustar' not in rec:
        rec['sph_hess'] = fo.sph_hess_min(sd.sol(tstar), lib[nm])
    rec['sec'] = round(time.time() - t0, 1)
    return rec

def short(r):
    if not r.get('admissible'): return 'inadmissible'
    gw = r.get('GW') or {}
    s = (f"first {r.get('lib_first')} mu* {r.get('lib_mustar', float('nan')):.5e} M_WR {gw.get('MWR', float('nan')):.5e} "
         f"B {gw.get('B', float('nan')):.3e} glob {r.get('global_min_rel', float('nan')):+.1e} hess {r.get('sph_hess')}")
    if 'true_first_mustar' in r: s += f" | TRUE FIRST {r['true_first_mustar']:.4e} {r['true_first_info']}"
    return s + f" ({r.get('sec')} s)"

if __name__ == '__main__':
    OUT = HERE / sys.argv[1]
    F05 = R.gr.fit_F(0.5); NOY = dict(family='noY', sin2=None, y=R.gr.YT, s=0.0)
    cache = {}
    for job in sys.argv[2:]:
        tag, Lb, lam, fmax, pat, r, glob, sig = job.split(':')
        Lb, lam, fmax, r, sig = float(Lb), float(lam), float(fmax), float(r), float(sig)
        if tag not in cache: cache[tag] = R.FG(tag)
        fo = cache[tag]; fo.sig = sig
        if tag == 'RLPSXY':
            c0 = lam * (fo.NN['I1'] + r * fo.NN['I2' if sig > 0 else 'I2m']); fit = F05
        else:
            c0 = fo.norm_start(lam, tag); fit = NOY if tag == 'RLP' else F05
        rec = dict(job=job, tag=tag, Lb=Lb, lam=lam, fmax=fmax, pattern=pat, r=r, sig=sig, glob=int(glob))
        rec = evaluate(fo, Lb, lam, fmax, pat, fit, c0, rec, glob == '1')
        with open(OUT, 'a', encoding='utf-8') as f:
            f.write(json.dumps(rec, default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o)) + '\n')
        print(job, short(rec), flush=True)
