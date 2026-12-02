"""Priority 6: R10's two post-hoc multistarts at the MEETS readings, with my own trajectory and down-run:
Z-A D F(0.5), F_UV = 20, at L_c = 2.7767e15; the literal Z-F start (1, 1, -1), F_UV = 4 pi, at L_c = 3.9557e15.
At mu*: B, M_WR, the probes (the parity image S8_L is added), and GL-S's multistart (W1's 11 special starts, GL-S's
9 Sigma starts, 16 random with seed 77, L-BFGS on the unit sphere) with GL-S's criterion."""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
import sys, math, json, pathlib, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import rz_common as R
import rz_point as P

ctx = P.Ctx(); S = ctx.S; C = S.C
fit = R.gr.fit_F(0.5)
H = lambda m: m.reshape(4, 2, 4, 2)
S8L = C.assemble({'L': H(np.eye(8))}); S8L = S8L / np.linalg.norm(S8L)
I_S8L = S.M.B.val(S8L)
oS = C.off['S']
SING = [oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)]
SCOL = [i for i in range(oS, oS + 120) if i not in set(SING)]
out = []
for lab, Lb, mk in (('Z-A D F(0.5) F_UV 20', 2.776695286982864e15, lambda Lb: P.traj_ZA(ctx, Lb, 'D', fit, 20.0)),
                    ('literal Z-F 4 pi', 3.9556894112552835e15,
                     lambda Lb: P.traj_ZF(ctx, Lb, 4 * math.pi, ratios=(1.0, 1.0, 1.0)))):
    t0 = time.time()
    tr = mk(Lb)
    p, sol = P.gw(ctx, tr, Lb, 1e4, want=True)
    cs = p['_cs']
    pv = {nm: float(ctx.PI[j] @ cs) for j, nm in enumerate(ctx.pnames)}
    pv['S8_L'] = float(I_S8L @ cs)
    order = sorted(pv, key=pv.get)[:5]
    fv = R.gr.FastVS(S, cs)
    rng = np.random.default_rng(77)
    starts = list(S.sp.values()) + list(R.gr.sigma_starts(S).values()) + [rng.normal(size=C.n) for _ in range(16)]
    pol = R.gr.sphere_min_lbfgs(fv, np.array(starts), gtol=1e-10, ftol=1e-14)
    vbest, xbest = pol[0]
    info = R.gr.orbit_info_S(S, xbest)
    big = max(info['normR'], info['normL']); small = min(info['normR'], info['normL'])
    rank = info['rankR'] if info['normR'] >= info['normL'] else info['rankL']
    ncol = float(np.linalg.norm(xbest[SCOL]))
    crit_b = bool(big > 0 and rank == 1 and small < 1e-5 * big and ncol < 1e-5 * big)
    rec = dict(label=lab, Lb=Lb, mustar=p.get('mustar'), mustar_over_Lb=p.get('mustar_over_Lb'), B=p.get('B'),
               MWR_over_mR=(p.get('MWR') or float('nan')) / R.MR, lowest_probes=[(nm, pv[nm]) for nm in order],
               minV=float(vbest), info=info, flat_first=bool(vbest >= -1e-9 or crit_b), sph_hess=S.sph_hess_min(cs),
               sec=round(time.time() - t0, 1))
    out.append(rec)
    print(f"{lab} at {Lb:.4e}: mu*/Lb {rec['mustar_over_Lb']:.5f}, B {rec['B']:.4f}, M_WR/m_R {rec['MWR_over_mR']:.4f}; "
          f"lowest probes {[(nm, round(v, 4)) for nm, v in rec['lowest_probes']]}; multistart min V {vbest:.6f}, orbit {info}, "
          f"flat first {rec['flat_first']}; spherical Hessian {rec['sph_hess']:.4f}; {rec['sec']} s", flush=True)
json.dump(out, open(HERE / 'rz_r10_output.json', 'w'), indent=1, default=float)
