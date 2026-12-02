"""GL-Z timing before the freeze (K8b): one point (shooting or Z-F trajectory, quartic down-run, GW assembly) at the
ladder's extreme settings, at Lambda_b = 1e16 GeV. Prints only wall times, RHS counts and solver status; no physical
output (no M_WR, no f(m_R), no crossing flag)."""
import sys, time, pathlib, math
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glz_lib as Z

E = Z.Engine(); gauge = Z.Gauge1L(E.bv, Mb=Z.MB_PA, db=Z.DB_CLASSN)
F05 = Z.gr.fit_F(0.5)
Lb = 1.0e16
for variant, pattern, lN, FUV, ratios in [('ZA', 'D', 1e6, 100.0, None), ('ZA', 'S', 1e7, 100.0, None),
                                          ('ZA', 'D', 1e6, 400.0, None), ('ZA', 'D', 1e4, 1000.0, None),
                                          ('ZF', 'S', 1e6, 100.0, (1.0, 1 / math.sqrt(8), 1 / math.sqrt(2))),
                                          ('ZF', 'S', 1e6, 1000.0, (1.0, 1.0, 1.0))]:
    t0 = time.time()
    traj, info = Z.solve_traj(E, gauge, Lb, variant, pattern, FUV, fit=F05, ratios=ratios or (1.0, 1.0, 1.0))
    t1 = time.time()
    sd = Z.down(E, traj, lN, Lb)
    t2 = time.time()
    p = Z.gw_point(E, traj, Lb, lN)
    t3 = time.time()
    print(f"{variant} {pattern} lambda_N {lN:.0e} F_UV {FUV:g}: trajectory {t1 - t0:.2f} s (ok {info['ok']}, "
          f"nfev {info.get('nfev')}); down-run {t2 - t1:.2f} s (status {sd.status}, {sd.nfev} RHS); "
          f"full point {t3 - t2:.2f} s", flush=True)
    print(f"   classification only: down_ok {p['down_ok']}, runaway {p['runaway']} (by {p.get('runaway_by')})", flush=True)
