"""U16 diagnostic (not in the frozen scan; labelled [E] where it extrapolates): for jobs with no flat direction above m_R,
report V4 at m_R per library direction (lowest 8, D5's rank) and the first library direction reaching zero when the
quartics are run further below m_R with the gauge/Yukawa couplings FROZEN at their m_R values (down to m_R/1e3).
Usage: py -3.11 -u u_diag.py OUT JOB ...  (JOB as u_run.py)"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import u_run as U
R = U.R
OUT = HERE / sys.argv[1]
F05 = R.gr.fit_F(0.5)
fo = R.FG('RLPSXY')
for job in sys.argv[2:]:
    tag, Lb, lam, fmax, pat, r, glob, sig = job.split(':')
    Lb, lam, fmax, r, sig = float(Lb), float(lam), float(fmax), float(r), float(sig); fo.sig = sig
    c0 = lam * (fo.NN['I1'] + r * fo.NN['I2' if sig > 0 else 'I2m'])
    su = fo.run_up(R.G0, U.fam_for(fo, fmax, pat, F05), Lb)
    sd = fo.run_down(su, c0, Lb)
    lib = R.library(fo)
    cm = sd.y[:, -1]
    vals = {k: float(cm @ fo.M.B.val(n)) for k, n in lib.items()}
    srt = sorted(vals.items(), key=lambda z: z[1])
    rec = dict(job=job, values_at_mR=dict(srt[:8]), D5_rank=[k for k, _ in srt].index('D5_R'), V_D5_mR=vals['D5_R'])
    g, fam = fo.unpack(su.sol(math.log(R.MR)))
    ext = solve_ivp(lambda t, c: fo.beta_c(c, g, fam), (math.log(R.MR), math.log(R.MR) - math.log(1e3)), cm,
                    method='RK45', rtol=1e-9, atol=1e-13, t_eval=np.linspace(math.log(R.MR), math.log(R.MR) - math.log(1e3), 300),
                    dense_output=True)
    nm, ts = fo.first_flat_library(ext, lib)
    rec['frozen_ext_first'] = nm; rec['frozen_ext_mustar'] = math.exp(ts) if ts is not None else None
    if nm is not None:
        gw = fo.gw_at(ext, type('o', (), {'sol': staticmethod(lambda t: su.sol(math.log(R.MR)))})(), ts, lib[nm])
        rec['frozen_ext_MWR'] = gw.get('MWR'); rec['frozen_ext_B'] = gw['B']
    with open(OUT, 'a', encoding='utf-8') as f:
        f.write(json.dumps(rec, default=float) + '\n')
    print(job, 'D5 rank at m_R', rec['D5_rank'], 'lowest', srt[:3], '| frozen-ext first', nm, rec['frozen_ext_mustar'],
          rec.get('frozen_ext_MWR'), flush=True)
