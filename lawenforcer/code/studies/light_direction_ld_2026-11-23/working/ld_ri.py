"""Check LD, Part R (PROTOCOL_LD s.2.3) and control LD-C5.

The aligned RG-improved two-loop procedure of Check RI's referee (referee_ri/ref_ri_dir.py, part F), with only the plane
direction and the tree exchange changed.
 ld_ri.py <k>    : the plane along r1 at RI's stored two-loop vacuum (out/ld_dir.json). dl_mf is taken along r1, with the
                   couplings and lam_h of own_matching at the new vacuum's tau.
 ld_ri.py 1 c5   : LD-C5. The plane is along own_matching's rdir at the stored two-loop tau_vac (the referee's aligned
                   direction), and dl_mf is as the referee's (ri_common.higgs_at).
Both:
 - RI's FastPlane and RGIPotential(k), with m_t^2 the stored two-loop value;
 - V2 attached at the stored one-loop tau_vac and s0;
 - vacuum_and_tuning_2 from the stored two-loop s0, then formula (b);
 - M_h = mh_of(lambda, m_R e^tau).

EXPECTED OUTCOME (written before the first run; PROTOCOL_LD C5, Q7):
 - c5 reproduces the referee's lambda (-0.006489, M_h 125.789 GeV) to 1e-6;
 - along r1 the two-loop M_h lies in the window at k = 1/2, 1 and 2.

Usage: py -3.11 ld_ri.py <k> [c5]    Output: out/ld_ri_k<k>.json or out/ld_ri_c5.json; stdout to
ld_ri_<k<k>|c5>_run<N>_output.txt. Results go to NOTE.md, not into this file.
"""
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
t0 = time.time()
import ld_common as LC   # noqa: E402
if str(LC.RIW) not in sys.path:
    sys.path.insert(0, str(LC.RIW))
import numpy as np   # noqa: E402
import ri_common as RC   # noqa: E402  (Check RI, read-only)

BL = RC.BL
RF = RC.RF


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


k = float(sys.argv[1])
c5 = len(sys.argv) > 2 and sys.argv[2] == 'c5'
assert not c5 or abs(k - 1.0) < 1e-12, 'LD-C5 is at k = 1'
st = LC.ri_stored(k)
one, two = st['one'], st['two']
refF = LC.ri_referee(k)['F']
tv = two['tau_vac']
om = RF.own_matching(RC.R, RC.RUN, t=math.log(RC.MR) + tv, below=RC.BELOW if tv < 0 else None, modes=('proj',),
                     do_dk1=False)
r_al = np.asarray(om['_rdir'], float)
if c5:
    rv = r_al
else:
    rv = np.asarray(LC.load(LC.OUT / 'ld_dir.json')['ri'][LC.key(k)]['r1'], float)
ang = float(math.acos(min(1.0, abs(float(rv @ r_al)))))
fn = LC.OUT / ('ld_ri_c5.json' if c5 else f'ld_ri_k{k:g}.json')
res = dict(k=k, c5=c5, setup_sec=RC.SETUP_SEC, angle_to_aligned=ang,
           referee_F=dict(lam=refF.get('lam'), Mh=refF.get('Mh'), s0=refF.get('s0'), tau=refF.get('tau')),
           stored_two=dict(lam=two['lam'], Mh=two['Mh'], s0=two['s0'], tau_vac=tv, mt2=two['mt2']),
           provenance=LC.provenance(__file__, HERE / 'ld_common.py', LC.RIW / 'ri_common.py'))
log(f'LD Part R, k = {k}{" (LD-C5, aligned direction)" if c5 else " (along r1)"}: angle to the aligned direction {ang:.6f} rad')
fp = RC.FastPlane(r=rv)
V = RC.RGIPotential(fp, k=k, mode='rgi')
V.mt2 = two['mt2']
V.attach_two_loop(one['tau_vac'], one['s0'])
try:
    s2, d2, hist = BL.vacuum_and_tuning_2(V, two['s0'])
    fb = BL.formula_b(V, s2, True)
    tv2 = V.tau_of(s2, 0.0)
    if c5:
        lam, Mh, dl = RC.higgs_at(fb['two_field_b'], tv2)
        dl_alt = None
    else:
        om2 = RF.own_matching(RC.R, RC.RUN, t=math.log(RC.MR) + tv2, below=RC.BELOW if tv2 < 0 else None, modes=('proj',),
                              do_dk1=False)
        Z = np.zeros((RC.C.n, RC.C.n))
        c2 = np.asarray(om2['_c'], float)
        dl = float(RC.G.tree_multifield_E(RC.hs, c2, rv, om2['lam_h'], Z)[0])
        lam_r = float(rv @ np.tensordot(c2, RC.hs.S.H_D5, axes=1) @ rv)
        dl_alt = float(RC.G.tree_multifield_E(RC.hs, c2, rv, lam_r, Z)[0])
        lam = fb['two_field_b'] + dl
        Mh = RF.mh_of(lam, math.exp(math.log(RC.MR) + tv2))[0]
    res['F'] = dict(vacuum=True, s0=s2, tau=tv2, mt2=V.mt2, d2=d2, tuning=hist, B=fb['B_eff'], K=fb['K_eff'],
                    Lam=fb['Lam_eff'], two_field_b=fb['two_field_b'], lam=lam, Mh=Mh, dl_mf=dl, dl_mf_alt_lam=dl_alt,
                    clamped=V.n_clamped, fb=fb)
    log(f'two loops: s0 {s2:.6f} (stored {two["s0"]:.6f}); tau {tv2:+.6f}; B {fb["B_eff"]:.6f} K {fb["K_eff"]:.6f} '
        f'Lam {fb["Lam_eff"]:.6f}; lambda {lam:+.8f} (referee aligned {refF.get("lam")}); M_h {Mh:.4f} (referee aligned '
        f'{refF.get("Mh")}); dl_mf {dl:+.6e}; clamped {V.n_clamped}')
except BL.NoVacuum as exc:
    res['F'] = dict(vacuum=False, reason=str(exc)[:2000], lam=None, Mh=None)
    log(f'two loops: NO VACUUM ({str(exc)[:200]})')
RC.EN.restore_setting()
res['sec'] = round(time.time() - t0, 1)
LC.save(fn, res)
log('done')
