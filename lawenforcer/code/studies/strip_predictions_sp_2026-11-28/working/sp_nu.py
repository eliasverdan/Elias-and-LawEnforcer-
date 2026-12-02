"""Test SP, O4 (PROTOCOL_SP s.3): the neutrino side at point P exactly as Test BS's bs_nu.py (GL-JN4's gljn4_nu.s3 =
GL-JN2's s3_eval, imported read-only): candidate K1's stored fit in the frame of the point's engine record
(out/rec_<P>.json written by sp_record.py). Adds the stored fit's light-neutrino read-outs (frame-independent inputs of
the fit). Output out/SP_<P>_O4.json. Usage: py -3.11 -B sp_nu.py P"""
import sys, os, json, pathlib, time, math
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
os.environ.pop('GLJN_DRY', None)
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sp_common as SC                   # noqa: E402
NOTES = SC.NOTES
J4 = NOTES / 'gl_joint_nt4_2026-11-11' / 'gljn4'
sys.path.insert(1, str(J4))
import gljn4_common as C4                # noqa: E402 (read-only)
sys.path.insert(2, str(C4.J2 / 'gljn2'))
import gljn2_nu as N2                    # noqa: E402 (GL-JN2, read-only)
L = N2.L
TAG = sys.argv[1]
t0 = time.time()
c = C4.candidates()[1]
d = json.loads((SC.OUT / f'rec_{TAG}.json').read_text(encoding='utf-8'))
rec = d['s2']['final']
out = dict(tag=TAG, spec=d.get('spec'), utc=C4.utc(), prefix=SC.prefix(),
           code={'sp_nu.py': SC.sha(__file__)},
           fit_S1=dict(M=c['M'], f=c['f'], vt=c['vt'], BR=c['BR'], origin=c['origin']),
           light=dict(m_lightest=c.get('ml'), Sigma=c.get('Sigma'), mbb=c.get('mbb'), delta=c.get('delta'), s23=c.get('s23'),
                      cls=c.get('cls'), ang=c.get('ang'),
                      note='inputs of the stored fit (GL-JN2 S1 K0 row); the same at every point where the fit exists'))
out.update(N2.s3_eval(c, rec))
b = out.get('best') or {}
out['summary'] = dict(N5=out.get('N5'), N6=out.get('N6'), rel=out.get('rel'), M_fit=out.get('M_fit'),
                      M_engine=out.get('M_engine'), f_need=out.get('f_need'), f_used=out.get('f_used'),
                      BR=b.get('BR_adm'), T_RH=b.get('T_RH'), m_phi=b.get('m_phi'), z_p=b.get('z_p'),
                      H_from_mphi=(None if b.get('m_phi') is None else b['m_phi'] / 2),
                      fit_exists=bool((out.get('fixed_vt') or {}).get('exists')),
                      fit=bool((out.get('fixed_vt') or {}).get('fit')), vt_used=out.get('vt_used'))
print(f"SP nu {TAG}: N5 {out.get('N5')} N6 {out.get('N6')} rel {out.get('rel')}; BR {b.get('BR_adm')} T_RH {b.get('T_RH')} "
      f"m_phi {b.get('m_phi')}; M_fit {out.get('M_fit')}; M_engine {out.get('M_engine')}", flush=True)
out['sec'] = round(time.time() - t0, 1)
(SC.OUT / f'SP_{TAG}_O4.json').write_text(json.dumps(C4.clean(L.jsonable(out)), indent=1), encoding='utf-8',
                                          newline='\n')
print(f'done {out["sec"]} s; restored {L.is_restored()}', flush=True)
