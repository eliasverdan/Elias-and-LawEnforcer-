"""Test BS stage 3: the neutrino side as GL-JN4's gljn4_nu.s3 (GL-JN2's s3_eval, imported read-only): candidate K1's
stored fit in the frame of a stage-2 engine record (out/S2H_TAG.json final). Output out/S3H_TAG.json.
For CTRL the result is compared with the record's gljn4/out/S3_c1_it1.json. Usage: py -3.11 -B bs_nu.py TAG"""
import sys, os, json, pathlib, time
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
os.environ.pop('GLJN_DRY', None)
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
J4 = NOTES / 'gl_joint_nt4_2026-11-11' / 'gljn4'
sys.path.insert(0, str(J4))
import gljn4_common as C4                # noqa: E402 (read-only)
sys.path.insert(1, str(C4.J2 / 'gljn2'))
import gljn2_nu as N2                    # noqa: E402 (GL-JN2, read-only)
L = N2.L
TAG = sys.argv[1]
t0 = time.time()
c = C4.candidates()[1]
d = json.loads((HERE / 'out' / f'S2H_{TAG}.json').read_text(encoding='utf-8'))
rec = d['s2']['final']
out = dict(tag=TAG, utc=C4.utc(), fit_S1=dict(M=c['M'], f=c['f'], vt=c['vt'], BR=c['BR'], origin=c['origin']))
out.update(N2.s3_eval(c, rec))
b = out.get('best') or {}
print(f"S3H {TAG}: N5 {out.get('N5')} N6 {out.get('N6')} rel {out.get('rel')}; BR {b.get('BR_adm')} T_RH {b.get('T_RH')} "
      f"m_phi {b.get('m_phi')}; vt used {out.get('vt_used')}; f_need {out.get('f_need')}; f_used {out.get('f_used')}",
      flush=True)
ro = out.get('readouts') or {}
print('type-II read-out:', json.dumps(C4.clean(ro.get('typeII')))[:600], flush=True)
if TAG == 'CTRL':
    st = json.loads((J4 / 'out' / 'S3_c1_it1.json').read_text(encoding='utf-8'))
    sb = st.get('best') or {}
    print(f"CONTROL vs record S3_c1_it1: BR {b.get('BR_adm')} vs {sb.get('BR_adm')}; f_need rel "
          f"{[x / y - 1 for x, y in zip(out['f_need'], st['f_need'])]}; N5 {out['N5']} vs {st['N5']}; N6 {out['N6']} vs "
          f"{st['N6']}", flush=True)
out['sec'] = round(time.time() - t0, 1)
(HERE / 'out' / f'S3H_{TAG}.json').write_text(json.dumps(C4.clean(L.jsonable(out)), indent=1), encoding='utf-8',
                                              newline='\n')
print(f'done {out["sec"]} s; restored {L.is_restored()}', flush=True)
