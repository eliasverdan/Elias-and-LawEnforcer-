"""Referee (Test SP): re-run the neutrino evaluation (GL-JN2 s3_eval, read-only) at one point from the stored engine record
out/rec_<P>.json and compare with out/SP_<P>_O4.json. Writes only referee/ref_nu_<P>.json. Usage: py -3.11 -B ref_nu.py P"""
import sys, os, json, pathlib, time
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
os.environ.pop('GLJN_DRY', None)
sys.stdout.reconfigure(encoding='utf-8')
H = pathlib.Path(__file__).resolve().parents[1]
NOTES = H.parents[1]
J4 = NOTES / 'gl_joint_nt4_2026-11-11' / 'gljn4'
sys.path.insert(0, str(J4))
import gljn4_common as C4                # noqa
sys.path.insert(1, str(C4.J2 / 'gljn2'))
import gljn2_nu as N2                    # noqa
L = N2.L
P = sys.argv[1]
t0 = time.time()
c = C4.candidates()[1]
rec = json.loads((H / 'out' / f'rec_{P}.json').read_text(encoding='utf-8'))['s2']['final']
r = N2.s3_eval(c, rec, log=lambda m: None)
st = json.loads((H / 'out' / f'SP_{P}_O4.json').read_text(encoding='utf-8'))
cmp = {}
for k in ('M_fit', 'f_need', 'rel'):
    cmp[k] = [(a, b, (a / b - 1) if b else None) for a, b in zip(r[k], st[k])]
for k in ('BR_adm', 'T_RH', 'm_phi'):
    a, b = (r.get('best') or {}).get(k), (st.get('best') or {}).get(k)
    cmp[k] = (a, b, (a / b - 1) if (a and b) else None)
cmp['N5'] = (r['N5'], st['N5']); cmp['N6'] = (r['N6'], st['N6'])
cmp['stored_fit_M'] = c['M']; cmp['v_frame'] = r['frame_engine']['v']
cmp['M_fit_over_storedM'] = [a / b for a, b in zip(r['M_fit'], c['M'])]
cmp['sec'] = round(time.time() - t0, 1)
print(json.dumps(L.jsonable(cmp), indent=1, default=str))
(H / 'referee' / f'ref_nu_{P}.json').write_text(json.dumps(L.jsonable(cmp), indent=1, default=str), encoding='utf-8')
