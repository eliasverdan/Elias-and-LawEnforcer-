"""Check PP, neutrino side (S3): K1's fit in the frame of an engine record, with GL-JN2's own s3_eval
(N/gl_joint_nt2_2026-11-11/gljn2/gljn2_nu.py, imported read-only; its s3 driver is NOT called: it asserts GL-JN2's
freeze and writes into GL-JN2's folder). Runs under python 3.11 WITHOUT SR/scripts/_deps, as GL-NT's code requires.

Usage (py -3.11 -B pp_nu.py WHICH RUN [S2RUN]):
  WHICH = stored     the control: GL-JN2's stored engine record of K1 at iteration 1 -> its stored S3 row
  WHICH = completed  this check's re-solved record out/S2_K1_run<S2RUN>.json -> N5, N6
Output out/S3_K1_<WHICH>_run<RUN>.json (never overwritten)."""
import sys, os, json, pathlib, time
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
J2G = NOTES / 'gl_joint_nt2_2026-11-11' / 'gljn2'
sys.path.insert(0, str(J2G))
import gljn2_nu as N2                    # noqa: E402  (GL-JN2, read-only)

C2 = N2.C2; L = N2.L
OUT = HERE / 'out'


def main(which, run, s2run=1):
    outp = OUT / ('S3_K1_%s_run%d.json' % (which, run))
    if outp.exists():
        raise SystemExit('ABORT: %s exists' % outp)
    t0 = time.time()
    print('PP S3 K1 %s run %d %s python %s' % (which, run, C2.utc(), sys.version.split()[0]), flush=True)
    cs = C2.load(J2G / 'out' / 'S1_candidates_run1.json')
    c = [q for q in cs['candidates'] if q['id'] == 1][0]
    if which == 'stored':
        src = J2G / 'out' / 'S2_c1_it1.json'
    else:
        src = OUT / ('S2_K1_run%d.json' % s2run)
    rec = C2.load(src)['final']
    out = dict(which=which, engine_record=str(src.name), engine_record_sha256=C2.sha256_file(src), role=c['role'],
               fit_S1=dict(M=c['M'], f=c['f'], vt=c['vt'], BR=c['BR'], origin=c['origin']))
    if not (rec.get('adm') and rec.get('gw_ok') and rec['L_levels']['six_M_over_MWR']):
        out.update(frame=None, N5=None, N6=None, note='no GW point or no positive six-fold Delta_L level: no frame')
        print(out['note'])
        C2.dump(outp, out)
        return
    out.update(N2.s3_eval(c, rec))
    st = C2.load(J2G / 'out' / 'S3_c1_it1.json')
    b = out.get('best') or {}; sb = st.get('best') or {}
    cmp_ = dict(BR=b.get('BR_adm'), BR_stored=sb.get('BR_adm'),
                BR_rel=(b['BR_adm'] / sb['BR_adm'] - 1) if b and sb else None,
                f_need_rel=[x / y - 1 for x, y in zip(out.get('f_need', []), st['f_need'])],
                rel=out.get('rel'), rel_stored=st.get('rel'), N5=out.get('N5'), N5_stored=st.get('N5'),
                N6=out.get('N6'), N6_stored=st.get('N6'), T_RH=b.get('T_RH'), T_RH_stored=sb.get('T_RH'),
                m_phi=b.get('m_phi'), m_phi_stored=sb.get('m_phi'),
                frame_rel={k: (out['frame'][k] / st['frame'][k] - 1) for k in ('k', 'M_WR', 'w', 'cap_value', 'T_G',
                                                                             'TAIL_M', 'G_R')},
                M_DELTA_rel=out['frame']['M_DELTA'][0] / st['frame']['M_DELTA'][0] - 1)
    out['against_stored_S3'] = cmp_
    if which == 'stored':
        ok = bool(cmp_['BR_rel'] is not None and abs(cmp_['BR_rel']) < 1e-9
                  and max(abs(x) for x in cmp_['f_need_rel']) < 1e-12 and out['N5'] == st['N5'] and out['N6'] == st['N6'])
        out['control_ok'] = ok
        print('CONTROL (stored record -> stored S3 row): BR %.10e (stored %.10e, rel %.1e); f_need rel %s; N5 %s N6 %s '
              '-> %s' % (cmp_['BR'], cmp_['BR_stored'], cmp_['BR_rel'], cmp_['f_need_rel'], out['N5'], out['N6'],
                         'PASS' if ok else 'FAIL'), flush=True)
    else:
        print('COMPLETED against the stored S3 row: %s' % json.dumps(C2.clean(cmp_)), flush=True)
    out['sec'] = round(time.time() - t0, 1)
    C2.dump(outp, L.jsonable(out))
    print('S3 done %s ; restored %s ; [%.0f s]' % (C2.utc(), L.is_restored(), time.time() - t0), flush=True)


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 1)
