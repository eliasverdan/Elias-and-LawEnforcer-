"""Test GL-JN4, neutrino side (S3): a candidate's fit in the frame of an engine record, with GL-JN2's own s3_eval
(N/gl_joint_nt2_2026-11-11/gljn2/gljn2_nu.py, imported read-only; its drivers s1, select, s3 are NOT called: they
assert GL-JN2's freeze and write into GL-JN2's folder). A copy of GL-JN3's gljn3_nu.py. Python 3.11 WITHOUT
SR/scripts/_deps, as GL-NT's code requires. Nothing outside N/gl_joint_nt4_2026-11-11/ is written.

Usage (py -3.11 -B gljn4_nu.py ...):
  control RUN        C7 (before the freeze): GL-JN3's stored engine record of K1 at iteration 1 -> its stored S3 row
  s3 CAND TAG RUN    decisive: candidate CAND (1 = K1, 2 = K2; GL-JN2's stored fits) in the frame of this test's
                     engine record out/S2_c<CAND>_<TAG>.json (TAG = it0, it1 or it2): N5, N6 and the read-outs.
                     Output out/S3_c<CAND>_<TAG>.json (never overwritten)."""
import sys, os, json, pathlib, time
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
os.environ.pop('GLJN_DRY', None)
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gljn4_common as C4                # noqa: E402
sys.path.insert(1, str(C4.J2 / 'gljn2'))
import gljn2_nu as N2                    # noqa: E402  (GL-JN2, read-only)

L = N2.L
PINS = ('gljn4/gljn4_nu.py',)


class Tee:
    def __init__(self, path, base):
        self.fh = open(path, 'w', encoding='utf-8', newline='\n', buffering=1); self.base = base

    def write(self, s):
        self.base.write(s); self.fh.write(s)

    def flush(self):
        self.base.flush(); self.fh.flush()


def nofile(p):
    if pathlib.Path(p).exists():
        raise SystemExit('ABORT: %s exists' % p)
    return p


def control(run):
    C4.check_sources(C4.NU_SOURCES)
    outp = nofile(C4.OUT / ('C7_run%d.json' % run))
    sys.stdout = Tee(nofile(C4.OUT / ('C7_run%d_output.txt' % run)), sys.stdout)
    t0 = time.time()
    print('GL-JN4 C7 run %d %s python %s ; code %s' % (run, C4.utc(), sys.version.split()[0], C4.code_hashes()), flush=True)
    c = C4.candidates()[1]
    rec = C4.load(C4.J3OUT / 'S2_c1_it1.json')['final']
    st = C4.load(C4.J3OUT / 'S3_c1_it1.json')
    res = N2.s3_eval(c, rec)
    b = res.get('best') or {}; sb = st.get('best') or {}
    dBR = b['BR_adm'] / sb['BR_adm'] - 1
    dfn = [x / y - 1 for x, y in zip(res['f_need'], st['f_need'])]
    ok = bool(abs(dBR) < 1e-9 and max(abs(x) for x in dfn) < 1e-12 and res['N5'] == st['N5'] and res['N6'] == st['N6']
              and res['N5'] and res['N6'] and abs(b['BR_adm'] - 2.181423986e-2) < 5e-12)
    print('C7: GL-JN3 K1 final record -> BR %.10e (stored %.10e, rel %.1e; the brief: 2.181423986e-2); f_need rel %s; N5 %s N6 %s '
          '(rel %s) -> CONTROL C7: %s [%.0f s]' % (b['BR_adm'], sb['BR_adm'], dBR, dfn, res['N5'], res['N6'],
                                                  res['rel'], 'PASS' if ok else 'FAIL', time.time() - t0), flush=True)
    out = dict(BR=b['BR_adm'], BR_stored=sb['BR_adm'], dBR=dBR, dfn=dfn, N5=res['N5'], N6=res['N6'], rel=res['rel'],
               readouts=res.get('readouts'), restored=L.is_restored(), ok=bool(ok and L.is_restored()),
               code=C4.code_hashes(), utc=C4.utc())
    C4.dump(outp, L.jsonable(out))


def s3(cand, tag, run):
    h = C4.assert_frozen(PINS, C4.NU_SOURCES)
    outp = nofile(C4.OUT / ('S3_c%d_%s.json' % (cand, tag)))
    sys.stdout = Tee(nofile(C4.OUT / ('S3_c%d_%s_run%d_output.txt' % (cand, tag, run))), sys.stdout)
    t0 = time.time()
    print('GL-JN4 S3 candidate %d %s run %d %s ; prefix %s ; python %s' % (cand, tag, run, C4.utc(), h,
                                                                        sys.version.split()[0]), flush=True)
    c = C4.candidates()[cand]
    src = C4.OUT / ('S2_c%d_%s.json' % (cand, tag))
    eng = C4.load(src)
    rec = eng['final']
    out = dict(cand=cand, tag=tag, role=c['role'], frozen_prefix_sha256=h, engine_record=src.name, code=C4.code_hashes(),
               engine_record_sha256=C4.sha256_file(src),
               fit_S1=dict(M=c['M'], f=c['f'], vt=c['vt'], BR=c['BR'], origin=c['origin']))
    if not (rec.get('adm') and rec.get('gw_ok') and rec['L_levels']['six_M_over_MWR']):
        out.update(frame=None, N5=None, N6=None, note='no GW point or no positive six-fold Delta_L level: no frame')
        print(out['note'])
        C4.dump(outp, out)
        return
    out.update(N2.s3_eval(c, rec))
    ro = out.get('readouts') or {}
    rv = ro.get('N6_residual_by_vt') or {}
    print('N6 residuals (f_used / f_need - 1), family by family: %s' % out.get('rel'))
    print('N6 residual of f_3 by vt: %s' % {k: (None if (v is None or 'rel' not in v) else v['rel'][2])
                                             for k, v in rv.items()})
    print('with the engine type-II coefficient: %s' % json.dumps(C4.clean(ro.get('typeII'))))
    b = out.get('best') or {}
    print('RESULT c%d %s: N5 %s N6 %s ; BR %s T_RH %s m_phi %s z_p %s ; vt used %s ; f_need %s ; f_used %s'
          % (cand, tag, out.get('N5'), out.get('N6'), b.get('BR_adm'), b.get('T_RH'), b.get('m_phi'), b.get('z_p'),
             out.get('vt_used'), out.get('f_need'), out.get('f_used')))
    out['sec'] = round(time.time() - t0, 1)
    C4.dump(outp, L.jsonable(out))
    print('S3 done %s ; restored %s ; [%.0f s]' % (C4.utc(), L.is_restored(), time.time() - t0), flush=True)


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'control':
        control(int(sys.argv[2]))
    elif cmd == 's3':
        s3(int(sys.argv[2]), sys.argv[3], int(sys.argv[4]))
    else:
        raise SystemExit('unknown command')
