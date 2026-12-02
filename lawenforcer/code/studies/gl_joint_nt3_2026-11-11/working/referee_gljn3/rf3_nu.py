"""Referee of Test GL-JN3, neutrino side (Q6): K1's fit in the frame of the test's final engine record, under the
referee's own driver. GL-NT's code is reached through GL-JN2's module gljn2_nu (imported read-only for its building
blocks eval_fit and the GL-JN helpers; its s3_eval, which the test calls, is NOT called here). python 3.11 without
SR/scripts/_deps. Nothing outside the referee's folder is written.

Usage: py -3.11 -B rf3_nu.py <run>"""
import sys, os, json, math, time, pathlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
os.environ.pop('GLJN_DRY', None)
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
J3 = HERE.parents[1]; NOTES = HERE.parents[2]
J2 = NOTES / 'gl_joint_nt2_2026-11-11'
sys.path.insert(0, str(J2 / 'gljn2'))
import gljn2_nu as N2                    # noqa: E402
JN = N2.JN; L = N2.L; np = N2.np
RUN = int(sys.argv[1])
OUT = HERE / 'out'
logp = OUT / f'n01_nu_run{RUN}_output.txt'; outp = OUT / f'n01_nu_run{RUN}.json'
assert not logp.exists() and not outp.exists()
fh = open(logp, 'w', encoding='utf-8', newline='\n', buffering=1)
T0 = time.time()


def log(*a):
    s = time.strftime('%H:%M:%S', time.gmtime()) + ' ' + ' '.join(str(x) for x in a)
    print(s, flush=True); fh.write(s + '\n')


def load(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


cands = load(J2 / 'gljn2' / 'out' / 'S1_candidates_run1.json')['candidates']
c = [q for q in cands if int(q['id']) == 1][0]
eng = load(J3 / 'gljn3' / 'out' / 'S2_c1_it1.json'); rec = eng['final']
st3 = load(J3 / 'gljn3' / 'out' / 'S3_c1_it1.json')
gw = rec['base']['GW']; six = rec['L_levels']['six_M_over_MWR']
MWR, v, Lb = gw['MWR'], gw['v'], float(rec.get('Lb', 1.5e15))
md = six * MWR
f_used = rec['majorana']['f_mu_e']
res = dict(run=RUN, frame_in=dict(MWR=MWR, v=v, md=md, six=six, Lb=Lb), f_used=f_used,
           candidate=dict(M=c['M'], vt=c['vt'], BR=c['BR'], cls=c['cls'], ang=c['ang']))
log('referee nu run', RUN, 'python', sys.version.split()[0], '; frame M_WR %.8e v %.8e M_Delta %.8e Lb %.3e' % (MWR, v, md, Lb))
log('L_levels of the record:', rec['L_levels'].get('M_over_MWR'), '; type II:', json.dumps(rec.get('typeII'))[:600])


def rowof(r):
    b = r.get('best') or {}
    o = dict(vt=r.get('vt'), exists=r.get('exists'), fit=r.get('fit'), admitted=r.get('admitted'),
             n_admitted=r.get('n_admitted'), h3_rows=r.get('h3_rows'), M=r.get('M'), window=r.get('window'),
             fails_by_size_only=r.get('fails_by_size_only'), M3_le_cap=r.get('M3_le_cap'), Delta=r.get('Delta'),
             BR=b.get('BR_adm'), T_RH=b.get('T_RH'), m_phi=b.get('m_phi'), z_p=b.get('z_p'),
             pf_consistent=(r.get('pf') or {}).get('pf_consistent'), sign_consistent=(r.get('pf') or {}).get('sign_consistent'))
    if r.get('M'):
        fn = [math.sqrt(2.0) * float(m) / FR['v'] for m in r['M']]
        o['f_need'] = fn; o['rel'] = [a / b_ - 1 for a, b_ in zip(f_used, fn)]
        o['N6'] = bool(all((abs(a - b_) <= 0.02 * b_) if b_ > 0.01 else (abs(a - b_) <= 0.002) for a, b_ in zip(f_used, fn)))
    return o


FR = dict(v=v)
try:
    JN.set_c_scale(JN.read_c_scale())
    frame = JN.set_frame_point(MWR, v, md, Lb)
    res['frame'] = {k: (list(x) if isinstance(x, tuple) else x) for k, x in frame.items()}
    log('frame set:', json.dumps(L.jsonable(frame))[:500])
    card = JN.card_of(c['ang']); cmap = {q[0]: q for q in card.classes}; cls = cmap[c['cls']]
    pt = card.point(np.atleast_2d(np.asarray(c['u'], float)), cls)
    t1 = time.time()
    r1 = N2.eval_fit(card, cls, pt, c['vt'])
    base = rowof(r1); res['stored_vt'] = base
    sb = st3.get('best') or {}
    log('stored vt %.4e: fit %s admitted %s (%s of %s rows) BR %s (test %s) T_RH %s m_phi %s z_p %s; window %s; N6 rel %s '
        '(test %s) N6 %s [%.0f s]' % (c['vt'], base['fit'], base['admitted'], base['n_admitted'], base['h3_rows'], base['BR'],
                                      sb.get('BR_adm'), base['T_RH'], base['m_phi'], base['z_p'], base['window'],
                                      base.get('rel'), st3.get('rel'), base.get('N6'), time.time() - t1))
    res['against_test'] = dict(dBR=None if not base['BR'] else base['BR'] / sb['BR_adm'] - 1,
                               drel=None if not base.get('rel') else [a - b for a, b in zip(base['rel'], st3['rel'])])
    log('against the test S3 row:', res['against_test'])
    wlo, whi = r1['window']
    # K0 across the window (masses and flags only)
    grid = sorted(set([0.90 * wlo, 0.97 * wlo, 0.995 * wlo, 1.005 * wlo, c['vt'], 1.2 * wlo, math.sqrt(wlo * whi) * 0.5,
                       math.sqrt(wlo * whi), 0.5 * whi, 0.8 * whi, 0.995 * whi, 1.005 * whi, 1.1 * whi]))
    res['k0_scan'] = []
    for vt in grid:
        k = N2.eval_fit(card, cls, pt, vt, h3=False)
        o = rowof(k); res['k0_scan'].append(o)
        log('  K0 at vt %.4e (%.3f of the lower edge): exists %s fit %s size-only %s M3<=cap %s M %s rel f3 %s N6 %s'
            % (vt, vt / wlo, o['exists'], o['fit'], o['fails_by_size_only'], o['M3_le_cap'],
               None if not o['M'] else ['%.5e' % m for m in o['M']], None if not o.get('rel') else '%+.5f' % o['rel'][2],
               o.get('N6')))
    # H3 admission across the window (full z grid)
    res['h3_scan'] = []
    for nm, vt in (('1.02 x lower edge', 1.02 * wlo), ('geometric mean', math.sqrt(wlo * whi)), ('0.98 x upper edge', 0.98 * whi)):
        t1 = time.time()
        k = N2.eval_fit(card, cls, pt, vt)
        o = rowof(k); o['name'] = nm; res['h3_scan'].append(o)
        log('  H3 at %s (vt %.4e): fit %s admitted %s (%s rows) BR %s T_RH %s rel %s N6 %s [%.0f s]'
            % (nm, vt, o['fit'], o['admitted'], o['n_admitted'], o['BR'], o['T_RH'], o.get('rel'), o.get('N6'), time.time() - t1))
    # the frame moved (referee): M_Delta x 0.97, x 1.03; v and M_WR x 0.99, x 1.01 together
    res['frame_moved'] = []
    for nm, fM, fv, fd in (('M_Delta x 0.97', 1.0, 1.0, 0.97), ('M_Delta x 1.03', 1.0, 1.0, 1.03),
                           ('M_WR, v, M_Delta x 0.99', 0.99, 0.99, 0.99), ('M_WR, v, M_Delta x 1.01', 1.01, 1.01, 1.01)):
        t1 = time.time()
        JN.set_frame_point(MWR * fM, v * fv, md * fd, Lb)
        FR['v'] = v * fv
        k = N2.eval_fit(card, cls, pt, c['vt'])
        o = rowof(k); o['name'] = nm; res['frame_moved'].append(o)
        log('  frame %s at the stored vt: fit %s size-only %s admitted %s (%s rows) BR %s window %s rel %s [%.0f s]'
            % (nm, o['fit'], o['fails_by_size_only'], o['admitted'], o['n_admitted'], o['BR'], o['window'], o.get('rel'),
               time.time() - t1))
    FR['v'] = v
finally:
    L.restore()
res['restored'] = bool(L.is_restored()); res['sec'] = round(time.time() - T0, 1)
outp.write_text(json.dumps(L.jsonable(res), indent=1), encoding='utf-8', newline='\n')
log('written; restored', res['restored'], '[%.0f s]' % (time.time() - T0))
fh.close()
