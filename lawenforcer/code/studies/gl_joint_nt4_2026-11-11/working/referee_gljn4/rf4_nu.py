"""Referee of Test GL-JN4, neutrino side (Q7, Q9): K1's fit in the frame of a point, under the referee's own driver
(after the GL-JN3 referee's rf3_nu.py). GL-NT's code is reached through GL-JN2's module gljn2_nu (imported read-only
for its building blocks eval_fit and the GL-JN helpers; its s3_eval, which the test calls, is NOT called here).
The frames are the referee's own (out/a025_frame_run1.json: own GW point, own Hessian block for the left-triplet
level, the Majorana couplings read from the engine's up-run at the own GW scale). python 3.11 without
SR/scripts/_deps. Nothing outside the referee's folder is written.

Usage: py -3.11 -B rf4_nu.py <run>"""
import sys, os, json, math, time, pathlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
os.environ.pop('GLJN_DRY', None)
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
J4 = HERE.parents[1]; NOTES = HERE.parents[2]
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
frames = load(OUT / 'a025_frame_run1.json')['frames']
st4 = load(J4 / 'gljn4' / 'out' / 'S3_c1_it1.json')
eng4 = load(J4 / 'gljn4' / 'out' / 'S2_c1_it1.json')['final']
res = dict(run=RUN, candidate=dict(M=c['M'], vt=c['vt'], BR=c['BR'], cls=c['cls'], ang=c['ang']), targets={})
log('referee nu run', RUN, 'python', sys.version.split()[0])
FR = dict(v=None, f_used=None)


def rowof(r):
    b = r.get('best') or {}
    o = dict(vt=r.get('vt'), exists=r.get('exists'), fit=r.get('fit'), admitted=r.get('admitted'),
             n_admitted=r.get('n_admitted'), h3_rows=r.get('h3_rows'), M=r.get('M'), window=r.get('window'),
             fails_by_size_only=r.get('fails_by_size_only'), M3_le_cap=r.get('M3_le_cap'), Delta=r.get('Delta'),
             BR=b.get('BR_adm'), T_RH=b.get('T_RH'), m_phi=b.get('m_phi'), z_p=b.get('z_p'),
             pf_consistent=(r.get('pf') or {}).get('pf_consistent'), sign_consistent=(r.get('pf') or {}).get('sign_consistent'))
    if r.get('M'):
        fn = [math.sqrt(2.0) * float(m) / FR['v'] for m in r['M']]
        o['f_need'] = fn; o['rel'] = [a / b_ - 1 for a, b_ in zip(FR['f_used'], fn)]
        o['N6'] = bool(all((abs(a - b_) <= 0.02 * b_) if b_ > 0.01 else (abs(a - b_) <= 0.002) for a, b_ in zip(FR['f_used'], fn)))
    return o


try:
    JN.set_c_scale(JN.read_c_scale())
    card = JN.card_of(c['ang']); cmap = {q[0]: q for q in card.classes}; cls = cmap[c['cls']]
    pt = card.point(np.atleast_2d(np.asarray(c['u'], float)), cls)
    for nm in ('tied_K1_it1', 'opp_it0', 'opp_it1couplings'):
        fr = frames[nm]
        MWR, v, md, Lb = fr['MWR'], fr['v'], fr['md'], float(fr['Lb'])
        FR['v'] = v; FR['f_used'] = fr['f_mu_e']
        T = dict(frame_in=dict(MWR=MWR, v=v, md=md, Lb=Lb, md_over_MWR=fr['md_over_MWR']), f_used=fr['f_mu_e'], f_in=fr['f_in'])
        frame = JN.set_frame_point(MWR, v, md, Lb)
        T['frame'] = {k: (list(x) if isinstance(x, tuple) else x) for k, x in frame.items()}
        log(f'=== {nm}: own frame M_WR {MWR:.9e} v {v:.9e} M_Delta {md:.9e}; frame set:', json.dumps(L.jsonable(frame))[:400])
        t1 = time.time()
        r1 = N2.eval_fit(card, cls, pt, c['vt'])
        base = rowof(r1); T['stored_vt'] = base
        log('stored vt %.4e: fit %s admitted %s (%s of %s rows) BR %s T_RH %s m_phi %s z_p %s; window %s; N6 rel %s N6 %s [%.0f s]'
            % (c['vt'], base['fit'], base['admitted'], base['n_admitted'], base['h3_rows'], base['BR'], base['T_RH'],
               base['m_phi'], base['z_p'], base['window'], base.get('rel'), base.get('N6'), time.time() - t1))
        if nm == 'tied_K1_it1':
            sb = st4['fixed_vt'].get('best') or {}
            T['against_test'] = dict(BR_test=sb.get('BR_adm'), dBR=None if not base['BR'] else base['BR'] / sb['BR_adm'] - 1,
                                     f_need_test=st4['f_need'],
                                     df_need=[a / b - 1 for a, b in zip(base['f_need'], st4['f_need'])],
                                     window_test=st4['fixed_vt']['window'])
            log('against the test S3 row:', T['against_test'])
        wlo, whi = r1['window']
        T['vt_over_lower_edge'] = c['vt'] / wlo
        grid = sorted(set([0.97 * wlo, 0.995 * wlo, 1.005 * wlo, c['vt'], 1.2 * wlo, math.sqrt(wlo * whi), 0.5 * whi,
                           0.995 * whi, 1.005 * whi]))
        T['k0_scan'] = []
        for vt in grid:
            k = N2.eval_fit(card, cls, pt, vt, h3=False)
            o = rowof(k); T['k0_scan'].append(o)
            log('  K0 at vt %.4e (%.3f of the lower edge): exists %s fit %s size-only %s M3<=cap %s rel %s N6 %s'
                % (vt, vt / wlo, o['exists'], o['fit'], o['fails_by_size_only'], o['M3_le_cap'],
                   None if not o.get('rel') else ['%+.6f' % q for q in o['rel']], o.get('N6')))
        T['h3_scan'] = []
        pts_ = [('geometric mean', math.sqrt(wlo * whi))]
        if nm == 'tied_K1_it1':
            pts_ = [('1.02 x lower edge', 1.02 * wlo), ('geometric mean', math.sqrt(wlo * whi)), ('0.98 x upper edge', 0.98 * whi)]
        for nm2, vt in pts_:
            t1 = time.time()
            k = N2.eval_fit(card, cls, pt, vt)
            o = rowof(k); o['name'] = nm2; T['h3_scan'].append(o)
            log('  H3 at %s (vt %.4e): fit %s admitted %s (%s rows) BR %s T_RH %s rel %s N6 %s [%.0f s]'
                % (nm2, vt, o['fit'], o['admitted'], o['n_admitted'], o['BR'], o['T_RH'], o.get('rel'), o.get('N6'),
                   time.time() - t1))
        if nm == 'tied_K1_it1':
            # the frame moved: M_Delta x 0.97 (the fit sits a few per cent above the window's lower edge)
            T['frame_moved'] = []
            for nm2, fd in (('M_Delta x 0.97', 0.97), ('M_Delta x 0.93', 0.93)):
                t1 = time.time()
                JN.set_frame_point(MWR, v, md * fd, Lb)
                k = N2.eval_fit(card, cls, pt, c['vt'])
                o = rowof(k); o['name'] = nm2; T['frame_moved'].append(o)
                log('  frame %s at the stored vt: fit %s size-only %s admitted %s (%s rows) BR %s window %s [%.0f s]'
                    % (nm2, o['fit'], o['fails_by_size_only'], o['admitted'], o['n_admitted'], o['BR'], o['window'],
                       time.time() - t1))
        res['targets'][nm] = T
        outp_part = OUT / f'n01_nu_part_{nm}_run{RUN}.json'
        outp_part.write_text(json.dumps(L.jsonable(T), indent=1), encoding='utf-8', newline='\n')
finally:
    L.restore()
res['restored'] = bool(L.is_restored()); res['sec'] = round(time.time() - T0, 1)
outp.write_text(json.dumps(L.jsonable(res), indent=1), encoding='utf-8', newline='\n')
log('written; restored', res['restored'], '[%.0f s]' % (time.time() - T0))
fh.close()
