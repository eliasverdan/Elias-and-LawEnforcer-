"""Referee reading (Q1, Q11): S1 at the best-fit angles in point A's frame repeated with OTHER seeds (GL-NT's
k0_search and h3_search unchanged, GL-NT's sizes; own frame setter from ref_nu). Question: do the admitted fits, the
smallest BR and the distribution of f_3 depend on the seed? Not a rerun of the frozen S1 (that is deterministic).
Usage: py -3.11 -B ref_s1.py ANG RUN"""
import sys, os, math, json, time, pickle, pathlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_nu as RN                         # noqa: E402  (own driver: frame setter; imports glnt_lib, glnt_engine)
L, E, B, S, np = RN.L, RN.E, RN.B, RN.S, RN.np
import glnt_search as GS                    # noqa: E402  (GL-NT, read-only)

SEEDS_K0 = dict(A=20261111100000, B=20261111600000)        # the test used 20261109100000 / 20261109600000
SEEDS_H3 = dict(A=20261111200000, B=20261111700000)        # the test used 20261109200000 / 20261109700000
JOB = dict(BF=40, FREE=41)                                  # the test used 20, 21


def main(ang, run):
    outp = HERE / 'out' / f'ref_s1_{ang}_run{run}.json'
    assert not outp.exists()
    logf = open(HERE / 'out' / f'ref_s1_{ang}_run{run}_output.txt', 'w', encoding='utf-8', newline='\n')

    def log(s):
        print(s, flush=True); logf.write(str(s) + '\n'); logf.flush()
    fa = json.loads((HERE.parent / 'GLJN_FRAME_A.json').read_text(encoding='utf-8'))
    fr = RN.my_frame(fa['MWR'], fa['v'], fa['md'], fa['Lb'])
    log('referee S1 %s run %d %s ; frame %s' % (ang, run, L.utc(), json.dumps(fr, default=str)))
    out = dict(ang=ang, frame=fr, seeds=dict(k0=SEEDS_K0, h3=SEEDS_H3, job=JOB[ang]))
    try:
        card = B.Card('T0-P(real)', 'R', history='H2', free_osc=(ang == 'FREE'))
        with open(L.GLNR_DIR / 'kappa_tables.pkl', 'rb') as f:
            tabs = pickle.load(f)
        k0 = GS.k0_search(card, JOB[ang], SEEDS_K0, log=lambda s: None, tag='K0 %s' % ang)
        fits = [e for e in k0['exact'] if e.get('fit')]
        log('K0: exact %d fits %d F_exact max %.4f (%.0f s)' % (k0['n_exact'], k0['n_fits'], k0['F_exact_max'],
                                                              k0['seconds']))
        rows = []
        if fits:
            h3 = GS.h3_search(card, JOB[ang], fits, SEEDS_H3, tabs, log=lambda s: None, tag='H3 %s' % ang)
            for c in h3['candidates']:
                hh = c['h3']
                if not hh.get('prepared'):
                    continue
                br = RN.best_row(hh['rows'])
                if br is None:
                    continue
                rows.append(dict(M=hh['M'], f3=RN.SQ2 * hh['M'][2] / fa['v'], BR=br['BR_adm'], p=br['p'], z_p=br['z_p'],
                                 T_RH=br['T_RH'], vt=c['k0']['vt'], F=c['k0']['F'], cls=c['cls']))
            rows.sort(key=lambda q: q['BR'])
            log('H3: candidates %d admitted %d (%.0f s)' % (len(h3['candidates']), len(rows), h3['seconds']))
            for q in rows:
                log('  M (%.3e, %.3e, %.3e) f_3 %.5f BR %.4e p %d z_p %g T_RH %.3e cls %d' % (*q['M'], q['f3'], q['BR'],
                                                                                         q['p'], q['z_p'], q['T_RH'],
                                                                                         q['cls']))
        out.update(k0=dict(n_exact=k0['n_exact'], n_fits=k0['n_fits'], F_exact_max=k0['F_exact_max']), admitted=rows)
    finally:
        L.restore()
    outp.write_text(json.dumps(L.jsonable(out), indent=1, default=str), encoding='utf-8', newline='\n')
    log('done %s restored %s' % (L.utc(), L.is_restored()))


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]))
