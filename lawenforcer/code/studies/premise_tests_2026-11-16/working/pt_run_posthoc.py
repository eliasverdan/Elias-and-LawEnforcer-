"""POST-HOC variant of pt_run.py: PT-CP with theta_tree = 0 imposed exactly.
Tests PT-M and PT-CP: the runs (protocol ../PROTOCOL_PT.txt, frozen). Usage (engine's interpreter, thread pins set):
  python -u pt_run.py > pt_run_run1_output.txt
Appends one record per job to pt_jobs.jsonl (resume: finished jobs are skipped)."""
import sys, os, json, math, time, hashlib, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pt_models as P                      # imports ty_common first (vendored numpy, scipy)
import numpy as np
T = P.T

# POST-HOC jobs (not in the frozen protocol): theta_tree = 0 imposed exactly, three branches, both orderings
JOBS = [('CPx0', 'NO', 8901), ('CPx1', 'NO', 8902), ('CPx2', 'NO', 8903),
        ('CPx0', 'IO', 8911), ('CPx1', 'IO', 8912), ('CPx2', 'IO', 8913)]


def main():
    proto = (HERE.parent / 'PROTOCOL_PT.txt').read_bytes()
    mark = b'----- marker: everything above this line is frozen -----'
    ph = hashlib.sha256(proto[:proto.index(mark)]).hexdigest()
    print('PT protocol prefix sha256', ph, flush=True)
    rt = T.runtime_check()
    print('runtime pins pass:', rt['pass'], '| python', rt['python']['version'], '| numpy', rt['numpy']['version'],
          '| scipy', rt['scipy']['version'], '|', rt['env']['value'], flush=True)
    if not rt['pass']:
        raise SystemExit('runtime pins fail')
    h, nmark = T.prefix_hash()
    print('Test Y frozen prefix check:', h == T.EXPECTED_SHA, flush=True)
    fout = HERE / 'pt_jobs_posthoc.jsonl'
    done = set()
    if fout.exists():
        for l in open(fout, encoding='utf-8'):
            q = json.loads(l); done.add((q['premise'], q['ordering']))
    T.fit_many = P.fit_many                 # global_search calls the module-level fit_many; workers build PTModel
    pool = T.make_pool(T.N_WORKERS)
    data = {o: T.data_at(T.MR, o, 'SK', None, True) for o in ('NO', 'IO')}
    t00 = time.time()
    for prem, ordr, seed in JOBS:
        if (prem, ordr) in done:
            continue
        model = P.PTModel(premise=prem, form='V2')
        print(f'job {prem}-{ordr}: seed {seed}, budget variant ({T.BUDGET_VARIANT["n_starts"]} starts)', flush=True)
        res = T.global_search(pool, model, data[ordr], T.BUDGET_VARIANT, seed, log=True)
        ba = res['best_admissible']
        rec = dict(premise=prem, ordering=ordr, seed=seed, protocol_sha256=ph, elapsed_s=res['elapsed_s'],
                   s2_history=res['s2_history'], s2_capped=res['s2_capped'], n_failed=res['n_failed'],
                   s1_quantiles=res['s1_quantiles'])
        if ba is None:
            rec.update(label='POOR', reason='no admissible fit',
                       best_total=float(res['best']['total']), best_chi2=float(res['best']['chi2']),
                       best_viol=float(res['best']['viol']))
        else:
            rec.update(label=T.fit_label(ba['chi2'], ba['max_pull']), chi2=float(ba['chi2']),
                       max_pull=float(ba['max_pull']), viol=float(ba['viol']))
            tops = res['top_admissible'][:20]
            rows = []
            for r in tops:
                sm = T.summary(model, r['x'], data[ordr])
                mm = model.matrices(np.asarray(r['x'])[None, :])
                rows.append(dict(chi2=sm['chi2'], max_pull=sm['max_pull'], viol=sm['viol'],
                                 worst=max(sm['pulls'], key=lambda k: abs(sm['pulls'][k])),
                                 theta_tree=float(mm['theta_tree'][0]),
                                 m_lightest_eV=sm['m_lightest_low_eV'], delta_pmns_deg=sm['delta_pmns_deg'],
                                 mbb_eV=sm['mbb_low_eV'], heavy_masses_GeV=sm['heavy_masses_GeV'],
                                 typeII_share=sm['typeII_share'], v126=sm['v126'], vt=sm['vt'],
                                 arg_r=float(np.angle(sm['r'])), arg_s=float(np.angle(sm['s'])),
                                 pulls=sm['pulls'], x=sm['x']))
            rec['top'] = rows
        with open(fout, 'a', encoding='utf-8') as fh:
            fh.write(json.dumps(T._jsonable(rec)) + '\n')
        if ba is None:
            print(f'  -> POOR (no admissible fit); best total {rec["best_total"]:.4g}, chi2 {rec["best_chi2"]:.4g}, '
                  f'viol {rec["best_viol"]:.3g}', flush=True)
        else:
            good = [r for r in rec['top'] if T.fit_label(r['chi2'], r['max_pull']) != 'POOR']
            th = [abs(r['theta_tree']) for r in good] or [float('nan')]
            print(f'  -> {rec["label"]}: chi2 {rec["chi2"]:.4g}, max pull {rec["max_pull"]:.3f} '
                  f'({rec["top"][0]["worst"]}), viol {rec["viol"]:.2e}; non-POOR in top 20: {len(good)}; '
                  f'|theta_tree| over them: min {min(th):.3g}, max {max(th):.3g}', flush=True)
    pool.shutdown()
    print(f'done in {time.time() - t00:.0f} s', flush=True)


if __name__ == '__main__':
    main()
