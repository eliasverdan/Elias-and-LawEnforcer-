"""Referee r1 plumbing probe for Test BAU-S (synthetic card ONLY: Haar V_L from rng 20260930301, D = (2e-3, 1.0, 60) GeV;
dummy all-zero kappa tables, so the fast objectives are meaningless -- only the plumbing is tested).

In ONE spawned worker (Pool(1), initializer bau_sign_common.worker_init), sequentially:
  1. run_s_job for 'S1-profile bin 4' (record mode, bin [4e-3, 5e-3] eV), H2, tiny sizes;
  2. run_s_job for 'S2' (size mode), H2, tiny sizes;
  3. a probe of the worker's module state after the jobs (restoration).
Checks: every accepted exact record carries 'size'; profile m_1 inside the bin; S2 acceptance == size-consistency;
accepted_frozen set where the wrapper rejected; module names restored."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
import pathlib
import multiprocessing

SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import bau_sign_common as S   # noqa: E402

B = S.B
np = B.np


def dummy_tables():
    rows = []
    for init in ('thermal', 'zero'):
        for a in range(len(B.TAB_LOGK)):
            rows.append((init, a, np.zeros(len(B.TAB_LOGP)), np.zeros(len(B.TAB_Z0))))
    return B.assemble_tables(rows, np.zeros(len(B.TAB_OMEGA_LZ)))


def state_probe(_):
    return dict(fast=B.fast_eval is S._ORIG_FAST, exact=B.exact_eval is S._ORIG_EXACT,
                top=B._diverse_top is S._ORIG_TOP, mlmin=B.ML_MIN, mlmax=dict(B.ML_MAX), sscan=dict(B.S_SCAN),
                mode=dict(S._MODE))


if __name__ == '__main__':
    kw = dict(VLbase=B.haar_unitary(np.random.default_rng(20260930301)), D=np.array([2e-3, 1.0, 60.0]))
    tiny = (6, 2, 2, 2, 1, ('A', 'B'))
    tabs = dummy_tables()
    tasks = [(0, 'S1-profile bin 4', 4, 4, kw, 'variant', 'record', S.BINS[4], 'H2', tiny),
             (1, 'S2', 1, 0, kw, 'primary', 'size', None, 'H2', tiny)]
    ctx = multiprocessing.get_context('spawn')
    with ctx.Pool(1, initializer=S.worker_init, initargs=(tabs,)) as pool:
        out = [pool.apply(S.run_s_job, (t,)) for t in tasks]
        st = pool.apply(state_probe, (0,))
    for (idx, res, summary, extra, lines, secs), t in zip(out, tasks):
        if res is None:
            print('JOB %s FAILED:' % t[1], lines[-1][:2000])
            continue
        ex = res['exact']
        acc = [e for e in ex if e.get('accepted')]
        has_size = [('size' in e) for e in ex if e.get('exists') and (e.get('accepted') or e.get('accepted_frozen'))]
        print('%s: %d exact, %d accepted, label %s, %.0f s ; every accepted/frozen-accepted record has size: %s'
              % (t[1], len(ex), len(acc), summary['label'], secs, all(has_size) if has_size else 'n/a'))
        seeds = sorted({s['seed'] for s in res['stats']})
        print('   scan seeds used:', seeds[:3], '...', seeds[-2:], '(%d)' % len(seeds))
        print('   classes scanned:', sorted({s['cls'] for s in res['stats']}))
        if t[7] is not None:
            mls = [e['ml'] for e in ex]
            print('   m_1 of exact points in [%.3e, %.3e]: all inside bin %s: %s'
                  % (min(mls), max(mls), t[7], all(t[7][0] * (1 - 1e-12) <= m <= t[7][1] * (1 + 1e-12) for m in mls)))
        if t[6] == 'size':
            bad = [e for e in ex if e.get('accepted') and not (e.get('size') or {}).get('size_consistent')]
            rej = [e for e in ex if e.get('accepted_frozen')]
            rej_ok = all(not e['accepted'] and not e['size']['size_consistent'] for e in rej)
            print('   S2: accepted but not size-consistent: %d ; wrapper-rejected (accepted_frozen): %d, all consistent '
                  'with the rule: %s' % (len(bad), len(rej), rej_ok))
            print('   S2 summary n_not_accepted_in_mpmath (counts wrapper rejections too): %d'
                  % summary['n_not_accepted_in_mpmath'])
        for e in acc[:2]:
            s = e.get('size') or {}
            print('   sample size record: vt %.3e T_b %.3e c_eff(L) %.4f c_eff(MPl) %.4f window %s consistent %s resp %s'
                  % (e['sgn'] * e['avt'], s.get('T_b', float('nan')), s.get('c_eff_Lambda', float('nan')),
                     s.get('c_eff_MPl', float('nan')), s.get('vt_window'), s.get('size_consistent'),
                     s.get('resp_check')))
    print('worker state after the jobs:', st)
    print('restored:', st['fast'] and st['exact'] and st['top'] and st['mlmin'] == S._ORIG_MLMIN
          and st['mlmax'] == S._ORIG_MLMAX and st['mode'] == {'size': False})
