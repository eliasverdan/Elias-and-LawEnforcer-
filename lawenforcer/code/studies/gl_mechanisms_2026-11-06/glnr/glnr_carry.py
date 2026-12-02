"""glnr_carry.py -- Test GL-NR decisive carry-over evaluations (protocol s.4.4).  DECISIVE: asserts the frozen prefix
hash first.

Every evaluation is the record's exact evaluator (bau_common.exact_from_mhat, every configuration of the bracket) at
glnr_lib.set_k(k, band, tail='mov', cap='record'), at a recorded (or searched) physical point with vt -> k vt (the
'fixed vt' route; C3 checks it against the record's chart route), followed by the P_F record (Test BAU-S's pf_record,
the band in force).  The window condition M_3 <= m3max(k) is applied in the analysis, not here.

Phases (argument):
  A1  the record's strict H2 passes with vt > 0 and M_3 <= m3max(1.70): in H2 and H1, both bands, at K(point).
  A2  W*: recorded (point, history) with vt > 0, M_3 <= m3max(1.70), recorded R_lo >= R_thr/2: own history, both
      bands, at K(point).
  A3  the gap set: the record's strict passes with vt > 0 and M_3 <= 1.2e14 that are P_F-consistent in the record or
      carry no P_F record (Test BAU run 1, Test BAU-E): own history, both bands, at every k of K_C.
  A4  the broad set: recorded (point, history) with vt > 0, M_3 <= m3max(1.70), R_hi >= R_thr and R_lo < R_thr/2:
      own history, both bands, at k in {k0(point), 1.70}.
  B   the search points: accepted exact points of search_out/ with vt > 0, M_3 <= m3max(1.70) and R_lo >= R_thr/2:
      same history and band at every k of K(point) other than the job's k; other history at the job's k.
  C   the tail-rule reading: every window pass found in A1-A4, B and the searches, re-evaluated with tail='abs'.
K_C = (1.14, 1.25, 1.40, 1.55, 1.70); k0(point) = max(1.14, k_need (1 + 1e-9)), k_need = M_3 g_R / (0.5681 m_R);
K(point) = {k0} + {k in K_C : k >= k0}; a point with k_need > 1.70 is not evaluated in A1, A2, A4 and B.
Output: carry_out/<phase>.jsonl (one line per evaluation; resumable), glnr_carry_<phase>_run<N>_output.txt.
"""
import sys
import json
import time
import math
import traceback
sys.dont_write_bytecode = True
import glnr_lib as L

H = L.assert_frozen()
B, S, np = L.B, L.S, L.np
phase = sys.argv[1]
run = int(sys.argv[2]) if len(sys.argv) > 2 else 1
# deviation D2: optional split PART/NPARTS (tasks with index % NPARTS == PART; own jsonl and log); tasks unchanged
PART, NPARTS = (int(x) for x in sys.argv[3].split('/')) if len(sys.argv) > 3 else (0, 1)
SUF = '' if NPARTS == 1 else '_p%d' % PART
OUT = L.GLNR / 'carry_out'
OUT.mkdir(exist_ok=True)
logp = L.GLNR / ('glnr_carry_%s%s_run%d_output.txt' % (phase, SUF, run))
if logp.exists():
    raise SystemExit('ABORT: %s exists' % logp)
sys.stdout = L.Tee(logp)
K_C = (1.14, 1.25, 1.40, 1.55, 1.70)
M3W = L.m3max(1.70)
R_THR = B.R_THR
KEEP = ('accepted', 'exists', 'M', 'R_lo', 'R_hi', 'R_core_lo', 'R_core_hi', 'R_seq_lo', 'R_seq_hi', 'R_c', 'Delta',
        'DL2', 'DL2_max', 'hierarchical', 'hierarchical_alt', 'dominant', 'staged', 'tail', 'heavy_overlap',
        'ml', 'Sigma', 'mbb', 'delta', 's23', 'cls', 'sgn', 'avt', 'vt_used', 'env_fallback')
KEEP_PF = ('T_b', 'c_eff_Lambda', 'c_eff_MPl', 'sign_consistent', 'pf_consistent', 'window_abs_vt', 'verdict',
           'precision_fallback', 'L_s_dev', 'MDelta_implied')


def k_need(M3):
    return M3 * L.GR_W1 / (L.FCAP * L.MR0)


def k0_of(M3):
    return max(1.14, k_need(M3) * (1 + 1e-9))


def kset(M3):
    k0 = k0_of(M3)
    return [k0] + [k for k in K_C if k >= k0 and abs(k - k0) > 1e-12]


def slim(e):
    out = {k: e.get(k) for k in KEEP}
    pf = e.get('pf') or {}
    out['pf'] = {k: pf.get(k) for k in KEEP_PF} if pf else None
    return out


def record_sets():
    W, G = {}, {}
    for src, hist, bf, e, pfr in L.record_points():
        if not e.get('accepted') or 'M' not in e or L.vt_of(e) <= 0:
            continue
        M3 = max(e['M'])
        pk = L.point_key(e)
        if M3 <= M3W:
            d = W.setdefault((pk, hist), dict(e=e, M3=M3, bf=bf, src=src, hist=hist, R_lo=-np.inf, R_hi=-np.inf,
                                              strict=False))
            d['R_lo'] = max(d['R_lo'], e['R_lo'])
            d['R_hi'] = max(d['R_hi'], e['R_hi'])
            d['strict'] |= L.is_strict(e)
        if M3 <= 1.2e14 and L.is_strict(e) and ((e.get('pf') or {}).get('pf_consistent') or not e.get('pf')):
            G.setdefault((pk, hist), dict(e=e, M3=M3, bf=bf, src=src, hist=hist))
    return W, G


def tasks_for_phase():
    """(task key, point record, origin dict, history, band, k) in a fixed order."""
    out = []
    if phase in ('A1', 'A2', 'A3', 'A4'):
        W, G = record_sets()
        if phase == 'A1':
            sel = sorted([v for v in W.values() if v['strict'] and v['hist'] == 'H2'], key=lambda v: v['M3'])
            for v in sel:
                for h in ('H2', 'H1'):
                    for band in ('abs', 'mov'):
                        for k in kset(v['M3']):
                            out.append((v, h, band, k))
        elif phase == 'A2':
            sel = sorted([v for v in W.values() if v['R_lo'] >= R_THR / 2], key=lambda v: (v['hist'], v['M3']))
            for v in sel:
                for band in ('abs', 'mov'):
                    for k in kset(v['M3']):
                        out.append((v, v['hist'], band, k))
        elif phase == 'A3':
            sel = sorted(G.values(), key=lambda v: (v['hist'], v['M3']))
            for v in sel:
                for band in ('abs', 'mov'):
                    for k in K_C:
                        out.append((v, v['hist'], band, k))
        else:
            sel = sorted([v for v in W.values() if v['R_hi'] >= R_THR and v['R_lo'] < R_THR / 2],
                         key=lambda v: (v['hist'], v['M3']))
            for v in sel:
                for band in ('abs', 'mov'):
                    for k in sorted({k0_of(v['M3']), 1.70}):
                        out.append((v, v['hist'], band, k))
    elif phase == 'B':
        for p in sorted((L.GLNR / 'search_out').glob('job_*.json')):
            jb = json.loads(p.read_text(encoding='utf-8'))
            if jb.get('failed'):
                continue
            j = jb['job']
            for e in jb['res']['exact']:
                e = L.numeric(e)
                if not e.get('accepted') or L.vt_of(e) <= 0 or max(e['M']) > M3W or e['R_lo'] < R_THR / 2:
                    continue
                kk = e['avt'] / j['k']           # vt at k = 1 (the scaling's preimage): stored as the k = 1 value
                base = dict(e, avt=kk)
                v = dict(e=base, M3=max(e['M']), bf=(j['ang'] == 'BF'), src='search job %d' % j['idx'],
                         hist=j['hist'])
                for k in kset(v['M3']):
                    if abs(k - j['k']) > 1e-12:
                        out.append((v, j['hist'], j['band'], k))
                out.append((v, 'H1' if j['hist'] == 'H2' else 'H2', j['band'], j['k']))
    elif phase == 'C':
        import glnr_analyze as A
        for wp in A.window_passes(primary_only=True):
            v = dict(e=wp['e1'], M3=wp['M3'], bf=wp['bf'], src=wp['src'] + ' [tail abs]', hist=wp['hist'])
            out.append((v, wp['hist'], wp['band'], wp['k'], 'abs'))
    return out


def main():
    print('GL-NR carry-over phase %s run %d part %d/%d, start %s, prefix %s' % (phase, run, PART, NPARTS, L.utc(), H))
    tasks = [t for i, t in enumerate(tasks_for_phase()) if i % NPARTS == PART]
    p = OUT / ('%s%s.jsonl' % (phase, SUF))
    done = set()
    if p.exists():
        for line in open(p, encoding='utf-8'):
            done.add(json.loads(line)['task'])
    print('%d tasks, %d already done' % (len(tasks), len(done)))
    t0 = time.time()
    n = 0
    with open(p, 'a', encoding='utf-8') as f:
        for t in tasks:
            v, h, band, k = t[:4]
            tail = t[4] if len(t) > 4 else 'mov'
            key = '%s|%s|%s|%s|%.12f|%s' % (v['src'], '%r' % (L.point_key(v['e']),), h, band, k, tail)
            if key in done:
                continue
            L.set_k(k, band, tail=tail, cap='record')
            try:
                e = L.eval_fixed(v['e'], k, h, with_pf=True)
                rec = dict(task=key, phase=phase, src=v['src'], hist_rec=v['hist'], hist=h, band=band, k=k, tail=tail,
                           bf=v['bf'], M3_rec=v['M3'], e1=dict((kk, v['e'][kk]) for kk in (
                               'ml', 'rho', 'sigma', 'rhoL', 'sigmaL', 'delta', 's23', 'cls', 'sgn', 'avt', 'bits')
                               if kk in v['e']), out=slim(e), error=None)
            except Exception:
                rec = dict(task=key, phase=phase, src=v['src'], hist=h, band=band, k=k, tail=tail, bf=v['bf'],
                           error=traceback.format_exc().strip().splitlines()[-1])
            finally:
                L.restore_k()
            f.write(json.dumps(L.jsonable(rec)) + '\n')
            f.flush()
            n += 1
            if n % 50 == 0:
                print('  %d evaluations, %.0f s, %s' % (n, time.time() - t0, L.utc()), flush=True)
    print('phase %s: %d new evaluations in %.0f s ; done %s' % (phase, n, time.time() - t0, L.utc()))


if __name__ == '__main__':
    main()
