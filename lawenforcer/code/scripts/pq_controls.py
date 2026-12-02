"""pq_controls.py -- controls of Tests P' and Q-Lambda (protocol section 3; RESULTS_2026-10-09_testsPprime_QLambda.md).

K-0 (hashes) runs in pq_common.startup; K-P1..K-P5 and K-Q1..K-Q6 here. Writes results/pq_controls_runN.json (or the
dry folder with PQ_DRY=1).
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pq_common as Q

ctx = Q.startup('controls', __file__)
rec = dict(P=Q.p_controls(), Q=Q.q_controls())
rec['ok'] = bool(rec['P']['ok'] and rec['Q']['ok'])
Q.hdr('controls: P %s, Q-Lambda %s -> %s' % ('PASS' if rec['P']['ok'] else 'FAIL', 'PASS' if rec['Q']['ok'] else 'FAIL',
                                             'ALL PASS' if rec['ok'] else 'FAILED'))
Q.say('LD restored after the controls: %s' % Q.L.restored_ok())
Q.save(ctx, 'controls', rec)
