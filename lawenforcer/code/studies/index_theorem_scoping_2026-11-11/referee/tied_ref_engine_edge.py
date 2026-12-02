_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import os, sys, io, contextlib
D = str(_REPO / "papers/S1_gauge_metric")
sys.path.insert(0, os.path.join(D, "index_theorem_scoping_2026-11-11"))
import probe_spectrum as ps
for s, rh, R in ((0, 1.0, 1.2), (1, 1.0, 4.0)):
    for N in (32, 48, 64):
        for al in (-1.99, -1.999):
            em = sorted(mm['mu'].real for mm in ps.case(4, s, rh, R, al, N=N))
            print('s=%d R=%.1f N=%d alpha=%.3f: Re mu<=0: %d; lowest %s; most negative real part %.4g' % (s, R, N, al, sum(e <= 0 for e in em), ' '.join('%.5f' % e for e in em[:3]), em[0]))
            sys.stdout.flush()
