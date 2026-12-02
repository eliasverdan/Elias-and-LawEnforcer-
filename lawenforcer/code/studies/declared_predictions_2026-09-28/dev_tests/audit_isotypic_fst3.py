"""Auditor dev test (not a DIP run): menu_isotypic for the fst_check2 basis at N_f = 3 (structural only; no seed,
no frozen random stream).  Checks that the Casimir-spread guard of dip_common.menu_isotypic does not trip (a trip
would make S1 UNDECIDED through dip_structure's fallback).  fst_state.npy goes to dev_tests/scratch."""
import os
import sys
import pathlib
import time
os.environ.setdefault('OPENBLAS_NUM_THREADS', '4')
os.environ.setdefault('OMP_NUM_THREADS', '4')
HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE.parents[2] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import pt_engine  # noqa: E402,F401
import dip_common as C  # noqa: E402

out = open(HERE / 'audit_isotypic_fst3_output.txt', 'w', encoding='utf-8')


def log(s):
    print(s, flush=True)
    out.write(s + '\n')
    out.flush()


C.import_fst_check2(scratch=HERE / 'scratch', log=log)
t0 = time.time()
g = C.make_geometry('fst', 3, log=log)
iso = g.menu_isotypic(log=log)
log('fst N_f = 3 isotypic: %d components, total dim %d [%.1f s total]'
    % (len(iso), sum(v.shape[1] for v in iso.values()), time.time() - t0))
out.close()
