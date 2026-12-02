"""Development smoke test of baul_controls C3, C4 (recorded Test BAU run-1 points, band restored) and C5 (synthetic)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import os
import sys
import time
import multiprocessing
os.environ['BAUL_DRY'] = '1'
sys.path.insert(0, str(_REPO / "code/scripts"))
import baul_controls as C
from baul_controls import L, B, R


def main():
    mpc = multiprocessing.get_context('spawn')
    t = time.time()
    with mpc.Pool(L.NPROC) as pool:
        tabs = B.build_tables(pool)
    print('tables %.0f s' % (time.time() - t), flush=True)
    with mpc.Pool(L.NPROC, initializer=R._init, initargs=(tabs,)) as pool:
        for name, fn in (('C3', C.c3), ('C4', C.c4), ('C5', C.c5)):
            t = time.time()
            r = fn(pool)
            print('%s %s %.0f s' % (name, r['pass_'], time.time() - t), flush=True)


if __name__ == '__main__':
    main()
