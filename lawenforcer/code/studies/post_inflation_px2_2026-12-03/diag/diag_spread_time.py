"""PX2 diagnostic (unscored): time of the T1 spread vs PIX's spread."""
import sys, time, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import px2_run2 as Q
Q.init_proc(); P = Q.P
t1 = Q.get_t1()
bg = P.load_bg('E', 0.3468)
t = time.time(); s0 = P.spread(bg, 0.15666); print('PIX spread', round(time.time() - t, 1), s0['g'], flush=True)
t = time.time(); s1 = Q.spread_t1(bg, 0.15666, t1); print('T1 spread', round(time.time() - t, 1), s1['g'], flush=True)
