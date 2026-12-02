"""Pre-freeze smoke tests for fd23_common (steps 2-3). Only the record's model and its saved bidoublet-test states are
used, with a stand-in mass matrix: no quantity of this test's model is computed.
Usage: python dev/fd23_smoke.py <part> > dev/fd23_smoke_<part>_run<k>_output.txt   (part: rk4, a, t)
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '12')
os.environ.setdefault('OMP_NUM_THREADS', os.environ['OPENBLAS_NUM_THREADS'])
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import fd23_common as F23  # noqa: E402
import numpy as np  # noqa: E402
BC = F23.BC
T0 = time.time()
BD_SCR = pathlib.Path(str(_REPO / "scratch/bd_tensors"))


def log(s):
    print(f'{s} [{time.time() - T0:.0f} s]', flush=True)


def peak():
    try:
        import ctypes
        from ctypes import wintypes

        class PMC(ctypes.Structure):
            _fields_ = [('cb', wintypes.DWORD), ('PageFaultCount', wintypes.DWORD),
                        ('PeakWorkingSetSize', ctypes.c_size_t), ('WorkingSetSize', ctypes.c_size_t),
                        ('QuotaPeakPagedPoolUsage', ctypes.c_size_t), ('QuotaPagedPoolUsage', ctypes.c_size_t),
                        ('QuotaPeakNonPagedPoolUsage', ctypes.c_size_t), ('QuotaNonPagedPoolUsage', ctypes.c_size_t),
                        ('PagefileUsage', ctypes.c_size_t), ('PeakPagefileUsage', ctypes.c_size_t)]
        c = PMC()
        c.cb = ctypes.sizeof(PMC)
        ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.windll.kernel32.GetCurrentProcess(), ctypes.byref(c), c.cb)
        return f'peak working set {c.PeakWorkingSetSize/2**30:.2f} GB, peak commit {c.PeakPagefileUsage/2**30:.2f} GB'
    except Exception as e:  # noqa: BLE001
        return f'(memory query failed: {e})'


part = sys.argv[1]
if part == 'rk4':
    S = F23.setup_fd(1.07, model='record')
    log('record model at kappa_ref set up')
    lam1, Y1, g1, m1, od = BC.rk4m_step(S['eng'], S['lam0'], S['Y0'], S['g0'], np.array([0.0, 0.0, 1.0]), -0.5)
    log('bd_common.rk4m_step done')
    lam2, Y2, g2, M2 = F23.rk4M_step(S['eng'], S['lam0'], S['Y0'], S['g0'], BC.PPHI.copy(), -0.5)
    log('fd23_common.rk4M_step done')
    print('lam identical:', bool(np.array_equal(lam1, lam2)), '| Y identical:', bool(np.array_equal(Y1, Y2)),
          '| g identical:', bool(np.array_equal(g1, g2)))
    mb = np.array([np.trace(P @ M2)/np.trace(P) for P in (BC.P10, BC.P6, BC.PPHI)])
    print('block projections of M:', mb.tolist(), '| bd block masses:', m1.tolist(),
          '| max rel diff', float(np.max(np.abs(mb - m1))/np.max(np.abs(m1))))
    rec = sum(mb[i]*P for i, P in enumerate((BC.P10, BC.P6, BC.PPHI)))
    print('M - block reconstruction (rel):', float(np.max(np.abs(M2 - rec))/np.max(np.abs(M2))), '| bd closure', od)
    print(F23.M_summary(M2))
    log(peak())
elif part == 'a':
    d = np.load(BD_SCR/'bd_lam_t1_1.070000.npz')
    lam, Y, g, t, x1 = d['lam'], d['Y'], d['g'], float(d['t']), d['x1']
    E = BC.setup()
    Y0, ker = E['Y0'], E['ker']
    del E
    ss = F23.sphere_starts_fd(ker)
    print('sphere starts', len(ss), '| light starts', len(F23.light_starts_fd(ss)))
    L = BC.Lsparse(lam)
    scale = abs(BC.R80(BC.XD5, BC.Lsparse(lam)))
    cur = (lam, Y, g, np.zeros((80, 80)), t, BC.R80(x1, L), x1, 0)
    a = F23.analyse_a_fd(cur, Y0, ker, ss, max(scale, 1e-3), log=log)
    print('reason', a['reason'], '| first_is_D5', a['first_is_D5'], '| vacuum', a.get('vacuum', {}).get('label'),
          '| arena n', a.get('arena', {}).get('n'), 'bad', a.get('arena', {}).get('n_bad'))
    print('portal_t1', a['portal_t1'])
    log(peak())
elif part == 'tgw':
    # the NO-GW-TUNED branch: a stand-in U whose H block is negative, so m_u^2 < 0 gives a positive H mass
    d = np.load(BD_SCR/'bd_lam_tD5_1.070000.npz')
    lam, Y, g, t = d['lam'], d['Y'], d['g'], float(d['t'])
    E = BC.setup()
    Y0, ker = E['Y0'], E['ker']
    del E
    ss = F23.sphere_starts_fd(ker)
    U = F23.PU.copy() - 0.5*BC.P10
    st = (lam, Y, g, U, t, BC.R80(BC.XD5, BC.Lmat(lam)), 0)
    b = F23.analyse_t(st, Y0, ker, ss, x_vac_a=None, state_t1=None, log=log)
    print('reason', b['reason'], '| m_tree', b.get('m_tree'))
    for k in ('tune_scan', 'gw_lost_at', 'last_gw_point', 'm_tune', 'induced', 'all_failures'):
        if k in b:
            print(k, b[k])
    log(peak())
elif part == 't':
    d = np.load(BD_SCR/'bd_lam_tD5_1.070000.npz')
    lam, Y, g, t = d['lam'], d['Y'], d['g'], float(d['t'])
    E = BC.setup()
    Y0, ker = E['Y0'], E['ker']
    del E
    ss = F23.sphere_starts_fd(ker)
    U = F23.PU.copy()                      # a stand-in mass matrix (no running): exercises the code only
    st = (lam, Y, g, U, t, BC.R80(BC.XD5, BC.Lmat(lam)), 0)
    b = F23.analyse_t(st, Y0, ker, ss, x_vac_a=None, state_t1=None, log=log)
    print('reason', b['reason'], '| PHISTABLE', b['PHISTABLE'], '| m_tree', b.get('m_tree'), '| m_tune', b.get('m_tune'))
    for k in ('tune_scan', 'gw_lost_at', 'last_gw_point', 'induced', 'estimates', 'BOTTOM_POSITIVE', 'H_STABLE', 'GLOBAL',
              'all_failures'):
        if k in b:
            print(k, b[k])
    if 'competitor' in b:
        print('competitor', {k: v for k, v in b['competitor'].items() if k != 'cls'}, b['competitor']['cls']['phi_share'])
    log(peak())
