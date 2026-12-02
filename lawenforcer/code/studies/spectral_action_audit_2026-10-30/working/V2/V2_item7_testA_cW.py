"""V2 item 7 (Ua-1): does Test A's M_N = f w with M_WR = g_R w/2 (M_N/M_WR = 4 at Lambda) move Test A?

Imports the record's engine READ-ONLY (SR\\scripts\\pt_engine.py); never calls startup() or save_json(), so nothing
is written into the record. The only change is a monkeypatch of CONTENTS['composite']['cW'] from 1/2 (doublet
W_R, M_N/M_WR = 2f/g_R = 4 at Lambda) to 1/sqrt2 (the spectral H-carrier value, M_N/M_WR = sqrt8 at Lambda).
cW enters only (a) V3's thresholds M_s = sqrt(2 lam_s) w, M_N = f w and (b) the diagnostics (spectrum, m_nu3^min).
Controls: the unpatched engine must reproduce Test A's run2 output (M_t 181.740, M_N 1.484e14, m_nu3 0.0707,
V3 M_t 181.520); the central M_t must be cW-independent (a deliberate check that would fail if cW leaked).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, math, pathlib, time
SR = pathlib.Path(str(_REPO / "code/scripts"))
import numpy, scipy, scipy.integrate, scipy.optimize   # pre-import this interpreter's numpy/scipy so the
sys.path.insert(0, str(SR))                              # engine's _deps (built for cp312) are not loaded
import pt_engine as E
from scipy.optimize import brentq

out = []


def p(s=""):
    print(s, flush=True)
    out.append(s)


MH = E.INPUTS['Mh']
N_C, N_V3 = 1.97854, 2.04782          # Test A run2 central and V3 roots
t0 = time.time()


def nu_line(r):
    nu = r['neutrino']
    return "M_N = %.4e, y_nu(M_N) = %.4f, m_nu3^min = %.4f eV" % (nu['M_N'], nu['y_nu_MN'], nu['m_nu3_min_eV'])


def refit(cfg, n0, width=0.15):
    a, b = n0 - width, n0 + width
    ra = E.evaluate(a, cfg)
    cache = {'x': ra['x']}

    def fun(n):
        r = E.evaluate(n, cfg, cache['x'])
        cache['x'] = r['x']
        return r['Mh'] - MH
    nst = brentq(fun, a, b, xtol=1e-7)
    return E.evaluate(nst, cfg, cache['x'], full=True)


results = {}
for label, cW in [("record cW = 1/2 (M_N/M_WR = 4 at Lambda) [CONTROL: must reproduce run2]", 0.5),
                  ("spectral cW = 1/sqrt2 (M_N/M_WR = sqrt8 at Lambda)", 1 / math.sqrt(2))]:
    E.CONTENTS['composite']['cW'] = cW
    cfg = E.default_cfg()
    rc = E.evaluate(N_C, cfg, full=True)
    p(label)
    p("  central at n* = %.5f: M_h = %.4f, M_t = %.3f ; %s ; M_N/m_R = %.3f"
      % (N_C, rc['Mh'], rc['Mt'], nu_line(rc), rc['neutrino']['M_N'] / rc['mR']))
    cfg3 = E.default_cfg(v3=True)
    r3 = refit(cfg3, N_V3)
    p("  V3 refit: n* = %.5f, M_t = %.3f (dM_t vs central %+.3f) ; thresholds M_s = %.4e, M_N = %.4e ; %s"
      % (r3['n'], r3['Mt'], r3['Mt'] - rc['Mt'], r3['v3']['M_s'], r3['v3']['M_N'], nu_line(r3)))
    results[cW] = (rc, r3)
    p("  elapsed %.0f s" % (time.time() - t0))
E.CONTENTS['composite']['cW'] = 0.5

rc0, r30 = results[0.5]
rc1, r31 = results[1 / math.sqrt(2)]
p("")
p("CONTROL reproduce run2: central M_t %.3f (181.740), M_N %.3e (1.484e14), m_nu3 %.4f (0.0707), V3 M_t %.3f (181.520) -> %s"
  % (rc0['Mt'], rc0['neutrino']['M_N'], rc0['neutrino']['m_nu3_min_eV'], r30['Mt'],
     "PASS" if (abs(rc0['Mt'] - 181.740) < 2e-3 and abs(r30['Mt'] - 181.520) < 3e-3
                and abs(rc0['neutrino']['m_nu3_min_eV'] - 0.0707) < 2e-4) else "FAIL"))
p("CHECK central M_t independent of cW: %.6f vs %.6f -> %s"
  % (rc0['Mt'], rc1['Mt'], "PASS (cW does not enter the central top mass)" if abs(rc0['Mt'] - rc1['Mt']) < 1e-9 else "DIFFERS"))
# decision rules of pt_A_run with V3 replaced (other variants unchanged; their dM_t do not involve cW except V3)
other = {'V1': 0.054, 'V2a': 0.000, 'V2b': 0.000, 'V4': 0.133, 'V5a': -0.557, 'V5b': 0.557, 'V6a': -0.075,
         'V6b': 0.075, 'V7': 0.002}
for lab, (rc, r3) in [("record", results[0.5]), ("spectral", results[1 / math.sqrt(2)])]:
    dth = max([abs(v) for v in other.values()] + [abs(r3['Mt'] - rc['Mt'])])
    bound = 2 * 0.29 + dth
    dev = abs(rc['Mt'] - 172.57)
    AT = 'INCONCLUSIVE' if dth > 5 else ('PASS' if dev <= bound else 'FAIL')
    AN = 'PASS' if rc['neutrino']['m_nu3_min_eV'] <= 0.20 else 'not PASS'
    p("%-8s Delta_th = %.3f, bound %.3f, |M_t - 172.57| = %.3f -> A-T %s ; m_nu3^min %.4f eV -> A-N %s ; Test A %s"
      % (lab, dth, bound, dev, AT, rc['neutrino']['m_nu3_min_eV'], AN, 'DEAD' if AT == 'FAIL' else '?'))

with open(str(pathlib.Path(__file__).with_name("V2_item7_testA_cW_output.txt")), "w") as fh:
    fh.write("\n".join(out) + "\n")
