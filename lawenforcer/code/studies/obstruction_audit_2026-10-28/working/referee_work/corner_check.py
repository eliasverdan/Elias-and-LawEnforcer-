# Referee check: load the engine part (lines 1-126) of the audit's two-loop script and evaluate the one-step corner
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import math, sys
src_path = str(_REPO / "code/studies/obstruction_audit_2026-10-28/working/U_work/two_step_line_2loop.py")
lines = open(src_path, encoding="utf-8").read().splitlines()
engine = "\n".join(lines[:126])
ns = {}
exec(compile(engine, "engine", "exec"), ns)
C = ns['CONTENTS']['LR-Delta (Phi + Delta_R + Delta_L)']
for mR in (3.0e13, 4.0e13, 4.4e13, 4.518e13, 4.6e13):
    mu, y = ns['crossing'](mR, C, loops=2)
    if mu is None:
        print("m_R = %.4e : no crossing" % mR); continue
    a3i = 4*math.pi/y[0]**2; aLi = 4*math.pi/y[1]**2
    print("m_R = %.4e -> M_C = %.4e  (M_C/m_R = %.4f)  1/a3 = %.3f  1/aL = %.3f" % (mR, mu, mu/mR, a3i, aLi))
# where does the SM-only 2-loop crossing (alpha3 = alpha~ at m_R with parity matching) sit?
from scipy.optimize import brentq
def D(lm):
    ysm = ns['run_sm'](math.exp(lm), 2)
    lr = ns['to_lr'](ysm)
    return 4*math.pi/lr[0]**2 - 4*math.pi/lr[3]**2
L = brentq(D, math.log(1e12), math.log(1e15))
print("SM two-loop one-step crossing (1/a3 = 1/a~ at m_R): %.4e GeV" % math.exp(L))
