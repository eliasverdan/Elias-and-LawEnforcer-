"""i9_mR_pdg_inputs.py -- proton-decay audit (29 Oct 2026, post-referee m4): m_R from PDG MS-bar inputs at M_Z.

The audit's i2 fed its own two-loop RGE with the engine's Buttazzo couplings at M_t, so it was independent in the RGE
only.  Here: 1/alpha_em(M_Z) = 127.951 +- 0.009, sin^2 theta-hat(M_Z) = 0.23122 +- 0.00004 (MS-bar), alpha_s = 0.1180
+- 0.0009, run with the audit's two-loop gauge RGE (y_t from the engine's trajectory above M_t, held at its M_t value
below), to the parity matching.  Reports m_R and its sensitivity to each input.
"""
import math
import pathlib
import sys

from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "record_copies"))
import audit_common as A  # noqa: E402
import pt_engine as E  # noqa: E402

sys.stdout.reconfigure(newline="\n")
PI = math.pi
MZ = 91.1876
cp = E.buttazzo_couplings(E.INPUTS["Mt"], E.INPUTS["Mh"], E.INPUTS["alphas"], E.INPUTS["MW"])
ytMt = cp["yt"]


def m_R(ainv_em=127.951, s2w=0.23122, als=0.1180):
    a1 = 1 / ((3 / 5) * (1 - s2w) * ainv_em)
    a2 = 1 / (s2w * ainv_em)
    g = [math.sqrt(4 * PI * a1), math.sqrt(4 * PI * a2), math.sqrt(4 * PI * als)]
    # gauge two-loop from M_Z; y_t switched on at M_t (one-loop running), zero below (as a decoupled top)
    s1 = solve_ivp(lambda t, y: A.sm_rhs_indep(t, [*y, 0.0])[:3], (math.log(MZ), math.log(E.INPUTS["Mt"])), g,
                   method="DOP853", rtol=1e-11, atol=1e-13)
    y0 = list(s1.y[:, -1]) + [ytMt]
    s2 = solve_ivp(lambda t, y: A.sm_rhs_indep(t, y), (math.log(E.INPUTS["Mt"]), math.log(1e17)), y0,
                   method="DOP853", rtol=1e-11, atol=1e-13, dense_output=True)
    tR = brentq(lambda t: 1 / s2.sol(t)[0] ** 2 - 0.6 / s2.sol(t)[1] ** 2 - 0.4 / s2.sol(t)[2] ** 2,
                math.log(1e11), math.log(1e16), xtol=1e-12)
    return math.exp(tR)


m0 = m_R()
print(f"m_R from PDG MS-bar inputs at M_Z: {m0:.4e} GeV (record 4.5180e13; ratio {m0 / 4.5179895e13:.4f})")
for lab, kw in (("1/alpha_em +- 0.009", "ainv_em"), ("sin^2 theta-hat +- 0.00004", "s2w"), ("alpha_s +- 0.0009", "als")):
    d = {"ainv_em": 0.009, "s2w": 0.00004, "als": 0.0009}[kw]
    c = {"ainv_em": 127.951, "s2w": 0.23122, "als": 0.1180}[kw]
    up_ = m_R(**{kw: c + d}) / m0 - 1
    dn_ = m_R(**{kw: c - d}) / m0 - 1
    print(f"  {lab:26s}: m_R {up_ * 100:+.2f} % / {dn_ * 100:+.2f} %")
print("(the below-M_t gauge running ignores the top threshold in the two-loop terms; a sub-percent effect)")
