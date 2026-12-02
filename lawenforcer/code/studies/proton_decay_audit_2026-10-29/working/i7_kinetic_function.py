"""i7_kinetic_function.py -- proton-decay audit (29 Oct 2026), link 3: a Phi-dependent gauge kinetic function.

POST-REFEREE NOTE (29 Oct 2026, referee.txt M1; code and output unchanged): the claim below that Tr[F f(Phi) F] is "the
most general" term is wrong.  Once sign Phi is admitted, the D-even, PS-invariant forms at the vacuum have three
independent block coefficients (so(6), so(4), and the 24 X generators), e.g. tr(F^T S F S) moves the X block alone, and
a degree-0 operator psi+ sbar Gamma([S, D S]) psi shifts the X-fermion coupling.  This script computes only the
so(6)/so(4) matching lever c'.  See i8_post_referee.py (P1, P2) and NOTE.md sections 4 and 10.

The record's action (soldering NOTE 2.2) has the gauge kinetic term -(1/4) F^a F^a with no Phi dependence, so the
54-scale condition is g4 = gL = gR.  The most general SO(10)-, Lorentz- and D-invariant term is
-(1/(4 g0^2)) Tr[F f(Phi) F] with f a matrix function of Phi.  Two cases are evaluated at Phi0 = diag(a 1_6, -b 1_4):
  (dim 5)  f = 1 + c Phi / M                 -> 1/alpha_4 - 1/alpha_L = c (a+b)/(alpha_0 M) = c M_X/(g0 alpha_0 M)  (i4 D1)
  (dim 4)  f = 1 + c' sign(Phi),  sign(Phi) = Phi (Phi^2)^(-1/2)  (smooth on the soldered sector, where det Phi != 0;
           the record already admits -beta log|det Phi|)   -> 1/g4^2 = (1 + c')/g0^2, 1/gL^2 = (1 - c')/g0^2,
           so 1/alpha_4 - 1/alpha_L = 2 c'/alpha_0, i.e. c' = Delta / (1/alpha_4 + 1/alpha_L).
For each content: the Delta = 1/alpha_4 - 1/alpha_L needed at mu = M_* (audit, 2022 W0, from i3) and the c' it takes.
The X, Y vectors (mixed generators) see Tr(T_X sign(Phi) T_X) = 0, so they couple with g0.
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
cpl = E.buttazzo_couplings(E.INPUTS["Mt"], E.INPUTS["Mh"], E.INPUTS["alphas"], E.INPUTS["MW"])
up = solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=2), (math.log(E.INPUTS["Mt"]), math.log(1e17)),
               [cpl["g1"], cpl["g2"], cpl["g3"], cpl["yt"], cpl["lam"]], method="DOP853", rtol=1e-11, atol=1e-13,
               dense_output=True)
tR = brentq(lambda t: 1 / up.sol(t)[0] ** 2 - 0.6 / up.sol(t)[1] ** 2 - 0.4 / up.sol(t)[2] ** 2, math.log(1e11),
            math.log(1e16), xtol=1e-12)
g1R, g2R, g3R, ytR, _ = up.sol(tR)
MSTAR = {"K0": 5.123e15, "K1": 5.347e15, "K2": 5.645e15, "K3": 5.577e15, "K1+X3": 5.438e15, "K2+X3": 5.861e15,
         "K2+X2": 5.849e15}
print(f"{'content':8s} {'M_* (i3)':>10s} {'Delta needed':>12s} {'1/a4+1/aL':>10s} {'c_prime':>8s}  "
      f"{'dim-5 c (Mbar_Pl)':>17s}")
for name, ms in MSTAR.items():
    b, B = A.as_float(*A.coeffs(A.FERMIONS_PS, A.contents()[name]))
    s = solve_ivp(A.ps_rhs_indep, (tR, math.log(2.435e18)), [g3R, g2R, g2R, ytR], args=(b, B, 2, True),
                  method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True)
    g4, gL = s.sol(math.log(ms))[:2]
    a4, aL = 4 * PI / g4 ** 2, 4 * PI / gL ** 2
    d = a4 - aL
    cprime = d / (a4 + aL)
    g0 = math.sqrt(2 * 4 * PI / (a4 + aL))
    c5 = d * g0 * (g0 * g0 / (4 * PI)) * 2.435e18 / ms
    print(f"{name:8s} {ms:10.3e} {d:12.3f} {a4 + aL:10.2f} {cprime:8.4f}  {c5:17.2f}")
print("c' > 0 weakens the SU(4) block relative to SU(2)_L x SU(2)_R at M_X; |c'| < 1 keeps both kinetic terms positive.")
print("For scale: a one-loop threshold from a heavy multiplet split by a factor r shifts Delta by (b4 - bL) ln r/(2 pi);")
print("  e.g. the 54's 20' at M_X/5 gives (4/3) ln 5/(2 pi) = %.3f, i.e. c' = %.4f at 1/alpha ~ 37."
      % (4 / 3 * math.log(5) / (2 * PI), 4 / 3 * math.log(5) / (2 * PI) / 74))
