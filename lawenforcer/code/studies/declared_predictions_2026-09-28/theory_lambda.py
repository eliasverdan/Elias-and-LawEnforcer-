"""theory_lambda.py -- agent "theory", 28 Sep 2026. One-loop spectral unification scale Lambda (g4 = gL = gR) above
the parity scale for several declared LR-symmetric contents. With parity gL = gR along the PS trajectory, so only
g4 = gL at Lambda is a condition: ln(Lambda/m_R) = 2 pi (1/alpha4 - 1/alphaL)(m_R) / (b4 - bL).
Uses pt_engine.ps_gauge_coeffs (read-only import); m_R, g3(m_R), g2(m_R) from theory_gauge.py (SM two loops).
"""
import sys, math, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / 'scripts'))
import pt_engine as E

mR, g4, gL = 4.5180e13, 0.568100, 0.540761
F = E.FERMIONS_PS
contents = {
    'Test LR: Phi + X_R(4,1,2) + X_L(4,2,1) + T_R + T_L + A(15,1,1)': [('1', '2', '2', 1), ('4', '1', '2', 1), ('4', '2', '1', 1),
                                                                     ('1', '1', '3', 0.5), ('1', '3', '1', 0.5), ('15', '1', '1', 0.5)],
    'Phi + Delta_R(10,1,3) + Delta_L(10,3,1)': [('1', '2', '2', 1), ('10', '1', '3', 1), ('10', '3', '1', 1)],
    '  + (6,1,1)_R + (6,1,1)_L': [('1', '2', '2', 1), ('10', '1', '3', 1), ('10', '3', '1', 1), ('6', '1', '1', 2)],
    '  + (15,2,2)': [('1', '2', '2', 1), ('10', '1', '3', 1), ('10', '3', '1', 1), ('15', '2', '2', 1)],
    '  + (6,1,1) x 2 + (15,2,2) (full one-family menu, LR)': [('1', '2', '2', 1), ('10', '1', '3', 1), ('10', '3', '1', 1),
                                                             ('6', '1', '1', 2), ('15', '2', '2', 1)],
}
a4inv, aLinv = 4 * math.pi / g4 ** 2, 4 * math.pi / gL ** 2
print('1/alpha4(m_R) = %.4f, 1/alphaL(m_R) = %.4f' % (a4inv, aLinv))
for name, sc in contents.items():
    b, bab = E.ps_gauge_coeffs(F, sc)
    L = 2 * math.pi * (a4inv - aLinv) / (b[0] - b[1])
    gU = math.sqrt(4 * math.pi / (a4inv - b[0] / (2 * math.pi) * L))
    print('%-62s b = (%+.3f, %+.3f, %+.3f): Lambda = %.3e GeV (Lambda/m_R = %.1f), g(Lambda) = %.4f'
          % (name, b[0], b[1], b[2], mR * math.exp(L), math.exp(L), gU))
