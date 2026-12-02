"""Higgs stability during inflation and the Higgs curvature coupling (papers 3 and 4).

Problem. Paper 3 takes xi_H = 0 (the Higgs couples only through D). Then the Higgs is massless during
inflation at H_inf ~ 1.6e13 GeV, while the SM quartic turns negative at ~1e10 GeV (1 sigma 1e9 - 2e11;
Markkanen, Rajantie, Stopyra 2018). Fluctuations ~ H/2pi probe the unstable region. On the RP^4 saddle
the Higgs zero mode is then unbounded (higgs_minimal_test assumed lambda > 0).

Literature. Herranen, Markkanen, Nurmi and Rajantie (PRL 113, 211102, 2014): curvature stabilises the
Higgs during inflation for xi_EW >~ 0.06 and destabilises it for xi_EW <~ 0.02, in the convention where the
conformal value is +1/6. Paper 3's convention, -(1/2) xi_H |H|^2 Rtilde in the Euclidean action, has the
conformal value at -1/6 and gives the Higgs a mass m_H^2/H^2 = mu2 = -12 xi_H on the saddle. So stability
needs xi_H <~ -0.06, i.e. mu2 >~ 0.7: the Higgs is massive during inflation and on the RP^4 saddle has no
zero mode (which also removes the lambda < 0 problem of higgs_minimal_test).

Cost. Paper 3's reheating width is Gamma = 4 (1 + 6 xi_H)^2 m^3 / (192 pi M_P^2 (1 + 6 eta)): it falls as
xi_H -> -1/6, lowering T_rh and N*. This script reruns paper 3's self-consistent N* (code/weyl_tests/
reheating_selfconsistent.py) for xi_H between -0.04 and -0.16. Near -1/6 the trace anomaly takes over
(paper 3: N* ~ 50 at the conformal value); it is not included here.
"""
import os
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'weyl_tests', 'reheating_selfconsistent.py')).read()
exec(src.split("for lab, kw in")[0])

print("%-8s %-6s %-9s %-10s %-8s %-8s %-9s" % ("xi_H", "mu2", "Gamma", "T_rh GeV", "N*", "n_s", "r"))
for xi in [0.0, -0.04, -0.06, -0.08, -0.10, -0.12, -0.14, -0.15, -0.16]:
    d = run(xiH=xi)
    print("%-8.2f %-6.2f %-9.3g %-10.2e %-8.2f %-8.4f %-9.2e" % (xi, -12 * xi, d['G'], d['T'], d['N'], d['ns'], d['r']))
print("""
Reading: stability (xi_H <~ -0.06) costs at most ~0.6 e-folds down to xi_H = -0.15, so n_s moves from
0.9624 to about 0.961-0.962 and r rises slightly. As xi_H -> -1/6 the Higgs channel closes and the trace
anomaly sets N* ~ 50 (paper 3). Still to check: after inflation the Higgs mass term follows
M^2 - eta Phi^2, which oscillates through zero as the inflaton oscillates about its vacuum, so the Higgs
can be tachyonic for part of each oscillation (the known post-inflationary instability; mild for
|xi_H| ~ 0.1 in the literature, to be confirmed for this potential).""")
