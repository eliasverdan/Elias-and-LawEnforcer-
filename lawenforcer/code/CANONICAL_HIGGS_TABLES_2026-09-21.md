# Canonical Higgs route: numerical tables (2026-09-21)

All masses below are running/tree or leading-QCD proxies in the declared one-loop truncations. No PS evolution or precision pole matching. Source scripts and full logs: `canonical_higgs_running.py` / `canonical_higgs_running_run4_output.txt`, `canonical_higgs_majorana.py` / `canonical_higgs_majorana_output.txt`, `canonical_higgs_followup.py` / `canonical_higgs_followup_output.txt`.

## CC2012 control, no particle decoupling

| log(Lambda/MZ) | Lambda (GeV) | fitted n | Higgs proxy (GeV) | top running proxy at MZ (GeV) | low-scale mass reduction |
|---:|---:|---:|---:|---:|---:|
| 25 | 6.56595e+12 | 1.667675993 | 125.500000 | 163.867346 | 0.780090 |
| 30 | 9.74474e+14 | 1.934909961 | 125.500000 | 164.512771 | 0.789706 |
| 35 | 1.44625e+17 | 2.227965611 | 125.500000 | 164.627687 | 0.798033 |

## Dynamical Majorana coupling and common-scale tree matching

| scalar mass (GeV) | fitted n | Higgs proxy (GeV) | top leading-QCD proxy at 172.6 GeV (GeV) | seesaw proxy (eV) | matched lambda_SM | positive-quartic diagnostics |
|---:|---:|---:|---:|---:|---:|:---|
| 1000 | 1.454956597 | 125.200000 | 172.661232 | 7.96667071e+09 | +0.096871783 | pass necessary tests only |
| 1000000 | 1.600809837 | 125.200000 | 172.544059 | 10003171.1 | +0.022203450 | pass necessary tests only |
| 1e+09 | 1.707041966 | 125.200000 | 172.934941 | 12261.192 | -0.016348339 | fail |
| 1e+12 | 1.799212537 | 125.200000 | 173.550357 | 15.8033674 | -0.038816526 | fail |
| 4.23e+13 | 1.868941034 | 125.200000 | 173.753060 | 0.46432585 | -0.045501314 | fail |
| 4.97212426e+14 | 1.958875257 | 125.200000 | 173.536615 | 0.05 | -0.046084322 | fail |

The last row fits the selected Higgs and neutrino proxies simultaneously. Its negative quartic prevents a claim of absolute stability in this approximation. No tunnelling lifetime was calculated.

## Refined boundary on this fitted branch

At scalar mass 33140832.8 GeV and n=1.658161404, lambda_SM at matching is 3.33066907e-16; the seesaw proxy is 334234.089 eV. This is one located boundary, not an exhaustive theorem about the parameter space.

The joint-fit SM quartic first crosses zero upward at 15059667.9 GeV (if roots are present).

Gauge-coupling non-unification is retained in these SM controls. The chosen boundary g is g2(Lambda). Quartic checks above the heavy threshold test copositivity; the formal Schur complement alone is not the high-field boundedness criterion. The mass parameters and heavy scale are inputs.
