"""Check LN, remaining arithmetic for the report (inputs are this check's saved outputs and named record outputs).
Usage: python -E ln_reduced2.py > ln_reduced2_run<N>_output.txt"""
import sys, math
sys.stdout.reconfigure(encoding='utf-8')
K16 = 16 * math.pi ** 2
n = 248
b1 = 2 * (n + 8) / K16; b2 = -12 * (3 * n + 14) / K16 ** 2
lstar = -b1 / b2; slope = abs(2 * b1 * lstar + 3 * b2 * lstar ** 2)
L0 = (3.3621, 3.5186)                      # ln_step1_run1_output.txt
TAU0 = (3.4965, 3.6249)                    # ln(Lambda_b/mu*), same file

print('[1] two-loop zero as if real: closeness of the matched start needed (reduced model, response 1)')
# ln_reduced_run1_output.txt [B]: dT = +0.4798 at lambda_1 = 8.888; beyond it dT grows by ln(10)/slope per decade
e0 = 1 - 8.888 / lstar; d0 = 0.4798
print(f'    at lambda_1 = 8.888: 1 - lambda_1/lambda* = {e0:.3e}, dT = {d0}; growth {math.log(10) / slope:.4f} e-fold per decade')
for frac in (0.25, 0.66):
    for resp in (1.0, 0.5):
        need = frac * L0[0] / resp
        dec = (need - d0) / (math.log(10) / slope)
        print(f'    dL = {frac} L0 at response {resp}: dT = {need:.3f} needs 1 - lambda_1/lambda* = 10^{math.log10(e0) - dec:.1f}')

print('\n[2] the record\'s two-loop gauge shift at this window as a change of L (glw_higher_run1_output.txt: M_WR x 1.0586-1.0658)')
for r in (1.0586, 1.0658):
    print(f'    ratio {r}: dL = {-math.log(r):+.4f} ({-100 * math.log(r) / L0[1]:+.2f} to {-100 * math.log(r) / L0[0]:+.2f} % of L0)')
print('    record, scale variation u_d = 0.1576-0.1624 (factor 2): '
      f'{100 * 0.1576 / L0[1]:.1f} to {100 * 0.1624 / L0[0]:.1f} % of L0; W1 range 0.299-0.305: {100 * 0.299 / L0[1]:.1f} to {100 * 0.305 / L0[0]:.1f} %')
print(f'    record (GL-C BR), pole against a compositeness scale: factor 1.4-1.5 either way = +-{math.log(1.4):.3f} to +-{math.log(1.5):.3f} '
      f'({100 * math.log(1.4) / L0[1]:.1f} to {100 * math.log(1.5) / L0[0]:.1f} % of L0)')

print('\n[3] balance toy for the response [A]: lambda_N(tau) = 1/(b1 (tau + T0 - E)), shape part of the D5 quartic grows like k tau')
print('    (tau = ln(Lambda_b/mu); T0 = 1/(b1 lambda_0) for a finite boundary coupling; E = extra e-folds spent at strong coupling)')
print('    zero of the D5 quartic: tau (tau + T0 - E) = tau0^2  =>  d tau/d T0 = -tau/(2 tau + T0), d tau/d E = +1/2 at E = 0')
for tau0 in TAU0:
    row = []
    for T0 in (0.0003, 0.0103, 0.0617, 0.3084, 0.6168):
        tau = (-T0 + math.sqrt(T0 * T0 + 4 * tau0 * tau0)) / 2
        row.append(f'T0 {T0}: {(tau0 - tau) / T0:.3f}')
    print(f'    tau0 = {tau0}: toy response (tau0 - tau)/T0 at ' + '; '.join(row) + '   [engine, ln_step2c: 0.63 ... 0.45]')
    for dL in (0.25 * L0[0], 0.66 * L0[0], math.log(350 / 34), math.log(740 / 29)):
        tau = tau0 + dL
        E = tau - tau0 * tau0 / tau
        print(f'      dL = +{dL:.3f} needs E = {E:.2f} extra e-folds at strong coupling (toy); one loop spends {1 / b1:.3f} e-fold above lambda_N = 1, '
              f'factor {E / (1 / b1):.0f}')

print('\n[4] literature dL as a fraction of this window\'s L0 (orientation only: O(4) numbers against an n = 248 L0)')
for d, nm in ((-1.481, 'F4, 1/a'), (-0.337, 'F4, pi/a'), (-1.315, 'hypercubic [memory], 1/a'), (-0.170, 'hypercubic [memory], pi/a')):
    print(f'    {nm}: {d:+.3f} = {100 * d / L0[0]:+.1f} to {100 * d / L0[1]:+.1f} %')
