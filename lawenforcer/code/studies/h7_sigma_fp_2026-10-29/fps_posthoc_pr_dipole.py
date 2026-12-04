"""fps_posthoc_pr_dipole.py -- POST-HOC diagnostic for Test FPS. Not pre-registered; it decides nothing.

Question (written 29 Oct 2026, after run 1 and before this script was run):
  Run 1 recorded that the single-boson process hh(s) (h hbar -> V* -> h' hbar') grows like E^8 both at alpha = 0 and at
  the gamma-gamma-optimal alpha*, while gamma-gamma grows like E^6 at every alpha. Porrati-Rahman [L-PR1] say a dipole
  of one specific strength removes the e/m^4 operators and leaves e/m^3. Does this engine reproduce that?
  (a) Is there an alpha_PR at which the E^8 growth of hh(s) cancels, leaving E^6?
  (b) At alpha_PR, what are the unitarity scales of gamma-gamma and hh(s) for the two components where the frozen scan
      found its extremes: the bidoublet at m_R (SU(2), g = 0.5396) and the colour triplet at 1 TeV (SU(3), g = 1.0620)?
      Is either above 10 m?
Expectation: (a) yes, one alpha_PR, colour-independent (the hh(s) current is colour-stripped); (b) both below 10 m.
Output: posthoc/fps_posthoc_run1_output.txt.
"""
import sys, math, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / 'scripts' / '_deps'))
sys.path.insert(0, str(HERE))
import numpy as np
import fps_engine as E
import fps_run as R
from fps_common import Tee, sha_file, say

out = HERE / 'posthoc'
out.mkdir(exist_ok=True)
sys.stdout = Tee(out / 'fps_posthoc_run1_output.txt')
say('fps_posthoc_pr_dipole.py -- post-hoc, not pre-registered; sha256', sha_file(__file__))
say('fps_engine.py', sha_file(HERE / 'fps_engine.py'), '| fps_run.py', sha_file(HERE / 'fps_run.py'))
t0 = time.time()
scan = R.Scan()
big = np.geomspace(100, 1000, 9)
pws = [scan.pw_hh(s) for s in big]
alphas = np.round(np.arange(-3, 3.00001, 0.001), 6)
Fh = np.array([R.Scan.Fval_hh(pw, 1.0, alphas) for pw in pws])          # (9, n_alpha), colour factor 1
ns = np.array([R.growth_exponent(big, Fh[:, j]) for j in range(len(alphas))])
j = int(np.argmin(ns))
say(f'(a) hh(s) growth exponent over sqrt s in [1e2, 1e3]: min over alpha in [-3,3] (step 1e-3) is n = {ns[j]:.4f} '
    f'at alpha_PR = {alphas[j]:+.3f}; n(alpha=0) = {ns[np.argmin(np.abs(alphas))]:.4f}')
# refine alpha_PR as the zero of the E^8 coefficient: fit F / s^3 at the two largest energies
lo, hi = alphas[max(j - 50, 0)], alphas[min(j + 50, len(alphas) - 1)]
fine = np.linspace(lo, hi, 2001)
Ff = np.array([R.Scan.Fval_hh(pw, 1.0, fine) for pw in pws])
nf = np.array([R.growth_exponent(big, Ff[:, k]) for k in range(len(fine))])
k = int(np.argmin(nf))
aPR = float(fine[k])
say(f'(a) refined: alpha_PR = {aPR:+.5f}, n_hh = {nf[k]:.4f}; at alpha_PR the gamma-gamma exponent is '
    f'{R.growth_exponent(big, np.array([R.Scan.Fval_gg(scan.pw_gg(s), [{"xx": 1, "yy": 1, "xy": 1}], [aPR])[0] for s in big])):.4f} (U(1))')
reps = R.reps()
for name, g in (('SU2', 0.539608364813417), ('SU3', 1.0620)):
    T, Tf, TR = reps[name]
    chans, _, _ = E.colour_channels(T)
    rep = {'chans': chans, 'TR': TR}
    egg = scan.EU('gg', rep, g, aPR)
    ehh = scan.EU('hh', rep, g, aPR)
    say(f'(b) {name} g = {g:.4f} at alpha_PR: E_U(gamma gamma) = {egg:.4f} m, E_U(hh(s)) = {ehh:.4f} m; '
        f'min = {min(egg, ehh):.4f} m (10 m needed for a window)')
say(f'done ({time.time() - t0:.0f} s)')
