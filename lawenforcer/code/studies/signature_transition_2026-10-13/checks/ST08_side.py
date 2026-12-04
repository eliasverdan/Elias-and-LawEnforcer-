"""Side run for one long history (N given on the command line), started from a continuation guess.

The slow-roll guess (HJK S4, S6) is corrected by the offsets of the converged N = 20 and N = 40 saddles
(linear extrapolation in N).  Writes out/ST08_side_N<N>.json in the record format of ST08_noboundary.py.
"""
import json
import sys
import time

import mpmath as mp

from nb_saddles import Model, slow_roll_guess, solve_saddle
from st_common import OUT

N = int(sys.argv[1])
mp.mp.dps = max(30, 25 + int(1.3 * N))
store = json.loads((OUT / "ST08_saddles.json").read_text())
m = Model(1)


def offsets(key):
    r = store[key]
    mp.mp.dps = 30
    phi_i, b, chi, phi0g, vg = slow_roll_guess(m, r["N"])
    return dict(re_phi=mp.mpf(r["phi0_re"]) - mp.re(phi0g),
                im_phi=mp.mpf(r["phi0_im"]) / mp.im(phi0g),
                re_v=mp.mpf(r["v_re"]) - mp.re(vg),
                im_v=mp.mpf(r["v_im"]) - mp.im(vg))


o20, o40 = offsets("N20"), offsets("N40")
mp.mp.dps = max(30, 25 + int(1.3 * N))
t = mp.mpf(N - 40) / 20
off = {k: o40[k] + t * (o40[k] - o20[k]) for k in o40}
phi_i, b, chi, phi0g, vg = slow_roll_guess(m, N)
phi0 = mp.mpc(mp.re(phi0g) + off["re_phi"], mp.im(phi0g) * off["im_phi"])
v = mp.mpc(mp.re(vg) + off["re_v"], mp.im(vg) + off["im_v"])
print(f"N = {N}, dps = {mp.mp.dps}: continuation guess phi0 = {mp.nstr(phi0, 12)}, v = {mp.nstr(v, 12)}", flush=True)
t0 = time.time()
sol = solve_saddle(m, b, chi, phi0, v, verbose=True)
H = mp.sqrt(m.V(mp.re(sol["phi0"])) / 3)
A = m.A_janssen(phi_i)
rec = dict(N=N, dps=mp.mp.dps, phi_i=str(phi_i), b=str(b), chi=str(chi),
           phi0_re=str(mp.re(sol["phi0"])), phi0_im=str(mp.im(sol["phi0"])),
           v_re=str(mp.re(sol["v"])), v_im=str(mp.im(sol["v"])),
           ReI=str(mp.re(sol["I"])), ImI=str(mp.im(sol["I"])),
           ReF_norm=str(mp.re(sol["F"]) * 3 * H ** 4 / 2), one_minus_A=str(1 - A),
           SR_ReI=str(-12 * mp.pi ** 2 / m.V(mp.re(sol["phi0"]))),
           residual=mp.nstr(sol["residual"], 3), constraint=mp.nstr(abs(sol["constraint"]), 3),
           iterations=sol["iterations"], seconds=round(time.time() - t0, 1), source="ST08_side continuation")
(OUT / f"ST08_side_N{N}.json").write_bytes(json.dumps(rec, indent=1).encode("utf-8"))
print(f"N = {N}: phi0 = {mp.nstr(sol['phi0'], 12)}, v = {mp.nstr(sol['v'], 12)}, Re I = {mp.nstr(mp.re(sol['I']), 12)}, "
      f"ReF_norm = {mp.nstr(mp.re(sol['F']) * 3 * H ** 4 / 2, 8)}, 1-A = {mp.nstr(1 - A, 8)}, "
      f"res {rec['residual']}, cons {rec['constraint']}, {rec['seconds']} s", flush=True)
