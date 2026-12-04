"""Patch e3f_bands.py (E3F A7; referee second pass M3): --run-scale puts N2's D5 point at the heaviest RUN heavy neutrino,
r_w = w/max yhat(w), instead of F5's w/yhat_max with the matching-scale yhat (the one-family r7's convention, kept by the
frozen N2). Only r_w changes (flows, u, g(w), the fermion loop and the wall as before). Reported, not multi-started."""
import pathlib
W = pathlib.Path(__file__).resolve().parents[1]
p = W / 'e3f_bands.py'
s = p.read_bytes().decode('utf-8')
reps = [
    ("--kref-only (N2, Q3): only the direct flow at kappa_ref = 1.07 (n_RK4 = 2); RC there and its multi-start task.\n",
     "--kref-only (N2, Q3): only the direct flow at kappa_ref = 1.07 (n_RK4 = 2); RC there and its multi-start task.\n"
     "--run-scale (N2, A7): r_w = w/max yhat(w), the heaviest run heavy neutrino at w; reported, no multi-start files.\n"),
    ("KREF_ONLY = '--kref-only' in sys.argv\n",
     "KREF_ONLY = '--kref-only' in sys.argv\nRUN_SCALE = '--run-scale' in sys.argv\n"),
    ("TAG = f'{TREAT}_{CFG}' + ('_alt' if ALT else '') + ('_kref' if KREF_ONLY else '') + ('_direct' if DIRECT else '')\n",
     "TAG = (f'{TREAT}_{CFG}' + ('_alt' if ALT else '') + ('_kref' if KREF_ONLY else '') + ('_direct' if DIRECT else '')\n"
     "       + ('_runscale' if RUN_SCALE else ''))\n"
     "assert not (RUN_SCALE and (ALT or TREAT != 'N2')), '--run-scale is an N2 reading of F5 (A7)'\n"),
    ("OUT = dict(protocol_sha256=C.protocol_sha(), treatment=TREAT, config=CFG, alt_scale=ALT, kref_only=KREF_ONLY,\n",
     "OUT = dict(protocol_sha256=C.protocol_sha(), treatment=TREAT, config=CFG, alt_scale=ALT, kref_only=KREF_ONLY,\n"
     "           run_scale=RUN_SCALE,\n"),
    ("            self.yhat = yws[0]\n",
     "            self.yhat = yws[0]\n"
     "            if RUN_SCALE:                          # A7: the heaviest run heavy neutrino at w\n"
     "                self.r_w = self.cp['w']/float(np.max(self.yhat))\n"),
    ("    if r['RC'] and not ALT:                      # A5(b): the alt-scale reading is not multi-started\n",
     "    if r['RC'] and not ALT and not RUN_SCALE:    # A5(b), A7: these readings are not multi-started\n"),
]
for o, n in reps:
    assert s.count(o) == 1, o[:70]
    s = s.replace(o, n)
p.write_bytes(s.encode('utf-8'))
print('ok')
